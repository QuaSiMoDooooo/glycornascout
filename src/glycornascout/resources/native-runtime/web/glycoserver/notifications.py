"""Optional SMTP completion mail with a token-bearing result link."""
from __future__ import annotations

import fcntl
import logging
import os
import re
import smtplib
import time
from datetime import datetime, timedelta, timezone
from pathlib import Path
from email.message import EmailMessage
from urllib.parse import quote, urlsplit

from pymongo import ReturnDocument

EMAIL = re.compile(r'^[A-Za-z0-9.!#$%&\'*+/=?^_`{|}~-]+@[A-Za-z0-9](?:[A-Za-z0-9.-]*[A-Za-z0-9])?$')


def enabled():
    if not all(os.environ.get(key) for key in ('GLYCO_SMTP_HOST', 'GLYCO_SMTP_FROM', 'GLYCO_PUBLIC_URL')):
        return False
    url = urlsplit(os.environ['GLYCO_PUBLIC_URL'])
    return url.scheme in {'http', 'https'} and bool(url.netloc) and not any((url.username, url.password, url.query, url.fragment))


def validate_recipient(value):
    if value in (None, ''):
        return None
    if not isinstance(value, str) or len(value) > 254 or not EMAIL.fullmatch(value) or '..' in value:
        raise ValueError('notification_email: enter one valid email address')
    if not enabled():
        raise ValueError('Email notifications are unavailable: configure SMTP and an absolute HTTP(S) GLYCO_PUBLIC_URL')
    return value


def send_completed(recipient, job_id, token, analysis, *, submitted_at=None):
    _send_terminal_message(recipient, job_id, token, analysis, 'completed', submitted_at)


def send_failed(recipient, job_id, token, analysis, *, submitted_at=None):
    _send_terminal_message(recipient, job_id, token, analysis, 'failed', submitted_at)


def _send_terminal_message(recipient, job_id, token, analysis, state, submitted_at):
    message = EmailMessage()
    message['From'] = os.environ['GLYCO_SMTP_FROM']
    message['To'] = recipient
    message['Subject'] = f'GlycoRNAScout analysis {state} · {job_id[:12]}'
    base = os.environ['GLYCO_PUBLIC_URL'].rstrip('/') + '/'
    access = quote(token, safe='')
    if state == 'completed':
        action = 'Open results'
        link = f'{base}#/results?id={job_id}&token={access}'
    else:
        action = 'Open task status'
        link = f'{base}#job={job_id}&token={access}'
    submitted = f'Submitted (UTC): {submitted_at}\n' if submitted_at else ''
    message.set_content(
        f'Your analysis "{analysis}" has {state}.\n'
        f'Job ID: {job_id}\n{submitted}\n{action}: {link}\n\n'
        'This link grants access to the job until its retention period ends. Do not forward it.'
    )
    _send_message(message)


def send_email_access_code(recipient, code):
    """Send a short-lived code used to retrieve jobs associated with an email."""
    message = EmailMessage()
    message['From'] = os.environ['GLYCO_SMTP_FROM']
    message['To'] = recipient
    message['Subject'] = 'GlycoRNAScout Jobs access code'
    message.set_content(
        f'Your GlycoRNAScout Jobs access code is {code}.\n\n'
        'The code expires in 10 minutes and can be used once. '
        'If you did not request it, you can ignore this message.'
    )
    _send_message(message)


def _send_message(message):
    port = int(os.environ.get('GLYCO_SMTP_PORT', '587'))
    accepted = False
    try:
        with smtplib.SMTP(os.environ['GLYCO_SMTP_HOST'], port, timeout=20) as client:
            if os.environ.get('GLYCO_SMTP_STARTTLS', 'true').lower() == 'true':
                client.starttls()
            username = os.environ.get('GLYCO_SMTP_USER')
            if username:
                client.login(username, os.environ.get('GLYCO_SMTP_PASSWORD', ''))
            client.send_message(message)
            accepted = True
    except (OSError, smtplib.SMTPException):
        if not accepted:
            raise


def deliver_terminal_notifications(collection, runtime):
    """Claim one saved terminal outcome and keep mail retries independent of the analysis."""
    runtime = Path(runtime)
    runtime.mkdir(parents=True, exist_ok=True)
    with (runtime / 'notification-delivery.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return False
        now = datetime.now(timezone.utc)
        # A prior process may have stopped after SMTP accepted the message.
        for job in collection.find({'notification_state': 'sending'}, {'_id': 1}):
            collection.update_one({'_id': job['_id'], 'notification_state': 'sending'},
                                  {'$set': {'notification_state': 'failed',
                                            'notification_error': 'Email delivery could not be confirmed.'}})
            (runtime / 'jobs' / job['_id'] / '.notification-token').unlink(missing_ok=True)
        job = collection.find_one_and_update(
            {'state': {'$in': ['completed', 'failed']}, 'notification_state': 'pending',
             'expires_at': {'$gt': now.isoformat()}, 'queue_deleting': {'$ne': True},
             '$or': [{'notification_retry_at': {'$exists': False}},
                     {'notification_retry_at': {'$lte': now.isoformat()}}]},
            {'$set': {'notification_state': 'sending'}, '$inc': {'notification_attempts': 1}},
            sort=[('created_at', 1), ('_id', 1)], return_document=ReturnDocument.AFTER,
        )
        if job is None:
            return False
        job_id = job['_id']
        secret = runtime / 'jobs' / job_id / '.notification-token'
        design = job['design']
        fields = {'notification_state': 'sent', 'notification_outcome': job['state']}
        sender = send_completed if job['state'] == 'completed' else send_failed
        try:
            sender(job['notification_email'], job_id, secret.read_text(),
                   design.get('experiment_name') or design.get('project_name') or 'Analysis',
                   submitted_at=job.get('created_at'))
        except (smtplib.SMTPResponseException, smtplib.SMTPRecipientsRefused, ConnectionRefusedError) as error:
            if isinstance(error, smtplib.SMTPRecipientsRefused):
                transient = bool(error.recipients) and all(400 <= code < 500 for code, _ in error.recipients.values())
            else:
                transient = isinstance(error, ConnectionRefusedError) or 400 <= error.smtp_code < 500
            fields['notification_state'] = 'failed'
            fields['notification_error'] = 'The mail server rejected the notification.'
            if transient and job['notification_attempts'] < 3:
                fields['notification_state'] = 'pending'
                retry_at = datetime.now(timezone.utc) + timedelta(seconds=60 * job['notification_attempts'])
                fields['notification_retry_at'] = retry_at.isoformat()
        except FileNotFoundError:
            fields.update(notification_state='failed', notification_error='The task access link is unavailable.')
        except (OSError, smtplib.SMTPException):
            fields.update(notification_state='failed', notification_error='Email delivery could not be confirmed.')
        update = {'$set': fields}
        if fields['notification_state'] == 'sent':
            fields['notification_sent_at'] = datetime.now(timezone.utc).isoformat()
            update['$unset'] = {'notification_error': '', 'notification_retry_at': ''}
        collection.update_one({'_id': job_id, 'notification_state': 'sending'}, update)
        if fields['notification_state'] != 'pending':
            secret.unlink(missing_ok=True)
        return True


def notification_loop(collection, runtime):
    logger = logging.getLogger(__name__)
    while True:
        try:
            if deliver_terminal_notifications(collection, runtime):
                continue
        except Exception:
            logger.exception('Could not process analysis notifications')
        time.sleep(5)
