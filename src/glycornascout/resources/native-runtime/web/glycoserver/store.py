"""MongoDB task registry. Large files remain outside MongoDB."""
from datetime import datetime, timedelta, timezone
import hashlib
import hmac
import re
from pymongo import MongoClient


class JobStore:
    def __init__(self, uri, database, *, initialize_email_indexes=True):
        self.client = MongoClient(uri, serverSelectionTimeoutMS=2000, tz_aware=True)
        self.collection = self.client[database].jobs
        self.aliases = self.client[database].job_aliases
        self.structures = self.client[database].structures
        self.email_access_codes = self.client[database].email_access_codes
        self.email_access_limits = self.client[database].email_access_limits
        self.email_access_sessions = self.client[database].email_access_sessions
        if initialize_email_indexes:
            self.email_access_codes.create_index('expires_at', expireAfterSeconds=0)
            self.email_access_limits.create_index('expires_at', expireAfterSeconds=0)
            self.email_access_sessions.create_index('expires_at', expireAfterSeconds=0)

    def ping(self):
        self.client.admin.command('ping')

    def create(self, job):
        value = dict(job)
        value['created_at'] = datetime.now(timezone.utc).isoformat()
        self.collection.insert_one(value)

    def update(self, job_id, **fields):
        fields['updated_at'] = datetime.now(timezone.utc).isoformat()
        query = {'_id': job_id}
        if 'state' in fields:
            query['state'] = {'$nin': ['completed', 'failed']}
        self.collection.update_one(query, {'$set': fields})

    def replace_completed_demo(self, job, expected):
        """Replace a reviewed demo generation without retaining obsolete fields."""
        if (job.get('_id') != expected.get('_id') or job.get('state') != 'completed'
                or not job.get('permanent') or expected.get('state') != 'completed'
                or not expected.get('permanent')):
            raise ValueError('Demo replacement requires matching completed permanent jobs')
        query = dict(_id=expected['_id'], state='completed', permanent=True,
                     updated_at=expected.get('updated_at', {'$exists': False}))
        value = dict(job, updated_at=datetime.now(timezone.utc).isoformat())
        result = self.collection.replace_one(query, value, upsert=False)
        return result.matched_count == 1

    def get(self, job_id):
        return self.collection.find_one({'_id': job_id})

    def get_alias(self, job_id):
        row = self.aliases.find_one({'_id': job_id}, {'job_id': 1})
        return row['job_id'] if row is not None else None

    def delete(self, job_id):
        deleted = self.collection.delete_one({'_id': job_id})
        if deleted.deleted_count:
            self.structures.delete_many({'job_id': job_id})
        return deleted

    def expired(self):
        return list(self.collection.find({'expires_at': {'$lte': datetime.now(timezone.utc).isoformat()},
                                          'permanent': {'$ne': True}},
                                         {'_id': 1, 'state': 1, 'worker_pid': 1}))

    @staticmethod
    def _email_key(email):
        return hashlib.sha256(email.strip().lower().encode('utf-8')).hexdigest()

    def create_email_challenge(self, email, code_hash, *, now, expires_at):
        key = self._email_key(email)
        previous = self.email_access_limits.find_one({'_id': key}) or {}
        recent = [stamp for stamp in previous.get('request_times', [])
                  if stamp > now - timedelta(days=1)]
        if previous.get('last_requested_at') and previous['last_requested_at'] > now - timedelta(seconds=60):
            return False
        if len(recent) >= 10:
            return False
        self.email_access_limits.replace_one(
            {'_id': key},
            {'_id': key, 'last_requested_at': now, 'expires_at': now + timedelta(days=1),
             'request_times': [*recent, now]},
            upsert=True,
        )
        self.email_access_codes.replace_one(
            {'_id': key},
            {'_id': key, 'code_hash': code_hash, 'created_at': now, 'expires_at': expires_at,
             'attempts': 0},
            upsert=True,
        )
        return True

    def consume_email_challenge(self, email, code_hash, *, now):
        key = self._email_key(email)
        record = self.email_access_codes.find_one(
            {'_id': key, 'expires_at': {'$gt': now}, 'attempts': {'$lt': 5}})
        if not record:
            return False
        if not hmac.compare_digest(record.get('code_hash', ''), code_hash):
            self.email_access_codes.update_one(
                {'_id': key, 'expires_at': {'$gt': now}, 'attempts': {'$lt': 5}},
                {'$inc': {'attempts': 1}},
            )
            return False
        deleted = self.email_access_codes.delete_one(
            {'_id': key, 'code_hash': code_hash, 'expires_at': {'$gt': now}})
        return deleted.deleted_count == 1

    def delete_email_challenge(self, email):
        self.email_access_codes.delete_one({'_id': self._email_key(email)})

    def create_email_access_session(self, email, token, *, expires_at):
        self.email_access_sessions.insert_one({
            '_id': hashlib.sha256(token.encode('utf-8')).hexdigest(),
            'email': email.strip().lower(),
            'created_at': datetime.now(timezone.utc),
            'expires_at': expires_at,
        })

    def email_for_session(self, token, *, now=None):
        now = now or datetime.now(timezone.utc)
        record = self.email_access_sessions.find_one({
            '_id': hashlib.sha256(token.encode('utf-8')).hexdigest(),
            'expires_at': {'$gt': now},
        }, {'email': 1})
        return record.get('email') if record else None

    def delete_email_access_session(self, token):
        self.email_access_sessions.delete_one({
            '_id': hashlib.sha256(token.encode('utf-8')).hexdigest(),
        })

    def list_email_jobs(self, email, *, now_iso):
        pattern = '^' + re.escape(email.strip()) + '$'
        query = {
            'notification_email': {'$regex': pattern, '$options': 'i'},
            'expires_at': {'$gt': now_iso},
            'permanent': {'$ne': True},
        }
        projection = {
            '_id': 1, 'state': 1, 'design': 1, 'created_at': 1, 'updated_at': 1,
            'expires_at': 1, 'candidate_rows': 1, 'notification_state': 1,
        }
        return list(self.collection.find(query, projection).sort(
            [('created_at', -1), ('_id', 1)]))

    def record_structure(self, key, record, *, job_id=None):
        """Keep structure source and method queryable alongside the filesystem artifact."""
        value = {field: record.get(field) for field in (
            'status', 'error', 'sequence_sha256', 'sequence_length', 'method', 'source',
            'source_accession', 'template', 'fallback_reason', 'mfe_kcal_mol', 'tool_version',
            'created_at', 'has_json', 'rna_type', 'structure_reason',
            'template_artifacts_matched', 'template_pairing_verified', 'layout_source',
            'r2dt_screen_version')}
        if job_id:
            value['job_id'] = job_id
        self.structures.update_one({'_id': key}, {'$set': value}, upsert=True)

    def get_structure(self, key):
        """Read a structure's persisted method and failure reason."""
        return self.structures.find_one({'_id': key}, {'_id': 0})
