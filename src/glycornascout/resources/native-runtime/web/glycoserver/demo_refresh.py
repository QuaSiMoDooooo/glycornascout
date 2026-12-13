"""Refresh completed permanent demos from exactly verified example revisions."""
from __future__ import annotations

import copy
from datetime import datetime, timezone
import fcntl
import json
from pathlib import Path
import shutil
import tempfile


def refresh_if_stale(existing, design, runtime, store, *, entry=None):
    if entry is not None:
        from .unified_demo_refresh import refresh
        return refresh(existing, design, runtime, store, entry)
    if (design.get('reference_snapshot') or '').startswith('unified-'):
        raise ValueError('Unified demo refresh requires its explicit selected entry')
    from . import literature, literature_worker, reproducibility
    from .workflow import sha256
    pid=design['pipeline_id']
    if pid=='cell24':
        from .cell24_cache import validated_cache
        from . import cell24_annotations, cell24_bindings
        from .literature_results import CELL24_RESULT_VIEW
        from .workflow import sha256
        cache=validated_cache()
        revision=dict(version='cell24-pmn-dynamic-v1',cache=str(cache),
                      result_view=CELL24_RESULT_VIEW,
                      representative_sha256=sha256(Path(cell24_annotations.__file__)),
                      template_binding_sha256=sha256(Path(cell24_bindings.__file__)),
                      complete_sha256=sha256(cache/'cohort/complete.json'),
                      selection_sha256=sha256(literature.selection_path(pid)),
                      policy_sha256=sha256(cache/'cohort/glycorna-identification.json'))
    else:
        cache = reproducibility.example_cache(pid)
        if cache is None:
            return existing
        revision = dict(version=reproducibility.VERSION, cache=str(cache))
    if existing.get('example_revision') == revision:
        return existing
    ident = existing['_id']; runtime = Path(runtime)
    locks = runtime/'demo-refresh-locks'; locks.mkdir(exist_ok=True)
    with (locks/(ident+'.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        latest = store.get(ident)
        if latest.get('example_revision') == revision:
            return latest
        if latest.get('state') != 'completed' or not latest.get('permanent'):
            raise ValueError('Only completed permanent examples can be refreshed')
        jobs = runtime/'jobs'; destination = jobs/ident
        job = copy.deepcopy(latest)
        job['design'] = copy.deepcopy(design)
        job['workflow_sha256']=sha256(literature.root(pid)/'main/Snakefile')
        # Refreshing a displayed demo must not resend an old notification.
        job['notification_email'] = None
        paths = literature.example_paths(design)
        job['input_files'] = {key:dict(source=path, bytes=Path(path).stat().st_size,
                                      sha256=None) for key,path in paths.items()}
        temporary = Path(tempfile.mkdtemp(prefix='demo-refresh-', dir=runtime))
        class Capture:
            fields = {}
            def update(self, _ident, **fields):
                self.fields.update(fields)
        capture = Capture()
        try:
            literature.make_config(temporary, design, paths)
            literature_worker.execute(job, temporary, capture)
            # Configuration paths must describe the installed directory after
            # the atomic swap, rather than its temporary construction path.
            for name in ('config.yaml', 'configuration.json', 'manifest.json', 'analysis/result/rna-distribution.json', 'analysis/result/candidate-annotations.json'):
                path = temporary/name
                if path.is_file():
                    path.write_text(path.read_text().replace(str(temporary), str(destination)))
            archive = runtime/'demo-history'/ident
            archive.mkdir(parents=True, exist_ok=True)
            stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
            previous = archive/stamp
            destination.rename(previous)
            try:
                temporary.rename(destination)
                store.update(ident, **capture.fields, design=design, workflow_sha256=job['workflow_sha256'],
                             example_revision=revision, previous_demo_directory=str(previous))
            except Exception:
                if destination.exists():
                    destination.rename(temporary)
                previous.rename(destination)
                raise
        finally:
            if temporary.exists():
                shutil.rmtree(temporary)
        return store.get(ident)
