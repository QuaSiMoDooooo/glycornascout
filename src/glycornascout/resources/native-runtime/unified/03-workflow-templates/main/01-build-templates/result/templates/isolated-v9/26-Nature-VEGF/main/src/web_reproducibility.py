"""Versioned controls for native tools whose defaults depend on scheduling."""
from __future__ import annotations

import hashlib
from functools import lru_cache
from pathlib import Path

VERSION = 'native-deterministic-v1'
PIPELINES = {'ont', 'scoops', 'amour', 'vegf'}
SALMON_SEED = 104729


@lru_cache(maxsize=1024)
def _artifact_digest(path, signature):
    from .workflow import sha256
    return sha256(path)


def example_cache(pid):
    """Resolve a twice-verified cache; an unregistered workflow stays archival."""
    import json
    from .workflow import ROOT, sha256
    registry = ROOT/'runtime/reproducible-examples.json'
    if not registry.is_file():
        return None
    record = json.loads(registry.read_text()).get(pid)
    if record is None:
        return None
    if record['version'] != VERSION:
        raise ValueError('Example cache method version is stale: '+pid)
    directory = Path(record['directory']).resolve()
    receipt = Path(record['receipt']).resolve()
    runtime = (ROOT/'runtime').resolve()
    if not directory.is_relative_to(runtime) or not receipt.is_relative_to(runtime):
        raise ValueError('Example cache must stay inside the server runtime')
    report = json.loads(receipt.read_text())
    if (report.get('state') != 'matched' or report.get('version') != VERSION or
            not report.get('checks') or not all(report['checks'].values()) or
            sha256(receipt) != record['receipt_sha256']):
        raise ValueError('Example cache lacks an intact exact-repeat receipt: '+pid)
    complete = directory/'cohort/complete.json'
    if sha256(complete) != record['complete_sha256']:
        raise ValueError('Example cache completion report changed: '+pid)
    for name, digest in record['artifacts'].items():
        path = directory/name
        stat = path.stat()
        signature = (stat.st_dev, stat.st_ino, stat.st_mtime_ns, stat.st_ctime_ns, stat.st_size)
        if not path.resolve().is_relative_to(directory) or _artifact_digest(path, signature) != digest:
            raise ValueError('Example cache artifact changed: '+pid+'/'+name)
    return directory


def patch_runtime(text, pid):
    """Patch the task-owned snapshot, keeping scientific source files immutable."""
    if pid not in PIPELINES:
        return text

    def replace(old, new):
        nonlocal text
        if text.count(old) != 1:
            raise ValueError(f'Reproducibility binding changed: {pid}: {old}')
        text = text.replace(old, new)

    if pid in {'scoops', 'amour'}:
        # Kallisto samples fragment lengths while workers finish read batches.
        # Its --seed controls bootstraps, not this fragment-distribution sample.
        old = "'quant','-i',a['kallisto'],'-o',folder,'-t',t]"
        replace(old, "'quant','-i',a['kallisto'],'-o',folder,'-t','1']")
    if pid == 'amour':
        replace("f'threads={t}',\n                         '-Xmx48g','dedupe=t'",
                "'threads=1','fetchthreads=1','seed=1','entryfilter=t',\n                         '-Xmx48g','dedupe=t'")
    if pid == 'ont':
        replace("'-l','U','-p',t,'-o',folder]",
                "'-l','U','-p','1','-o',folder]")
        marker = "self.env=os.environ.copy();env=Path(config['environment_prefix'])"
        replace(marker, marker + "\n        self.env['GLYCO_SALMON_SEED']='104729'")
    return text


def configure(cfg, pid):
    if pid not in PIPELINES:
        return
    cfg['reproducibility'] = dict(version=VERSION)
    if pid in {'scoops', 'amour'}:
        cfg['reproducibility']['kallisto_quant_threads'] = 1
    if pid == 'amour':
        cfg['reproducibility']['clumpify'] = dict(threads=1, fetchthreads=1,
                                                seed=1, entryfilter=True)
    if pid == 'vegf':
        cfg['reproducibility']['umi_ties'] = 'per-read-seeded-canonical-order'
    if pid == 'ont':
        from .workflow import ROOT
        binary = ROOT.parents[1]/'bin/salmon-seeded-1.10.0/install/bin/salmon'
        if not binary.is_file():
            raise ValueError('Build the seeded Salmon dependency with scripts/build-seeded-salmon.py')
        cfg['tools']['salmon'] = str(binary)
        with binary.open('rb') as handle:
            digest = hashlib.file_digest(handle, 'sha256').hexdigest()
        cfg['reproducibility'].update(salmon_seed=SALMON_SEED, salmon_quant_threads=1,
                                      salmon_binary_sha256=digest)


def counter_class(source):
    """Keep best-AS UMI deduplication, with a seed specific to each read.

    Canonical candidate order removes dependence on SAM reference encounter
    order. The tuple key also preserves unrestricted transcript/position ranges.
    """
    import importlib.util
    import random
    spec = importlib.util.spec_from_file_location('vegf_native_counter', source)
    module = importlib.util.module_from_spec(spec)
    # Read external source without creating __pycache__ beside the original.
    exec(compile(Path(source).read_text(), str(source), 'exec'), module.__dict__)

    class Counter(module.DedupCounter):
        def __init__(self, seed):
            super().__init__(seed)
            self.assignment_seed = seed

        def _flush(self):
            if not self.best:
                return
            choices = sorted(set(self.best), key=lambda x: (
                x[0], self.ref_names[x[1]], x[2], x[3]))
            identity = f'{self.assignment_seed}\0{self.cur_read}'.encode()
            seed = int.from_bytes(hashlib.sha256(identity).digest(), 'big')
            key = random.Random(seed).choice(choices)
            if key not in self.seen:
                self.seen.add(key)
                self.counts[self.ref_names[key[1]]] += 1
            self.best = []
            self.best_score = None

    return Counter
