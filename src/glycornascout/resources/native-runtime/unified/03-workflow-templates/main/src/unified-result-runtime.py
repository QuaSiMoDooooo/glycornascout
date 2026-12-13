# Purpose: Publish selected-reference categories and complete source labels through unchanged native result readers
# Created: 2026-11-08
# Creator: Quasimodo
# Last modified: 2026-11-08
"""Per-invocation result contracts; shared Web module globals remain unchanged."""
from __future__ import annotations

from collections import Counter
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import tempfile
from types import FunctionType


def module(name, filename):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(filename))
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


CATEGORIES = module('task_result_categories', 'reference-rna-categories.py')
EV = module('task_result_ev_labels', 'ev-result-annotations.py')
GENES = module('task_result_gene_labels', 'reference-gene-labels.py')
LABELS = module('task_result_coordinate_labels', 'reference-coordinate-labels.py')


def scoped(function, **values):
    result = FunctionType(function.__code__, dict(function.__globals__, **values), function.__name__,
                          function.__defaults__, function.__closure__)
    result.__kwdefaults__ = function.__kwdefaults__
    return result


def rewrite_categories(path, library):
    """Change only rna_type, retaining every scientific value and native identity."""
    before, after, count = Counter(), Counter(), 0
    original_hash, changed_hash = hashlib.sha256(), hashlib.sha256()
    fd = tempfile.NamedTemporaryFile('w', dir=path.parent, prefix='.category-', delete=False, newline='')
    temporary = Path(fd.name)
    try:
        with path.open(newline='') as source, fd as target:
            reader = csv.DictReader(source, delimiter=chr(9))
            if (not reader.fieldnames or len(reader.fieldnames) != len(set(reader.fieldnames))
                    or not {'rna_id', 'rna_type'} <= set(reader.fieldnames)):
                raise ValueError('Candidate table requires unique identity and category columns')
            writer = csv.DictWriter(target, fieldnames=reader.fieldnames, delimiter=chr(9), lineterminator=chr(10))
            writer.writeheader()
            for row in reader:
                if None in row or None in row.values():
                    raise ValueError('Candidate table contains malformed rows')
                updated = CATEGORIES.classify(row, library)
                for record, digest in ((row, original_hash), (updated, changed_hash)):
                    digest.update((json.dumps({k:v for k,v in record.items() if k != 'rna_type'}, sort_keys=True)+chr(10)).encode())
                before[row['rna_type']] += 1; after[updated['rna_type']] += 1
                writer.writerow(updated); count += 1
        if original_hash.hexdigest() != changed_hash.hexdigest():
            raise ValueError('RNA category publication changed scientific candidate values')
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
    return dict(rows=count, before_categories=dict(before), after_categories=dict(after),
                unchanged_scientific_values_sha256=original_hash.hexdigest())


def publish(directory, config, design, native, sources, annotation_sources, annotations, distributions):
    """Apply already validated whole-library contracts using the task's exact files."""
    directory = Path(directory); pid = design['pipeline_id']
    from_manifest = json.loads((directory/config['web_source_binding']['path']).read_text())['manifest']
    checksums = {row['role']: row.get('sha256') for row in from_manifest['files']}
    # Custom uploads may omit declared hashes; the source consumer has compared
    # every staged file to the immutable original ZIP before this function.
    for role, path in sources.items():
        if not checksums.get(role):
            checksums[role] = CATEGORIES.sha(path)
    library = CATEGORIES.load_categories(pid, sources, checksums)
    report = dict(source_binding=config['web_source_binding'],
                  categories=rewrite_categories(directory/'analysis/result/candidates.tsv', library),
                  annotation_source_contracts={})
    gene_cache, coordinate_cache = {}, {}
    native_gtf, native_ev, native_coordinates = annotations._gtf, annotations._ev, annotations._coordinate_sidecar
    def gtf(path, data):
        native_gtf(path, data)
        if str(path) not in gene_cache:
            gene_cache[str(path)] = GENES.gene_labels(path)
        labels, evidence = gene_cache[str(path)]
        selected = GENES.apply_gene_labels(data, labels)
        report['annotation_source_contracts']['gtf'] = dict(evidence, selected=selected)
    def ev(current_sources, data):
        native_ev(current_sources, data)
        labels, evidence = EV.source_lengths(current_sources)
        selected = EV.apply_source_lengths(data, labels)
        report['annotation_source_contracts']['ev'] = dict(evidence, selected=selected)
    def coordinates(path, data, **kwargs):
        native_coordinates(path, data, **kwargs)
        if pid in LABELS.WORKFLOWS:
            if str(path) not in coordinate_cache:
                coordinate_cache[str(path)] = LABELS.source_labels(path)
            labels, evidence = coordinate_cache[str(path)]
            selected = LABELS.apply_labels(data, labels, separate_precursors=kwargs.get('separate_precursors', True))
            report['annotation_source_contracts']['coordinate_labels'] = dict(evidence, selected=selected)
    build = scoped(annotations.build_annotations, _gtf=gtf, _ev=ev, _coordinate_sidecar=coordinates)
    save = scoped(annotations.save_annotations, build_annotations=build)
    save(directory, design, sources=annotation_sources, native=native)
    metrics = dict(distributions.METRICS, **CATEGORIES.RESULT_METRICS)
    build = scoped(distributions.build_distribution, METRICS=metrics)
    scoped(distributions.save_distribution, build_distribution=build)(directory, design, native)
    report['metric'] = metrics[pid]
    (directory/'analysis/result/result-source-contract.json').write_text(json.dumps(report, indent=2)+chr(10))
    return report
