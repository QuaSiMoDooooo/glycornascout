# Purpose: Preserve official GTF gene labels and use explicit stable-ID labels only where the selected source omits gene_name
# Created: 2026-11-08
# Creator: Quasimodo
# Last modified: 2026-11-08
"""Audit the entire supplied annotation; do not invent gene symbols or search other releases."""
from __future__ import annotations

import gzip
import re


def gene_labels(path):
    names, genes = {}, set()
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt', encoding='utf-8') as stream:
        for line in stream:
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) != 9:
                raise ValueError('Gene labels require a complete valid source GTF')
            attributes = dict(re.findall(r'(\w+) "([^"]*)"', fields[8]))
            identity = attributes.get('gene_id')
            if not identity:
                continue
            genes.add(identity)
            name = attributes.get('gene_name', '').strip()
            if name:
                if identity in names and names[identity] != name:
                    raise ValueError('Selected source GTF assigns conflicting gene names: '+identity)
                names[identity] = name
    if not genes:
        raise ValueError('Selected source GTF contains no gene identities')
    return {identity: names.get(identity) or identity for identity in genes}, dict(
        scope='complete_selected_reference_library', gene_ids=len(genes),
        official_gene_names=len(names), stable_gene_id_labels=len(genes-set(names)))


def apply_gene_labels(data, labels):
    fallback = 0
    for identity, item in data.items():
        if identity not in labels:
            raise ValueError('Result gene identity is absent from the selected complete source GTF: '+identity)
        if item['names']:
            continue
        label = labels[identity]
        item['names'].add(label)
        item['name_order'].append(label)
        item['preferred_name'] = label
        if label == identity:
            item['sources'].add('gtf: stable gene_id label; source gene_name absent')
            fallback += 1
        else:
            item['sources'].add('gtf: official source gene_name')
    return dict(stable_gene_id_labels=fallback)
