"""Source GeneID-scoped name compatibility for unchanged VEGF curation rules.

An alias is never a GeneID join key and never supplies a genomic coordinate.
Current display names and the native reference/counting identities are retained.
"""
from __future__ import annotations

import csv
import gzip


def read_aliases(path, species, expected_genes, source_id, source_sha256):
    permitted = {species['taxid'], *species.get('annotation_taxids', [])}
    result = {}
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt', encoding='utf-8') as stream:
        reader = csv.reader(stream, delimiter='\t')
        header = [value.lstrip('#') for value in next(reader, [])]
        names = ['tax_id', 'GeneID', 'Symbol', 'Synonyms']
        if not set(names) <= set(header):
            raise ValueError('NCBI gene_info lacks explicit GeneID, Symbol or Synonyms')
        indices = [header.index(name) for name in names]
        for values in reader:
            if not values or values[0].startswith('#'):
                continue
            if len(values) != len(header):
                raise ValueError('Truncated complete NCBI gene alias source row')
            taxid, gene_id, symbol, synonyms = [values[i] for i in indices]
            if int(taxid) not in permitted:
                continue
            if gene_id not in expected_genes or symbol != expected_genes[gene_id]['symbol']:
                raise ValueError('Gene alias source differs from the frozen species/GeneID metadata')
            value = dict(gene_id=gene_id, official_symbol=symbol,
                         synonyms=sorted(set(synonyms.split('|')) - {'', '-', symbol}),
                         source_id=source_id, source_sha256=source_sha256)
            if gene_id in result and result[gene_id] != value:
                raise ValueError('Conflicting source aliases for the same exact GeneID')
            result[gene_id] = value
    if result.keys() != expected_genes.keys():
        raise ValueError('NCBI gene aliases do not cover the complete frozen species gene metadata')
    return result


def canonical_evidence(record, aliases, rules):
    """Match a declared synonym belonging to this record's already resolved GeneID."""
    if (record.get('type') or record.get('output_type')) != 'rRNA':
        return None
    gene_id = record.get('gene_id', '')
    source = aliases.get(gene_id)
    if not source or source['gene_id'] != gene_id:
        return None
    if record.get('gene_name') not in {source['official_symbol'], *source['synonyms']}:
        return None
    pattern = rules.get('rRNA', {}).get('canonical_symbol_regex')
    if pattern is None:
        return None
    matches = sorted(alias for alias in source['synonyms'] if pattern.fullmatch(alias))
    if not matches:
        return None
    return dict(gene_id=gene_id, official_symbol=source['official_symbol'],
                selected_name=record['gene_name'], matched_source_alias=matches[0],
                source_id=source['source_id'], source_sha256=source['source_sha256'])


def curated_with_alias(group, native_rule, rules, aliases):
    """Re-evaluate only an otherwise rejected canonical-name condition."""
    keep, reason = native_rule(group, rules)
    if keep or reason != 'noncanonical_rRNA':
        return keep, reason, None
    evidence = canonical_evidence(group, aliases, rules)
    if evidence is None:
        return keep, reason, None
    accepted, _ = native_rule(dict(group, gene_name=evidence['matched_source_alias']), rules)
    if accepted:
        return True, 'kept_source_gene_alias', evidence
    return keep, reason, None
