#!/usr/bin/env python3
# Purpose: Build unified VEGF curated small-RNA references with native selection and complete source annotations
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-07
"""Keep native exact-sequence/UMI units; no author sequence inheritance or sample-dependent membership."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import fcntl
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import sqlite3
import subprocess
import sys
import tempfile

MAIN = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(MAIN/'src'))
import vegf_source_policy as policy
import vegf_gene_aliases as gene_names
from reference_model import Locus


def module(name, filename):
    spec = importlib.util.spec_from_file_location(name,Path(__file__).with_name(filename))
    value = importlib.util.module_from_spec(spec); spec.loader.exec_module(value)
    return value


builder = module('vegf_build_dependencies','build-ensembl-workflow-references.py')
metadata = module('vegf_source_metadata','prepare-vegf-metadata.py')
REVISION = 'native-curated-v1'
ALIASED_REVISION = 'native-curated-v2'
COORDINATE_FIELDS = ['reference_id','reference_role','reference_sha256','rna_name','rna_type','sequence_length',
    'chrom','start_0','end_exclusive','strand','assembly','location_kind','location_scope','exon_blocks','source','reason',
    'source_reference_id','source_provider','source_gene_id','source_rna_name','source_rna_type','direct_source_annotations']
DECISION_FIELDS = ['source_reference_id','source_role','source_rna_type','output_type','gene_name','sequence_length',
    'sequence_sha256','selection_reason','status','reason','representative_id','curation_name_evidence']
csv.field_size_limit(64*1024*1024)


def table(path):
    with Path(path).open(encoding='utf-8') as stream:
        yield from csv.DictReader(stream,delimiter='\t')


def write_table(path, rows, fields):
    with Path(path).open('w',encoding='utf-8') as stream:
        writer = csv.DictWriter(stream,fieldnames=fields,delimiter='\t',lineterminator='\n',extrasaction='ignore')
        writer.writeheader(); writer.writerows(rows)


def compile_rules(config, species):
    settings = config['species'][species]
    types = {}; excludes = set(); conditions = {}
    for row in settings['types']:
        name, value = row['rnacentral_type'], row['output_type']
        if row.get('condition'): conditions[name] = row['condition']
        if not value or value == 'EXCLUDE': excludes.add(name)
        else: types[name] = value
    canonical = [(int(r['priority']),r['pattern'],re.compile(r['pattern']),r['output_type']) for r in settings['canonical']]
    canonical.sort(key=lambda r:(r[0],-len(r[1])))
    rules = defaultdict(dict)
    for row in settings['curation']:
        name, rule, value = row['output_type'],row['rule'],row.get('value') or ''
        if rule == 'exclude_keywords': rules[name][rule] = [v.lower() for v in value.split('|') if v]
        elif rule in {'canonical_genes','allow_no_location_genes'}: rules[name][rule] = {v for v in value.split('|') if v}
        elif rule in {'canonical_symbol_regex','exclude_generic_name'}: rules[name][rule] = re.compile(value)
        elif rule == 'canonical_description_regex': rules[name][rule] = re.compile(value,re.I)
        elif rule == 'canonical_length_ranges':
            rules[name][rule] = [(label,int(lo),int(hi)) for item in value.split('|')
                                 for label,interval in [item.split(':',1)] for lo,hi in [interval.split('-',1)]]
        elif rule == 'loc_exact_product': rules[name][rule] = [v.strip().lower() for v in value.split('||') if v.strip()]
        elif rule in {'min_length','max_length'}: rules[name][rule] = int(value)
        else: rules[name][rule] = value
    flags = settings['species']
    rules['_species'] = {key:flags.get(key,'yes').strip().lower() in {'yes','true','1'}
                         for key in ['require_gtrnadb','require_mirbase']}
    if flags.get('rrna_description_regex'):
        rules['rRNA']['canonical_description_regex'] = re.compile(flags['rrna_description_regex'],re.I)
    authority = {r['output_type']:dict(gene=r['gene_name_order'].split(','),product=r['product_order'].split(','))
                 for r in settings['authority']}
    return types, excludes, conditions, canonical, rules, authority


def metadata_values(path, species):
    allowed = [species['taxid'],*species.get('annotation_taxids',[])]
    placeholders = ','.join('?' for _ in allowed)
    genes = {}; symbols = defaultdict(set); refs = defaultdict(set); extra = defaultdict(list); descriptions = defaultdict(list)
    with sqlite3.connect(Path(path).resolve().as_uri()+'?mode=ro',uri=True) as connection:
        for gene_id, symbol, description in connection.execute('SELECT gene_id,symbol,description FROM gene WHERE taxid IN ('+placeholders+') ORDER BY taxid,gene_id',allowed):
            value = dict(symbol=symbol,description=description)
            if gene_id in genes and genes[gene_id] != value: raise ValueError('NCBI GeneID has conflicting species metadata')
            genes[gene_id] = value
            if symbol and symbol != '-': symbols[symbol].add(gene_id)
        for accession,gene_id in connection.execute('SELECT accession,gene_id FROM accession WHERE taxid IN ('+placeholders+')',allowed):
            refs[accession].add(gene_id)
            # A versionless RNAcentral annotation can identify a gene. It cannot supply genome coordinates or sequence identity.
            refs[accession.split('.')[0]].add(gene_id)
        for urs,provider,accession,rna_type,name in connection.execute('SELECT urs,provider,accession,rna_type,name FROM expert WHERE taxid IN ('+placeholders+') ORDER BY urs,provider,accession,rna_type,name',allowed):
            extra[urs+'_'+str(species['taxid'])].append([provider,accession,rna_type,name])
        for identity,description in connection.execute('SELECT reference_id,description FROM description WHERE species=? ORDER BY reference_id,description',(species['species'],)):
            descriptions[identity].append(description)
    return genes,{k:next(iter(v)) for k,v in symbols.items() if len(v)==1},\
        {k:next(iter(v)) for k,v in refs.items() if len(v)==1},{k for k,v in refs.items() if len(v)>1},extra,descriptions


def source_record(row, sequence_description, extra, descriptions):
    identity = row['reference_id']
    if not re.fullmatch(r'URS[0-9A-F]{10}_\d+',identity): raise ValueError('Noncanonical RNAcentral source identity')
    types = set(json.loads(row['all_rna_types'])) | {row['rna_type']}
    record = dict(urs=identity,source_role='rnacentral',source_rna_type=row['rna_type'],rna_types=types,
                  fasta_desc=sequence_description,description=(descriptions.get(identity) or [sequence_description])[0],
                  source_length=int(row['sequence_length']),source_sha256=row['sequence_sha256'])
    for provider,accession,kind,name in [*json.loads(row['provider_records']),*extra.get(identity,[])]:
        key = dict(REFSEQ='refseq',GTRNADB='gtrnadb',MIRBASE='mirbase',RFAM='rfam',HGNC='hgnc',
                   SNORNADB='snorna',SNODB='snorna',SNOPY='snorna').get(provider)
        if key:
            value = (accession,name,kind)
            if value not in record.setdefault(key,[]): record[key].append(value)
    return record


def resolve(records, ruleset, gene_values):
    types,excludes,conditions,canonical,_,authority = ruleset
    genes,symbols,accessions,ambiguous = gene_values[:4]
    for record in records.values():
        if record.get('author_record') or record.get('author_match'):
            raise ValueError('Unified VEGF must not inherit historical author sequence membership')
        record['ncbi_symbols'] = {genes[accessions[a]]['symbol'] for a,_,_ in record.get('refseq',[])
                                  if a in accessions and accessions[a] in genes}
    policy.resolve_metadata(records,types,excludes,canonical,conditions,authority,genes,symbols,accessions,ambiguous)


def selection(records, species, rules, aliases=None):
    """Exact full-sequence deduplication precedes native curated selection, as before."""
    groups = defaultdict(list); decisions = {}; aliases = aliases or {}
    for identity,record in sorted(records.items()):
        sequence = record.get('seq','')
        reason = 'outside_native_rna_classes' if not record.get('output_type') else ''
        if not reason and (len(sequence)<10 or set(sequence)-set('ACGTN')): reason = 'invalid_sequence'
        decisions[identity] = dict(source_reference_id=identity,source_role=record['source_role'],
            source_rna_type=record['source_rna_type'],output_type=record.get('output_type') or '',
            gene_name=record.get('gene_name',''),sequence_length=len(sequence),sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest() if sequence else '',
            selection_reason=record.get('selection_reason',''),status='excluded' if reason else 'pending',reason=reason,representative_id='')
        if not reason: groups[sequence].append(record)
    full = []; curated = []
    def key(record):
        canonical = record.get('selection_reason')=='canonical_gene' or gene_names.canonical_evidence(record,aliases,rules) is not None
        return (not canonical,policy.TYPE_PRIORITY[record['output_type']],
                not bool(record.get('gene_name')), min(record.get('locations',[]),default=('~',0,0,'+')),record['urs'])
    for sequence,items in sorted(groups.items()):
        representative = min(items,key=key)
        types = sorted({r['output_type'] for r in items},key=lambda t:policy.TYPE_PRIORITY[t])
        group = dict(seq=sequence,source_reference_id=representative['urs'],urs_ids=sorted(r['urs'] for r in items),
            type=representative['output_type'],type_set=types,gene_name=representative['gene_name'],
            product=representative['product'],description=representative.get('description',''),
            has_location=any(r.get('locations') for r in items),selection_reason=representative['selection_reason'],
            gene_id=representative.get('gene_id',''),ncbi_id=representative.get('ncbi_id',''),
            gtrnadb=any(r.get('gtrnadb') for r in items),
            mirbase_pre=any(k=='pre_miRNA' for r in items for _,_,k in r.get('mirbase',[])),
            mirbase_mature=any(k=='miRNA' for r in items for _,_,k in r.get('mirbase',[])))
        native_rule = policy.curated_keep_human if species=='human' else policy.curated_keep_species
        keep,reason,evidence = gene_names.curated_with_alias(group,native_rule,rules,aliases)
        group['curation_reason'] = reason
        group['curation_name_evidence'] = json.dumps(evidence,sort_keys=True) if evidence else ''
        full.append(group)
        if keep: curated.append(group)
        for record in items:
            decisions[record['urs']].update(status='retained' if keep and record is representative else 'exact_duplicate' if keep else 'excluded_curated',
                                           reason=reason,representative_id=representative['urs'],curation_name_evidence=group['curation_name_evidence'])
    # Reproduce the native type/name ordered IDs, with stable-source tie breaking.
    def assign(groups):
        result = []; counts = Counter()
        for group in sorted(groups,key=lambda g:(policy.TYPE_PRIORITY[g['type']],g['gene_name'],g['urs_ids'][0])):
            category = re.sub(r'[^A-Za-z0-9._-]+','_',group['type']).strip('._-') or 'RNA'
            gene = re.sub(r'[^A-Za-z0-9._-]+','_',group['gene_name']).strip('._-') or 'NA'
            counts[category] += 1
            result.append(dict(group,transcript_id=f'{category}_{gene}_{counts[category]}'))
        return result
    return assign(curated),assign(full),decisions


def coordinates(rows, records, targets, assembly):
    mapping = {source:group for group in targets for source in group['urs_ids']}
    found = set(); emitted = set()
    for row in rows:
        identity = row['reference_id']; group = mapping.get(identity)
        if group is None: continue
        sequence = group['seq']; checksum = hashlib.sha256(sequence.encode()).hexdigest()
        if row['reference_sha256'] != checksum or int(row['sequence_length']) != len(sequence):
            raise ValueError('VEGF direct source coordinate sequence identity mismatch: '+identity)
        if row['location_kind']=='genomic':
            blocks = tuple(tuple(v) for v in json.loads(row['exon_blocks']))
            locus = Locus(row['chrom'],row['strand'],blocks,row['assembly'],row['source'])
            if locus.assembly!=assembly or locus.sequence_length!=len(sequence) or int(row['start_0'])!=blocks[0][0] or int(row['end_exclusive'])!=blocks[-1][1]:
                raise ValueError('VEGF direct source exon/assembly geometry mismatch: '+identity)
        elif row['location_kind'] not in {'rna_reference','sequence_reference'} or not row['reason']:
            raise ValueError('VEGF unresolved source requires an explicit coordinate kind and reason')
        target = group['transcript_id']; found.add(identity)
        value = dict(row,reference_id=target,rna_name=group['gene_name'],rna_type=group['type'],
                     source_reference_id=identity,source_rna_name=row['rna_name'],source_rna_type=row['rna_type'])
        key = tuple(str(value.get(k,'')) for k in COORDINATE_FIELDS)
        if key not in emitted:
            emitted.add(key); yield value
    if set(mapping)-found: raise ValueError('VEGF selected sources lack complete coordinate/reason sidecars')


def verify_inputs(root, names):
    report = json.loads((root/'complete.json').read_text())
    for name in names:
        if builder.ensembl.digest(root/name)!=report['artifacts'][name]['sha256']:
            raise ValueError('Unified VEGF source artifact changed: '+str(root/name))
    return report


def mirbase_sources(root):
    catalog = {}
    for row in table(root/'rna_catalog.tsv'):
        key = (row['reference_role'],row['reference_id'])
        if key in catalog: raise ValueError('Duplicate VEGF miRBase role/identity')
        catalog[key] = row
    records = {}; by_accession = {}; coordinate_keys = {}
    for role in ['mature','hairpin']:
        for header,sequence in builder.ensembl.fasta(root/(role+'.fa')):
            row = catalog.pop((role,header.split()[0])); accession = row['accession']
            checksum = hashlib.sha256(sequence.encode()).hexdigest()
            if checksum!=row['sequence_sha256'] or len(sequence)!=int(row['sequence_length']):
                raise ValueError('VEGF selected miRBase catalog and sequence disagree')
            kind = 'miRNA' if role=='mature' else 'pre_miRNA'
            identity = 'MIRBASE_'+role+'_'+accession
            if identity in records: raise ValueError('Duplicate VEGF miRBase accession')
            records[identity] = dict(urs=identity,seq=sequence,rna_types={kind},source_role=role,source_rna_type=kind,
                description=row['rna_name'],fasta_desc=row['rna_name'],mirbase=[(accession,row['rna_name'],kind)])
            by_accession[(role,accession,checksum)] = identity
            coordinate_keys[(role,row['reference_id'])] = identity
    if catalog: raise ValueError('VEGF selected miRBase catalog contains unrepresented sequence IDs')
    return records,by_accession,coordinate_keys


def source_coordinates(central, mirbase, coordinate_keys):
    yield from table(central/'rna_coordinates.tsv')
    for row in table(mirbase/'rna_coordinates.tsv'):
        key = (row['reference_role'],row['reference_id'])
        if key not in coordinate_keys: raise ValueError('VEGF miRBase coordinates lack an exact source role/identity')
        yield dict(row,reference_id=coordinate_keys[key])


def source_library(species, stage, config, reference_revision=REVISION, source_specs=None):
    if reference_revision not in {REVISION,ALIASED_REVISION}:
        raise ValueError('Unknown immutable VEGF reference revision')
    name = species['species']; common = stage/'result/common'
    central = common/'rnacentral/direct-joined-v2'/name; mirbase = common/'mirbase/direct-v1'/name
    native = common/'vegf'/metadata.REVISION
    report = verify_inputs(central,['reference.sqlite','rna_catalog.tsv','rna_coordinates.tsv'])
    mir_report = verify_inputs(mirbase,['mature.fa','hairpin.fa','rna_catalog.tsv','rna_coordinates.tsv'])
    meta_report = verify_inputs(native,['metadata.sqlite'])
    if report['species']!=name or report['assembly']!=species['assembly'] or mir_report['species']!=name:
        raise ValueError('VEGF input species or assembly differs')
    if not any(r['species']==name and r['taxid']==species['taxid'] for r in meta_report['identity']['species']):
        raise ValueError('VEGF NCBI metadata does not cover selected species')
    alias_path = None; alias_sha = None; alias_id = 'ncbi-gene-'+name+'-info'
    if reference_revision==ALIASED_REVISION:
        if source_specs is None:
            raise ValueError('Source-supported aliases require the complete pinned source specifications')
        alias_path,alias_sha = builder.ensembl.validated_source(alias_id,stage,source_specs)
        if meta_report['identity']['input_sha256'].get(alias_id)!=alias_sha:
            raise ValueError('Gene aliases must use the same frozen gene_info as the resolved metadata')
    identity = dict(reference_snapshot=builder.SNAPSHOT,species=name,assembly=species['assembly'],policy=config,
        input_sha256={str(root.relative_to(common))+'/'+filename:source_report['artifacts'][filename]['sha256']
                      for root,source_report,names in [(central,report,['reference.sqlite','rna_catalog.tsv','rna_coordinates.tsv']),
                          (mirbase,mir_report,['mature.fa','hairpin.fa','rna_catalog.tsv','rna_coordinates.tsv']),
                          (native,meta_report,['metadata.sqlite'])] for filename in names},
        builder_sha256=builder.ensembl.digest(Path(__file__)),policy_sha256=builder.ensembl.digest(Path(policy.__file__)))
    if alias_path is not None:
        identity.update(reference_revision=reference_revision,gene_alias_source_sha256=alias_sha,
                        gene_alias_reader_sha256=builder.ensembl.digest(Path(gene_names.__file__)),
                        gene_alias_policy='Exact resolved GeneID and source-declared synonyms only; unchanged native QC and coordinate rules; no reverse alias join')
    root = common/'vegf'/reference_revision/name; root.parent.mkdir(parents=True,exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (root/'complete.json').is_file(): return root,builder.verify(root,identity)
        if root.exists(): raise ValueError('Incomplete VEGF reference requires inspection')
        temporary = Path(tempfile.mkdtemp(prefix=name+'-',dir=root.parent))
        ruleset = compile_rules(config,name); gene_values = metadata_values(native/'metadata.sqlite',species)
        aliases = gene_names.read_aliases(alias_path,species,gene_values[0],alias_id,alias_sha) if alias_path is not None else {}
        records,mirbase_accessions,coordinate_keys = mirbase_sources(mirbase)
        counts = Counter(); catalog_seen = set()
        with sqlite3.connect((central/'reference.sqlite').resolve().as_uri()+'?mode=ro',uri=True) as connection, (temporary/'source-exclusions.tsv').open('w') as exclusions:
            out = csv.DictWriter(exclusions,fieldnames=DECISION_FIELDS,delimiter='\t',lineterminator='\n'); out.writeheader()
            for row in table(central/'rna_catalog.tsv'):
                if row['reference_id'] in catalog_seen: raise ValueError('Duplicate VEGF RNAcentral catalog identity')
                catalog_seen.add(row['reference_id'])
                counts['rnacentral_source_records'] += 1
                source_description = ''
                if not gene_values[5].get(row['reference_id']):
                    value = connection.execute('SELECT description FROM sequence WHERE reference_id=?',(row['reference_id'],)).fetchone()
                    if value is None: raise ValueError('VEGF catalog identity is absent from the full RNAcentral sequence library')
                    source_description = value[0]
                record = source_record(row,source_description,gene_values[4],gene_values[5])
                record['ncbi_symbols'] = {gene_values[0][gene_values[2][a]]['symbol'] for a,_,_ in record.get('refseq',[])
                                          if a in gene_values[2] and gene_values[2][a] in gene_values[0]}
                kind,why,_ = policy.choose_output_type(record,*ruleset[:2],ruleset[3],ruleset[2])
                current_mirbase_match = any(
                    ('mature' if kind=='miRNA' else 'hairpin',accession,row['sequence_sha256']) in mirbase_accessions
                    for accession,_,_ in record.get('mirbase',[])) if kind in {'miRNA','premiRNA'} else False
                if not kind or (kind in {'miRNA','premiRNA'} and not current_mirbase_match):
                    reason = 'miRNA_roles_replaced_by_selected_mirbase23_1_library' if kind else 'outside_native_rna_classes'
                    counts['preselection_excluded:'+reason] += 1
                    out.writerow(dict(source_reference_id=row['reference_id'],source_role='rnacentral',source_rna_type=row['rna_type'],
                        output_type=kind or '',sequence_length=row['sequence_length'],sequence_sha256=row['sequence_sha256'],
                        selection_reason=why,status='replaced_by_versioned_source' if kind else 'excluded',reason=reason))
                    continue
                value = connection.execute('SELECT sequence,sequence_sha256,description FROM sequence WHERE reference_id=?',(row['reference_id'],)).fetchone()
                if value is None or value[1]!=row['sequence_sha256'] or hashlib.sha256(value[0].encode()).hexdigest()!=value[1] or len(value[0])!=int(row['sequence_length']):
                    raise ValueError('VEGF RNAcentral catalog and complete sequence disagree')
                record = source_record(row,value[2],gene_values[4],gene_values[5]); record['seq'] = value[0]
                if record['urs'] in records: raise ValueError('VEGF source identity collision')
                records[record['urs']] = record
        resolve(records,ruleset,gene_values)
        for record in records.values(): record['locations'] = []
        for row in source_coordinates(central,mirbase,coordinate_keys):
            if row['reference_id'] in records and row['location_kind']=='genomic':
                records[row['reference_id']]['locations'].append((row['chrom'],int(row['start_0']),int(row['end_exclusive']),row['strand']))
        curated,full,decisions = selection(records,name,ruleset[4],aliases)
        if not curated: raise ValueError('VEGF complete-source curated reference is empty')
        counts.update(dict(retained=len(curated),full_reference_sequences=len(full),selected_source_records=len(records)))
        all_rows = lambda: source_coordinates(central,mirbase,coordinate_keys)
        summary = []; categories = Counter()
        for label,groups in [('',curated),('full-',full)]:
            source_rows = list(coordinates(all_rows(),records,groups,species['assembly']))
            by_id = defaultdict(list)
            for row in source_rows: by_id[row['reference_id']].append(row)
            transcript_rows = []; catalog = []
            with (temporary/(label+'ncrna.fa')).open('w') as stream:
                for group in groups:
                    target = group['transcript_id']; loci = by_id[target]; genomic = [r for r in loci if r['location_kind']=='genomic']
                    locs = sorted({r['chrom']+':'+','.join(f'{a+1}..{b}' for a,b in json.loads(r['exon_blocks']))+':'+r['strand'] for r in genomic})
                    checksum = hashlib.sha256(group['seq'].encode()).hexdigest()
                    # Native counting uses only the first FASTA token; complete locations live in the required sidecar.
                    stream.write('>'+target+'\n'+group['seq']+'\n')
                    transcript_rows.append(dict(transcript_id=target,type=group['type'],gene_name=group['gene_name'],product=group['product'],
                        length=len(group['seq']),sequence_sha256=checksum,gene_id=group['gene_id'],ncbi_id=group['ncbi_id'],
                        n_locations=len(locs),location=';'.join(locs) or 'not available',source_reference_id=group['source_reference_id'],
                        alternate_reference_ids=json.dumps([v for v in group['urs_ids'] if v!=group['source_reference_id']]),curation_reason=group['curation_reason']))
                    if alias_path is not None:
                        transcript_rows[-1]['curation_name_evidence'] = group['curation_name_evidence']
                    reason = '' if genomic else '; '.join(sorted({r['reason'] for r in loci if r['reason']}))
                    catalog.append(dict(reference_id=target,rna_name=group['gene_name'],rna_type=group['type'],sequence_length=len(group['seq']),
                        sequence_sha256=checksum,valid_genomic_occurrences=len(locs),alignment_eligible=True,reason=reason))
                    if alias_path is not None:
                        catalog[-1]['curation_name_evidence'] = group['curation_name_evidence']
                    if not label: categories[group['type']] += 1
            write_table(temporary/(label+'transcripts.tsv'),transcript_rows,list(transcript_rows[0]))
            write_table(temporary/(label+'rna_catalog.tsv'),catalog,list(catalog[0]))
            write_table(temporary/(label+'rna_coordinates.tsv'),source_rows,COORDINATE_FIELDS)
            if not label: counts['genomic_rnas'] = sum(int(r['valid_genomic_occurrences'])>0 for r in catalog)
        write_table(temporary/'candidate-decisions.tsv',(decisions[i] for i in sorted(decisions)),DECISION_FIELDS)
        summary = [dict(rna_type=category,curated_sequences=categories[category],full_sequences=sum(g['type']==category for g in full),
                        source_records=sum(r.get('output_type')==category for r in records.values())) for category in policy.RNA_TYPES]
        write_table(temporary/'rna-category-summary.tsv',summary,list(summary[0]))
        result = dict(status='vegf_sources_prepared_not_execution_accepted',identity=identity,counts=dict(counts),rna_categories=summary,
                      decisions=dict(Counter(r['status'] for r in decisions.values())),artifacts=builder.artifacts(temporary),completed_at=datetime.now(timezone.utc).isoformat())
        (temporary/'complete.json').write_text(json.dumps(result,indent=2)+'\n'); temporary.rename(root)
        return root,result


def build(species,stage,config,workflow,threads,sources_only=False,reference_revision=REVISION,source_specs=None):
    library,report = source_library(species,stage,config,reference_revision,source_specs)
    if sources_only: return report
    name = species['species']; parent = stage/'result/workflows/vegf'
    root = parent/name if reference_revision==REVISION else parent/reference_revision/name
    root.parent.mkdir(parents=True,exist_ok=True)
    tools = Path(workflow['legacy_config']['environment_prefix'])/'bin'
    identity = dict(reference_snapshot=builder.SNAPSHOT,pipeline_id='vegf',species=name,assembly=species['assembly'],source_library=report['identity'],
        index_tool_sha256={tool:builder.ensembl.digest((tools/tool).resolve()) for tool in ['bowtie2-build','bowtie2-build-s','bowtie2-build-l','samtools']})
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (root/'complete.json').is_file(): return builder.verify(root,identity)
        if root.exists(): raise ValueError('Incomplete VEGF native index requires inspection')
        temporary = Path(tempfile.mkdtemp(prefix=name+'-',dir=root.parent))
        roles = dict(transcripts='sources/ncrna.fa',transcripts_metadata='sources/transcripts.tsv',
                     rna_coordinates='sources/rna_coordinates.tsv',rna_catalog='sources/rna_catalog.tsv')
        for role,path in roles.items(): builder.link_file(library/Path(path).name,temporary/path)
        prefix = temporary/'indexes/bowtie2/ncrna'; prefix.parent.mkdir(parents=True)
        commands = [[str(tools/'bowtie2-build'),'--threads',str(threads),str(temporary/roles['transcripts']),str(prefix)],
                    [str(tools/'samtools'),'faidx',str(temporary/roles['transcripts'])]]
        env = dict(os.environ,PATH=str(tools)+':'+os.environ.get('PATH',''))
        with (temporary/'index-build.log').open('w') as log:
            for command in commands: subprocess.run(command,check=True,env=env,stdout=log,stderr=log)
        for suffix in ['1','2','3','4','rev.1','rev.2']:
            if not any(Path(str(prefix)+'.'+suffix+extension).is_file() for extension in ['.bt2','.bt2l']):
                raise ValueError('VEGF native Bowtie2 index is incomplete')
        assets = dict(roles,bowtie2='indexes/bowtie2/ncrna')
        (temporary/'web-assets.json').write_text(json.dumps(dict(reference_snapshot=builder.SNAPSHOT,pipeline_id='vegf',species=name,assets=assets),indent=2)+'\n')
        (temporary/'reference-sources.json').write_text(json.dumps(dict(reference_snapshot=builder.SNAPSHOT,pipeline_id='vegf',species=name,
            files=[dict(role=role,path=path,sha256=builder.ensembl.digest(temporary/path)) for role,path in roles.items()]),indent=2)+'\n')
        result = dict(status='reference_built_not_workflow_execution_accepted',identity=identity,counts=report['counts'],commands=commands,
                      artifacts=builder.artifacts(temporary),completed_at=datetime.now(timezone.utc).isoformat())
        (temporary/'complete.json').write_text(json.dumps(result,indent=2)+'\n'); temporary.rename(root)
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--species',action='append',required=True); parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--reference-revision',choices=[REVISION,ALIASED_REVISION],default=ALIASED_REVISION)
    parser.add_argument('--sources-only',action='store_true'); args = parser.parse_args()
    if args.threads<1: parser.error('Threads must be positive')
    species = {r['species']:r for r in json.loads((MAIN/'config/species.json').read_text()) if r['core']}
    config = json.loads((MAIN/'config/vegf-reference-policy.json').read_text())
    source_specs = {row['id']:row for row in json.loads((MAIN/'config/ncbi-gene-sources.json').read_text())['sources']}
    workflow = next(r for r in json.loads((MAIN.parents[1]/'03-workflow-templates/main/config/workflows.json').read_text())['workflows'] if r['pipeline_id']=='vegf')
    for name in args.species:
        if name not in species: parser.error('Unknown core species: '+name)
        report = build(species[name],Path(__file__).resolve().parents[1],config,workflow,args.threads,args.sources_only,
                       reference_revision=args.reference_revision,source_specs=source_specs)
        print(json.dumps(dict(species=name,status=report['status'],counts=report['counts'])),flush=True)


if __name__=='__main__': main()
