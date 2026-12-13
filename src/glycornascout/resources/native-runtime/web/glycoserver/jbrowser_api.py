"""Serve the selected reference generation and bounded annotation searches."""
from __future__ import annotations

from functools import lru_cache
import hashlib
import json
import re
from pathlib import Path
import sqlite3

from flask import Blueprint, abort, current_app, jsonify, request, send_file

from .workflow_selection import current_entry

jbrowser_api = Blueprint('jbrowser_tool', __name__)
SPECIES = ('human','mouse','rat','zebrafish','fruit-fly','yeast','arabidopsis')
TRACK_NAMES = {'genes':'Ensembl genes and transcripts','rna':'Unified RNA annotations',
               'rnacentral':'RNAcentral annotations','mirbase':'miRBase annotations',
               'gtrnadb':'GtRNAdb-linked tRNAs',
               'rna_reference':'Unified RNA reference sequences'}
PUBLIC_ASSETS = {'genome','fai','genes','genes_index','rna','rna_index','rnacentral',
                 'rnacentral_index','mirbase','mirbase_index','gtrnadb','gtrnadb_index',
                 'rna_genome','rna_fai','rna_reference','rna_reference_index',
                 'rfam_coordinates','gtf','trna_fasta','rna_fasta'}

@jbrowser_api.errorhandler(503)
@jbrowser_api.errorhandler(409)
@jbrowser_api.errorhandler(400)
@jbrowser_api.errorhandler(404)
def tool_error(error):
    return jsonify(error=error.description), error.code

@lru_cache(maxsize=4)
def _read_catalog(path, mtime_ns, size):
    return json.loads(Path(path).read_text())

def _prepared_catalog():
    entry=current_entry()
    if entry is None:
        abort(503,description='Select a unified reference registry for JBrowser.')
    path=Path(current_app.config['RUNTIME'])/'jbrowse/catalog.json'
    try:
        stat=path.stat();catalog=_read_catalog(str(path),stat.st_mtime_ns,stat.st_size)
        selected=Path(current_app.config['UNIFIED_REGISTRY'])/'registry.json'
        sha=hashlib.sha256(selected.read_bytes()).hexdigest()
    except (OSError,ValueError,KeyError):
        abort(503,description='JBrowser reference preparation is incomplete.')
    if catalog.get('reference_snapshot')!=entry.registry.get('reference_snapshot') or catalog.get('registry_sha256')!=sha:
        abort(503,description='Prepare JBrowser for the selected reference registry.')
    if request.args.get('v',catalog['generation'])!=catalog['generation']:
        abort(409,description='The reference collection changed. Reload JBrowser.')
    return catalog

def _record(catalog,species):
    if species not in SPECIES or species not in catalog['species']:abort(404)
    record=catalog['species'][species]
    for roles in record['sources'].values():
        for source in roles.values():
            _check_stat(source)
    _check_stat(catalog['gtrnadb_mapping'])
    return record

def _check_stat(receipt):
    try:
        stat=Path(receipt['path']).stat()
    except OSError:
        abort(503,description='A selected reference file is unavailable. Prepare JBrowser again.')
    if stat.st_size!=receipt['bytes'] or stat.st_mtime_ns!=receipt['mtime_ns']:
        abort(503,description='A reference file changed. Prepare JBrowser again.')

def _asset_path(catalog,species,record,asset):
    value=record['assets'].get(asset)
    if value is None:abort(404)
    receipt=record['asset_receipts'].get(asset)
    if receipt is None:
        abort(503,description='The selected browser asset has no provenance receipt.')
    _check_stat(receipt)
    path=Path(value)
    if not path.is_absolute():
        path=Path(current_app.config['RUNTIME'])/'jbrowse'/catalog['generation']/species/path
    return path

@jbrowser_api.get('/catalog')
def genome_browser_catalog():
    catalog=_prepared_catalog();rows=[]
    for species in SPECIES:
        r=_record(catalog,species)
        rows.append(dict(species=species,assembly=r['assembly'],default_location=r['default_location'],
                         rna_default_location=r['rna_default_location'],
                         tracks=[dict(id=k,name=v,count=(r['gtf_feature_counts'].get('gene',0) if k=='genes' else
                                      sum(r['sequence_counts'].values()) if k=='rna_reference' else r['track_counts'].get(k,0)))
                                 for k,v in TRACK_NAMES.items() if k=='genes' or k=='rna_reference' or r['track_counts'].get(k)],
                         sequence_counts=r['sequence_counts'],
                         rfam_source_occurrences=r['rfam_source_occurrences']))
    return jsonify(reference_snapshot=catalog['reference_snapshot'],generation=catalog['generation'],species=rows)

@jbrowser_api.route('/assets/<species>/<asset>',methods=['GET','HEAD'])
def genome_browser_asset(species,asset):
    if species not in SPECIES or asset not in PUBLIC_ASSETS:abort(404)
    catalog=_prepared_catalog();record=_record(catalog,species)
    path=_asset_path(catalog,species,record,asset)
    try:
        response=send_file(path,conditional=True,max_age=3600,mimetype='application/octet-stream')
    except OSError:
        abort(503,description='The requested browser asset is unavailable.')
    return response

@jbrowser_api.get('/search/<species>')
def annotation_search(species):
    if species not in SPECIES:abort(404)
    view=request.args.get('view','genome');query=request.args.get('q','').strip()
    if view not in {'genome','rna'} or not 2<=len(query)<=120:
        abort(400,description='Enter 2–120 characters and select a reference view.')
    catalog=_prepared_catalog();record=_record(catalog,species)
    path=_asset_path(catalog,species,record,'search')
    escaped=query.lower().replace('\\','\\\\').replace('%','\\%').replace('_','\\_')
    with sqlite3.connect('file:'+str(path)+'?mode=ro',uri=True) as db:
        rows=db.execute("SELECT label,chrom,start,end,track FROM features WHERE view=? AND keywords LIKE ? ESCAPE '\\' ORDER BY (sort_name=?) DESC,sort_name,chrom,start LIMIT 30",(view,'%'+escaped+'%',query.lower())).fetchall()
    return jsonify(matches=[dict(label=r[0],ref=r[1],start=r[2],end=r[3],track=r[4],
                                 location=f'{r[1]}:{r[2]+1}..{r[3]}') for r in rows])


@lru_cache(maxsize=8)
def _reference_lengths(path, mtime_ns, size):
    with Path(path).open() as handle:
        return {fields[0]: int(fields[1]) for line in handle if (fields := line.split())}


def _assembly_family(value):
    name = value.strip().lower()
    name = {'hg38': 'grch38', 'hg19': 'grch37', 'mm39': 'grcm39', 'mm10': 'grcm38'}.get(name, name)
    return re.sub(r'\.p\d+$', '', name)


@jbrowser_api.get('/resolve/<species>')
def resolve_region(species):
    """Resolve result deep links against the browser's actual indexed references."""
    view = request.args.get('view', 'genome')
    location = request.args.get('location', '')
    match = re.fullmatch(r'(.{1,500}):(\d+)\.\.(\d+)', location)
    if view not in {'genome', 'rna'} or not match:
        abort(400, description='Provide a reference and a 1-based inclusive region.')
    reference, start, end = match.group(1), int(match.group(2)), int(match.group(3))
    if start < 1 or end < start:
        abort(400, description='The requested region has invalid coordinates.')
    catalog = _prepared_catalog()
    record = _record(catalog, species)
    if view == 'genome':
        assembly = request.args.get('assembly', '')
        if not assembly or _assembly_family(assembly) != _assembly_family(record['assembly']):
            abort(409, description=f"This result uses {assembly or 'an unrecorded assembly'}; JBrowser uses {record['assembly']} for this species.")
    path = _asset_path(catalog, species, record, 'fai' if view == 'genome' else 'rna_fai')
    stat = path.stat()
    lengths = _reference_lengths(str(path), stat.st_mtime_ns, stat.st_size)
    resolved = reference if reference in lengths else None
    if resolved is None and view == 'genome':
        short = reference.removeprefix('chr')
        aliases = {short, 'chr' + short}
        if short in {'M', 'MT'}:
            aliases.update({'M', 'MT', 'chrM', 'chrMT'})
        matches = aliases.intersection(lengths)
        if len(matches) == 1:
            resolved = matches.pop()
    if resolved is None and view == 'rna':
        # Match complete source IDs/names, never the first substring search hit.
        path = _asset_path(catalog, species, record, 'search')
        escaped = reference.lower().replace('\\', '\\\\').replace('%', '\\%').replace('_', '\\_')
        boundary = re.compile(r'(?<![\w.\-])' + re.escape(reference) + r'(?![\w.\-])', re.I)
        with sqlite3.connect('file:' + str(path) + '?mode=ro', uri=True) as db:
            rows = db.execute("SELECT chrom,keywords,sort_name FROM features WHERE view='rna' AND (sort_name=? OR keywords LIKE ? ESCAPE '\\') LIMIT 201", (reference.lower(), '%' + escaped + '%')).fetchall()
        matches = {row[0] for row in rows if row[0] in lengths and (row[2] == reference.lower() or boundary.search(row[1]))}
        if len(rows) > 200 or len(matches) > 1:
            abort(409, description='This RNA identifier matches multiple reference sequences. Select a specific RNA in JBrowser search.')
        if len(matches) == 1:
            resolved = matches.pop()
    if resolved is None:
        abort(404, description='The requested reference is not present in this JBrowser collection.')
    if end > lengths[resolved]:
        abort(400, description='The requested interval extends beyond this reference sequence.')
    return jsonify(location=f'{resolved}:{start}..{end}', species=species, view=view, assembly=record['assembly'])
