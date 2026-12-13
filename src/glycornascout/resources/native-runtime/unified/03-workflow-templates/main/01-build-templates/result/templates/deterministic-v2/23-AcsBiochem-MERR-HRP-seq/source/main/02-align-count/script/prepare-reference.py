#!/usr/bin/env python3
# Purpose: Acquire the exact assembly and annotation releases used in MERR HRP-seq
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-28
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import subprocess

ROOT = Path(__file__).resolve().parents[3]
SOURCE = ROOT.parents[1] / 'rawdata/newdata-ER-RNA/23-AcsBiochem-MERR-HRP-seq'
REFS = [
    ('human-fasta', 'GRCh38.primary_assembly.genome.fa.gz', 'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/GRCh38.primary_assembly.genome.fa.gz'),
    ('human-gtf', 'gencode.v38.annotation.gtf.gz', 'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/gencode.v38.annotation.gtf.gz'),
    ('rat-fasta', 'Rattus_norvegicus.Rnor_6.0.dna.toplevel.fa.gz', 'https://ftp.ensembl.org/pub/release-104/fasta/rattus_norvegicus/dna/Rattus_norvegicus.Rnor_6.0.dna.toplevel.fa.gz'),
    ('rat-gtf', 'Rattus_norvegicus.Rnor_6.0.104.chr.gtf.gz', 'https://ftp.ensembl.org/pub/release-104/gtf/rattus_norvegicus/Rattus_norvegicus.Rnor_6.0.104.chr.gtf.gz'),
]

def fetch(ref):
    role, name, url = ref
    path=ROOT/'reference'/name
    marker=path.with_suffix(path.suffix+'.validated.json')
    if marker.exists():
        record=json.loads(marker.read_text())
        if path.exists() and path.stat().st_size==record['bytes']:
            return name
    with (ROOT / 'logs' / f'download-{role}.log').open('w') as log:
        subprocess.run(['curl', '-fL', '--retry', '3', '--connect-timeout', '30', '-C', '-', '-o', str(ROOT / 'reference' / name), url], stdout=log, stderr=log, check=True)
    return name

def main():
    (ROOT / 'main/config/samples.tsv').write_bytes((SOURCE / 'metadata/sample-manifest.tsv').read_bytes())
    with (ROOT / 'main/config/references.tsv').open('w') as out:
        writer = csv.writer(out, delimiter=chr(9), lineterminator=chr(10))
        writer.writerow(['role', 'filename', 'url'])
        writer.writerows(REFS)
    params = {
        'cutadapt': {'adapter_r1': 'AGATCGGAAGAGCACACGTCTGAACTCCAGTCA', 'adapter_r2': 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT', 'error_rate': 0.1, 'overlap': 3, 'quality_trim': None, 'minimum_length': None, 'provenance': 'Adapter removal published; adapter sequences and full CLI unpublished. Standard NEBNext Illumina read-through adapters, raw-read evidence audited.'},
        'hisat2': {'threads': 20, 'options': 'defaults; genome-only fresh index; no strandness or supplied splice sites', 'human': 'GRCh38.p13 primary assembly; GENCODE v38', 'rat': 'Rnor_6.0 toplevel; Ensembl 104 chr annotation'},
        'htseq': {'stranded': 'no', 'order': 'name', 'format': 'bam', 'mode': 'union', 'type': 'exon', 'idattr': 'gene_id', 'minaqual': 10, 'nonunique': 'none'},
        'DESeq2': {'design': '~condition', 'test': 'Wald', 'small_threshold': 'log2FoldChange > 2 and pvalue < 0.05', 'human_total': 'enriched vs input diagnostic contrast; APEX2-ERM absent'},
    }
    (ROOT / 'main/config/parameters.json').write_text(json.dumps(params, indent=2))
    with ThreadPoolExecutor(4) as executor:
        for result in executor.map(fetch, REFS):
            print(result, flush=True)

if __name__ == '__main__':
    main()
