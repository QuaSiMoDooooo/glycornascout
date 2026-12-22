#!/usr/bin/env python3
# Purpose: Probe frozen Auto-build evaluation sources without downloading payloads
# Created: 2026-12-22
# Creator: Quasimodo
# Last modified: 2026-12-22
"""Record lightweight HTTP and local-file identity for the four scenarios."""

from __future__ import annotations

import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen


SOURCES = {
    "dog_ensembl_genome": "https://ftp.ensembl.org/pub/release-116/fasta/canis_lupus_familiaris/dna/Canis_lupus_familiaris.ROS_Cfam_1.0.dna.toplevel.fa.gz",
    "dog_ensembl_gtf": "https://ftp.ensembl.org/pub/release-116/gtf/canis_lupus_familiaris/Canis_lupus_familiaris.ROS_Cfam_1.0.116.gtf.gz",
    "dog_ensembl_cdna": "https://ftp.ensembl.org/pub/release-116/fasta/canis_lupus_familiaris/cdna/Canis_lupus_familiaris.ROS_Cfam_1.0.cdna.all.fa.gz",
    "dog_ensembl_ncrna": "https://ftp.ensembl.org/pub/release-116/fasta/canis_lupus_familiaris/ncrna/Canis_lupus_familiaris.ROS_Cfam_1.0.ncrna.fa.gz",
    "chicken_ensembl_genome": "https://ftp.ensembl.org/pub/release-116/fasta/gallus_gallus/dna/Gallus_gallus.bGalGal1.mat.broiler.GRCg7b.dna.toplevel.fa.gz",
    "chicken_ensembl_gtf": "https://ftp.ensembl.org/pub/release-116/gtf/gallus_gallus/Gallus_gallus.bGalGal1.mat.broiler.GRCg7b.116.gtf.gz",
    "chicken_ensembl_cdna": "https://ftp.ensembl.org/pub/release-116/fasta/gallus_gallus/cdna/Gallus_gallus.bGalGal1.mat.broiler.GRCg7b.cdna.all.fa.gz",
    "chicken_ensembl_ncrna": "https://ftp.ensembl.org/pub/release-116/fasta/gallus_gallus/ncrna/Gallus_gallus.bGalGal1.mat.broiler.GRCg7b.ncrna.fa.gz",
    "bat_refseq_genome": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/027/574/615/GCF_027574615.1_DD_ASM_mEF_20220401/GCF_027574615.1_DD_ASM_mEF_20220401_genomic.fna.gz",
    "bat_refseq_gtf": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/027/574/615/GCF_027574615.1_DD_ASM_mEF_20220401/GCF_027574615.1_DD_ASM_mEF_20220401_genomic.gtf.gz",
    "bat_fastq_r1": "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR364/023/SRR36489423/SRR36489423_1.fastq.gz",
    "bat_fastq_r2": "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR364/023/SRR36489423/SRR36489423_2.fastq.gz",
    "dog_fastq": "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR365/001/SRR3659971/SRR3659971.fastq.gz",
    "chicken_fastq": "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR108/042/SRR10868942/SRR10868942.fastq.gz",
}

ENSEMBL_METADATA = {
    "dog": "https://rest.ensembl.org/info/genomes/canis_lupus_familiaris?content-type=application/json",
    "chicken": "https://rest.ensembl.org/info/genomes/gallus_gallus?content-type=application/json",
    "bat": "https://rest.ensembl.org/info/genomes/eptesicus_fuscus?content-type=application/json",
}


def probe_url(url: str) -> dict[str, object]:
    request = Request(url, method="HEAD", headers={"User-Agent": "GlycoRNAScout-evaluation/0.1"})
    try:
        with urlopen(request, timeout=30) as response:
            return {
                "status": response.status,
                "content_length": response.headers.get("Content-Length"),
                "final_url": response.geturl(),
            }
    except HTTPError as error:
        return {"status": error.code, "final_url": error.geturl()}
    except URLError as error:
        return {"status": None, "error": str(error.reason)}


def local_identity(path: Path) -> dict[str, object]:
    stat = path.stat()
    digest = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return {
        "path": str(path),
        "bytes": stat.st_size,
        "md5": digest.hexdigest(),
        "mtime_epoch": stat.st_mtime,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--local-dir", type=Path)
    args = parser.parse_args()
    payload: dict[str, object] = {
        "probed_at": datetime.now(timezone.utc).isoformat(),
        "remote": {},
        "ensembl_metadata": {},
        "local_fastq": {},
    }
    remote = payload["remote"]
    assert isinstance(remote, dict)
    for name, url in SOURCES.items():
        remote[name] = {"url": url, **probe_url(url)}
    metadata = payload["ensembl_metadata"]
    assert isinstance(metadata, dict)
    for name, url in ENSEMBL_METADATA.items():
        metadata[name] = {"url": url, **probe_url(url)}
    if args.local_dir is not None:
        local = payload["local_fastq"]
        assert isinstance(local, dict)
        for accession in ("SRR10075168", "SRR10075169", "SRR10075170", "SRR10075171"):
            local[accession] = local_identity(args.local_dir / f"{accession}.fastq.gz")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
