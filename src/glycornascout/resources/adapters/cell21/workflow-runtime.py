#!/usr/bin/env python3
# Purpose: Execute provenance-tracked paper-specific RNA preprocessing and quantification stages
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-12-15

import argparse
import collections
import csv
import gzip
import hashlib
import importlib.util
import json
import logging
import os
import re
import shutil
import subprocess
import sys
from contextlib import ExitStack
from pathlib import Path

from web_adapter_config import integer


def read_table(path):
    with Path(path).open(encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_table(path, rows, fields=None):
    rows = list(rows)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = fields or (list(rows[0]) if rows else [])
    if not fields:
        raise ValueError(f"Explicit schema required for empty table: {path}")
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def save_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".part")
    partial.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2, default=str) + "\n", encoding="utf-8"
    )
    partial.replace(path)


def sha(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def parse_cell21_bowtie_log(parser, path):
    """Accept Bowtie2's alternate summary for a genuinely exhausted cascade."""
    text = Path(path).read_text(encoding="utf-8", errors="replace").strip()
    if re.fullmatch(r"0 reads\s+0(?:\.0+)?% overall alignment rate", text):
        return dict(
            input_reads=0,
            unaligned_reads=0,
            aligned_once_reads=0,
            aligned_multiple_reads=0,
            overall_alignment_rate_percent=0.0,
        )
    return parser(path)


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def only(paths, role):
    paths = sorted(set(Path(p) for p in paths if Path(p).is_file()))
    if len(paths) != 1:
        raise ValueError(f"{role}: expected exactly one asset, got {paths}")
    return paths[0]


def resolve_assets(study, reference, species):
    """Read only the selected unified/uploaded reference manifest."""
    root = Path(reference).resolve()
    path = root / "web-assets.json"
    if not path.is_file():
        raise ValueError("Unified reference has not completed its build: " + str(root))
    payload = json.loads(path.read_text())
    if payload.get("pipeline_id") != "cell21" or payload.get("species") != species:
        raise ValueError("Unified reference identity does not match this workflow")
    if payload.get("reference_snapshot") != "unified-2026-11-07-v1":
        raise ValueError("Unified reference version is missing or incompatible")
    assets = {key: str(root / value) for key, value in payload["assets"].items()}
    if any(not Path(value).resolve().is_relative_to(root) for value in assets.values()):
        raise ValueError("Unified reference asset leaves its bundle")
    return assets


def asset_files(assets):
    result = []
    for key, value in assets.items():
        p = Path(value)
        if key == "star":
            result.extend(
                str(p / x)
                for x in ["Genome", "SA", "SAindex", "genomeParameters.txt"]
                if (p / x).is_file()
            )
        elif key in [
            "bowtie2",
            "genome",
            "repeat",
            "trna",
            "ncrna",
            "DV",
            "ZV",
            "HCV_JFH1",
            "retroviral",
        ]:
            result.extend(str(x) for x in p.parent.glob(p.name + ".*.bt2*") if x.is_file())
        elif key == "adapters":
            result.extend(str(x) for x in p.parent.glob(p.name + ".*.ebwt"))
        elif key == "hisat2":
            result.extend(str(x) for x in p.parent.glob(p.name + ".*.ht2*"))
        elif p.is_file():
            result.append(str(p))
    return sorted(set(result))


def cell21_stages(species, assets):
    """Retain original human filters; use rebuilt three-layer references elsewhere."""
    order = (
        ["DV", "ZV", "HCV_JFH1", "repeat", "retroviral", "trna", "genome"]
        if species == "human"
        else ["repeat", "trna", "genome"]
    )
    stages = []
    for name in order:
        prefix = Path(assets[name])
        suffixes = ["1", "2", "3", "4", "rev.1", "rev.2"]
        if not any(
            all(Path(str(prefix) + "." + suffix + "." + ext).is_file() for suffix in suffixes)
            for ext in ["bt2", "bt2l"]
        ):
            raise FileNotFoundError(f"Incomplete GSE136967 {species}/{name} index: {prefix}")
        stages.append((name, prefix))
    return stages


class Runner:
    def __init__(self, config, row, output, threads):
        self.config = config
        self.row = row
        self.root = Path(output).absolute()
        self.threads = threads
        self.source = Path(config["source_workflow"])
        self.project = Path(config["project_root"])
        self.study = config["study"]
        self.sid = row["sample"]
        self.commands = []
        self.work = self.root / "data" / self.sid
        self.work.mkdir(parents=True, exist_ok=True)
        self.result = self.root / "samples" / self.sid
        self.result.mkdir(parents=True, exist_ok=True)
        self.species = config.get("species") or row["species"]
        self.reference = config["references"][self.species]
        self.assets = resolve_assets(self.study, self.reference, self.species)
        self.env = os.environ.copy()
        env = Path(config["environment_prefix"])
        self.env["PATH"] = str(env / "bin") + os.pathsep + self.env.get("PATH", "")
        self.env["LD_LIBRARY_PATH"] = (
            str(env / "lib") + os.pathsep + self.env.get("LD_LIBRARY_PATH", "")
        )
        for name in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]:
            self.env[name] = "1"
        self.log = self.result / "commands.log"

    def execute(self, command, stdout=None, cwd=None):
        command = list(map(str, command))
        self.commands.append(command)
        with self.log.open("a", buffering=1) as log:
            log.write("COMMAND " + json.dumps(command, ensure_ascii=False) + "\n")
            with ExitStack() as stack:
                dest = stack.enter_context(Path(stdout).open("wb")) if stdout else log
                subprocess.run(command, env=self.env, cwd=cwd, stdout=dest, stderr=log, check=True)

    def pipeline(self, commands, stdout=None, cwd=None):
        commands = [list(map(str, c)) for c in commands]
        self.commands.extend(commands)
        with self.log.open("a", buffering=1) as log, ExitStack() as stack:
            log.write("PIPELINE " + json.dumps(commands, ensure_ascii=False) + "\n")
            dest = stack.enter_context(Path(stdout).open("wb")) if stdout else log
            processes = []
            previous = None
            for i, command in enumerate(commands):
                proc = subprocess.Popen(
                    command,
                    env=self.env,
                    cwd=cwd,
                    stdin=previous,
                    stdout=dest if i == len(commands) - 1 else subprocess.PIPE,
                    stderr=log,
                )
                if previous is not None:
                    previous.close()
                previous = proc.stdout
                processes.append(proc)
            codes = [p.wait() for p in processes]
        if any(codes):
            raise RuntimeError(f"{self.sid}: pipeline exit codes {codes}; {self.log}")

    def merge_inputs(self):
        files = []
        for mate, key in enumerate(["fastq1", "fastq2"], 1):
            if not self.row[key]:
                continue
            parts = [Path(x) for x in self.row[key].split(";")]
            if len(parts) == 1 and parts[0].name.endswith(".gz"):
                files.append(parts[0])
                continue
            target = self.work / f"input.{mate}.fastq.gz"
            with target.open("wb") as out:
                for part in parts:
                    if part.name.endswith(".gz"):
                        with part.open("rb") as inp:
                            shutil.copyfileobj(inp, out, 8 * 1024 * 1024)
                    else:
                        with (
                            part.open("rb") as inp,
                            gzip.GzipFile(fileobj=out, mode="wb", mtime=0) as compressed,
                        ):
                            shutil.copyfileobj(inp, compressed, 8 * 1024 * 1024)
            files.append(target)
        return files

    def preprocess(self):
        f = self.merge_inputs()
        p = self.config["parameters"]
        assay = self.row["assay"]
        t = str(self.threads)
        out = [self.work / "read1.fastq.gz"]
        if len(f) == 2:
            out.append(self.work / "read2.fastq.gz")
        if self.study == "20 GB Surface-seq":
            if assay == "surface-seq":
                adapter = (
                    self.project
                    / "rawdata/newdata-csRNA/20 GB Surface-seq/GSE150237/reference/surface_seq_3prime_adapter.fa"
                )
                cmd = [
                    "trimmomatic",
                    "SE",
                    "-threads",
                    t,
                    "-phred33",
                    f[0],
                    out[0],
                    f"ILLUMINACLIP:{adapter}:2:20:7",
                    "SLIDINGWINDOW:4:15",
                    "MINLEN:20",
                ]
            else:
                adapter = (
                    Path(self.config["environment_prefix"])
                    / "share/trimmomatic/adapters/TruSeq3-PE-2.fa"
                )
                cmd = [
                    "trimmomatic",
                    "PE",
                    "-threads",
                    t,
                    "-phred33",
                    *f,
                    out[0],
                    self.work / "unpaired1.fastq.gz",
                    out[1],
                    self.work / "unpaired2.fastq.gz",
                    f"ILLUMINACLIP:{adapter}:2:30:10",
                    "SLIDINGWINDOW:4:15",
                    "MINLEN:50",
                ]
            self.execute(cmd)
        elif self.study == "25-proteincell-AMOUR":
            self.execute(
                [
                    "clumpify.sh",
                    "qin=auto",
                    f"in={f[0]}",
                    f"out={out[0]}",
                    f"threads={t}",
                    "-Xmx48g",
                    "dedupe=t",
                    "repair=f",
                    "lowcomplexity=f",
                    "rcomp=f",
                    "deleteinput=f",
                    "deletetemp=t",
                ]
            )
        elif self.study == "25-MolCell-SCOOPS-seq":
            if assay == "crispr":
                self.execute(
                    [
                        "cutadapt",
                        "-j",
                        t,
                        "-g",
                        "TCTTGTGGAAAGGACGAAACACCN",
                        "-e",
                        "0.1",
                        "-m",
                        "20",
                        "-l",
                        "20",
                        "--json",
                        self.result / "cutadapt.json",
                        "-o",
                        out[0],
                        f[0],
                    ]
                )
            else:
                umi = [self.work / f"umi.{m}.fastq.gz" for m in [1, 2]]
                self.execute(
                    [
                        "umi_tools",
                        "extract",
                        "--extract-method=string",
                        "--compresslevel=1",
                        "--ignore-read-pair-suffixes",
                        "--bc-pattern=NNNNN",
                        "--stdin",
                        f[0],
                        "--read2-in",
                        f[1],
                        "--stdout",
                        umi[0],
                        "--read2-out",
                        umi[1],
                        "--log",
                        self.result / "umi.log",
                    ]
                )
                self.execute(
                    [
                        "cutadapt",
                        "-j",
                        t,
                        "-a",
                        p["R1_adapter"],
                        "-A",
                        p["R2_adapter"],
                        "--json",
                        self.result / "cutadapt.json",
                        "-o",
                        out[0],
                        "-p",
                        out[1],
                        *umi,
                    ]
                )
        elif self.study == "23-AcsBiochem-MERR-HRP-seq":
            self.execute(
                [
                    "cutadapt",
                    "-j",
                    t,
                    "-a",
                    p["cutadapt"]["adapter_r1"],
                    "-A",
                    p["cutadapt"]["adapter_r2"],
                    "-e",
                    "0.1",
                    "-O",
                    "3",
                    "--json",
                    self.result / "cutadapt.json",
                    "-o",
                    out[0],
                    "-p",
                    out[1],
                    *f,
                ]
            )
        elif self.study in [
            "23-AnalChem-N-glycosylated-SPCgRNA",
            "25-AnalChem-O‑Glycosylated-TnORNA",
        ]:
            clean = self.work / "clean.fastq.gz"
            self.execute(
                [
                    "trimmomatic",
                    "SE",
                    "-threads",
                    t,
                    "-phred33",
                    f[0],
                    clean,
                    "LEADING:20",
                    "TRAILING:20",
                    "SLIDINGWINDOW:4:20",
                    "MINLEN:17",
                ]
            )
            self.execute(
                [
                    "cutadapt",
                    "-j",
                    t,
                    "-a",
                    "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC",
                    "-O",
                    "8",
                    "-e",
                    "0.1",
                    "-m",
                    "17",
                    "-o",
                    out[0],
                    clean,
                ]
            )
        elif self.study == "26 NSMB EV":
            adapter = (
                "AACTGTAGGCACCATCAAT"
                if self.row["library_structure"] == "linker"
                else "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
            )
            self.execute(
                [
                    "cutadapt",
                    "-j",
                    t,
                    "-a",
                    adapter,
                    "-O",
                    "8",
                    "-m",
                    "15",
                    "--discard-untrimmed",
                    "--json",
                    self.result / "cutadapt.json",
                    "-o",
                    out[0],
                    f[0],
                ]
            )
        elif self.study == "26 Nature VEGF":
            self.execute(
                [
                    "cutadapt",
                    "-j",
                    t,
                    "-u",
                    "6",
                    "--rename={id}_{cut_prefix}",
                    "-a",
                    "AGATCGGTTGAGCACACGTCTGAACTCCAGTCAC",
                    "-e",
                    "0.1",
                    "-O",
                    "5",
                    "-m",
                    "15",
                    "--json",
                    self.result / "cutadapt.json",
                    "-o",
                    out[0],
                    f[0],
                ]
            )
        elif self.study == "25 biorixv rPAL-seq":
            first = self.work / "pass1.fastq.gz"
            self.execute(
                [
                    "cutadapt",
                    "-j",
                    t,
                    *p["cutadapt_pass1"],
                    "--json",
                    self.result / "pass1.json",
                    "-o",
                    first,
                    f[0],
                ]
            )
            self.execute(
                [
                    "cutadapt",
                    "-j",
                    t,
                    *p["cutadapt_pass2"],
                    "--json",
                    self.result / "pass2.json",
                    "-o",
                    out[0],
                    first,
                ]
            )
        elif self.study == "24-Cell-rerun-GSE224128" and assay == "cell24-small":
            program = Path(self.config["tools"]["cell24_collapse"])
            collapsed = self.work / "collapsed.fa"
            self.execute([program, f[0], collapsed, self.result / "preprocess-counts.tsv"])
            out = [collapsed]
        elif self.study == "21-Cell-GSE136967":
            quality = self.work / "quality.fastq"
            collapsed = self.work / "collapsed.fasta"
            out = [self.work / "f18.fastq"]
            self.pipeline(
                [
                    ["gzip", "-dc", f[0]],
                    [
                        "fastq_quality_filter",
                        "-v",
                        "-Q33",
                        "-q",
                        str(integer("quality_phred")),
                        "-p",
                        str(integer("quality_percent")),
                    ],
                ],
                quality,
            )
            self.execute(["fastx_collapser", "-v", "-Q33", "-i", quality, "-o", collapsed])
            converter = Path(__file__).with_name("fasta_to_fastq.pl")
            self.pipeline(
                [
                    ["perl", converter, collapsed],
                    ["fastx_clipper", "-v", "-n", "-l32", "-Q33", "-a", p["adapter"]],
                    ["fastx_trimmer", "-f18", "-Q33"],
                ],
                out[0],
            )
        else:
            for source, target in zip(f, out):
                if target.is_symlink() and target.resolve() == source.resolve():
                    continue
                if target.exists() or target.is_symlink():
                    raise FileExistsError(target)
                target.symlink_to(source.absolute())
        save_json(
            self.result / "preprocess.json",
            {
                "sample": self.sid,
                "species": self.species,
                "files": list(map(str, out)),
                "input_paths": f,
                "input_signature": [{"path": str(x), "bytes": x.stat().st_size} for x in f],
                "commands": self.commands,
                "source_workflow": str(self.source),
                "reference": self.reference,
            },
        )

    def quantify(self):
        prep = json.loads((self.result / "preprocess.json").read_text())
        f = prep["files"]
        a = self.assets
        t = str(self.threads)
        counts = {}
        qc = {}
        p = self.config["parameters"]
        assay = self.row["assay"]
        if self.study in ["25-proteincell-AMOUR", "25-MolCell-SCOOPS-seq"] and assay != "crispr":
            folder = self.result / "kallisto"
            command = [
                self.config["tools"]["kallisto"],
                "quant",
                "-i",
                a["kallisto"],
                "-o",
                folder,
                "-t",
                t,
            ]
            if self.study == "25-proteincell-AMOUR":
                command += ["--single", "-l", "30", "-s", "10"]
            self.execute(command + f)
            rows = read_table(folder / "abundance.tsv")
            counts = {r["target_id"]: float(r["est_counts"]) for r in rows}
            qc = json.loads((folder / "run_info.json").read_text())
        elif self.study == "20 GB Surface-seq":
            prefix = str(self.work / "star.")
            self.execute(
                [
                    "STAR",
                    "--runMode",
                    "alignReads",
                    "--runThreadN",
                    t,
                    "--genomeDir",
                    a["star"],
                    "--readFilesIn",
                    *f,
                    "--readFilesCommand",
                    "zcat",
                    "--outFileNamePrefix",
                    prefix,
                    "--outSAMtype",
                    "BAM",
                    "Unsorted",
                    "--quantMode",
                    "GeneCounts",
                ]
            )
            raw = self.result / "featureCounts.txt"
            self.execute(
                [
                    "featureCounts",
                    "-T",
                    t,
                    *(["-p"] if len(f) == 2 else []),
                    "-t",
                    "exon",
                    "-g",
                    "gene_id",
                    "-a",
                    a["gtf"],
                    "-o",
                    raw,
                    prefix + "Aligned.out.bam",
                ]
            )
            with raw.open() as handle:
                rows = csv.reader((x for x in handle if not x.startswith("#")), delimiter="\t")
                next(rows)
                counts = {r[0]: int(r[-1]) for r in rows}
            qc = {
                "assigned": sum(counts.values()),
                "counting": "featureCounts unstranded exon/gene_id",
            }
        elif self.study == "23-AcsBiochem-MERR-HRP-seq":
            bam = self.work / "name.bam"
            raw = self.result / "htseq.tsv"
            self.pipeline(
                [
                    ["hisat2", "-p", t, "-x", a["hisat2"], "-1", f[0], "-2", f[1]],
                    [
                        "samtools",
                        "sort",
                        "-n",
                        "-@",
                        "2",
                        "-m",
                        "512M",
                        "-T",
                        self.work / "namesort",
                        "-o",
                        bam,
                        "-",
                    ],
                ]
            )
            self.execute(
                [
                    sys.executable,
                    self.source / "main/02-align-count/script/htseq-safe-quality.py",
                    "-s",
                    "no",
                    "-r",
                    "name",
                    "-f",
                    "bam",
                    "-m",
                    "union",
                    "-t",
                    "exon",
                    "-i",
                    "gene_id",
                    "-a",
                    "10",
                    "--nonunique",
                    "none",
                    bam,
                    a["gtf"],
                ],
                raw,
            )
            for line in raw.read_text().splitlines():
                name, value = line.split("\t")
                (qc if name.startswith("__") else counts)[name] = int(value)
        elif self.study == "26 Nature VEGF":
            raw = self.result / "dedup-counts.tsv"
            seed = int(subprocess.check_output(["cksum"], input=self.sid.encode()).split()[0])
            self.pipeline(
                [
                    [
                        "bowtie2",
                        "-x",
                        a["bowtie2"],
                        "-U",
                        f[0],
                        "--end-to-end",
                        "-k",
                        "10",
                        "--no-unal",
                        "-p",
                        t,
                    ],
                    [
                        sys.executable,
                        Path(__file__).with_name("vegf-counts.py"),
                        "--source",
                        self.source / "main/02-align-count/script/align-dedup-count.py",
                        "--seed",
                        str(seed),
                        "--out",
                        raw,
                    ],
                ]
            )
            with raw.open() as handle:
                counts = {r[0]: int(r[1]) for r in csv.reader(handle, delimiter="\t")}
            qc = {"deduplicated_molecules": sum(counts.values()), "seed": seed}
        elif self.study == "26 NSMB EV":
            if "bowtie2" not in a:
                raise ValueError(
                    f"EV position counting requires matching genome index for {self.species}; configure reference assets"
                )
            sam = self.work / "genome.sam"
            raw = self.result / "position-counts.tsv"
            stats = self.result / "position-stats.json"
            self.execute(["bowtie2", "-p", t, "-x", a["bowtie2"], "-U", f[0], "-S", sam])
            features = self.ev_features() if "assembly_report" in a else a["features"]
            self.execute(
                [
                    sys.executable,
                    self.source / "main/02-align-count/script/count-reads-position.py",
                    "--genome-sam",
                    sam,
                    "--features",
                    features,
                    "--sample",
                    self.sid,
                    "--min-mapq",
                    "0",
                    "--strand-mode",
                    "same",
                    "--out",
                    raw,
                    "--stats",
                    stats,
                ]
            )
            counts = {r["feature_id"]: int(r["count"]) for r in read_table(raw)}
            qc = json.loads(stats.read_text())
            if qc["reads"] != sum(
                qc[k]
                for k in [
                    "unmapped",
                    "secondary",
                    "qc_or_duplicate",
                    "low_mapq",
                    "assigned",
                    "unassigned_after_ncrna",
                ]
            ):
                raise ValueError("EV read assignment conservation failed")
        elif self.study == "25 NCB GalNAz-seq exosome ONT":
            bam = self.work / "transcripts.name.bam"
            genome = self.work / "genome.bam"
            self.pipeline(
                [
                    [
                        "minimap2",
                        "-ax",
                        "map-ont",
                        "-N",
                        "100",
                        "--secondary=yes",
                        "-t",
                        t,
                        a["transcript_index"],
                        f[0],
                    ],
                    ["samtools", "sort", "-n", "-@", "2", "-o", bam, "-"],
                ]
            )
            self.pipeline(
                [
                    ["minimap2", "-ax", "splice", "-k14", "-t", t, a["genome_index"], f[0]],
                    ["samtools", "sort", "-@", "2", "-o", genome, "-"],
                ]
            )
            self.execute(["samtools", "index", genome])
            self.execute(["samtools", "quickcheck", "-v", bam, genome])
            folder = self.result / "salmon"
            self.execute(
                [
                    self.config["tools"]["salmon"],
                    "quant",
                    "--ont",
                    "-t",
                    a["transcripts"],
                    "-a",
                    bam,
                    "-l",
                    "U",
                    "-p",
                    t,
                    "-o",
                    folder,
                ]
            )
            counts = {r["Name"]: float(r["NumReads"]) for r in read_table(folder / "quant.sf")}
            qc = json.loads((folder / "aux_info/meta_info.json").read_text())
        elif self.study == "25-MolCell-SCOOPS-seq" and assay == "crispr":
            import pysam

            bam = self.work / "guides.bam"
            index = self.source / "reference/brunello"
            self.pipeline(
                [
                    [
                        "bowtie2",
                        "--local",
                        "--score-min",
                        "L,40,0",
                        "-L",
                        "11",
                        "-N",
                        "1",
                        "-i",
                        "S,1,0.75",
                        "-p",
                        t,
                        "-x",
                        index,
                        "-U",
                        f[0],
                    ],
                    ["samtools", "view", "-b", "-o", bam],
                ]
            )
            counts = collections.Counter()
            qc = collections.Counter()
            with pysam.AlignmentFile(bam, "rb", check_sq=False) as handle:
                for r in handle.fetch(until_eof=True):
                    qc["alignment_records"] += 1
                    if not r.has_tag("AS") or r.get_tag("AS") < 40:
                        qc["failed"] += 1
                        continue
                    if r.has_tag("XS") and r.get_tag("XS") > r.get_tag("AS") - 2:
                        qc["ambiguous"] += 1
                        continue
                    counts[r.reference_name] += 1
                    qc["accepted"] += 1
        elif self.study in [
            "23-AnalChem-N-glycosylated-SPCgRNA",
            "25-AnalChem-O‑Glycosylated-TnORNA",
        ]:
            counts, qc = self.quantify_analchem(f[0])
        elif self.study == "25 biorixv rPAL-seq":
            counts, qc = self.quantify_rpal(f[0])
        elif self.study == "24-Cell-rerun-GSE224128":
            counts, qc = self.quantify_cell24(f)
        elif self.study == "21-Cell-GSE136967":
            counts, qc = self.quantify_cell21(f[0])
        else:
            raise ValueError(f"No method implemented for {self.study}/{assay}")
        if any(not float(v) >= 0 for v in counts.values()):
            raise ValueError("Nonfinite or negative counts")
        write_table(
            self.result / "counts.tsv",
            ({"feature_id": k, "count": v} for k, v in sorted(counts.items())),
            ["feature_id", "count"],
        )
        save_json(
            self.result / "quantification.json",
            {
                "sample": self.sid,
                "species": self.species,
                "assay": assay,
                "reference": self.reference,
                "assets": a,
                "features": len(counts),
                "count_sum": sum(counts.values()),
                "qc": qc,
                "commands": self.commands,
                "stage": "quantification_complete",
            },
        )

    def ev_features(self):
        """Translate only proven assembly aliases; preserve feature IDs and intervals."""
        a = self.assets
        lengths = {
            r[0]: int(r[1]) for r in csv.reader(Path(a["genome_fai"]).open(), delimiter="\t")
        }
        aliases = {}
        with Path(a["assembly_report"]).open() as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                fields = line.rstrip().split("\t")
                if len(fields) < 9:
                    continue
                # assigned-molecule (column 3) is NOT a scaffold synonym.
                # EV annotations include primary assembled molecules only.
                if fields[1] != "assembled-molecule":
                    continue
                identifiers = [fields[0], fields[4], fields[6], fields[9]]
                expanded = identifiers + [x.removeprefix("chr") for x in identifiers]
                if fields[0] in ["MT", "chrM", "mitochondrion_genome"]:
                    expanded += ["MT", "Mito", "mitochondrion_genome", "Mt"]
                if fields[0] == "Pltd":
                    expanded += ["Pt"]
                candidates = [x for x in expanded if x != "na" and x in lengths]
                candidates = sorted(set(candidates))
                if len(candidates) > 1:
                    raise ValueError(f"Ambiguous genome aliases: {fields}")
                if candidates:
                    contig = candidates[0]
                    if lengths[contig] != int(fields[8]):
                        raise ValueError(f"Genome assembly length mismatch: {contig}")
                    for alias in identifiers:
                        if alias != "na":
                            aliases[alias] = contig
        destination = self.work / "features.genome-aliases.bed"
        total = 0
        with Path(a["features"]).open() as source, destination.open("w") as out:
            for line in source:
                row = line.rstrip().split("\t")
                contig = aliases.get(row[0], row[0] if row[0] in lengths else None)
                if contig is None:
                    raise ValueError(
                        f"EV annotated contig absent from verified genome aliases: {row[0]}"
                    )
                if not 0 <= int(row[1]) < int(row[2]) <= lengths[contig]:
                    raise ValueError("EV feature out of genome bounds")
                row[0] = contig
                out.write("\t".join(row) + "\n")
                total += 1
        save_json(
            self.result / "genome-aliases.json",
            dict(
                assembly_report=a["assembly_report"],
                genome_fai=a["genome_fai"],
                source_features=a["features"],
                rows=total,
                aliases=aliases,
            ),
        )
        return str(destination)

    def quantify_analchem(self, fastq):
        module = load_module(self.source / "script/run-blast-short-unique.py", "study_blast")
        counts = collections.Counter()
        weights = collections.Counter()
        with gzip.open(fastq, "rt") as handle:
            while header := handle.readline():
                seq = handle.readline().strip().upper()
                handle.readline()
                handle.readline()
                weights[seq] += 1
        query = self.work / "collapsed.fa"
        indexed = {}
        with query.open("w") as handle:
            for i, (seq, n) in enumerate(sorted(weights.items()), 1):
                name = f"q{i:09d}"
                handle.write(f">{name}\n{seq}\n")
                indexed[name] = n
        metadata = module.load_metadata(Path(self.assets["blast_metadata"]))
        raw = self.result / "blast-assignments.tsv"
        qc = module.run_query(query, raw, indexed, metadata, 100, Path(self.assets["blast"]))
        for r in read_table(raw):
            if r["rna_class"] in ["snoRNA", "tRNA"]:
                counts[r["rna_class"] + "|" + r["canonical_id"]] += int(r["count"])
        hairpin = Path(self.assets["hairpin"])
        mature = Path(self.assets["mature"])
        if hairpin.stat().st_size and mature.stat().st_size and weights:
            folder = self.result / "mirdeep"
            folder.mkdir(exist_ok=True)
            for source, name in [(hairpin, "hairpin.fa"), (mature, "mature.fa")]:
                link = folder / name
                if not link.exists():
                    link.symlink_to(source.absolute())
            with (folder / "reads.fa").open("w") as handle:
                for i, (seq, n) in enumerate(sorted(weights.items()), 1):
                    handle.write(f">sam_{i}_x{n}\n{seq}\n")
            prefix = {
                "human": "hsa",
                "mouse": "mmu",
                "rat": "rno",
                "zebrafish": "dre",
                "fruit-fly": "dme",
                "arabidopsis": "ath",
            }[self.species]
            self.execute(
                [
                    "quantifier.pl",
                    "-p",
                    "hairpin.fa",
                    "-m",
                    "mature.fa",
                    "-r",
                    "reads.fa",
                    "-t",
                    prefix,
                    "-y",
                    "template",
                    "-j",
                    "-T",
                    str(self.threads),
                ],
                cwd=folder,
            )
            csvpath = folder / "miRNAs_expressed_all_samples_template.csv"
            if not csvpath.is_file():
                raise FileNotFoundError(csvpath)
            with csvpath.open() as handle:
                table = csv.DictReader(handle, delimiter="\t")
                if not table.fieldnames or table.fieldnames[:2] != ["#miRNA", "read_count"]:
                    raise ValueError(f"Unexpected miRDeep columns: {table.fieldnames}")
                for r in table:
                    values = list(r.values())
                    try:
                        key = "miRNA|" + str(values[0])
                        counts[key] = max(counts.get(key, 0), float(values[1]))
                    except (ValueError, TypeError):
                        raise ValueError(f"Unexpected miRDeep schema: {r}")
            qc["mirna_status"] = "quantifier_completed"
        else:
            qc["mirna_status"] = (
                "not_applicable_no_species_miRBase_precursors"
                if not hairpin.stat().st_size
                else "empty_preprocessed_input"
            )
        return counts, qc

    def quantify_rpal(self, fastq):
        p = self.config["parameters"]
        bam = self.work / "qname.bam"
        raw = self.result / "em-counts.tsv"
        self.pipeline(
            [
                [
                    "bowtie2",
                    *p["bowtie2"],
                    "-p",
                    str(self.threads),
                    "-x",
                    self.assets["bowtie2"],
                    "-U",
                    fastq,
                ],
                [
                    "samtools",
                    "sort",
                    "-n",
                    "-@",
                    "2",
                    "-m",
                    "512M",
                    "-T",
                    self.work / "namesort",
                    "-o",
                    bam,
                    "-",
                ],
            ]
        )
        marker = self.work / "em.state-marker"
        em = self.source / "main/02-align-quantify/script/umi-em-dedup.py"
        common = [
            "--out-counts",
            raw,
            "--tempdb",
            marker,
            "--umi-from",
            "qname",
            "--qname-umi-split",
            "_",
            "--umi-length",
            "12",
            "--weight-mode",
            "AS",
            "--beta",
            "0.1",
            "--gamma",
            "1.0",
            "--min-mapq",
            "0",
            "--max-iters",
            "30",
            "--tol",
            "1e-3",
            "--perread-delta-as",
            "2",
            "--perread-topk",
            "0",
            "--shards",
            "64",
            "--tmpdir",
            self.work,
        ]
        self.execute([sys.executable, em, bam, "--phase", "em", *common])
        hard = self.result / "hard.coord.bam"
        self.pipeline(
            [
                [
                    sys.executable,
                    em,
                    bam,
                    "--phase",
                    "dedup",
                    *common,
                    "--out-bam",
                    "-",
                    "--assigned-mapq",
                    "255",
                    "--no-tags",
                    "--assign-workers",
                    "2",
                    "--io-threads",
                    "2",
                ],
                [
                    "samtools",
                    "sort",
                    "-@",
                    "2",
                    "-m",
                    "512M",
                    "-T",
                    self.work / "coordsort",
                    "-o",
                    hard,
                    "-",
                ],
            ]
        )
        self.execute(["samtools", "quickcheck", "-v", hard])
        self.execute(["samtools", "index", hard])
        records = read_table(raw)
        counts = {r.get("transcript_id", r.get("transcript")): float(r["count"]) for r in records}
        qc = json.loads(Path(str(marker) + ".state/meta.json").read_text())
        if abs(sum(counts.values()) - int(qc["usable_groups"])) > 0.02:
            raise ValueError("UMI EM conservation failed")
        return counts, qc

    def quantify_cell24(self, files):
        if self.row["assay"] == "cell24-bulk":
            a = self.assets
            for key in ["star", "gtf", "rsem"]:
                if key not in a:
                    raise ValueError(f"{self.species}: missing matching bulk {key} reference asset")
            gtf = Path(a["gtf"])
            if gtf.suffix == ".gz":
                expanded = self.work / "annotation.gtf"
                with gzip.open(gtf, "rb") as source, expanded.open("wb") as dest:
                    shutil.copyfileobj(source, dest, 8 * 1024 * 1024)
                gtf = expanded
            prefix = str(self.work / "rnaseq.")
            self.execute(
                [
                    "STAR",
                    "--genomeDir",
                    a["star"],
                    "--sjdbGTFfile",
                    gtf,
                    "--runThreadN",
                    str(self.threads),
                    "--readFilesIn",
                    *files,
                    "--readFilesCommand",
                    "zcat",
                    "--outFileNamePrefix",
                    prefix,
                    "--outSAMunmapped",
                    "Within",
                    "--outSAMtype",
                    "BAM",
                    "Unsorted",
                    "--quantMode",
                    "TranscriptomeSAM",
                    "--outFilterType",
                    "BySJout",
                    "--outSAMattributes",
                    "NH",
                    "HI",
                    "AS",
                    "NM",
                    "MD",
                    "--outFilterMultimapNmax",
                    "20",
                    "--outFilterMismatchNmax",
                    "999",
                    "--outFilterMismatchNoverLmax",
                    "0.04",
                    "--alignIntronMin",
                    "20",
                    "--alignIntronMax",
                    "1000000",
                    "--alignMatesGapMax",
                    "1000000",
                    "--alignSJoverhangMin",
                    "8",
                    "--alignSJDBoverhangMin",
                    "1",
                    "--sjdbScore",
                    "1",
                ]
            )
            output = self.result / "rsem"
            self.execute(
                [
                    "rsem-calculate-expression",
                    "--alignments",
                    "--paired-end",
                    "--strandedness",
                    "none",
                    "--no-bam-output",
                    "-p",
                    str(self.threads),
                    prefix + "Aligned.toTranscriptome.out.bam",
                    a["rsem"],
                    output,
                ]
            )
            rows = read_table(Path(str(output) + ".genes.results"))
            counts = {r["gene_id"]: float(r["expected_count"]) for r in rows}
            return counts, {
                "genes": len(counts),
                "expected_count_sum": sum(counts.values()),
                "gtf": a["gtf"],
                "counting": "STAR TranscriptomeSAM / RSEM unstranded paired-end",
            }
        import pysam

        a = self.assets
        base = self.work / "cell24"
        un1 = Path(str(base) + ".adapter-unmapped.fa")
        un2 = Path(str(base) + ".ncrna-unmapped.fa")
        self.execute(
            [
                "bowtie",
                "-f",
                "-p",
                str(self.threads),
                "-v",
                "1",
                "-k",
                "3",
                "--best",
                "--norc",
                "--un",
                un1,
                "-x",
                a["adapters"],
                files[0],
                str(base) + ".adapters.bwt",
            ]
        )
        common = [
            "-f",
            "-p",
            str(self.threads),
            "-D",
            "20",
            "-R",
            "3",
            "-N",
            "0",
            "-L",
            "18",
            "-i",
            "S,1,0.50",
            "--score-min",
            "L,0,-0.6",
        ]
        counts = collections.Counter()
        details = []
        mapped_weight = 0
        for name, index, inp, un, k, extra in [
            ("ncrna", a["ncrna"], un1, un2, "3", ["--norc"]),
            ("genome", a["genome"], un2, Path(str(base) + ".unmapped.fa"), "10", []),
        ]:
            sam = Path(str(base) + "." + name + ".sam")
            self.execute(
                ["bowtie2", *common, "-k", k, *extra, "--un", un, "-x", index, "-U", inp, "-S", sam]
            )
            seen = set()
            with pysam.AlignmentFile(sam, "r", check_sq=False) as handle:
                for rec in handle.fetch(until_eof=True):
                    if rec.is_unmapped or rec.query_name in seen:
                        continue
                    seen.add(rec.query_name)
                    n = int(rec.query_name.rsplit("_x", 1)[1])
                    seq = rec.get_forward_sequence()
                    counts[seq] = max(counts[seq], n)
                    mapped_weight += n
                    details.append(
                        {
                            "sequence": seq,
                            "count": n,
                            "stage": name,
                            "RNAname": re.sub(r"__locus\d+$", "", rec.reference_name),
                            "start": rec.reference_start,
                            "end": rec.reference_end,
                            "strand": "-" if rec.is_reverse else "+",
                        }
                    )
        write_table(
            self.result / "sequence-annotations.tsv",
            details,
            ["sequence", "count", "stage", "RNAname", "start", "end", "strand"],
        )
        return counts, {
            "mapped_weighted_reads": mapped_weight,
            "sequence_count_sum": sum(counts.values()),
            "sequence_duplicate_policy": "max_per_original_sequence",
        }

    def quantify_cell21(self, fastq):
        core = load_module(Path(__file__).with_name("cell21_cascade.py"), "cascade_core")
        source_parser = core.parse_bowtie_log
        core.parse_bowtie_log = lambda path: parse_cell21_bowtie_log(source_parser, path)
        counts = collections.Counter()
        qc = {}
        current = Path(fastq)
        paperlike = bool(self.assets.get("repeat_segments") and self.assets.get("trna_sequences"))
        filters = self.config["parameters"].get(
            "cell21_rtstop_filters",
            {
                "repeat": str(integer("mapq")),
                "trna": "unique" if paperlike else str(integer("mapq")),
                "genome": str(integer("mapq")),
            },
        )
        if not paperlike:
            filters = {
                "repeat": str(integer("mapq")),
                "trna": str(integer("mapq")),
                "genome": str(integer("mapq")),
            }
            for name in ("DV", "ZV", "HCV_JFH1", "retroviral"):
                filters[name] = str(integer("mapq"))
        expected_filters = {"repeat", "trna", "genome"}
        if not paperlike:
            expected_filters.update({"DV", "ZV", "HCV_JFH1", "retroviral"})
        if set(filters) != expected_filters:
            raise ValueError(f"Invalid Cell21 RT-stop filters: {filters}")
        # Human retains all original filters; other species use their rebuilt cascade.
        stages = cell21_stages(self.species, self.assets)
        bowtie = Path(self.config["tools"]["cell21_bowtie2"])
        for name, index in stages:
            un = self.work / (name + ".unaligned.fastq.gz")
            stats, signal = core.run_stage(
                name,
                index,
                current,
                un,
                self.result / (name + ".bowtie2.log"),
                self.threads,
                None,
                None,
                str(bowtie),
                "gzip",
                aligner_args=None,
                signal_weight="molecule",
                rtstop_rule=self.config["parameters"]["rtstop_rule"],
                repeat_segments=self.assets.get("repeat_segments") if name == "repeat" else None,
            )
            if not stats["conservation_ok"]:
                raise ValueError(f"Cascade accounting failure: {self.sid}/{name}")
            selected_filter = filters[name] if name in filters else "30"
            if selected_filter not in signal["rtstops_unmasked"]:
                raise ValueError(f"Missing RT-stop filter {selected_filter}: {self.sid}/{name}")
            stats["selected_rtstop_filter"] = selected_filter
            save_json(self.result / (name + ".signal.json"), {"stats": stats, "signal": signal})
            if name in ["repeat", "trna", "genome"]:
                for strand, values in signal["rtstops_unmasked"][selected_filter].items():
                    for key, value in values.items():
                        counts[name + "|" + strand + "|" + key] += value
            qc[name] = stats
            current = un
        return counts, qc


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--samples", type=Path, required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--stage", choices=["preprocess", "quantify"], required=True)
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    rows = read_table(args.samples)
    selected = [r for r in rows if r["sample"] == args.sample]
    if len(selected) != 1:
        raise ValueError(f"Sample must match exactly once: {args.sample}")
    runner = Runner(config, selected[0], args.output, args.threads)
    getattr(runner, args.stage)()


if __name__ == "__main__":
    main()
