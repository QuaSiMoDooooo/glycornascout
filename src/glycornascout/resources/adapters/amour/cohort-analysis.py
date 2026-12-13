#!/usr/bin/env python3
# Purpose: Identify RNA candidates using each source study's own cohort and statistical definitions
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-12-10

import argparse
import collections
import csv
import gzip
import importlib.util
import json
import logging
import math
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
from effect_size import fold_at_least, log2_ratio, ratio_columns
import pandas as pd
from web_adapter_config import number

spec = importlib.util.spec_from_file_location(
    "runtime", Path(__file__).with_name("workflow-runtime.py")
)
runtime = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runtime)


def link(source, destination):
    source = Path(source).absolute()
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.is_symlink() and destination.resolve() == source.resolve():
        return
    if destination.exists() or destination.is_symlink():
        raise FileExistsError(destination)
    destination.symlink_to(source)


def identification_groups(rows):
    """Keep feature spaces and source comparisons independent across species/cohorts."""
    groups = collections.OrderedDict()
    samples = set()
    tags = set()
    for row in rows:
        if row["sample"] in samples:
            raise ValueError("Duplicate sample identifier: " + row["sample"])
        samples.add(row["sample"])
        groups.setdefault((row["species"], row["cohort"]), []).append(row)
    for species, cohort in groups:
        tag = species + "-" + re.sub("[^A-Za-z0-9-]", "-", cohort)
        if tag in tags:
            raise ValueError("Species/cohort output-name collision: " + tag)
        tags.add(tag)
        yield species, cohort, tag, groups[(species, cohort)]


def scoops_statistics(matrix, rows):
    """Apply the source eight-library, two-replicate normalization unchanged."""
    order = ["Input_WT", "Input_KO", "SCOOPS_WT", "SCOOPS_KO"]
    replicates = {
        condition: [r["replicate"] for r in rows if r["condition"] == condition]
        for condition in order
    }
    if len(rows) != 8 or set(r["condition"] for r in rows) != set(order):
        raise ValueError("SCOOPS requires all four source RNA conditions and two replicates each")
    if any(len(values) != 2 or len(set(values)) != 2 for values in replicates.values()):
        raise ValueError("SCOOPS requires two distinct original replicates per condition")
    if any(set(values) != set(replicates[order[0]]) for values in replicates.values()):
        raise ValueError("SCOOPS condition replicate identifiers must match")
    rows = sorted(rows, key=lambda r: (order.index(r["condition"]), r["replicate"]))
    count = matrix[[r["sample"] for r in rows]].to_numpy(dtype=float)
    if not np.isfinite(count).all() or (count < 0).any():
        raise ValueError("Invalid SCOOPS counts")
    rounded = np.round(count)
    valid = (rounded > 0).all(axis=1)
    if not valid.any():
        raise ValueError(
            "SCOOPS median-of-ratios requires shared positive transcripts in the original libraries"
        )
    logs = np.log(rounded[valid])
    sf = np.exp(np.median(logs - logs.mean(axis=1)[:, None], axis=0))
    normalized = rounded / sf
    s = normalized[:, 4:]
    wt = s[:, :2].mean(axis=1)
    ko = s[:, 2:].mean(axis=1)
    background = (wt < ko / 2) & (s >= 32).all(axis=1)
    if not background.any():
        raise ValueError(
            "No SCOOPS background satisfies the original threshold in this species/cohort"
        )
    b = s[background]
    bf = np.median(b / np.exp(np.log(b).mean(axis=1))[:, None], axis=0)
    adjusted = s / bf
    fc, fold_status = log2_ratio(adjusted[:, :2].mean(axis=1), adjusted[:, 2:].mean(axis=1) + 1)
    calls = pd.DataFrame(
        {
            "transcript_id": matrix.index,
            "log2FC": fc,
            "fold_change_status": fold_status,
            "background": background,
            "high_confidence": (fc > 2) & (adjusted[:, :2] > 32).all(axis=1),
        }
    )
    normalization = {
        "samples": [r["sample"] for r in rows],
        "library_factors": sf.tolist(),
        "background_factors": bf.tolist(),
        "background_transcripts": int(background.sum()),
    }
    return calls, normalization


class Cohort:
    def __init__(self, config, samples, output):
        self.c = config
        self.rows = runtime.read_table(samples)
        self.samples = Path(samples)
        if config.get("species"):
            for row in self.rows:
                row["species"] = config["species"]
        self.out = Path(output).absolute()
        self.dest = self.out / "cohort"
        self.dest.mkdir(parents=True, exist_ok=True)
        self.study = config["study"]
        self.source = Path(config["source_workflow"])
        self.commands = []
        self.env = os.environ.copy()
        prefix = Path(config["environment_prefix"])
        self.env["PATH"] = str(prefix / "bin") + os.pathsep + self.env.get("PATH", "")
        self.env["OPENBLAS_NUM_THREADS"] = "1"
        self.env["OMP_NUM_THREADS"] = "1"

    def execute(self, cmd):
        cmd = list(map(str, cmd))
        self.commands.append(cmd)
        with (self.dest / "commands.log").open("a", buffering=1) as log:
            log.write(json.dumps(cmd, ensure_ascii=False) + "\n")
            subprocess.run(cmd, stdout=log, stderr=log, env=self.env, check=True)

    def group_matrix(self, rows, name):
        cols = []
        for r in rows:
            tab = pd.read_csv(
                self.out / "samples" / r["sample"] / "counts.tsv", sep="\t"
            ).set_index("feature_id")
            if not tab.index.is_unique:
                raise ValueError("Duplicate counted feature")
            cols.append(tab["count"].rename(r["sample"]))
        matrix = pd.concat(cols, axis=1).fillna(0)
        matrix.index.name = "feature_id"
        matrix.to_csv(self.dest / (name + ".counts.tsv"), sep="\t")
        return matrix

    def run(self):
        method = {
            "20 GB Surface-seq": self.surface,
            "25-proteincell-AMOUR": self.amour,
            "25-MolCell-SCOOPS-seq": self.scoops,
            "23-AcsBiochem-MERR-HRP-seq": self.merr,
            "26 NSMB EV": self.ev,
            "26 Nature VEGF": self.vegf,
            "25 NCB GalNAz-seq exosome ONT": self.ont,
            "25 biorixv rPAL-seq": self.rpal,
            "24-Cell-rerun-GSE224128": self.cell24,
            "21-Cell-GSE136967": self.cell21,
            "23-AnalChem-N-glycosylated-SPCgRNA": self.analchem,
            "25-AnalChem-O‑Glycosylated-TnORNA": self.analchem,
        }[self.study]
        method()
        for r in self.rows:
            q = json.loads((self.out / "samples" / r["sample"] / "quantification.json").read_text())
            if q["stage"] != "quantification_complete":
                raise ValueError("Incomplete quantification")
        outputs = [
            {
                "path": str(p.relative_to(self.dest)),
                "bytes": p.stat().st_size,
                "sha256": runtime.sha(p),
            }
            for p in sorted(self.dest.rglob("*"))
            if p.is_file() and p.name not in ["complete.json", "commands.log"]
        ]
        if not outputs:
            raise ValueError("No cohort outputs")
        runtime.save_json(
            self.dest / "complete.json",
            {
                "study": self.study,
                "status": "completed",
                "samples": len(self.rows),
                "commands": self.commands,
                "outputs": outputs,
                "source_workflow": str(self.source),
            },
        )

    def surface(self):
        for (species, assay, cohort), frame in pd.DataFrame(self.rows).groupby(
            ["species", "assay", "cohort"], sort=False
        ):
            rows = frame.to_dict("records")
            tag = species + "-" + re.sub("[^A-Za-z0-9-]", "-", cohort)
            meta = []
            for r in rows:
                original = json.loads(r["source_record_json"])
                original.update(
                    sample=r["sample"],
                    counts_file=str(self.out / "samples" / r["sample"] / "featureCounts.txt"),
                )
                meta.append(original)
            manifest = self.dest / (tag + ".samples.tsv")
            runtime.write_table(manifest, meta)
            if assay == "surface-seq":
                assets = runtime.resolve_assets(self.study, self.c["references"][species], species)
                self.execute(
                    [
                        "Rscript",
                        self.source / "scripts/06_deseq2_el4.R",
                        manifest,
                        assets["gtf"],
                        self.dest / tag,
                        "0.05",
                    ]
                )
            else:
                self.execute(
                    [
                        "Rscript",
                        self.source / "scripts/10_deseq2_pbmc.R",
                        manifest,
                        cohort,
                        self.dest / tag,
                        "0.15",
                        "~condition",
                    ]
                )

    def amour(self):
        groups = list(identification_groups(self.rows))
        calls = []
        for species, cohort, tag, rows in groups:
            name = "transcript" if len(groups) == 1 else tag + ".transcript"
            matrix = self.group_matrix(rows, name)
            tpms = []
            for r in rows:
                q = pd.read_csv(
                    self.out / "samples" / r["sample"] / "kallisto/abundance.tsv", sep="\t"
                ).set_index("target_id")
                if not q.index.is_unique:
                    raise ValueError("Duplicate AMOUR transcript identifier: " + r["sample"])
                if set(q.index) != set(matrix.index):
                    raise ValueError(
                        "AMOUR count/TPM transcript identifiers differ: " + r["sample"]
                    )
                if not np.isfinite(q.tpm).all() or (q.tpm < 0).any():
                    raise ValueError("Invalid AMOUR TPM: " + r["sample"])
                tpms.append(q.tpm.rename(r["sample"]))
            tpm = pd.concat(tpms, axis=1).fillna(0)
            tpm.index.name = "transcript_id"
            tpm.to_csv(self.dest / (name + "-tpm.tsv"), sep="\t")
            threshold = number("tpm")
            ids = [r["sample"] for r in rows]
            chosen = tpm.loc[(tpm[ids] > threshold).any(axis=1)]
            for idx, r in chosen.iterrows():
                calls.append(
                    {
                        "species": species,
                        "cohort": cohort,
                        "transcript_id": idx,
                        "mean_TPM": r[ids].mean(),
                        "replicates": len(ids),
                    }
                )
        runtime.write_table(
            self.dest / "surface-rna-candidates.tsv",
            calls,
            ["species", "cohort", "transcript_id", "mean_TPM", "replicates"],
        )

    def scoops(self):
        rows = [r for r in self.rows if r["assay"] == "scoops"]
        matrix = self.group_matrix(rows, "scoops")
        order = ["Input_WT", "Input_KO", "SCOOPS_WT", "SCOOPS_KO"]
        rows = sorted(rows, key=lambda r: (order.index(r["condition"]), r["replicate"]))
        count = matrix[[r["sample"] for r in rows]].to_numpy()
        rounded = np.round(count)
        valid = (rounded > 0).all(axis=1)
        if not valid.any():
            raise ValueError(
                "SCOOPS median-of-ratios requires shared positive transcripts; increase subset depth"
            )
        logs = np.log(rounded[valid])
        sf = np.exp(np.median(logs - logs.mean(axis=1)[:, None], axis=0))
        normalized = rounded / sf
        s = normalized[:, 4:]
        wt = s[:, :2].mean(axis=1)
        ko = s[:, 2:].mean(axis=1)
        background = (wt < ko / 2) & (s >= 32).all(axis=1)
        if not background.any():
            raise ValueError(
                "No SCOOPS background satisfies original threshold; increase subset depth"
            )
        b = s[background]
        bf = np.median(b / np.exp(np.log(b).mean(axis=1))[:, None], axis=0)
        adjusted = s / bf
        fc, fold_status = log2_ratio(adjusted[:, :2].mean(axis=1), adjusted[:, 2:].mean(axis=1) + 1)
        calls = pd.DataFrame(
            {
                "transcript_id": matrix.index,
                "log2FC": fc,
                "fold_change_status": fold_status,
                "background": background,
                "high_confidence": (fc > 2) & (adjusted[:, :2] > 32).all(axis=1),
            }
        )
        calls.to_csv(self.dest / "scoops-transcripts.tsv", sep="\t", index=False)
        calls.loc[calls.high_confidence].to_csv(
            self.dest / "heprna-candidates.tsv", sep="\t", index=False
        )
        runtime.save_json(
            self.dest / "normalization.json",
            {
                "samples": [r["sample"] for r in rows],
                "library_factors": sf.tolist(),
                "background_factors": bf.tolist(),
                "background_transcripts": int(background.sum()),
            },
        )
        crispr = [r for r in self.rows if r["assay"] == "crispr"]
        if crispr:
            self.group_matrix(crispr, "crispr-guide")

    def merr(self):
        workspace = self.dest / "source-layout"
        folder = workspace / "main/03-differential-compare/result"
        folder.mkdir(parents=True, exist_ok=True)
        original = []
        for r in self.rows:
            x = json.loads(r["source_record_json"])
            original.append(x)
        runtime.write_table(workspace / "main/config/samples.tsv", original)
        for sp in ["human", "rat"]:
            rows = [r for r in self.rows if r["species"] == sp]
            m = self.group_matrix(rows, sp)
            m.columns = [json.loads(r["source_record_json"])["count_column"] for r in rows]
            m.to_csv(folder / (sp + ".fresh-counts.tsv"), sep="\t")
        self.execute(
            [
                "Rscript",
                self.source / "main/03-differential-compare/script/fit-deseq2.R",
                workspace,
                "fresh",
            ]
        )

    def ev(self):
        for species, frame in pd.DataFrame(self.rows).groupby("species", sort=False):
            rows = frame.to_dict("records")
            m = self.group_matrix(rows, species)
            assets = runtime.resolve_assets(self.study, self.c["references"][species], species)
            fmap = {r["feature_id"]: r for r in runtime.read_table(assets["feature_map"])}
            amap = (
                {r["feature_id"]: r for r in runtime.read_table(assets["feature_author_map"])}
                if "feature_author_map" in assets
                else {}
            )
            grouped = collections.defaultdict(lambda: np.zeros(len(rows)))
            for fid, value in m.iterrows():
                info = fmap.get(fid, {})
                if fid in amap:
                    name = "author:" + amap[fid]["author_id"]
                elif info.get("feature_class") == "miRNA":
                    name = "miRNA:" + info["display_name"]
                elif info:
                    name = "rnacentral:" + info["feature_class"] + "|" + info["display_name"]
                else:
                    raise ValueError(f"Counted EV feature absent from selected annotation: {fid}")
                grouped[name] += value.to_numpy()
            gene = pd.DataFrame.from_dict(grouped, orient="index", columns=m.columns)
            gene.index.name = "feature_id"
            if not np.allclose(gene.sum().to_numpy(), m.sum().to_numpy()):
                raise ValueError("EV feature-to-gene conservation failed")
            path = self.dest / (species + ".gene-counts.tsv")
            gene.to_csv(path, sep="\t")
            meta = self.dest / (species + ".samples.tsv")
            runtime.write_table(meta, rows)
            self.execute(
                [
                    "Rscript",
                    self.source / "main/03-differential-compare/script/fit-edger.R",
                    path,
                    meta,
                    self.dest / (species + "-edger"),
                ]
            )

    def vegf(self):
        for species, frame in pd.DataFrame(self.rows).groupby("species", sort=False):
            rows = frame.to_dict("records")
            self.group_matrix(rows, species)
            meta = self.dest / (species + ".samples.tsv")
            runtime.write_table(meta, [dict(r, sample_id=r["sample"]) for r in rows])
            assets = runtime.resolve_assets(self.study, self.c["references"][species], species)
            self.execute(
                [
                    "Rscript",
                    self.source / "main/03-differential-compare/script/fit-deseq2.R",
                    self.dest / (species + ".counts.tsv"),
                    meta,
                    assets["transcripts_metadata"],
                    self.dest / (species + "-deseq2"),
                ]
            )

    def analchem(self):
        matrix = self.group_matrix(self.rows, "rna")
        matrix.to_csv(self.dest / "identified-rna-counts.tsv", sep="\t")
        total = matrix.sum(axis=0)
        rpm = matrix.divide(total.where(total > 0), axis=1) * 1e6
        rpm.to_csv(self.dest / "identified-rna-rpm.tsv", sep="\t", na_rep="NA")
        runtime.write_table(
            self.dest / "identification-summary.tsv",
            [
                {
                    "sample": r["sample"],
                    "condition": r["condition"],
                    "detected_ids": int((matrix[r["sample"]] > 0).sum()),
                    "assigned_reads": float(total[r["sample"]]),
                    "replication": r["replicate"],
                }
                for r in self.rows
            ],
        )

    def cell24(self):
        from scipy.stats import hypergeom

        small = [r for r in self.rows if r["assay"] == "cell24-small"]
        m = self.group_matrix(small, "small-rna")
        totals = m.sum(axis=0)
        m = m.loc[m.sum(axis=1) > 100]
        rpm = m.divide(totals, axis=1) * 1e6
        results = []
        for cohort, frame in pd.DataFrame(small).groupby("cohort", sort=False):
            rows = frame.to_dict("records")
            inputs = [r for r in rows if r["condition"] == "Input"]
            if len(inputs) != 1:
                raise ValueError(f"{cohort}: original single input required")
            inp = inputs[0]["sample"]
            for row in rows:
                if row["condition"] == "Input":
                    continue
                sid = row["sample"]
                a = m[sid].to_numpy()
                c = m[inp].to_numpy()
                p = hypergeom.sf(a - 1, int(totals[sid] + totals[inp]), a + c, int(totals[sid]))
                q = np.empty(len(p))
                order = np.argsort(p, kind="stable")
                if len(p):
                    q[order] = np.minimum.accumulate(
                        (p[order] * len(p) / np.arange(1, len(p) + 1))[::-1]
                    )[::-1].clip(0, 1)
                ratio = ratio_columns(rpm[sid].to_numpy(), rpm[inp].to_numpy())
                passes_fold = fold_at_least(ratio, 4)
                for i, seq in enumerate(m.index):
                    results.append(
                        {
                            "sequence": seq,
                            "cohort": cohort,
                            "comparison": sid,
                            **{field: values[i] for field, values in ratio.items()},
                            "pvalue": p[i],
                            "FDR": q[i],
                            "enriched": q[i] < 0.05 and passes_fold[i],
                        }
                    )
        rpm.to_csv(self.dest / "small-rna-rpm.tsv", sep="\t")
        runtime.write_table(
            self.dest / "small-rna-tests.tsv",
            results,
            [
                "sequence",
                "cohort",
                "comparison",
                "fold",
                "ratio_log2fc",
                "fold_change_status",
                "pvalue",
                "FDR",
                "enriched",
            ],
        )
        bulk = [r for r in self.rows if r["assay"] == "cell24-bulk"]
        if bulk:
            order = ["Control RNA", "exRNaseA digested"]
            bulk = sorted(bulk, key=lambda r: (order.index(r["condition"]), int(r["replicate"])))
            if [r["condition"] for r in bulk] != [order[0], order[0], order[1], order[1]]:
                raise ValueError(
                    "The source bulk model requires two control and two exRNaseA replicates"
                )
            workspace = self.dest / "bulk-source-layout"
            (workspace / "result").mkdir(parents=True, exist_ok=True)
            (workspace / "config").mkdir(exist_ok=True)
            counts = self.group_matrix(bulk, "bulk-rsem")
            counts.to_csv(
                workspace / "result/rnaseq-rerun-counts.tsv.gz", sep="\t", compression="gzip"
            )
            self.execute(["Rscript", self.source / "script/normalize-rnaseq.R", workspace])

    def ont(self):
        for species, frame in pd.DataFrame(self.rows).groupby("species", sort=False):
            rows = frame.to_dict("records")
            folder = self.dest / species
            folder.mkdir(exist_ok=True)
            assets = runtime.resolve_assets(self.study, self.c["references"][species], species)
            annotation = pd.read_csv(assets["tx2gene"], sep="\t", dtype=str).set_index(
                "transcript_id"
            )
            if not annotation.index.is_unique:
                raise ValueError("Duplicate reference transcript IDs")
            matrices = {}
            for measure, column in [("numreads", "NumReads"), ("tpm", "TPM")]:
                columns = []
                for row in rows:
                    tab = pd.read_csv(
                        self.out / "samples" / row["sample"] / "salmon/quant.sf", sep="\t"
                    )
                    tab["Name"] = tab["Name"].str.split("|", regex=False).str[0]
                    if tab.Name.duplicated().any():
                        raise ValueError("Nonunique ONT transcript IDs after source pipe parsing")
                    columns.append(tab.set_index("Name")[column].rename(row["sample"]))
                values = pd.concat(columns, axis=1).fillna(0)
                missing = values.index.difference(annotation.index)
                if len(missing):
                    raise ValueError(
                        f"ONT transcripts absent from selected reference metadata: {missing[:5].tolist()}"
                    )
                meta = annotation.loc[values.index]
                tx = values.copy()
                tx.insert(0, "gene_name", meta.gene_name.to_numpy())
                tx.insert(0, "gene_id", meta.gene_id.to_numpy())
                tx.index.name = "feature_id"
                tx.to_csv(folder / f"transcript_{measure}.tsv", sep="\t", float_format="%.6f")
                genes = values.groupby(meta.gene_id.to_numpy(), sort=True).sum()
                names = (
                    meta.drop_duplicates("gene_id")
                    .set_index("gene_id")
                    .gene_name.reindex(genes.index)
                )
                gene = genes.copy()
                gene.insert(0, "gene_name", names.to_numpy())
                gene.index.name = "feature_id"
                gene.to_csv(
                    folder / ("gene_numreads.tsv" if measure == "numreads" else "gene_tpm_sum.tsv"),
                    sep="\t",
                    float_format="%.6f",
                )
                if not np.allclose(
                    genes.sum().to_numpy(), values.sum().to_numpy(), rtol=1e-10, atol=1e-5
                ):
                    raise ValueError("ONT transcript-to-gene count conservation failed")
                if measure == "numreads":
                    labels = genes.groupby(names.to_numpy(), sort=True).sum()
                    labels.index.name = "feature_id"
                    labels.insert(0, "gene_name", labels.index)
                    labels.to_csv(folder / "label_numreads.tsv", sep="\t", float_format="%.6f")
                    matrices["genes"] = len(genes)
                    matrices["transcripts"] = len(values)
            manifest = []
            for row in rows:
                original = json.loads(row["source_record_json"])
                original.update(
                    run_accession=row["sample"],
                    cell_material=row["cohort"],
                    label_capture=row["condition"],
                )
                manifest.append(original)
            samples = folder / "samples.tsv"
            runtime.write_table(samples, manifest)
            self.execute(
                [
                    "Rscript",
                    Path(__file__).with_name("ont-edger.R"),
                    samples,
                    folder / "transcript_numreads.tsv",
                    folder / "gene_numreads.tsv",
                    folder / "edger",
                ]
            )
            runtime.save_json(
                folder / "aggregation.json",
                dict(
                    matrices,
                    reference=self.c["references"][species],
                    tx2gene=assets["tx2gene"],
                    sample_order=[r["sample"] for r in rows],
                    count_conservation=True,
                ),
            )

    def rpal(self):
        workspace = self.dest / "source-layout"
        manifests = []
        references = []
        for row in self.rows:
            original = json.loads(row["source_record_json"])
            original.update(
                library_name=row["sample"],
                species=row["species"],
                experiment_group=row["cohort"],
                condition=row["condition"],
                replicate=row["replicate"],
            )
            manifests.append(original)
        runtime.write_table(workspace / "main/config/GSE308686_sample_manifest.tsv", manifests)
        for species, frame in pd.DataFrame(self.rows).groupby("species", sort=False):
            rows = frame.to_dict("records")
            matrix = self.group_matrix(rows, species)
            folder = workspace / "main/02-align-quantify/result"
            folder.mkdir(parents=True, exist_ok=True)
            matrix.to_csv(folder / f"count-matrix-{species}.csv.gz", compression="gzip")
            assets = runtime.resolve_assets(self.study, self.c["references"][species], species)
            references.append(dict(species=species, transcript_family=assets["transcript_family"]))
        runtime.write_table(workspace / "main/config/reference-assets.tsv", references)
        self.execute(
            [
                "Rscript",
                Path(__file__).with_name("rpal-enrichment.R"),
                workspace,
                "raw",
                "enrichment",
            ]
        )

    def cell21(self):
        raise ValueError(
            "GSE136967 original-reference RT-stop projection and replicate integration pending"
        )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--samples", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    Cohort(config, args.samples, args.output).run()


import web_replicates

if __name__ == "__main__":
    main()
