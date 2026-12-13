#!/usr/bin/env python3
"""Summarize FastQC zip reports into one TSV.

Usage: 08_summarize_fastqc.py <fastqc_dir> <output.tsv>
"""
import sys
import zipfile
import re
from pathlib import Path


def parse_report(zpath):
    with zipfile.ZipFile(zpath) as zf:
        names = [n for n in zf.namelist() if n.endswith("fastqc_data.txt")]
        if not names:
            return None
        text = zf.read(names[0]).decode("utf-8", "replace")
    rec = {"file": zpath.name.replace("_fastqc.zip", "")}
    module = None
    adapter_max = None
    adapter_cols = []
    adapter_values = {}
    qual_means = []
    for line in text.splitlines():
        if line.startswith(">>"):
            module = line.strip(">").split("\t")[0]
            continue
        fields = line.split("\t")
        if line.startswith("Total Sequences"):
            rec["total_sequences"] = fields[1]
        elif line.startswith("Sequence length"):
            rec["sequence_length"] = fields[1]
        elif line.startswith("%GC"):
            rec["pct_gc"] = fields[1]
        elif line.startswith("#Total Deduplicated Percentage"):
            rec["pct_deduplicated"] = fields[1]
        elif module == "Adapter Content" and line.startswith("#Position"):
            adapter_cols = fields[1:]
        elif module == "Adapter Content" and re.match(r"^\d+(-\d+)?$", fields[0]):
            for name, value in zip(adapter_cols, fields[1:]):
                try:
                    v = float(value)
                except ValueError:
                    continue
                adapter_max = v if adapter_max is None else max(adapter_max, v)
                adapter_values[name] = max(adapter_values.get(name, 0.0), v)
        elif module == "Per base sequence quality" and re.match(r"^\d+(-\d+)?$", fields[0]):
            try:
                qual_means.append(float(fields[1]))
            except (ValueError, IndexError):
                pass
    if adapter_max is not None:
        rec["adapter_max_pct"] = f"{adapter_max:.2f}"
    for name in ("Illumina Universal Adapter", "PolyA", "PolyG"):
        if name in adapter_values:
            rec["max_" + name.replace(" ", "_").replace("'", "")] = f"{adapter_values[name]:.2f}"
    if qual_means:
        rec["per_base_quality_min_mean"] = f"{min(qual_means):.2f}"
        rec["per_base_quality_last_mean"] = f"{qual_means[-1]:.2f}"
    return rec


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    indir, out = Path(sys.argv[1]), Path(sys.argv[2])
    rows = []
    for z in sorted(indir.glob("*_fastqc.zip")):
        r = parse_report(z)
        if r:
            rows.append(r)
    keys = ["file", "total_sequences", "sequence_length", "pct_gc",
            "pct_deduplicated", "adapter_max_pct", "max_Illumina_Universal_Adapter",
            "max_PolyA", "max_PolyG",
            "per_base_quality_min_mean", "per_base_quality_last_mean"]
    with open(out, "w") as fh:
        fh.write("\t".join(keys) + "\n")
        for r in rows:
            fh.write("\t".join(r.get(k, "NA") for k in keys) + "\n")
    print(f"wrote {out} ({len(rows)} reports)")


if __name__ == "__main__":
    main()
