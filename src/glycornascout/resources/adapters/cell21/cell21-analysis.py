#!/usr/bin/env python3
# Purpose: Integrate source GSE136967 replicate RT-stops and annotate genomic projections
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-12-15

import collections
import csv
import hashlib
import importlib.util
import json
import math
import subprocess
from pathlib import Path

from web_adapter_config import integer, number

_spec = importlib.util.spec_from_file_location(
    "cell21_runtime", Path(__file__).with_name("workflow-runtime.py")
)
rt = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(rt)
BRANCHES = ["repeat", "trna", "genome"]
STRANDS = ["+", "-"]


def fasta(path):
    records = {}
    with Path(path).open() as handle:
        name = None
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in records:
                    raise ValueError(f"Duplicate FASTA identifier: {name}")
                records[name] = ""
            else:
                records[name] += line.strip().upper().replace("U", "T")
    return records


def sequence_relations(original, target):
    """Map only exact sequence containment, allowing validated RNA orientation."""
    reverse = target.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
    for direction, query in [("+", target), ("-", reverse)]:
        start = original.find(query)
        if start >= 0:
            while start >= 0:
                yield start, start + len(query), 0, direction
                start = original.find(query, start + 1)
        else:
            offset = query.find(original)
            while offset >= 0:
                yield 0, len(original), offset, direction
                offset = query.find(original, offset + 1)


def project_base(position, strand, blocks):
    length = sum(end - start for start, end in blocks)
    if not 0 <= position < length:
        return None
    offset = position if strand == "+" else length - 1 - position
    for start, end in blocks:
        if offset < end - start:
            return start + offset
        offset -= end - start
    raise ValueError("Invalid projection blocks")


def projection_maps(reference):
    reference = Path(reference)
    bundle = json.loads((reference / "main/config/bundle.json").read_text())
    original = {
        branch: fasta(reference / layer["fasta"])
        for branch in ["repeat", "trna"]
        for layer in bundle["cascade"]
        if layer["name"] == branch
    }
    segments = repeat_segment_maps(reference, bundle)
    original = repeat_member_original(reference, bundle, segments, original)
    maps = collections.defaultdict(list)
    audit = []
    if bundle["reference_loci"]:
        for row in rt.read_table(reference / bundle["reference_loci"]):
            if row["projection_eligible"] != "True":
                continue
            row = dict(row)
            row["source_start"] = int(row.get("source_start") or 0)
            row["source_end"] = int(row.get("source_end") or row["sequence_length"])
            row["target_offset"] = int(row.get("target_offset") or 0)
            row["sequence_orientation"] = row.get("sequence_orientation") or "+"
            row["sequence_length"] = int(row["sequence_length"])
            row.setdefault(
                "projection_source",
                "selected_reference_supplied_direct_transcript_map"
                if segments
                else "selected_reference_supplied_full_transcript_map",
            )
            if row["sequence_orientation"] not in STRANDS:
                raise ValueError(f"Invalid projection orientation: {row['primary_rna_id']}")
            if not 0 <= row["source_start"] < row["source_end"] <= row["sequence_length"]:
                raise ValueError(f"Invalid projection window: {row['primary_rna_id']}")
            sequence = original[row["branch"]][row["reference_id"]]
            if len(sequence) != row["sequence_length"]:
                raise ValueError(f"Projection sequence length mismatch: {row['reference_id']}")
            if (
                row["target_offset"] < 0
                or row["target_offset"] + row["source_end"] - row["source_start"]
                > row["sequence_length"]
            ):
                raise ValueError(f"Invalid projection target offset: {row['primary_rna_id']}")
            source_sha = row.get("source_sequence_sha256")
            if source_sha:
                source_sequence = sequence[row["source_start"] : row["source_end"]]
                candidates = [source_sequence]
                if row["sequence_orientation"] == "-":
                    candidates.append(
                        source_sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
                    )
                if source_sha not in [
                    hashlib.sha256(value.encode("ascii")).hexdigest() for value in candidates
                ]:
                    raise ValueError(f"Projection source sequence mismatch: {row['primary_rna_id']}")
            maps[row["reference_id"]].append(row)
    else:
        raise ValueError("Unified reference requires its own direct projection map")
    grouped = collections.defaultdict(list)
    for row in rt.read_table(reference / bundle["reference_loci"]):
        grouped[(row["branch"], row["reference_id"])].append(row)
    for (branch, reference_id), rows in sorted(grouped.items()):
        eligible = [row for row in rows if row["projection_eligible"] == "True"]
        audit.append(
            dict(
                branch=branch,
                reference_id=reference_id,
                length=len(original[branch][reference_id]),
                projection_windows=len(eligible),
                unprojectable_primary_rna_ids=",".join(
                    sorted(
                        {
                            row["primary_rna_id"]
                            for row in rows
                            if row["projection_eligible"] != "True"
                        }
                    )
                ),
                legacy_hg19_coordinates_used="False",
                method=",".join(
                    sorted(
                        {
                            row.get("projection_source", "")
                            for row in eligible
                            if row.get("projection_source")
                        }
                    )
                )
                or "no_direct_projection",
            )
        )
    species = bundle.get("species")
    if not species:
        raise ValueError("Cell21 reference bundle must identify its species")
    with Path(
        str(rt.resolve_assets("21-Cell-GSE136967", reference, species)["genome_fasta"]) + ".fai"
    ).open() as handle:
        genome_rows = list(csv.reader(handle, delimiter="\t"))
    audit.append(
        dict(
            branch="genome",
            reference_id="genome",
            length=sum(int(row[1]) for row in genome_rows),
            projection_windows=len(genome_rows),
            unprojectable_primary_rna_ids="",
            legacy_hg19_coordinates_used="False",
            method="direct_genome_alignment",
        )
    )
    return original, maps, audit


def repeat_segment_maps(reference, bundle):
    if not bundle.get("repeat_segments"):
        return []
    return sorted(
        rt.read_table(Path(reference) / bundle["repeat_segments"]),
        key=lambda row: int(row["segment_order"]),
    )


def repeat_member_original(reference, bundle, segments, original):
    records = fasta(
        Path(reference)
        / next(layer["fasta"] for layer in bundle["cascade"] if layer["name"] == "repeat")
    )
    for segment in segments:
        start = int(segment["segment_start_0"])
        end = int(segment["segment_end_0"])
        sequence = records["Repeat_regions"][start:end]
        if sequence_sha(sequence) != segment["source_sequence_sha256"]:
            raise ValueError(f"Repeat member sequence mismatch: {segment['paper_label']}")
        original["repeat"][segment["source_reference_id"]] = sequence
    return original


def sequence_sha(sequence):
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def merge_replicates(signals):
    if not signals:
        raise ValueError("Cell21 requires at least one RT-stop library per condition")
    common = set(signals[0])
    for signal in signals[1:]:
        common.intersection_update(signal)
    return {
        key: sum(signal[key] for signal in signals)
        for key in common
        if all(signal[key] >= 1 for signal in signals)
    }


def analyze(cohort):
    design = collections.defaultdict(list)
    for row in cohort.rows:
        design[(row["species"], row["cohort"], row["condition"])].append(row)
    mapq = str(integer("mapq"))
    pseudocount = number("pseudocount")
    log2fc_threshold = number("log2fc_strict_threshold")
    reports = []
    for species in sorted({row["species"] for row in cohort.rows}):
        reference = Path(cohort.c["references"][species])
        bundle = json.loads((reference / "main/config/bundle.json").read_text())
        original, loci, mapaudit = projection_maps(reference)
        repeat_segments = repeat_segment_maps(reference, bundle)
        repeat_container_length = len(original["repeat"]["Repeat_regions"]) if repeat_segments else 0
        destination = cohort.dest / species
        destination.mkdir(parents=True, exist_ok=True)
        audit_fields = [
            "branch",
            "reference_id",
            "length",
            "projection_windows",
        ]
        if repeat_segments:
            audit_fields.append("unprojectable_primary_rna_ids")
        audit_fields.extend(["legacy_hg19_coordinates_used", "method"])
        rt.write_table(
            destination / "projection-reference-audit.tsv",
            mapaudit,
            audit_fields,
        )
        merged = {}
        repeat_audit = []
        for (sp, group, condition), rows in design.items():
            if sp != species:
                continue
            if len({row["replicate"] for row in rows}) != len(rows):
                raise ValueError(f"Duplicate replicate labels: {sp}/{group}/{condition}")
            for branch in BRANCHES:
                values = []
                for row in rows:
                    path = cohort.out / "samples" / row["sample"] / (branch + ".signal.json")
                    payload = json.loads(path.read_text())
                    if not payload["stats"]["conservation_ok"]:
                        raise ValueError(f"Failed source read conservation: {path}")
                    configured_filters = (
                        cohort.c["parameters"].get("cell21_rtstop_filters", {})
                        if repeat_segments
                        else {}
                    )
                    filter_name = configured_filters.get(branch, mapq)
                    if repeat_segments and payload["stats"].get(
                        "selected_rtstop_filter"
                    ) != filter_name:
                        raise ValueError(f"RT-stop filter mismatch for saved signal: {path}")
                    rtstops = payload["signal"]["rtstops_unmasked"]
                    if filter_name not in rtstops:
                        raise ValueError(
                            f"RT-stop signal lacks configured filter {filter_name}: {path}"
                        )
                    selected = rtstops[filter_name]
                    if branch == "repeat" and repeat_segments:
                        labels = {
                            segment["source_reference_id"]: segment
                            for segment in repeat_segments
                        }
                        for strand in STRANDS:
                            for key, count in selected[strand].items():
                                member_id, local_position = key.rsplit(":", 1)
                                segment = labels.get(member_id)
                                position = int(local_position)
                                spacer = 0 <= position <= repeat_container_length
                                repeat_audit.append(
                                    dict(
                                        sample=row["sample"],
                                        strand=strand,
                                        segment_order=segment["segment_order"]
                                        if segment
                                        else 0,
                                        paper_label=segment["paper_label"]
                                        if segment
                                        else "spacer"
                                        if spacer
                                        else "outside_reference",
                                        source_reference_id=member_id if segment else "",
                                        local_reference_position=position,
                                        raw_reference_position=position
                                        + int(segment["segment_start_0"])
                                        if segment
                                        else position,
                                        rtstops=count,
                                    )
                                )
                    values.append(selected)
                for strand in STRANDS:
                    merged[(group, condition, branch, strand)] = merge_replicates(
                        [value[strand] for value in values]
                    )
        if repeat_segments:
            rt.write_table(
                destination / "repeat-signal-segment-audit.tsv",
                repeat_audit,
                [
                    "sample",
                    "strand",
                    "segment_order",
                    "paper_label",
                    "source_reference_id",
                    "local_reference_position",
                    "raw_reference_position",
                    "rtstops",
                ],
            )
        sites = []
        denominators = []
        for group in sorted({r["cohort"] for r in cohort.rows if r["species"] == species}):
            conditions = {
                r["condition"]
                for r in cohort.rows
                if r["species"] == species and r["cohort"] == group
            }
            if conditions != {"Input", "Enriched"}:
                raise ValueError(
                    f"Expected unchanged Input/Enriched comparison for {species}/{group}: {conditions}"
                )
            for branch in BRANCHES:
                totals = {}
                for condition in ["Input", "Enriched"]:
                    for strand in STRANDS:
                        sides = [strand] if branch == "genome" else STRANDS
                        total = sum(
                            sum(merged[(group, condition, branch, side)].values()) for side in sides
                        )
                        if total <= 0:
                            raise ValueError(
                                f"Zero source RPM denominator: {species}/{group}/{condition}/{branch}/{strand}"
                            )
                        totals[(condition, strand)] = total
                        denominators.append(
                            dict(
                                cohort=group,
                                condition=condition,
                                branch=branch,
                                strand=strand,
                                denominator=total,
                            )
                        )
                for strand in STRANDS:
                    control = merged[(group, "Input", branch, strand)]
                    enriched = merged[(group, "Enriched", branch, strand)]
                    for key in sorted(control.keys() | enriched.keys()):
                        rid, position = key.rsplit(":", 1)
                        irpm = round(control.get(key, 0) * 1e6 / totals[("Input", strand)], 2)
                        erpm = round(enriched.get(key, 0) * 1e6 / totals[("Enriched", strand)], 2)
                        lfc = round(
                            math.log2(erpm + pseudocount) - math.log2(irpm + pseudocount), 2
                        )
                        sites.append(
                            dict(
                                site_id="SITE_" + str(len(sites)).zfill(9),
                                cohort=group,
                                branch=branch,
                                reference_id=rid,
                                reference_position=int(position),
                                strand=strand,
                                reads_input=control.get(key, 0),
                                RPM_input=irpm,
                                reads_enriched=enriched.get(key, 0),
                                RPM_enriched=erpm,
                                log2FC=lfc,
                                site_enriched=lfc > log2fc_threshold,
                            )
                        )
        site_fields = [
            "site_id",
            "cohort",
            "branch",
            "reference_id",
            "reference_position",
            "strand",
            "reads_input",
            "RPM_input",
            "reads_enriched",
            "RPM_enriched",
            "log2FC",
            "site_enriched",
        ]
        rt.write_table(destination / "all-rtstop-sites.tsv", sites, site_fields)
        rt.write_table(
            destination / "normalization-denominators.tsv",
            denominators,
            ["cohort", "condition", "branch", "strand", "denominator"],
        )
        enriched = [site for site in sites if site["site_enriched"]]
        rt.write_table(destination / "enriched-source-sites.tsv", enriched, site_fields)
        projected = []
        failed = []
        repeat_member_ids = {row["source_reference_id"] for row in repeat_segments}
        trna_sequences = (
            {
                row["alignment_reference_id"]: row
                for row in rt.read_table(reference / bundle["trna_sequences"])
            }
            if bundle.get("trna_sequences")
            else {}
        )
        with (
            Path(
                str(rt.resolve_assets(cohort.c["study"], reference, species)["genome_fasta"])
                + ".fai"
            )
        ).open() as handle:
            genome_lengths = {row[0]: int(row[1]) for row in csv.reader(handle, delimiter="\t")}
        for site in enriched:
            rid = site["reference_id"]
            pos = site["reference_position"]
            own = {}
            if site["branch"] == "genome":
                contig = rid.removeprefix("chr")
                if contig in ["M", "MT"]:
                    contig = "MT"
                # The source index may use chr-prefixed names; annotation metadata is canonical.
                valid_length = genome_lengths.get(rid, genome_lengths.get(contig))
                if valid_length is not None and 0 <= pos < valid_length:
                    own[(contig, pos, site["strand"])] = "direct_genome_alignment"
            else:
                if rid not in original[site["branch"]] and not (
                    site["branch"] == "repeat" and rid in repeat_member_ids
                ):
                    raise ValueError(f"Unknown original reference: {rid}")
                for row in loci[rid]:
                    if not int(row["source_start"]) <= pos < int(row["source_end"]):
                        continue
                    offset = pos - int(row["source_start"]) + int(row["target_offset"])
                    orientation = row["sequence_orientation"]
                    if orientation == "-":
                        offset = int(row["sequence_length"]) - 1 - offset
                    blocks = [
                        (int(row["start"]) + int(start), int(row["start"]) + int(start) + int(size))
                        for start, size in zip(
                            row["block_starts"].rstrip(",").split(","),
                            row["block_sizes"].rstrip(",").split(","),
                        )
                    ]
                    target = project_base(offset, row["strand"], blocks)
                    if target is None:
                        raise ValueError(
                            "Exact sequence relation produced invalid transcript position"
                        )
                    sense = (
                        site["strand"]
                        if orientation == "+"
                        else ("-" if site["strand"] == "+" else "+")
                    )
                    direction = (
                        row["strand"] if sense == "+" else ("-" if row["strand"] == "+" else "+")
                    )
                    own[(row["chrom"], target, direction)] = row["projection_source"]
            if not own:
                reason = "no_direct_same_assembly_source_map_or_RTstop_outside_reference"
                if site["branch"] == "repeat" and rid == "Repeat_regions":
                    reason = (
                        "repeat_spacer_no_segment_window"
                        if 0 <= pos < repeat_container_length
                        else "repeat_RTstop_outside_concatenated_reference"
                    )
                elif site["branch"] == "trna" and rid in trna_sequences:
                    if pos >= int(trna_sequences[rid]["source_length"]):
                        reason = "trna_appended_cca_no_direct_genomic_source_sequence"
                failed.append(dict(site, failure_reason=reason))
            for (contig, position, strand), source in sorted(own.items()):
                projected.append(
                    dict(
                        projection_id=len(projected),
                        site_id=site["site_id"],
                        cohort=site["cohort"],
                        branch=site["branch"],
                        reference_id=rid,
                        chrom=contig,
                        start=position,
                        end=position + 1,
                        strand=strand,
                        projection_locus_count=len(own),
                        projection_source=source,
                    )
                )
        projection_fields = [
            "projection_id",
            "site_id",
            "cohort",
            "branch",
            "reference_id",
            "chrom",
            "start",
            "end",
            "strand",
            "projection_locus_count",
            "projection_source",
        ]
        rt.write_table(destination / "projected-enriched-sites.tsv", projected, projection_fields)
        rt.write_table(
            destination / "unprojectable-source-sites.tsv", failed, site_fields + ["failure_reason"]
        )
        annotation = {
            row["annotation_record_id"]: row
            for row in rt.read_table(reference / bundle["annotation_metadata"])
        }
        data = cohort.out / "data/cohort" / species
        data.mkdir(parents=True, exist_ok=True)
        bed = data / "projected-sites.bed"
        with bed.open("w") as handle:
            for row in projected:
                handle.write(
                    "\t".join(
                        map(
                            str,
                            [
                                row["chrom"],
                                row["start"],
                                row["end"],
                                row["projection_id"],
                                0,
                                row["strand"],
                            ],
                        )
                    )
                    + "\n"
                )
        overlaps = data / "site-annotation-overlap.tsv"
        with overlaps.open("w") as output, (destination / "bedtools.log").open("w") as log:
            subprocess.run(
                [
                    "bedtools",
                    "intersect",
                    "-a",
                    str(bed),
                    "-b",
                    str(reference / bundle["annotation_genome_compatible_bed12"]),
                    "-wa",
                    "-wb",
                    "-split",
                ],
                stdout=output,
                stderr=log,
                env=cohort.env,
                check=True,
            )
        entities = {}
        assigned = set()
        evidence = []
        seen = set()
        with overlaps.open() as handle:
            for fields in csv.reader(handle, delimiter="\t"):
                point = projected[int(fields[3])]
                ann = annotation[fields[9]]
                if ann["strand"] not in [".", point["strand"]]:
                    continue
                key = ann["primary_rna_id"] + "|" + ann["annotation_coordinate"]
                pair = (point["projection_id"], key)
                if pair in seen:
                    continue
                seen.add(pair)
                assigned.add(point["site_id"])
                evidence.append(
                    dict(
                        point,
                        primary_rna_id=ann["primary_rna_id"],
                        rna_type=ann["rna_type"],
                        entity_key=key,
                    )
                )
                entities.setdefault(
                    key,
                    dict(ann, entity_key=key, source_sites=set(), cohorts=set(), branches=set()),
                )
                entities[key]["source_sites"].add(point["site_id"])
                entities[key]["cohorts"].add(point["cohort"])
                entities[key]["branches"].add(point["branch"])
        rt.write_table(
            destination / "annotation-evidence.tsv",
            evidence,
            projection_fields + ["primary_rna_id", "rna_type", "entity_key"],
        )
        calls = [
            dict(
                (key, row[key])
                for key in [
                    "primary_rna_id",
                    "annotation_coordinate",
                    "chrom",
                    "start",
                    "end",
                    "strand",
                    "rna_type",
                    "databases",
                    "description",
                    "entity_key",
                ]
            )
            | dict(
                enriched_source_sites=len(row["source_sites"]),
                cohorts=",".join(sorted(row["cohorts"])),
                candidate_sources=",".join(sorted(row["branches"])),
            )
            for row in entities.values()
        ]
        rt.write_table(
            destination / "rna-coordinate-entities.tsv",
            calls,
            [
                "primary_rna_id",
                "annotation_coordinate",
                "chrom",
                "start",
                "end",
                "strand",
                "rna_type",
                "databases",
                "description",
                "entity_key",
                "enriched_source_sites",
                "cohorts",
                "candidate_sources",
            ],
        )
        ids = collections.defaultdict(list)
        for row in calls:
            ids[row["primary_rna_id"]].append(row)
        rt.write_table(
            destination / "rna-stable-ids.tsv",
            [
                dict(
                    primary_rna_id=uid,
                    coordinate_entities=len(rows),
                    rna_types=",".join(sorted({r["rna_type"] for r in rows})),
                )
                for uid, rows in sorted(ids.items())
            ],
            ["primary_rna_id", "coordinate_entities", "rna_types"],
        )
        rt.write_table(
            destination / "rna-type-counts.tsv",
            [
                dict(
                    rna_type=kind,
                    stable_ids=len({r["primary_rna_id"] for r in calls if r["rna_type"] == kind}),
                    coordinate_entities=sum(r["rna_type"] == kind for r in calls),
                )
                for kind in sorted(cohort.c["parameters"]["allowed_rna_types"])
            ],
            ["rna_type", "stable_ids", "coordinate_entities"],
        )
        failed_ids = {row["site_id"] for row in failed}
        statuses = [
            dict(
                site,
                assignment_status="annotated_candidate"
                if site["site_id"] in assigned
                else "not_projectable"
                if site["site_id"] in failed_ids
                else "no_same_strand_exon_overlap",
            )
            for site in enriched
        ]
        rt.write_table(
            destination / "source-site-assignment.tsv",
            statuses,
            site_fields + ["assignment_status"],
        )
        report = dict(
            species=species,
            reference=str(reference),
            stable_ids=len(ids),
            coordinate_entities=len(calls),
            source_sites=len(sites),
            enriched_source_sites=len(enriched),
            projected_locus_rows=len(projected),
            assignment_counts=dict(collections.Counter(r["assignment_status"] for r in statuses)),
            input_samples=sum(row["species"] == species for row in cohort.rows),
            legacy_hg19_coordinates_used=False,
            original_alignment_reference_replaced=False,
            projection_method="supplied_direct_segment_and_transcript_blocks"
            if repeat_segments
            else "exact_sequence_and_validated_transcript_blocks"
            if mapaudit
            else "selected_reference_transcript_blocks",
        )
        if repeat_segments:
            report.update(
                rtstop_filters=cohort.c["parameters"].get("cell21_rtstop_filters", {}),
                repeat_segments=len(repeat_segments),
            )
        rt.save_json(destination / "identification.json", report)
        reports.append(report)
    rt.save_json(
        cohort.dest / "identification-summary.json", dict(study=cohort.study, species=reports)
    )
