"""Prepare oriented motif windows from a saved RT-stop mapping result."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import random
import subprocess
import tarfile
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import yaml

from glycornascout.catalog import workflow_by_id
from glycornascout.errors import DependencyError, ResultError
from glycornascout.runtime import RuntimePaths, activated_runtime

COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
REQUIRED_COLUMNS = ("site_id", "sequence_id", "position", "label")


@dataclass(frozen=True)
class MotifPreparation:
    """Generated files and counts for one cohort of site-level evidence."""

    sequences: Path
    sites: Path
    summary: Path
    workflow: str
    species: str
    cohort: str
    positive_sites: int
    control_sites: int
    flank: int

    def as_dict(self) -> dict[str, object]:
        """Return a JSON-serializable record."""
        payload = asdict(self)
        for key in ("sequences", "sites", "summary"):
            payload[key] = str(payload[key])
        return payload


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _design(task: Path) -> dict[str, Any]:
    path = task / "config.yaml"
    if not path.is_file():
        raise ResultError(f"Saved task configuration does not exist: {path}")
    try:
        config = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, yaml.YAMLError) as error:
        raise ResultError(f"Could not read saved task configuration: {error}") from error
    design = config.get("web_design") if isinstance(config, dict) else None
    if not isinstance(design, dict):
        raise ResultError("Saved task configuration has no web_design object")
    if design.get("pipeline_id") != "cell21":
        raise ResultError(
            f"Site-evidence motif preparation requires {workflow_by_id('cell21').name}"
        )
    return design


def _source_paths(
    task: Path,
    config: dict[str, Any],
    design: dict[str, Any],
    needed_roles: set[str],
) -> dict[str, Path]:
    from glycoserver.literature_results import assets
    from glycoserver.reference_contracts import indexed_fasta, prepared_sources
    from glycoserver.task_reference_sources import consumer

    if config.get("web_source_binding"):
        bound = consumer(task, config)
        if bound is None:
            raise ResultError("Saved task source binding could not be loaded")
        return {role: Path(path) for role, path in bound.sources(design).items()}
    if design.get("reference_source") == "literature":
        native = assets(str(design["pipeline_id"]), str(design["species"]))
        root = Path(config["references"][str(design["species"])])
        data = root / "main/02-build/data"
        direct = {
            "repeat_fasta": data / "repeat.fa",
            "trna_fasta": data / "trna.fa",
            "DV_fasta": data / "DV.fa",
            "ZV_fasta": data / "ZV.fa",
            "HCV_JFH1_fasta": data / "HCV_JFH1.fa",
            "retroviral_fasta": data / "retroviral.fa",
        }
        sources = {
            role: path for role, path in direct.items() if role in needed_roles and path.is_file()
        }
        if "genome" in needed_roles:
            genome_source = data / "genome.fa"
            sources["genome"] = (
                genome_source
                if genome_source.is_file()
                else indexed_fasta(
                    str(design["pipeline_id"]),
                    str(design["species"]),
                    "genome",
                    native["genome"],
                )
            )
        if needed_roles <= set(sources):
            return sources
        return {
            role: Path(path)
            for role, path in prepared_sources(
                str(design["pipeline_id"]), str(design["species"])
            ).items()
        }
    raise ResultError(
        "Legacy custom tasks without web_source_binding cannot prepare motif windows; "
        "rerun the analysis with the current source-only reference contract"
    )


def _site_rows(task: Path, species: str) -> tuple[list[dict[str, str]], Path]:
    archive = task / "analysis/result/native-results.tar.gz"
    if not archive.is_file():
        raise ResultError(f"Native result archive does not exist: {archive}")
    target = f"cohort/{species}/all-rtstop-sites.tsv"
    rows: list[dict[str, str]] = []
    required = {
        "site_id",
        "cohort",
        "branch",
        "reference_id",
        "reference_position",
        "strand",
        "site_enriched",
    }
    with tarfile.open(archive, "r:gz") as handle:
        grouped = []
        legacy = []
        for member in handle:
            parts = member.name.split("/")
            if member.name == target:
                legacy.append(member)
            elif (
                len(parts) == 5
                and parts[:2] == ["cohort", "groups"]
                and parts[3:] == [species, "all-rtstop-sites.tsv"]
            ):
                grouped.append(member)
        members = grouped or legacy
        if not members:
            raise ResultError(f"Native result archive lacks {target} or per-group site tables")
        seen: set[str] = set()
        for member in members:
            if not member.isfile() or member.name in seen:
                raise ResultError(f"Invalid or duplicate native archive entry: {member.name}")
            seen.add(member.name)
            stream = handle.extractfile(member)
            if stream is None:
                raise ResultError(f"Could not read {member.name}")
            with io.TextIOWrapper(stream, encoding="utf-8", newline="") as text:
                reader = csv.DictReader(text, delimiter="\t")
                missing = required - set(reader.fieldnames or [])
                if missing:
                    raise ResultError(
                        f"{member.name} is missing columns: {', '.join(sorted(missing))}"
                    )
                rows.extend(reader)
    if not rows:
        raise ResultError("Native all-rtstop-sites.tsv contains no observed sites")
    return rows, archive


def _stable_sample(rows: list[dict[str, str]], limit: int, key: str) -> list[dict[str, str]]:
    ordered = sorted(rows, key=lambda row: row["site_id"])
    if len(ordered) <= limit:
        return ordered
    seed = int.from_bytes(hashlib.sha256(key.encode()).digest()[:8], "big")
    selected = random.Random(seed).sample(ordered, limit)
    return sorted(selected, key=lambda row: row["site_id"])


def _reverse_complement(sequence: str) -> str:
    return sequence.upper().translate(COMPLEMENT)[::-1]


def _selected_fasta(path: Path, wanted: set[str]) -> dict[str, str]:
    opener = gzip.open if str(path).endswith(".gz") else open
    found: dict[str, str] = {}
    identity: str | None = None
    chunks: list[str] = []

    def emit() -> None:
        if identity not in wanted:
            return
        sequence = "".join(chunks).upper().replace("U", "T")
        if not sequence:
            raise ResultError(f"Task reference FASTA has an empty record: {identity}")
        previous = found.get(identity)
        if previous is not None and previous != sequence:
            raise ResultError(f"Task reference FASTA has conflicting duplicate records: {identity}")
        found[identity] = sequence

    with opener(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith(">"):
                emit()
                header = line[1:].strip()
                if not header:
                    raise ResultError("Task reference FASTA has an empty header")
                identity = header.split()[0]
                chunks = []
            elif identity in wanted:
                chunks.append("".join(line.split()))
        emit()
    missing = wanted - set(found)
    if missing:
        raise ResultError(
            f"Task reference FASTA lacks {len(missing)} requested record(s): "
            + ", ".join(sorted(missing)[:5])
        )
    return found


def _padded_window(
    sequence: str,
    *,
    position_1: int,
    flank: int,
    strand: str,
) -> str:
    start = position_1 - 1 - flank
    end = position_1 + flank
    window = sequence[max(start, 0) : min(end, len(sequence))]
    if start < 0:
        window = "N" * (-start) + window
    if end > len(sequence):
        window += "N" * (end - len(sequence))
    if len(window) != 2 * flank + 1 or strand not in {"+", "-"}:
        raise ResultError("Site reference window has invalid coordinates or strand")
    return _reverse_complement(window) if strand == "-" else window


def _genome_index(genome: Path, cache: Path, runtime: RuntimePaths) -> Path:
    if genome.suffix == ".gz":
        raise ResultError("Genome motif windows require an uncompressed indexed genome FASTA")
    cache.mkdir(parents=True, exist_ok=True)
    index = cache / (genome.name + ".fai")
    if index.is_file():
        return index
    samtools = runtime.binary("samtools")
    if samtools is None:
        raise DependencyError("samtools is required to index the task genome")
    partial = index.with_suffix(index.suffix + ".part")
    subprocess.run(
        [str(samtools), "faidx", "--fai-idx", str(partial), str(genome)],
        check=True,
        capture_output=True,
        text=True,
    )
    partial.replace(index)
    return index


def _genome_windows(
    rows: list[dict[str, str]],
    genome: Path,
    flank: int,
    runtime: RuntimePaths,
    cache: Path,
) -> dict[str, str]:
    import pysam

    index = _genome_index(genome, cache, runtime)
    result: dict[str, str] = {}
    with pysam.FastaFile(str(genome), filepath_index=str(index)) as fasta:
        for row in rows:
            requested = row["reference_id"]
            aliases = {
                requested,
                requested.removeprefix("chr"),
                requested if requested.startswith("chr") else "chr" + requested,
            }
            if requested in {"chrM", "MT", "M"}:
                aliases.update({"chrM", "MT", "M"})
            matches = sorted(aliases & set(fasta.references))
            if len(matches) != 1:
                raise ResultError(
                    f"Task genome reference {requested!r} is missing or ambiguous: "
                    + (", ".join(matches) if matches else "no matching sequence")
                )
            chrom = matches[0]
            position = int(row["reference_position"])
            length = fasta.get_reference_length(chrom)
            start = max(0, position - 1 - flank)
            end = min(length, position + flank)
            sequence = fasta.fetch(chrom, start, end).upper()
            sequence = "N" * max(0, -(position - 1 - flank)) + sequence
            sequence += "N" * max(0, position + flank - length)
            if len(sequence) != 2 * flank + 1 or row["strand"] not in {"+", "-"}:
                raise ResultError("Genome site window has invalid length or strand")
            result[row["site_id"]] = (
                _reverse_complement(sequence) if row["strand"] == "-" else sequence
            )
    return result


def prepare_site_motif_inputs(
    result_dir: str | Path,
    *,
    runtime: RuntimePaths,
    output_dir: str | Path,
    cohort: str | None = None,
    flank: int = 25,
    max_per_label: int = 10_000,
    reference_cache: str | Path | None = None,
) -> MotifPreparation:
    """Create a motif sequences FASTA and sites TSV from native RT-stop evidence."""
    task = Path(result_dir).expanduser().resolve()
    design = _design(task)
    workflow = workflow_by_id(str(design["pipeline_id"]))
    if workflow.route != "site":
        raise ResultError("Motif preparation requires a site-level workflow result")
    if flank < 10 or flank > 100:
        raise ResultError("Motif flank length must be between 10 and 100 nt")
    if max_per_label < 5:
        raise ResultError("max_per_label must be at least five")
    output = Path(output_dir).expanduser().resolve()
    cache = (
        Path(reference_cache).expanduser().resolve()
        if reference_cache is not None
        else output / "reference-cache"
    )
    output.mkdir(parents=True, exist_ok=True)
    rows, archive = _site_rows(task, str(design["species"]))
    cohorts = sorted({row["cohort"] for row in rows if row["cohort"]})
    selected_cohort = cohort or (cohorts[0] if len(cohorts) == 1 else "")
    if not selected_cohort:
        raise ResultError(
            "The site-level result contains multiple cohorts; select one with --cohort: "
            + ", ".join(cohorts)
        )
    if selected_cohort not in cohorts:
        raise ResultError(f"Cohort {selected_cohort!r} is absent from the site result")
    cohort_rows = [row for row in rows if row["cohort"] == selected_cohort]
    positive = _stable_sample(
        [row for row in cohort_rows if row["site_enriched"].casefold() == "true"],
        max_per_label,
        f"{selected_cohort}:positive",
    )
    control = _stable_sample(
        [row for row in cohort_rows if row["site_enriched"].casefold() == "false"],
        max_per_label,
        f"{selected_cohort}:control",
    )
    if len(positive) < 5 or len(control) < 5:
        raise ResultError(
            "Motif preparation requires at least five enriched and five background sites "
            f"for cohort {selected_cohort}; found {len(positive)} and {len(control)}"
        )

    config = yaml.safe_load((task / "config.yaml").read_text(encoding="utf-8"))
    with activated_runtime(runtime):
        needed_roles = {
            {
                "repeat": "repeat_fasta",
                "trna": "trna_fasta",
                "genome": "genome",
                "DV": "DV_fasta",
                "ZV": "ZV_fasta",
                "HCV_JFH1": "HCV_JFH1_fasta",
                "retroviral": "retroviral_fasta",
            }.get(row["branch"], row["branch"])
            for row in positive + control
        }
        sources = _source_paths(task, config, design, needed_roles)

        selected = positive + control
        branch_rows: dict[str, list[dict[str, str]]] = {}
        for row in selected:
            if row["branch"] != "genome":
                branch_rows.setdefault(row["branch"], []).append(row)
        sequences_by_site: dict[str, str] = {}
        role_for_branch = {
            "repeat": "repeat_fasta",
            "trna": "trna_fasta",
            "DV": "DV_fasta",
            "ZV": "ZV_fasta",
            "HCV_JFH1": "HCV_JFH1_fasta",
            "retroviral": "retroviral_fasta",
        }
        for branch, values in branch_rows.items():
            role = role_for_branch.get(branch)
            if role is None or role not in sources:
                raise ResultError(f"No task reference FASTA is declared for branch {branch!r}")
            path = sources[role]
            sequences = _selected_fasta(path, {row["reference_id"] for row in values})
            for row in values:
                sequences_by_site[row["site_id"]] = _padded_window(
                    sequences[row["reference_id"]],
                    position_1=int(row["reference_position"]),
                    flank=flank,
                    strand=row["strand"],
                )
        genome_rows = [row for row in selected if row["branch"] == "genome"]
        if genome_rows:
            if "genome" not in sources:
                raise ResultError("The site-level task's selected reference has no genome FASTA")
            sequences_by_site.update(
                _genome_windows(
                    genome_rows,
                    sources["genome"],
                    flank,
                    runtime,
                    cache,
                )
            )

    minimum_known = flank + 1
    sampled_positive = len(positive)
    sampled_control = len(control)
    positive = [
        row
        for row in positive
        if sum(base in "ACGT" for base in sequences_by_site[row["site_id"]]) >= minimum_known
    ]
    control = [
        row
        for row in control
        if sum(base in "ACGT" for base in sequences_by_site[row["site_id"]]) >= minimum_known
    ]
    if len(positive) < 5 or len(control) < 5:
        raise ResultError(
            "Motif windows contain fewer than five informative sequences per label after "
            f"requiring at least {minimum_known} known bases"
        )

    fasta_path = output / "sequences.fasta"
    sites_path = output / "sites.tsv"
    summary_path = output / "site-motif-summary.json"
    rows_out: list[dict[str, str]] = []
    with fasta_path.open("w", encoding="utf-8", newline="\n") as fasta:
        for label, values in (("positive", positive), ("control", control)):
            for row in values:
                sequence_id = f"{label}_{row['site_id']}"
                fasta.write(f">{sequence_id}\n{sequences_by_site[row['site_id']]}\n")
                output_row = {
                    "site_id": row["site_id"],
                    "sequence_id": sequence_id,
                    "position": str(flank + 1),
                    "label": label,
                    "cohort": selected_cohort,
                    "branch": row["branch"],
                    "reference_id": row["reference_id"],
                    "reference_position": row["reference_position"],
                    "strand": row["strand"],
                    "source_site_id": row["site_id"],
                    "reads_input": row.get("reads_input", ""),
                    "reads_enriched": row.get("reads_enriched", ""),
                    "rpm_input": row.get("RPM_input", ""),
                    "rpm_enriched": row.get("RPM_enriched", ""),
                    "log2fc": row.get("log2FC", ""),
                }
                if row["branch"] == "genome":
                    position = int(row["reference_position"])
                    output_row.update(
                        chrom=row["reference_id"],
                        start0=str(position - 1),
                        end0=str(position),
                    )
                rows_out.append(output_row)
    with sites_path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=[
                *REQUIRED_COLUMNS,
                "cohort",
                "branch",
                "reference_id",
                "reference_position",
                "strand",
                "source_site_id",
                "reads_input",
                "reads_enriched",
                "rpm_input",
                "rpm_enriched",
                "log2fc",
                "chrom",
                "start0",
                "end0",
            ],
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows_out)
    source_summary = {
        role: {"path": str(path), "sha256": _sha256(path)}
        for role, path in sources.items()
        if role
        in {
            "repeat_fasta",
            "trna_fasta",
            "genome",
            "DV_fasta",
            "ZV_fasta",
            "HCV_JFH1_fasta",
            "retroviral_fasta",
        }
    }
    summary_path.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "workflow": workflow.id,
                "species": design["species"],
                "cohort": selected_cohort,
                "coordinate_system": {
                    "window_position": "1-based single-base center",
                    "genomic_interval": "0-based half-open",
                },
                "window_nt": 2 * flank + 1,
                "flank_nt": flank,
                "positive_sites": len(positive),
                "control_sites": len(control),
                "sampled_positive_sites": sampled_positive,
                "sampled_control_sites": sampled_control,
                "filtered_low_information_positive": sampled_positive - len(positive),
                "filtered_low_information_control": sampled_control - len(control),
                "source_sites": len(cohort_rows),
                "sampling": {
                    "max_per_label": max_per_label,
                    "positive_sampled": len(positive)
                    < sum(row["site_enriched"].casefold() == "true" for row in cohort_rows),
                    "control_sampled": len(control)
                    < sum(row["site_enriched"].casefold() == "false" for row in cohort_rows),
                    "seed": "sha256(cohort:label)",
                },
                "inputs": {
                    "native_archive": str(archive),
                    "native_archive_sha256": _sha256(archive),
                    "reference_sources": source_summary,
                },
                "generated_at": datetime.now(timezone.utc).isoformat(),
            },
            indent=2,
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )
    return MotifPreparation(
        sequences=fasta_path,
        sites=sites_path,
        summary=summary_path,
        workflow=workflow.id,
        species=str(design["species"]),
        cohort=selected_cohort,
        positive_sites=len(positive),
        control_sites=len(control),
        flank=flank,
    )
