"""Prepare oriented motif windows from a saved RT-stop mapping result."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import random
import subprocess
import tarfile
from dataclasses import asdict, dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import yaml

from glycornascout.catalog import RT_STOP, workflow_by_id
from glycornascout.config import (
    DEFAULT_MOTIF_FLANK,
    DEFAULT_MOTIF_MAX_PER_LABEL,
    MAX_MOTIF_FLANK,
    MIN_MOTIF_FLANK,
)
from glycornascout.errors import DependencyError, ResultError
from glycornascout.execution import (
    OutputDirectoryTransaction,
    normalize_absolute_path,
    open_utf8_text,
    read_utf8_text,
    validate_utf8_source,
    write_text_atomic,
)
from glycornascout.runtime import (
    RuntimePaths,
    activated_runtime,
    call_native_workflow,
    native_workflow_matches,
    public_native_identifier,
    public_native_label,
    public_native_record,
)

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
    try:
        with path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
                digest.update(chunk)
    except OSError as error:
        message = public_native_label(str(error))
        raise ResultError(f"Could not read {path.name} for checksum: {message}") from None
    return digest.hexdigest()


def _design(task: Path) -> dict[str, Any]:
    path = task / "config.yaml"
    if not path.is_file():
        raise ResultError(f"Saved task configuration does not exist: {path}")
    try:
        config = yaml.safe_load(
            read_utf8_text(
                path,
                error_type=ResultError,
                context="saved task configuration",
            )
        )
    except (OSError, UnicodeError, yaml.YAMLError) as error:
        message = public_native_label(str(error))
        raise ResultError(f"Could not read saved task configuration: {message}") from None
    design = config.get("web_design") if isinstance(config, dict) else None
    if not isinstance(design, dict):
        raise ResultError("Saved task configuration has no web_design object")
    if not native_workflow_matches(design, RT_STOP):
        raise ResultError(
            f"Site-evidence motif preparation requires {workflow_by_id(RT_STOP).name}"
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
        native = call_native_workflow(RT_STOP, assets, str(design["species"]))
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
                else call_native_workflow(
                    RT_STOP,
                    indexed_fasta,
                    str(design["species"]),
                    "genome",
                    native["genome"],
                )
            )
        if needed_roles <= set(sources):
            return sources
        return {
            role: Path(path)
            for role, path in call_native_workflow(
                RT_STOP, prepared_sources, str(design["species"])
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
    try:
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
    except ResultError:
        raise
    except (OSError, UnicodeError, tarfile.TarError, csv.Error, KeyError) as error:
        message = public_native_label(str(error))
        raise ResultError(f"Could not read native site evidence: {message}") from None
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

    with open_utf8_text(
        path,
        error_type=ResultError,
        context=f"task reference FASTA {path.name}",
        gzip_input=str(path).endswith(".gz"),
    ) as stream:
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


def _repeat_reference_sequences(
    fasta_path: Path,
    segments_path: Path,
) -> tuple[str, dict[str, str]]:
    """Resolve admitted Cell21 repeat members from the assembled container."""
    container = _selected_fasta(fasta_path, {"Repeat_regions"})["Repeat_regions"]
    segments: dict[str, str] = {}
    required = {
        "source_reference_id",
        "segment_start_0",
        "segment_end_0",
        "source_sequence_sha256",
    }
    try:
        with open_utf8_text(
            segments_path,
            error_type=ResultError,
            context=f"task repeat segment table {segments_path.name}",
            newline="",
        ) as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            missing_columns = required - set(reader.fieldnames or [])
            if missing_columns:
                raise ResultError(
                    f"{segments_path.name} is missing columns: "
                    + ", ".join(sorted(missing_columns))
                )
            for row in reader:
                member = (row.get("source_reference_id") or "").strip()
                if not member or member == "Repeat_regions" or member in segments:
                    raise ResultError(
                        f"{segments_path.name} has an invalid or duplicate repeat member: "
                        f"{member or '<empty>'}"
                    )
                try:
                    start = int(row["segment_start_0"])
                    end = int(row["segment_end_0"])
                except (TypeError, ValueError):
                    raise ResultError(
                        f"{segments_path.name} has a non-integer repeat segment for {member}"
                    ) from None
                if start < 0 or end <= start or end > len(container):
                    raise ResultError(
                        f"{segments_path.name} has an invalid repeat segment window for {member}"
                    )
                sequence = container[start:end]
                expected = (row.get("source_sequence_sha256") or "").strip()
                if hashlib.sha256(sequence.encode("ascii")).hexdigest() != expected:
                    raise ResultError(
                        f"Task repeat member sequence differs from its source: {member}"
                    )
                segments[member] = sequence
    except ResultError:
        raise
    except (OSError, UnicodeError, csv.Error, ValueError) as error:
        message = public_native_label(str(error))
        raise ResultError(f"Could not read task repeat segment table: {message}") from None
    if not segments:
        raise ResultError(f"{segments_path.name} contains no repeat members")
    return container, segments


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


def _reference_window(
    sequence: str,
    *,
    reference_position: str,
    flank: int,
    strand: str,
) -> str:
    """Use the native 0-based reference position as the window center."""
    try:
        position_0 = int(reference_position)
    except (TypeError, ValueError):
        raise ResultError("Site reference position must be an integer") from None
    if position_0 < 0:
        raise ResultError("Site reference position must be nonnegative")
    return _padded_window(
        sequence,
        position_1=position_0 + 1,
        flank=flank,
        strand=strand,
    )


def _genome_interval(row: dict[str, str]) -> tuple[int, int]:
    """Return one validated 0-based half-open genomic interval."""
    public_id = public_native_identifier(row.get("site_id", "unknown"))
    raw_position = row.get("reference_position", "")
    try:
        position = int(raw_position)
    except (TypeError, ValueError):
        raise ResultError(
            f"Genome site {public_id} needs a nonnegative 0-based reference position"
        ) from None
    if position < 0:
        raise ResultError(f"Genome site {public_id} needs a nonnegative 0-based reference position")
    return position, position + 1


def _genome_index(genome: Path, cache: Path, runtime: RuntimePaths) -> Path:
    if genome.suffix == ".gz":
        raise ResultError("Genome motif windows require an uncompressed indexed genome FASTA")
    index = cache / (genome.name + ".fai")
    samtools = runtime.binary("samtools")
    if samtools is None:
        raise DependencyError("samtools is required to index the task genome")
    try:
        with OutputDirectoryTransaction(cache, error_type=ResultError):
            if index.is_file():
                return index
            partial = index.with_suffix(index.suffix + ".part")
            partial.unlink(missing_ok=True)
            try:
                subprocess.run(
                    [str(samtools), "faidx", "--fai-idx", str(partial), str(genome)],
                    check=True,
                    capture_output=True,
                    text=True,
                )
                partial.replace(index)
            except (OSError, subprocess.CalledProcessError) as error:
                message = public_native_label(str(error))
                raise ResultError(f"Could not index the task genome: {message}") from None
            finally:
                partial.unlink(missing_ok=True)
            return index
    except ResultError:
        raise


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
            _, position = _genome_interval(row)
            length = fasta.get_reference_length(chrom)
            start = max(0, position - flank)
            end = min(length, position + flank + 1)
            sequence = fasta.fetch(chrom, start, end).upper()
            sequence = "N" * max(0, -(position - flank)) + sequence
            sequence += "N" * max(0, position + flank + 1 - length)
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
    flank: int = DEFAULT_MOTIF_FLANK,
    max_per_label: int = DEFAULT_MOTIF_MAX_PER_LABEL,
    reference_cache: str | Path | None = None,
) -> MotifPreparation:
    """Create a motif sequences FASTA and sites TSV from native RT-stop evidence."""
    task = normalize_absolute_path(
        result_dir,
        error_type=ResultError,
        context="site motif result directory",
    )
    design = _design(task)
    workflow = workflow_by_id(RT_STOP)
    if workflow.route != "site":
        raise ResultError("Motif preparation requires a site-level workflow result")
    if not MIN_MOTIF_FLANK <= flank <= MAX_MOTIF_FLANK:
        raise ResultError(f"Motif flank must be {MIN_MOTIF_FLANK}-{MAX_MOTIF_FLANK} nt per side")
    if not 5 <= max_per_label <= DEFAULT_MOTIF_MAX_PER_LABEL:
        raise ResultError(f"max_per_label must be between 5 and {DEFAULT_MOTIF_MAX_PER_LABEL}")
    output = normalize_absolute_path(
        output_dir,
        error_type=ResultError,
        context="site motif output directory",
    )
    cache = (
        normalize_absolute_path(
            reference_cache,
            error_type=ResultError,
            context="site motif reference cache",
        )
        if reference_cache is not None
        else output / "reference-cache"
    )
    rows, archive = _site_rows(task, str(design["species"]))
    cohorts = sorted({row["cohort"] for row in rows if row["cohort"]})
    selected_cohort = cohort or (cohorts[0] if len(cohorts) == 1 else "")
    if not selected_cohort:
        raise ResultError(
            "The site-level result contains multiple groups; select one with --group: "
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

    try:
        config = yaml.safe_load(
            read_utf8_text(
                task / "config.yaml",
                error_type=ResultError,
                context="saved task configuration",
            )
        )
    except yaml.YAMLError as error:
        message = public_native_label(str(error))
        raise ResultError(f"Could not read saved task configuration: {message}") from None
    if not isinstance(config, dict):
        raise ResultError("Saved task configuration is not a YAML mapping")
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
        repeat_container: str | None = None
        repeat_members: dict[str, str] | None = None
        if "repeat_segments" in sources:
            if "repeat_fasta" not in sources:
                raise ResultError("The task repeat segment table requires a repeat FASTA container")
            repeat_container, repeat_members = _repeat_reference_sequences(
                sources["repeat_fasta"],
                sources["repeat_segments"],
            )
        for branch, values in branch_rows.items():
            role = role_for_branch.get(branch)
            if role is None or role not in sources:
                raise ResultError(f"No task reference FASTA is declared for branch {branch!r}")
            path = sources[role]
            sequences = (
                {}
                if branch == "repeat" and repeat_members is not None
                else _selected_fasta(path, {row["reference_id"] for row in values})
            )
            for row in values:
                reference_id = row["reference_id"]
                if branch == "repeat" and repeat_members is not None:
                    if reference_id == "Repeat_regions":
                        sequence = repeat_container or ""
                    elif reference_id in repeat_members:
                        sequence = repeat_members[reference_id]
                    else:
                        raise ResultError(
                            f"Task repeat segment table lacks requested member: {reference_id}"
                        )
                else:
                    sequence = sequences[reference_id]
                sequences_by_site[row["site_id"]] = _reference_window(
                    sequence,
                    reference_position=row["reference_position"],
                    flank=flank,
                    strand=row["strand"],
                )
        genome_rows = [row for row in selected if row["branch"] == "genome"]
        assembly: str | None = None
        if genome_rows:
            if "genome" not in sources:
                raise ResultError("The site-level task's selected reference has no genome FASTA")
            raw_assembly = design.get("assembly")
            if not isinstance(raw_assembly, str) or not raw_assembly.strip():
                raise ResultError("Genome motif windows require the saved task's assembly label")
            assembly = raw_assembly.strip()
            for row in genome_rows:
                _genome_interval(row)
        if genome_rows:
            validate_utf8_source(
                sources["genome"],
                source_format="FASTA",
                error_type=ResultError,
                context="task genome FASTA",
            )
    source_summary = {
        role: {"path": str(path), "sha256": _sha256(path)}
        for role, path in sources.items()
        if role
        in {
            "repeat_fasta",
            "repeat_segments",
            "trna_fasta",
            "genome",
            "DV_fasta",
            "ZV_fasta",
            "HCV_JFH1_fasta",
            "retroviral_fasta",
        }
    }
    archive_sha256 = _sha256(archive)
    fasta_path = output / "sequences.fasta"
    sites_path = output / "sites.tsv"
    summary_path = output / "site-motif-summary.json"

    try:
        with OutputDirectoryTransaction(output, error_type=ResultError):
            if genome_rows:
                sequences_by_site.update(
                    _genome_windows(
                        genome_rows,
                        sources["genome"],
                        flank,
                        runtime,
                        cache,
                    )
                )

            minimum_known = DEFAULT_MOTIF_FLANK + 1
            trim = max(0, flank - DEFAULT_MOTIF_FLANK)

            def informative(row: dict[str, str]) -> bool:
                sequence = sequences_by_site[row["site_id"]]
                scored = sequence[trim : len(sequence) - trim]
                return sum(base in "ACGT" for base in scored) >= minimum_known

            sampled_positive = len(positive)
            sampled_control = len(control)
            positive = [row for row in positive if informative(row)]
            control = [row for row in control if informative(row)]
            if len(positive) < 5 or len(control) < 5:
                raise ResultError(
                    "Motif windows contain fewer than five informative sequences per label "
                    f"after requiring at least {minimum_known} known bases"
                )

            fasta_chunks: list[str] = []
            rows_out: list[dict[str, str]] = []
            for label, values in (("positive", positive), ("control", control)):
                for row in values:
                    public_site_id = public_native_identifier(row["site_id"])
                    sequence_id = f"{label}_{public_site_id}"
                    fasta_chunks.append(f">{sequence_id}\n{sequences_by_site[row['site_id']]}\n")
                    output_row = {
                        "site_id": public_site_id,
                        "sequence_id": sequence_id,
                        "position": str(flank + 1),
                        "label": label,
                        "cohort": selected_cohort,
                        "branch": row["branch"],
                        "reference_id": row["reference_id"],
                        "reference_position": row["reference_position"],
                        "strand": row["strand"],
                        "source_site_id": public_site_id,
                        "reads_input": row.get("reads_input", ""),
                        "reads_enriched": row.get("reads_enriched", ""),
                        "rpm_input": row.get("RPM_input", ""),
                        "rpm_enriched": row.get("RPM_enriched", ""),
                        "log2fc": row.get("log2FC", ""),
                    }
                    if row["branch"] == "genome":
                        start0, end0 = _genome_interval(row)
                        output_row.update(
                            chrom=row["reference_id"],
                            start0=str(start0),
                            end0=str(end0),
                            assembly=assembly or "",
                        )
                    rows_out.append(output_row)

            sites_buffer = io.StringIO(newline="")
            writer = csv.DictWriter(
                sites_buffer,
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
                    "assembly",
                    "start0",
                    "end0",
                ],
                delimiter="\t",
                lineterminator="\n",
                extrasaction="ignore",
            )
            writer.writeheader()
            writer.writerows(rows_out)
            summary = {
                "schema_version": 1,
                "workflow": workflow.id,
                "species": design["species"],
                "cohort": selected_cohort,
                "coordinate_system": {
                    "window_position": "1-based single-base center",
                    "reference_position": "0-based",
                    "genomic_interval": "0-based half-open",
                },
                "window_nt": 2 * flank + 1,
                "scored_window_nt": 2 * DEFAULT_MOTIF_FLANK + 1,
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
                "inputs": public_native_record(
                    {
                        "native_archive": str(archive),
                        "native_archive_sha256": archive_sha256,
                        "reference_sources": source_summary,
                    }
                ),
                "generated_at": datetime.now(UTC).isoformat(),
            }
            write_text_atomic(
                fasta_path,
                "".join(fasta_chunks),
                error_type=ResultError,
                context="site motif FASTA",
            )
            write_text_atomic(
                sites_path,
                sites_buffer.getvalue(),
                error_type=ResultError,
                context="site motif sites table",
            )
            write_text_atomic(
                summary_path,
                json.dumps(summary, indent=2, sort_keys=True) + "\n",
                error_type=ResultError,
                context="site motif summary",
            )
    except ResultError:
        raise
    except (OSError, UnicodeError, KeyError, TypeError, ValueError) as error:
        message = public_native_label(str(error))
        raise ResultError(f"Could not prepare site motif inputs: {message}") from None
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
