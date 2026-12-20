# Purpose: Translate concise scientific reference inputs into native workflow contracts
# Created: 2026-11-27
# Creator: Quasimodo
# Last modified: 2026-11-27
"""Public source tables contain biological inputs; derived fields belong to builds.

All translations use the supplied reference only. Optional source provenance
preserves published annotations in distributed examples without making users
reconstruct database curation logs. Native algorithms consume the expanded files.
"""

from __future__ import annotations

from collections import Counter, defaultdict
import copy
import csv
import fcntl
import hashlib
import json
from pathlib import Path
import shutil
import tempfile
import zipfile

SCHEMA = "concise-reference-v1"
REVISION = 3
PAPERLIKE_REVISION = "paperlike-unified-sources-v3"
PAPERLIKE_SCHEMA = "cell21-paperlike-repeat-trna-v1"
PIDS = {
    "cell21",
    "cell24",
    "surface",
    "merr",
    "amour",
    "scoops",
    "spcgrna",
    "tnorna",
    "ont",
    "rpal",
    "vegf",
    "ev",
}
COORDINATES = [
    "reference_id",
    "reference_role",
    "chrom",
    "start_0",
    "end_exclusive",
    "strand",
    "assembly",
    "location_kind",
    "location_scope",
    "exon_blocks",
    "reason",
    "rna_name",
    "rna_type",
    "gene_id",
]
FIELDS = {
    "transcript_family": ["transcript_id", "biotype", "family"],
    "blast_metadata": ["subject_id", "canonical_id", "rna_class", "rna_name", "gene_id", "family"],
    "ncrna_metadata": [
        "reference_id",
        "RNAname",
        "type",
        "rna_name",
        "chrom",
        "start_0",
        "end_exclusive",
        "strand",
        "assembly",
        "location_kind",
        "location_scope",
        "reason",
    ],
    "tx2gene": [
        "transcript_id",
        "gene_id",
        "gene_name",
        "gene_type",
        "transcript_type",
        "chromosome",
        "strand",
        "start_1",
        "end_1",
        "exon_blocks",
        "assembly",
    ],
    "rna_metadata": ["transcript_id", "rna_name", "biotype", "family"],
    "transcript_details": ["transcript_id", "rna_name", "biotype"],
    "transcripts_metadata": [
        "transcript_id",
        "type",
        "gene_name",
        "product",
        "gene_id",
        "ncbi_id",
        "location",
        "source_reference_id",
        "alternate_reference_ids",
    ],
    "feature_map": [
        "feature_id",
        "display_name",
        "feature_class",
        "reference_id",
        "rna_name",
        "source_provider",
    ],
    "retroviral_metadata": ["reference_id", "family_name", "location_reason"],
}


def encoded(value):
    return (json.dumps(value, ensure_ascii=False, sort_keys=True, indent=2) + "\n").encode()


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_rows(path):
    from .reference_integrity import table

    return list(table(path))


def write_rows(path, rows, fields=None, delimiter="\t"):
    path = Path(path)
    fields = fields or list(dict.fromkeys(k for row in rows for k in row))
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=fields,
            delimiter=delimiter,
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
    return path


def row_key(row):
    return hashlib.sha256(encoded(row)).hexdigest()


def is_compact(manifest):
    return (
        isinstance(manifest, dict)
        and manifest.get("contract_version") == 4
        and manifest.get("input_schema") == SCHEMA
    )


def native_version(manifest):
    return manifest.get("native_version") or (
        "unified" if manifest.get("reference_snapshot") else "paper"
    )


def reject_cell21_paperlike(manifest):
    """Keep the Repeat_regions/post-CCA contract out of the legacy concise path."""
    if (manifest.get("pipeline_id") == "cell21"
            and manifest.get("species") == "human"
            and (manifest.get("reference_schema") == PAPERLIKE_SCHEMA
                 or manifest.get("reference_revision") == PAPERLIKE_REVISION
                 or manifest.get("reference_variant") == PAPERLIKE_REVISION)):
        raise ValueError(
            "Human Cell21 references using the Repeat_regions/post-CCA tRNA schema "
            "require the complete versioned source bundle; concise reference export is not supported.")


def public_roles(pid, species, version, available=None):
    from .reference_contracts import required_roles, optional_roles

    unified = version == "unified"
    snapshot = "unified-2026-11-07-v1" if unified else None
    required = required_roles(pid, species, snapshot, "source-sequences-v3" if unified else None)
    optional = optional_roles(pid, snapshot)
    if pid in {"amour", "scoops"}:
        required = (required - {"tx2gene", "tx2type"}) | {"transcript_metadata"}
    if pid == "cell21" and unified:
        required -= {"repeat_fasta", "trna_fasta", "compatible_annotation", "reference_loci"}
    if pid == "rpal" and unified:
        required -= {"transcript_family", "rna_catalog"}
    if pid == "vegf" and unified:
        required -= {"rna_catalog"}
    if pid == "ev" and unified and species == "human":
        required -= {"feature_gene_map"}
    return required, (optional - required) | {"source_provenance"}


def inspect(path, design=None):
    """Validate ZIP structure and concise role contracts without running tools."""
    from .reference_uploads import safe_relative, MAX_ENTRIES, MAX_EXPANDED, INDEX_SUFFIXES

    with zipfile.ZipFile(path) as archive:
        entries = archive.infolist()
        if len(entries) > MAX_ENTRIES or sum(r.file_size for r in entries) > MAX_EXPANDED:
            raise ValueError("Reference ZIP exceeds expanded size or entry limits")
        names = set()
        import stat

        for row in entries:
            name = str(safe_relative(row.filename.rstrip("/")))
            mode = row.external_attr >> 16
            if (
                name.casefold() in names
                or row.flag_bits & 1
                or stat.S_ISLNK(mode)
                or stat.S_IFMT(mode) not in (0, stat.S_IFREG, stat.S_IFDIR)
            ):
                raise ValueError("Reference ZIP contains duplicate or unsafe members")
            names.add(name.casefold())
        if archive.getinfo("web-reference.json").file_size > 65536:
            raise ValueError("Reference manifest is too large")
        manifest = json.loads(archive.read("web-reference.json"))
        if not is_compact(manifest):
            raise ValueError("Select a concise-reference-v1 manifest")
        from .workflow_identity import normalize_reference_manifest

        manifest = normalize_reference_manifest(manifest)
        reject_cell21_paperlike(manifest)
        pid, species = manifest.get("pipeline_id"), manifest.get("species")
        if (
            pid not in PIDS
            or species
            not in {
                "human",
                "mouse",
                "rat",
                "zebrafish",
                "fruit-fly",
                "yeast",
                "arabidopsis",
                "custom",
            }
            or native_version(manifest) not in {"paper", "unified"}
            or not isinstance(manifest.get("assembly"), str)
            or not 1 <= len(manifest["assembly"]) <= 120
        ):
            raise ValueError("Reference workflow, species, version and assembly are required")
        if design and any(
            manifest.get(k) != design.get(k) for k in ("pipeline_id", "species", "assembly")
        ):
            raise ValueError("Reference ZIP workflow, species and assembly must match the analysis")
        prefix = str(safe_relative(manifest.get("reference_root")))
        required, optional = public_roles(pid, species, native_version(manifest))
        roles, expected = set(), {"web-reference.json"}
        items = manifest.get("files")
        if not isinstance(items, list) or not items:
            raise ValueError("Reference manifest requires source files")
        for row in items:
            name = str(safe_relative(row["path"]))
            full = prefix + "/" + name
            role = row["role"]
            if (
                role in roles
                or full.casefold() in {x.casefold() for x in expected}
                or name.lower().endswith(INDEX_SUFFIXES)
                or row.get("format") not in {"FASTA", "GTF", "BED", "TSV", "CSV", "JSON"}
                or (row.get("required") is not True and role != "source_provenance")
            ):
                raise ValueError(
                    "Reference files require unique roles, supported formats and source files"
                )
            roles.add(role)
            if full in archive.namelist():
                expected.add(full)
            elif row.get("required", True):
                raise ValueError("Missing reference source: " + name)
        if not required <= roles <= required | optional:
            raise ValueError("Concise reference source roles differ from the selected workflow")
        actual = {r.filename for r in entries if not r.is_dir()}
        if actual != expected:
            raise ValueError("Reference ZIP contains undeclared source files")
    return manifest


def peek(path):
    """Recognise the public schema while leaving legacy diagnostics to its inspector."""
    try:
        with zipfile.ZipFile(path) as archive:
            entry = archive.getinfo("web-reference.json")
            if entry.file_size > 65536:
                return False
            return is_compact(json.loads(archive.read(entry)))
    except (OSError, zipfile.BadZipFile, KeyError, ValueError, TypeError):
        return False


def _maps(paths):
    from .reference_integrity import _mapping

    genes, types = _mapping(paths["tx2gene"]), _mapping(paths["tx2type"])
    rows = []
    for identity, gene in genes.items():
        values = types.get(identity)
        if not values:
            raise ValueError("Transcript type mapping is missing: " + identity)
        if len(values) == 1:
            name, kind, transcript_type = "", values[0], values[0]
        else:
            name, kind = values[1], values[2]
            transcript_type = values[3] if len(values) > 3 else kind
        rows.append(
            dict(
                transcript_id=identity,
                gene_id=gene[0],
                gene_name=name,
                rna_type=kind,
                transcript_type=transcript_type,
            )
        )
    return rows


def export(manifest, paths, cache, *, include_optional=False):
    reject_cell21_paperlike(manifest)
    """Materialise small public tables beside immutable source paths, once per signature."""
    paths = {r: Path(p) for r, p in paths.items()}
    if manifest["pipeline_id"] in {"surface", "merr"}:
        return _distribution(copy.deepcopy(manifest), paths, include_optional)
    signature = dict(
        revision=REVISION,
        manifest=manifest,
        files=[(r, str(p), p.stat().st_size, p.stat().st_mtime_ns) for r, p in paths.items()],
    )
    key = hashlib.sha256(encoded(signature)).hexdigest()
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    destination = cache / key
    with (cache / (key + ".lock")).open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not (destination / "complete.json").is_file():
            if destination.exists():
                shutil.rmtree(destination)
            destination.mkdir()
            _export(manifest, paths, destination)
        payload = json.loads((destination / "complete.json").read_text())
    return _distribution(
        payload["manifest"], {r: Path(p) for r, p in payload["paths"].items()}, include_optional
    )


def _distribution(manifest, paths, include_optional):
    """Expose only required source files; retain optional records in the internal cache."""
    if include_optional:
        return manifest, paths
    manifest = copy.deepcopy(manifest)
    manifest["files"] = [row for row in manifest["files"] if row.get("required", True)]
    roles = {row["role"] for row in manifest["files"]}
    return manifest, {role: path for role, path in paths.items() if role in roles}


def _export(manifest, paths, destination):
    pid, version = manifest["pipeline_id"], native_version(manifest)
    unified = version == "unified"
    result, rows_by_role, exported_columns = {}, {}, {}
    provenance = dict(schema_version=1, roles={}, native_version=version)
    tables = {item["role"] for item in manifest["files"] if item["format"] in {"TSV", "CSV"}}
    skip = set()
    if pid in {"amour", "scoops"}:
        result["transcript_metadata"] = write_rows(
            destination / "transcript_metadata.tsv", _maps(paths)
        )
        from .reference_integrity import _mapping

        mapping = _mapping(paths["tx2type"])
        provenance["mapping_widths"] = {"tx2type": sorted({len(v) + 1 for v in mapping.values()})}
        skip |= {"tx2gene", "tx2type"}
    if pid == "cell21" and unified:
        skip |= {"repeat_fasta", "trna_fasta", "compatible_annotation", "reference_loci"}
    if pid == "rpal" and unified:
        skip |= {"transcript_family", "rna_catalog"}
    if pid == "vegf" and unified:
        skip.add("rna_catalog")
    if pid == "ev" and unified and manifest["species"] == "human":
        skip.add("feature_gene_map")
    for role, path in paths.items():
        if role in skip:
            # Derived roles need no user table. Keep original annotations outside
            # the required interface for lossless example/source attribution.
            if role in tables and role not in {"tx2gene", "tx2type"}:
                provenance["roles"][role] = dict(rows=read_rows(path))
            continue
        if role not in tables:
            result[role] = path
            continue
        original = read_rows(path)
        rows_by_role[role] = original
        available = set(original[0]) if original else set()
        fields = list(original[0]) if original else []
        if role in FIELDS:
            fields = [k for k in FIELDS[role] if k in available]
        elif role == "rna_coordinates":
            fields = [k for k in COORDINATES if k in available]
        elif role == "metadata" and pid == "cell21":
            fields = ["annotation_record_id", "primary_rna_id"]
            if unified:
                fields += ["fasta_id", "rna_name", "rna_type"]
            else:
                fields += ["rna_type"]
        elif role == "reference_catalog" and pid == "cell21" and unified:
            fields = [
                "source_provider",
                "source_reference_id",
                "fasta_id",
                "rna_name",
                "rna_type",
                "branch",
                "projection_reason",
            ]
        elif role in {"reference_catalog", "reference_loci", "projection_loci"}:
            # Historical projection eligibility is a scientific declaration;
            # preserve it and its reason while deriving redundant sizes/checksums.
            fields = (
                [
                    k
                    for k in original[0]
                    if k
                    not in {
                        "length",
                        "sha256",
                        "sequence_length",
                        "spliced_length",
                        "source_id_count",
                    }
                ]
                if original
                else []
            )
        else:
            fields = list(original[0]) if original else []
        if role == "rna_metadata" and pid == "rpal" and unified:
            fields = ["transcript_id", "rna_name", "biotype", "family"]
            families = {
                r["transcript_id"]: r["family"] for r in read_rows(paths["transcript_family"])
            }
        compact, extras = [], {}
        for row in original:
            values = dict(row)
            if role in {"metadata", "reference_catalog"} and pid == "cell21" and unified:
                values["fasta_id"] = "RNA_" + row["sequence_sha256"]
            if role == "rna_metadata" and pid == "rpal" and unified:
                values["family"] = families[row["transcript_id"]]
            public = {k: values.get(k, "") for k in fields}
            compact.append(public)
            # Keys include the entire concise record: edited example rows never
            # inherit source attribution from the old biological record.
            extra = {k: v for k, v in row.items() if k not in fields}
            if extra:
                extras.setdefault(row_key(public), []).append(extra)
        suffix = ".csv" if role == "transcript_family" else ".tsv"
        result[role] = write_rows(
            destination / (role + suffix), compact, fields, "," if suffix == ".csv" else "\t"
        )
        exported_columns[role] = fields
        provenance["roles"][role] = dict(
            fields=list(original[0]) if original else fields, extras=extras
        )
    result["source_provenance"] = destination / "source-provenance.json"
    result["source_provenance"].write_bytes(encoded(provenance))
    public = {
        k: copy.deepcopy(v)
        for k, v in manifest.items()
        if k not in {"files", "annotation_integrity", "index_policy"}
    }
    public.update(
        contract_version=4,
        input_schema=SCHEMA,
        native_version=version,
        reference_root="reference",
        files=[],
        index_policy="The server derives reference tables, validates source links and builds native indexes.",
    )
    for role, path in result.items():
        fmt = (
            "JSON"
            if role == "source_provenance"
            else "CSV"
            if path.suffix == ".csv"
            else "TSV"
            if role in tables or role == "transcript_metadata"
            else next(r["format"] for r in manifest["files"] if r["role"] == role)
        )
        suffix = (
            ".fa.gz"
            if fmt == "FASTA" and path.name.endswith(".gz")
            else {
                "FASTA": ".fa",
                "GTF": ".gtf.gz" if path.name.endswith(".gz") else ".gtf",
                "BED": ".bed",
                "CSV": ".csv",
                "TSV": ".tsv",
                "JSON": ".json",
            }[fmt]
        )
        item = dict(role=role, path=role + suffix, format=fmt, required=role != "source_provenance")
        if path.parent == destination:
            item["sha256"] = sha(path)
        else:
            original = next(r for r in manifest["files"] if r["role"] == role)
            if original.get("sha256"):
                item["sha256"] = original["sha256"]
        if role in rows_by_role and result[role].parent == destination:
            item["columns"] = exported_columns[role]
        public["files"].append(item)
    (destination / "complete.json").write_bytes(
        encoded(dict(manifest=public, paths={r: str(p) for r, p in result.items()}))
    )


class Expansion:
    def __init__(self, manifest, sources, destination):
        self.manifest = manifest
        self.pid = manifest["pipeline_id"]
        self.unified = native_version(manifest) == "unified"
        self.sources = dict(sources)
        self.destination = Path(destination)
        self.destination.mkdir(parents=True, exist_ok=True)
        self.provenance = {}
        self.mapping_widths = {}
        if "source_provenance" in sources:
            supplied = json.loads(Path(sources["source_provenance"]).read_text())
            self.provenance = supplied.get("roles", {})
            self.mapping_widths = supplied.get("mapping_widths", {})
        self.indexes = {}

    def index(self, role):
        from .reference_integrity import fasta_index

        if role not in self.indexes:
            self.indexes[role] = fasta_index(self.sources[role])
        return self.indexes[role]

    def rows(self, role):
        rows = read_rows(self.sources[role])
        extra = self.provenance.get(role, {}).get("extras", {})
        seen = Counter()
        for row in rows:
            key = row_key(row)
            position = seen[key]
            seen[key] += 1
            values = extra.get(key, [])
            if position < len(values):
                row.update(values[position])
        return rows

    def save(self, role, rows, fields=None):
        suffix = ".csv" if role == "transcript_family" else ".tsv"
        self.sources[role] = write_rows(
            self.destination / (role + suffix), rows, fields, "," if suffix == ".csv" else "\t"
        )

    def original_rows(self, role, generated, key):
        """Restore optional source descriptions only on a matching native identity."""
        source = self.provenance.get(role, {}).get("rows", [])
        originals = {r[key]: r for r in source}
        result = []
        for row in generated:
            original = originals.get(row[key], {})
            value = dict(original, **row)
            for field in ("reason", "alternate_reference_ids", "annotation_source"):
                if original.get(field):
                    value[field] = original[field]
            if "valid_genomic_occurrences" in original:
                # Some published catalogs count source occurrences before the
                # distributed coordinate table collapses duplicate annotations.
                # Preserve that source count while requiring the same genomic status.
                if bool(int(original["valid_genomic_occurrences"])) != bool(
                    int(row["valid_genomic_occurrences"])
                ):
                    raise ValueError(
                        "Source catalog genomic status differs from the supplied coordinates"
                    )
                value["valid_genomic_occurrences"] = original["valid_genomic_occurrences"]
            result.append(value)
        return result

    def sequence(self, row, role, identity, length="sequence_length", checksum="sequence_sha256"):
        value = self.index(role).get(identity)
        if value is None:
            raise ValueError(f"{role}: metadata has no exact FASTA ID {identity}")
        if row.get(length) and int(row[length]) != value[0]:
            raise ValueError("Reference length differs from supplied FASTA: " + identity)
        if row.get(checksum) and row[checksum] != value[1]:
            raise ValueError("Reference checksum differs from supplied FASTA: " + identity)
        row[length], row[checksum] = str(value[0]), value[1]
        return value

    def expand(self):
        if self.pid == "cell21" and self.unified:
            reject_cell21_paperlike(self.manifest)
            self.cell21()
        else:
            self.general()
        self.sources.pop("source_provenance", None)
        return self.sources

    def general(self):
        pid = self.pid
        if pid == "rpal" and not self.unified:
            self.save("transcript_family", self.rows("transcript_family"))
        if pid in {"amour", "scoops"}:
            rows = self.rows("transcript_metadata")
            genes = self.destination / "tx2gene.tsv"
            types = self.destination / "tx2type.tsv"
            with genes.open("w") as gene, types.open("w") as kind:
                for r in rows:
                    gene.write(r["transcript_id"] + "\t" + r["gene_id"] + "\n")
                    values = (
                        [r["transcript_id"], r["rna_type"]]
                        if self.unified
                        else [
                            r["transcript_id"],
                            r["gene_id"],
                            r.get("gene_name", ""),
                            r["rna_type"],
                        ]
                    )
                    if not self.unified and pid == "amour":
                        values.append(r.get("transcript_type") or r["rna_type"])
                    if (
                        not self.unified
                        and pid == "scoops"
                        and self.mapping_widths.get("tx2type") == [5]
                    ):
                        values.append("")
                    kind.write("\t".join(values) + "\n")
            self.sources.update(tx2gene=genes, tx2type=types)
            self.sources.pop("transcript_metadata")
        if "rna_coordinates" in self.sources:
            rows = self.rows("rna_coordinates")
            canonical = {}
            if pid in {"spcgrna", "tnorna"}:
                canonical = {
                    r["canonical_id"]: r["subject_id"] for r in self.rows("blast_metadata")
                }
            for row in rows:
                role = row.get("reference_role") or "transcripts"
                if pid in {"rpal", "vegf"}:
                    role = "transcripts"
                identity = row["reference_id"]
                if role == "blast_fasta":
                    identity = canonical.get(identity, identity)
                self.sequence(row, role, identity, checksum="reference_sha256")
                row.setdefault("source", "User-supplied direct coordinate annotation")
                row.setdefault("mapping_method", "supplied_direct_annotation")
            self.save("rna_coordinates", rows)
        if pid == "cell21":
            bed = self.bed()
            compatible = {r[3] for r in self.bed("compatible_annotation").values()}
            rows = self.rows("metadata")
            for row in rows:
                self.bed_fields(row, bed[row["annotation_record_id"]])
                row.update(
                    annotation_coordinate=f"{row['chrom']}:{row['start']}-{row['end']}({row['strand']})",
                    genome_compatible=str(row["annotation_record_id"] in compatible),
                )
                row.setdefault("source_rna_type", row["rna_type"])
                row.setdefault("databases", "")
                row.setdefault("description", "")
            self.save("metadata", rows)
            for role in ("reference_catalog", "reference_loci", "projection_loci"):
                if role not in self.sources:
                    continue
                rows = self.rows(role)
                for row in rows:
                    branch = row.get("branch") or (
                        "trna" if row["reference_id"].startswith("TRNA_") else "repeat"
                    )
                    seqrole = (
                        "projection_" + branch if role == "projection_loci" else branch + "_fasta"
                    )
                    if role == "reference_catalog" and "projection_" + branch in self.sources:
                        seqrole = "projection_" + branch
                    self.sequence(
                        row,
                        seqrole,
                        row["reference_id"],
                        length="length" if role == "reference_catalog" else "sequence_length",
                        checksum="sha256" if role == "reference_catalog" else "sequence_sha256",
                    )
                    if "block_sizes" in row:
                        row["spliced_length"] = str(
                            sum(int(x) for x in row["block_sizes"].rstrip(",").split(","))
                        )
                    if role == "reference_catalog":
                        row.setdefault(
                            "source_id_count", str(len(row.get("primary_rna_ids", "").split(";")))
                        )
                self.save(role, rows)
        for role, idkey, fasta, length, checksum in [
            ("blast_metadata", "subject_id", "blast_fasta", "length", "sequence_sha256"),
            ("ncrna_metadata", "reference_id", "ncrna_fasta", "length", "reference_sha256"),
            ("tx2gene", "transcript_id", "transcripts", "fasta_length", "reference_sha256"),
            ("rna_metadata", "transcript_id", "transcripts", "length", "sequence_sha256"),
            ("transcript_details", "transcript_id", "transcripts", "length", "sequence_sha256"),
            ("transcripts_metadata", "transcript_id", "transcripts", "length", "sequence_sha256"),
            ("feature_map", "feature_id", "rna_fasta", "sequence_length", "reference_sha256"),
        ]:
            if role not in self.sources or role == "tx2gene" and pid != "ont":
                continue
            rows = self.rows(role)
            ranks = (
                {identity: i for i, identity in enumerate(self.index(fasta))}
                if role == "ncrna_metadata" and self.unified
                else {}
            )
            for row in rows:
                if fasta in self.sources:
                    self.sequence(row, fasta, row[idkey], length, checksum)
                if role == "blast_metadata":
                    row.setdefault("source", "User-supplied RNA reference")
                    row.setdefault("alternate_reference_ids", "[]")
                    row.setdefault("alternate_rna_names", "[]")
                    row.setdefault("source_record_count", "1")
                if role == "tx2gene":
                    row.setdefault("source_transcript_id", row["transcript_id"])
                    row.setdefault("source_gene_id", row["gene_id"])
                    blocks = json.loads(row.get("exon_blocks") or "[]")
                    if blocks:
                        row["exon_count"] = str(len(blocks))
                    row["spliced_length"] = (
                        str(sum(b - a for a, b in blocks)) if blocks else row["fasta_length"]
                    )
                if role == "ncrna_metadata" and self.unified:
                    row["sequence_sha256"] = row[checksum]
                    row["reference_rank"] = str(ranks[row[idkey]])
                    row.setdefault("canonical_reference_id", row[idkey])
                    row.setdefault("canonical_rna_name", row.get("rna_name") or row["RNAname"])
                    row.setdefault("alternate_reference_ids", "[]")
                if role == "transcripts_metadata":
                    row["n_locations"] = str(
                        len(list(filter(None, row.get("location", "").split(";"))))
                    )
                if role == "rna_metadata" and pid == "rpal":
                    row.setdefault("rna_type", row["biotype"])
                    family = row.get("family", "").split(":")
                    row.setdefault(
                        "compartment",
                        family[1] if len(family) >= 3 and family[0] == "rRNA" else "not_specified",
                    )
            self.save(role, rows)
        if pid == "rpal" and self.unified:
            rows = self.rows("rna_metadata")
            self.save(
                "transcript_family",
                [
                    dict(transcript_id=r["transcript_id"], biotype=r["biotype"], family=r["family"])
                    for r in rows
                ],
            )
        if pid in {"rpal", "vegf"} and self.unified:
            role = "rna_metadata" if pid == "rpal" else "transcripts_metadata"
            metadata = {r["transcript_id"]: r for r in self.rows(role)}
            coords = defaultdict(set)
            reasons = defaultdict(set)
            for row in self.rows("rna_coordinates"):
                if row["location_kind"] == "genomic":
                    coords[row["reference_id"]].add(
                        (
                            row["chrom"],
                            row["start_0"],
                            row["end_exclusive"],
                            row["strand"],
                            row.get("exon_blocks", ""),
                        )
                    )
                elif row.get("reason"):
                    reasons[row["reference_id"]].add(row["reason"])
            generated = []
            for identity, (length, checksum, _) in self.index("transcripts").items():
                row = metadata[identity]
                generated.append(
                    dict(
                        reference_id=identity,
                        rna_name=row.get("rna_name") or row.get("gene_name") or identity,
                        rna_type=row.get("biotype") or row.get("type"),
                        sequence_length=str(length),
                        sequence_sha256=checksum,
                        valid_genomic_occurrences=str(len(coords[identity])),
                        alignment_eligible="True",
                        reason="" if coords[identity] else "; ".join(sorted(reasons[identity])),
                        alternate_reference_ids=row.get("alternate_reference_ids") or "[]",
                    )
                )
            self.save("rna_catalog", self.original_rows("rna_catalog", generated, "reference_id"))
        if pid == "ev" and self.unified and self.manifest["species"] == "human":
            from .reference_ev import gene_index, select_gene

            _, _, index = gene_index(self.sources["gene_annotation"], {})
            generated = []
            with self.sources["features"].open() as stream:
                for row in csv.reader(stream, delimiter="\t"):
                    feature = dict(
                        chrom=row[0],
                        start=int(row[1]),
                        end=int(row[2]),
                        strand=row[6],
                        feature_class=row[5],
                    )
                    hit = select_gene(index, feature)
                    if row[5] in {"rRNA", "snRNA", "snoRNA"} and hit:
                        overlap, gene = hit
                        generated.append(
                            dict(
                                feature_id=row[3],
                                **gene,
                                overlap=str(overlap),
                                assembly=self.manifest["assembly"],
                                annotation_source="Supplied GTF; native class/strand/span-overlap assignment",
                            )
                        )
            for r in generated:
                r["start"], r["end"] = str(r["start"]), str(r["end"])
            self.save(
                "feature_gene_map", self.original_rows("feature_gene_map", generated, "feature_id")
            )

    def bed(self, role="annotation"):
        result = {}
        with self.sources[role].open() as stream:
            for row in csv.reader(stream, delimiter="\t"):
                if len(row) != 12 or row[3] in result:
                    raise ValueError("Cell21 BED12 requires unique annotation IDs")
                result[row[3]] = row
        return result

    @staticmethod
    def bed_fields(row, bed):
        row.update(
            chrom=bed[0],
            start=bed[1],
            end=bed[2],
            strand=bed[5],
            block_sizes=bed[10],
            block_starts=bed[11],
        )

    def cell21(self):
        """Build branch libraries and complete projections from declared RNA occurrences."""
        from .reference_sequences import fasta

        records = fasta(self.sources["rna_fasta"], set(self.index("rna_fasta")))
        identities = {identity: value[1] for identity, value in self.index("rna_fasta").items()}
        by_checksum = {checksum: identity for identity, checksum in identities.items()}
        full = self.destination / "rna_fasta.fa"
        with full.open("w") as stream:
            seen = set()
            for identity, sequence in records.items():
                checksum = identities[identity]
                if checksum not in seen:
                    stream.write(">RNA_" + checksum + "\n" + sequence + "\n")
                    seen.add(checksum)
        catalog = self.rows("reference_catalog")
        groups = defaultdict(list)
        for row in catalog:
            identity = row.pop("fasta_id")
            self.sequence(row, "rna_fasta", identity)
            checksum = identities[identity]
            row["reference_id"] = {"": "RNA_", "repeat": "REP_", "trna": "TRNA_"}[
                row["branch"]
            ] + checksum
            groups[checksum].append(row)
        canonical = {}
        for checksum, rows in groups.items():
            representative = min(
                rows, key=lambda r: (r["source_provider"] != "RNAcentral", r["source_reference_id"])
            )
            canonical[checksum] = representative
            for row in rows:
                row.update(
                    primary_rna_id=representative["source_reference_id"],
                    canonical_rna_name=representative["rna_name"],
                    canonical_rna_type=representative["rna_type"],
                )
        bed = self.bed()
        annotations = self.rows("metadata")
        by_sequence = defaultdict(list)
        for row in annotations:
            identity = row.pop("fasta_id")
            self.sequence(row, "rna_fasta", identity)
            checksum = row["sequence_sha256"]
            representative = canonical[checksum]
            if (row["primary_rna_id"], row["rna_name"], row["rna_type"]) != (
                representative["source_reference_id"],
                representative["rna_name"],
                representative["rna_type"],
            ):
                raise ValueError("RNA metadata and sequence catalog disagree on the representative")
            self.bed_fields(row, bed[row["annotation_record_id"]])
            row.update(
                annotation_coordinate=f"{row['chrom']}:{row['start']}-{row['end']}({row['strand']})",
                genome_compatible="True",
            )
            row.setdefault("source_rna_type", row["rna_type"])
            row.setdefault("databases", "")
            row.setdefault("description", "")
            row.setdefault(
                "source_annotations",
                json.dumps(
                    [
                        dict(
                            source_provider=representative["source_provider"],
                            source_reference_id=representative["source_reference_id"],
                            source="User-supplied BED12 annotation",
                        )
                    ]
                ),
            )
            by_sequence[checksum].append(row)
        for checksum, rows in groups.items():
            for row in rows:
                row["valid_genomic_occurrences"] = str(len(by_sequence[checksum]))
                if not by_sequence[checksum] and not row.get("projection_reason", "").strip():
                    raise ValueError(
                        "RNA without direct genomic coordinates requires a reason: "
                        + row["source_reference_id"]
                    )
        self.save("metadata", annotations)
        self.save("reference_catalog", catalog)
        self.sources["compatible_annotation"] = self.sources["annotation"]
        loci = []
        for branch, prefix in [("repeat", "REP_"), ("trna", "TRNA_")]:
            branchpath = self.destination / (branch + "_fasta.fa")
            with branchpath.open("w") as stream:
                for checksum, rows in sorted(groups.items()):
                    if branch not in {r["branch"] for r in rows}:
                        continue
                    reference_id = prefix + checksum
                    identity = by_checksum[checksum]
                    stream.write(">" + reference_id + "\n" + records[identity] + "\n")
                    base = dict(
                        reference_id=reference_id,
                        branch=branch,
                        primary_rna_id=canonical[checksum]["source_reference_id"],
                        sequence_sha256=checksum,
                        sequence_length=str(len(records[identity])),
                    )
                    if by_sequence[checksum]:
                        for r in by_sequence[checksum]:
                            loci.append(
                                dict(
                                    base,
                                    **{
                                        k: r[k]
                                        for k in [
                                            "chrom",
                                            "start",
                                            "end",
                                            "strand",
                                            "block_sizes",
                                            "block_starts",
                                            "source_annotations",
                                        ]
                                    },
                                    genome_compatible="True",
                                    spliced_length=r["sequence_length"],
                                    projection_eligible="True",
                                    projection_reason="",
                                )
                            )
                    else:
                        loci.append(
                            dict(
                                base,
                                chrom="",
                                start="",
                                end="",
                                strand="",
                                block_sizes="",
                                block_starts="",
                                source_annotations="[]",
                                genome_compatible="False",
                                spliced_length="",
                                projection_eligible="False",
                                projection_reason=rows[0]["projection_reason"],
                            )
                        )
            self.sources[branch + "_fasta"] = branchpath
        self.save("reference_loci", loci)
        self.sources["rna_fasta"] = full
        if "retroviral_metadata" in self.sources:
            rows = self.rows("retroviral_metadata")
            for row in rows:
                self.sequence(row, "retroviral_fasta", row["reference_id"])
                row.update(included="True", location_kind="sequence_reference")
                row.setdefault("family_name_basis", "user_supplied_family_name")
            self.save("retroviral_metadata", rows)


def expand(manifest, sources, destination):
    """Return a complete v3 native manifest and files without building alignment indexes."""
    reject_cell21_paperlike(manifest)
    sources = {r: Path(p) for r, p in sources.items()}
    for item in manifest["files"]:
        path = sources.get(item["role"])
        if path is not None and item.get("sha256") and sha(path) != item["sha256"]:
            raise ValueError("Concise reference source checksum mismatch: " + item["role"])
    expander = Expansion(manifest, sources, destination)
    paths = expander.expand()
    native = {
        k: copy.deepcopy(v)
        for k, v in manifest.items()
        if k not in {"input_schema", "native_version", "files", "annotation_integrity"}
    }
    native.update(contract_version=3, reference_root="reference", files=[])
    for role, path in paths.items():
        fmt = (
            "FASTA"
            if role in {"genome", "transcripts", "mature", "hairpin", "adapter"}
            or role.endswith("_fasta")
            or role in {"projection_repeat", "projection_trna"}
            else "GTF"
            if role in {"gtf", "gene_annotation"}
            else "BED"
            if role in {"features", "annotation", "compatible_annotation"}
            else "CSV"
            if role == "transcript_family"
            else "TSV"
        )
        suffix = {"FASTA": ".fa", "GTF": ".gtf", "BED": ".bed", "CSV": ".csv", "TSV": ".tsv"}[fmt]
        if path.name.endswith(".gz"):
            suffix += ".gz"
        native["files"].append(
            dict(role=role, path=role + suffix, required=True, format=fmt, sha256=sha(path))
        )
    return native, paths


def normalize_archive(path, directory, design=None):
    """Convert a concise ZIP once before binding its native task; retain the original upload."""
    from . import raw_references

    if raw_references.peek(path, design):
        return raw_references.normalize_archive(path, directory, design)
    if not peek(path):
        return str(path), None
    with zipfile.ZipFile(path) as archive:
        manifest = json.loads(archive.read("web-reference.json"))
    if not is_compact(manifest):
        return str(path), None
    inspect(path, design)
    directory = Path(directory)
    archive_hash = sha(path)
    work = directory / "reference-input-conversion"
    work.mkdir(exist_ok=True)
    receipt = work / "complete.json"
    output = work / "native-reference.zip"
    if receipt.exists():
        record = json.loads(receipt.read_text())
        if record["input_sha256"] != archive_hash or record["output_sha256"] != sha(output):
            raise ValueError("Reference input conversion differs from its saved upload")
        return str(output), record
    with tempfile.TemporaryDirectory(dir=work) as folder:
        root = Path(folder)
        with zipfile.ZipFile(path) as archive:
            archive.extractall(root)
        sources = {
            r["role"]: root / manifest["reference_root"] / r["path"]
            for r in manifest["files"]
            if (root / manifest["reference_root"] / r["path"]).is_file()
        }
        native, sources = expand(manifest, sources, root / "expanded")
        with zipfile.ZipFile(
            output.with_suffix(".part"), "w", compression=zipfile.ZIP_STORED, allowZip64=True
        ) as archive:
            archive.writestr("web-reference.json", encoded(native))
            for item in native["files"]:
                archive.write(sources[item["role"]], native["reference_root"] + "/" + item["path"])
        output.with_suffix(".part").replace(output)
    record = dict(
        input_path=str(Path(path).resolve()),
        input_sha256=archive_hash,
        output_sha256=sha(output),
        input_schema=SCHEMA,
        manifest=native,
    )
    receipt.write_bytes(encoded(record))
    return str(output), record


def public_export(manifest, paths):
    from .workflow import ROOT
    from . import raw_references

    if manifest.get("reference_snapshot") == "unified-2026-11-07-v1" and raw_references.enabled():
        from .workflow import PIPELINE

        stage = (
            PIPELINE
            / "test/multi-species-pipeline-unified-version/02-reference-rebuild/main/01-build-reference"
        )
        return raw_references.export(manifest, paths, ROOT / "runtime/raw-database-sources", stage)
    return export(manifest, paths, ROOT / "runtime/concise-references")
