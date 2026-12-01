"""Stable access to candidate records and RNA sequences in a result directory."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

import yaml

from glycornascout.errors import ResultError
from glycornascout.runtime import RuntimePaths, activated_runtime


class ResultRepository:
    """Read candidates, annotations and exact RNA sequences without changing results."""

    def __init__(
        self,
        result_directory: str | Path,
        *,
        runtime: RuntimePaths | None = None,
    ) -> None:
        self.root = Path(result_directory).expanduser().resolve()
        self.runtime = runtime
        self.result_dir = self.root / "analysis/result"
        self.candidates_path = self.result_dir / "candidates.tsv"
        self.annotations_path = self.result_dir / "candidate-annotations.json"
        if not self.candidates_path.is_file():
            raise ResultError(f"Candidates table does not exist: {self.candidates_path}")

    @classmethod
    def from_job(cls, runtime_jobs: str | Path, job_id: str) -> ResultRepository:
        """Resolve a Web runtime job directory."""
        return cls(Path(runtime_jobs) / job_id)

    def candidates(self) -> list[dict[str, str]]:
        """Read the candidate table as a list of dictionaries."""
        try:
            with self.candidates_path.open(encoding="utf-8", newline="") as stream:
                return list(csv.DictReader(stream, delimiter="\t"))
        except (OSError, UnicodeError, csv.Error) as error:
            raise ResultError(f"Could not read candidates table: {error}") from error

    def annotations(self) -> dict[str, Any]:
        """Read candidate annotations when the workflow produced them."""
        if not self.annotations_path.is_file():
            return {}
        try:
            payload = json.loads(self.annotations_path.read_text(encoding="utf-8"))
        except (OSError, UnicodeError, json.JSONDecodeError) as error:
            raise ResultError(f"Could not read candidate annotations: {error}") from error
        candidates = payload.get("candidates") if isinstance(payload, dict) else None
        return candidates if isinstance(candidates, dict) else {}

    def design(self) -> dict[str, Any]:
        """Return the saved Web design from a task directory."""
        path = self.root / "config.yaml"
        if not path.is_file():
            raise ResultError(f"Saved task configuration does not exist: {path}")
        try:
            payload = yaml.safe_load(path.read_text(encoding="utf-8"))
        except (OSError, UnicodeError, yaml.YAMLError) as error:
            raise ResultError(f"Could not read saved task design: {error}") from error
        design = payload.get("web_design") if isinstance(payload, dict) else None
        if not isinstance(design, dict):
            raise ResultError("Saved task configuration has no web_design object")
        return design

    def find(
        self,
        *,
        rna_id: str | None = None,
        rna_name: str | None = None,
    ) -> dict[str, str]:
        """Find one candidate by public RNA ID/name or native candidate ID."""
        if not rna_id and not rna_name:
            raise ResultError("Provide rna_id or rna_name")
        wanted_id = rna_id.casefold() if rna_id else ""
        wanted_name = rna_name.casefold() if rna_name else ""
        matches: list[dict[str, str]] = []
        for row in self.candidates():
            ids = {
                row.get("candidate_id", ""),
                row.get("rna_id", ""),
                row.get("reference_id", ""),
            }
            names = {
                row.get("rna_name", ""),
                row.get("description", ""),
                row.get("gene_name", ""),
            }
            if wanted_id and wanted_id not in {value.casefold() for value in ids if value}:
                continue
            if wanted_name and wanted_name not in {value.casefold() for value in names if value}:
                continue
            matches.append(row)
        if not matches:
            selector = rna_id or rna_name
            raise ResultError(f"No candidate matched {selector!r}")
        identities = {
            row.get("rna_id") or row.get("candidate_id") or row.get("description") or ""
            for row in matches
        }
        if len(identities) > 1:
            raise ResultError(
                f"Selector matched {len(matches)} candidates; use a full rna_id or rna_name"
            )
        return matches[0]

    def annotation(self, row: dict[str, str]) -> dict[str, Any]:
        """Return the matching annotation record for a candidate row."""
        annotations = self.annotations()
        for key in (row.get("rna_id"), row.get("candidate_id")):
            if key and key in annotations:
                value = annotations[key]
                return value if isinstance(value, dict) else {}
        return {}

    def sequence(self, row: dict[str, str]) -> tuple[str, str]:
        """Return an exact candidate sequence and a public FASTA identifier."""
        sequence = row.get("sequence", "").strip().upper().replace("U", "T")
        if sequence:
            identifier = row.get("rna_id") or row.get("candidate_id") or "candidate"
            return sequence, identifier
        if self.runtime is not None and (self.root / "config.yaml").is_file():
            try:
                with activated_runtime(self.runtime):
                    from glycoserver.literature_results import sequence_for

                    resolved, _source = sequence_for(self.root, self.design(), row)
            except Exception as error:
                raise ResultError(f"Could not resolve the saved RNA sequence: {error}") from error
            if resolved:
                identifier = row.get("rna_id") or row.get("candidate_id") or "candidate"
                return resolved.upper().replace("U", "T"), identifier
        annotation = self.annotation(row)
        reference_id = next(iter(annotation.get("reference_ids", [])), "")
        raise ResultError(
            "This result row does not store an extractable sequence in candidates.tsv. "
            "Provide the native runtime and a task-bound reference to extract it"
            + (f" for {reference_id}." if reference_id else ".")
        )

    def fasta(
        self,
        *,
        rna_id: str | None = None,
        rna_name: str | None = None,
    ) -> str:
        """Return one selected result sequence in FASTA format."""
        row = self.find(rna_id=rna_id, rna_name=rna_name)
        sequence, identifier = self.sequence(row)
        return f">{identifier}\n{sequence}\n"
