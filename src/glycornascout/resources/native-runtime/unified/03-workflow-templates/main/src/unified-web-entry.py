# Purpose: Bind Web form and upload contracts to explicit unified workflow selections
# Created: 2026-11-08
# Creator: Quasimodo
# Last modified: 2026-11-08
"""Web entry adapter; activation and scientific acceptance remain explicit gates."""

from __future__ import annotations

import copy
import csv
import importlib.util
import json
from pathlib import Path
import re
import stat
import zipfile


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


TASK = module("unified_web_entry_task", Path(__file__).with_name("unified-task-config.py"))
REGISTRY = TASK.REGISTRY
PREPARED = module(
    "unified_web_entry_sources", Path(__file__).with_name("prepared-reference-contract.py")
)


class WebEntry:
    """Resolve new Web inputs without replacing global historical-job settings."""

    def __init__(self, root, registry_directory, native):
        self.base = Path(root).resolve()
        directory = Path(registry_directory).resolve()
        path = directory / "registry.json"
        receipt = REGISTRY.read(directory / "complete.json")
        registry = REGISTRY.read(path)
        rows = registry.get("workflows", [])
        if (
            receipt.get("registry_sha256") != REGISTRY.sha(path)
            or registry.get("reference_snapshot") != REGISTRY.SNAPSHOT
            or registry.get("status")
            != "verified_unified_bindings_pending_complete_production_acceptance"
            or registry.get("production_cutover") is not False
            or registry.get("profiles") != 84
            or len(rows) != 12
            or {r["pipeline_id"] for r in rows} != REGISTRY.WORKFLOWS
            or rows[0]["pipeline_id"] != "cell21"
            or any(set(r["references"]) != REGISTRY.SPECIES for r in rows)
        ):
            raise ValueError("Web entry requires the explicitly verified 12 by 7 unified registry")
        self.entries = {r["pipeline_id"]: copy.deepcopy(r) for r in rows}
        self.registry = registry
        self.native = native
        self.native_specs = copy.deepcopy(native.PARAMETERS)
        self.bindings = copy.deepcopy(native.BINDINGS)
        self.validate_groups = native.validate_groups
        self.hasher = PREPARED.ArtifactHasher()
        self.inputs = {
            str(path): REGISTRY.sha(path),
            str(directory / "complete.json"): REGISTRY.sha(directory / "complete.json"),
        }
        self.binding_inputs = dict(self.inputs)
        inventory_path = self.base / "03-workflow-templates/main/config/workflows.json"
        inventory = self.read_sealed(inventory_path)
        self.defaults = {
            r["pipeline_id"]: copy.deepcopy(r["parameters"]) for r in inventory["workflows"]
        }
        self.specs = copy.deepcopy(self.native_specs)
        for pid, values in self.defaults.items():
            TASK.effective_parameters({}, values, self.specs[pid])
            for name, value in values.items():
                self.specs[pid][name]["default"] = value
                if "help" in self.specs[pid][name]:
                    self.specs[pid][name]["help"]["default_reason"] = (
                        f"The selected unified template uses {value}."
                    )

    def read_sealed(self, path):
        path = Path(path)
        expected = self.registry["inputs"].get(str(path))
        if not expected or REGISTRY.sha(path) != expected:
            raise ValueError("Web entry input differs from its sealed registry: " + str(path))
        self.inputs[str(path)] = expected
        return REGISTRY.read(path)

    def entry(self, pid):
        if pid not in self.entries:
            raise ValueError("Select a registered unified literature workflow")
        return copy.deepcopy(self.entries[pid])

    def method(self, pid):
        # The method inventory preserves the paper's historical database wording;
        # the live source release is carried by the explicit reference contract.
        return self.entry(pid)["method"].replace(
            "RNAcentral 28 projection", "RNAcentral projection"
        )

    def root(self, pid):
        return REGISTRY.local(self.base, self.entry(pid)["delivery_template"]["path"], file=False)

    def settings(self, pid):
        path = self.root(pid) / "main/config/config.json"
        value = self.read_sealed(path)
        expected = {
            sp: str(self.base / r["native_reference"])
            for sp, r in self.entry(pid)["references"].items()
        }
        configured = value.get("references")
        if (
            not isinstance(configured, dict)
            or set(configured) != set(expected)
            or any(not isinstance(item, str) or not item for item in configured.values())
            or value.get("reference_snapshot") != REGISTRY.SNAPSHOT
        ):
            raise ValueError("Unified template settings contain a different reference selection")
        return value

    def selected_rows(self, pid, species, *, roles=False):
        entry = self.entry(pid)
        if not roles and species != entry["example"]["species"]:
            return []
        path = self.root(pid) / "main/config/samples.tsv"
        checksum = REGISTRY.sha(path)
        if checksum != entry["example"]["samples_sha256"]:
            raise ValueError("Web entry samples differ from the frozen complete test selection")
        self.inputs[str(path)] = checksum
        with path.open(encoding="utf-8", newline="") as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    def source_manifest(self, pid, species):
        profile = self.entry(pid)["references"].get(species)
        if profile is None:
            raise ValueError("Prepared references require one of the seven registered species")
        bundle = REGISTRY.local(self.base, profile["source_bundle"], file=False)
        path = bundle / "web-reference.json"
        if REGISTRY.sha(path) != profile["source_manifest_sha256"]:
            raise ValueError("Downloadable source manifest changed from the selected registry")
        value = REGISTRY.read(path)
        if (
            value.get("pipeline_id") != pid
            or value.get("species") != species
            or value.get("reference_snapshot") != REGISTRY.SNAPSHOT
            or value.get("assembly") != profile["assembly"]
            or value.get("reference_revision") != profile["reference_revision"]
        ):
            raise ValueError("Prepared source identity differs from the selected workflow")
        self.inputs[str(path)] = profile["source_manifest_sha256"]
        return value

    def prepared_contract(self, pid, species):
        from glycoserver.reference_contracts import required_roles, optional_roles

        profile = self.entry(pid)["references"][species]
        result = REGISTRY.prepared_sources(
            self.base,
            profile,
            PREPARED.load_bundle,
            required=required_roles(pid, species, REGISTRY.SNAPSHOT, profile["reference_revision"]),
            optional=optional_roles(pid, REGISTRY.SNAPSHOT),
            digest=self.hasher,
        )
        self.inputs.update(result["inputs"])
        return result

    def reference_files(self, pid, species):
        manifest = self.source_manifest(pid, species)
        bundle = REGISTRY.local(
            self.base, self.entry(pid)["references"][species]["source_bundle"], file=False
        )
        return {
            r["role"]: PREPARED.local(bundle, manifest["reference_root"] + "/" + r["path"])
            for r in manifest["files"]
        }

    def reference(self, pid, species, include_downloads=True):
        entry = self.entry(pid)
        if species == "custom":
            return dict(
                pipeline_id=pid,
                species="custom",
                reference="custom",
                assembly="user-uploaded",
                source="custom",
                route=entry["route"],
                files=[],
                path=None,
                manifest_sha256=None,
            )
        manifest = self.source_manifest(pid, species)
        profile = entry["references"][species]
        files = []
        if include_downloads:
            from glycoserver.literature_downloads import describe

            for i, (item, path) in enumerate(
                zip(manifest["files"], self.reference_files(pid, species).values(), strict=True)
            ):
                row = describe(
                    item["role"], path, f"/api/pipelines/{pid}/reference/{species}/asset/{i}"
                )
                row.update(
                    name=item["path"],
                    sha256=item["sha256"],
                    role=item["role"],
                    format=item["format"],
                )
                files.append(row)
            files.extend(
                describe(
                    "",
                    path,
                    f"/api/pipelines/{pid}/examples/{species}/fastq/{i}",
                    "Raw FASTQ",
                    f"{sample} · {mate}",
                    "Complete FASTQ from the validated test sample selection.",
                )
                for i, (sample, mate, path) in enumerate(self.example_files(pid, species))
            )
        return dict(
            pipeline_id=pid,
            species=species,
            assembly=manifest["assembly"],
            route=entry["route"],
            source="literature",
            reference=f"{pid}:{species}",
            reference_snapshot=REGISTRY.SNAPSHOT,
            reference_revision=profile["reference_revision"],
            annotation=self.method(pid),
            manifest_sha256=profile["source_manifest_sha256"],
            files=files,
            path=str(self.base / profile["native_reference"]),
            annotation_integrity=manifest["annotation_integrity"],
        )

    def catalogue(self):
        return [
            dict(
                id=pid,
                label=e["workflow_name"],
                route=e["route"],
                method=self.method(pid),
                species=list(e["references"]),
                example_species=[e["example"]["species"]],
                example_native_complete=e["example"]["native_complete"],
                precomputed_locked_parameters=list(self.defaults[pid]),
                reference_snapshot=REGISTRY.SNAPSHOT,
                custom_species_supported=True,
            )
            for pid, e in self.entries.items()
        ]

    def template(self, pid, species=None, example=False, include_downloads=True):
        entry = self.entry(pid)
        species = species or entry["example"]["species"]
        if example and species != entry["example"]["species"]:
            raise ValueError("Workflow examples retain their frozen test species")
        reference = self.reference(pid, species, include_downloads=False)
        rows = self.selected_rows(pid, species, roles=not example)
        samples = []
        for i, row in enumerate(rows, 1):
            keys = {
                side: [
                    f"s{i}_{mate}_{j + 1}"
                    for j, _ in enumerate(filter(None, row[field].split(";")))
                ]
                for side, mate, field in [
                    ("read1_keys", "r1", "fastq1"),
                    ("read2_keys", "r2", "fastq2"),
                ]
            }
            samples.append(
                dict(
                    sample_id=row["sample"],
                    run_id=row["run"],
                    group_id=row["cohort"],
                    condition=row["condition"],
                    replicate_id=row["replicate"],
                    template_role=row["sample"],
                    file_key=keys["read1_keys"][0],
                    assay=row["assay"],
                    library_structure=row["library_structure"],
                    paired_end=bool(keys["read2_keys"]),
                    slot_id=i,
                    **keys,
                )
            )
        cfg = self.settings(pid)
        return dict(
            project_name=entry["workflow_name"],
            experiment_name=entry["workflow_name"] if example else "",
            pipeline_id=pid,
            species=species,
            reference_source=reference["source"],
            reference=reference["reference"],
            reference_snapshot=None if species == "custom" else REGISTRY.SNAPSHOT,
            reference_revision=None if species == "custom" else reference.get("reference_revision"),
            assembly=reference["assembly"],
            protocol="rt_stop" if pid == "cell21" else "rna_enrichment",
            input_format="fastq",
            adapter=cfg["parameters"].get("adapter", "Template-specific adapters"),
            read_layout="paired_end" if any(s["read2_keys"] for s in samples) else "single_end",
            barcode_length=17 if pid == "cell21" else 0,
            sample_source="literature-validation" if example else None,
            example_mode="quick-demo" if example else None,
            example_start="quantified" if example else "fastq",
            samples=samples,
            comparisons=[],
            analysis_parameters=copy.deepcopy(self.defaults[pid]),
            method=self.method(pid),
        )

    def effective(self, design):
        pid = design["pipeline_id"]
        self.entry(pid)
        return TASK.effective_parameters(
            design.get("analysis_parameters", {}), self.defaults[pid], self.specs[pid]
        )

    def validate(self, design):
        pid = design["pipeline_id"]
        custom = design.get("reference_source") == "custom"
        example = design.get("sample_source") == "literature-validation"
        template_species = "custom" if custom else design.get("species")
        expected = self.template(pid, template_species, include_downloads=False)
        if (
            design.get("protocol") != expected["protocol"]
            or design.get("input_format") != "fastq"
            or design.get("sample_source") not in (None, "literature-validation")
            or not isinstance(design.get("experiment_name"), str)
            or not 1 <= len(design["experiment_name"].strip()) <= 120
        ):
            raise ValueError("Use raw FASTQ and a valid analysis name for the selected workflow")
        if custom:
            if (
                example
                or design.get("reference") != "custom"
                or not isinstance(design.get("assembly"), str)
                or not 1 <= len(design["assembly"]) <= 120
            ):
                raise ValueError(
                    "Uploaded references require user FASTQ and their own manifest assembly"
                )
        elif design.get("reference_source") != "literature" or any(
            design.get(k) != expected[k]
            for k in ("reference", "assembly", "reference_snapshot", "reference_revision")
        ):
            raise ValueError(
                "Use the exact unified reference selection or upload a complete reference bundle"
            )
        roles = {s["template_role"]: s for s in expected["samples"]}
        samples = design.get("samples")
        if not isinstance(samples, list) or not samples:
            raise ValueError("Configure native workflow samples")
        seen, keys = set(), set()
        for sample in samples:
            role = roles.get(sample.get("template_role"))
            if role is None or any(
                sample.get(k) != role[k] for k in ("condition", "assay", "library_structure")
            ):
                raise ValueError("Preserve the selected native assay role and condition")
            for name in ("sample_id", "replicate_id", "group_id"):
                value = sample.get(name)
                if (
                    not isinstance(value, str)
                    or not TASK.SAFE.fullmatch(value)
                    or value in {".", ".."}
                ):
                    raise ValueError("Unsafe native sample identity: " + name)
            if sample["sample_id"].casefold() in seen:
                raise ValueError("Duplicate sample name")
            seen.add(sample["sample_id"].casefold())
            for side in ("read1_keys", "read2_keys"):
                values = sample.get(side)
                if not isinstance(values, list) or bool(values) != bool(role[side]):
                    raise ValueError("FASTQ layout differs from the selected native assay role")
                for value in values:
                    if (
                        not isinstance(value, str)
                        or not re.fullmatch("[A-Za-z0-9_-]{1,60}", value)
                        or value in keys
                    ):
                        raise ValueError("Each technical FASTQ requires a unique file key")
                    keys.add(value)
            if sample.get("file_key") != sample["read1_keys"][0]:
                raise ValueError("Primary FASTQ key differs from the first R1 file")
            if not example:
                sample["run_id"] = sample["sample_id"]
        self.validate_groups(pid, samples)
        design["analysis_parameters"] = self.effective(design)
        if example:
            original = self.template(pid, design["species"], example=True, include_downloads=False)
            if samples != original["samples"]:
                raise ValueError(
                    "Workflow examples retain their complete frozen samples and FASTQ associations"
                )
            mode = design.get("example_mode", "quick-demo")
            if mode not in {"quick-demo", "de-novo"}:
                raise ValueError("Select Quick demo or De novo run")
            if mode == "quick-demo":
                if design["analysis_parameters"] != self.defaults[pid]:
                    raise ValueError("Quick demos require the frozen native parameters")
                REGISTRY.completed_example(self.base, self.entry(pid))
            design.update(
                example_mode=mode, example_start="quantified" if mode == "quick-demo" else "fastq"
            )
        else:
            design.update(example_mode=None, example_start="fastq")
        return design

    def example_paths(self, design):
        self.validate(design)
        if design.get("sample_source") != "literature-validation":
            raise ValueError("Select the frozen workflow example")
        rows = {
            r["sample"]: r for r in self.selected_rows(design["pipeline_id"], design["species"])
        }
        paths = {}
        for sample in design["samples"]:
            for side, field in [("read1_keys", "fastq1"), ("read2_keys", "fastq2")]:
                values = [p for p in rows[sample["template_role"]][field].split(";") if p]
                for key, value in zip(sample[side], values, strict=True):
                    path = Path(value)
                    if not path.is_file() or not path.stat().st_size:
                        raise ValueError("Frozen example FASTQ is missing: " + key)
                    paths[key] = str(path)
        return paths

    def example_files(self, pid, species):
        files = []
        for row in self.selected_rows(pid, species):
            for field, mate in [("fastq1", "R1"), ("fastq2", "R2")]:
                for value in filter(None, row[field].split(";")):
                    path = Path(value)
                    if not path.is_file() or not path.stat().st_size:
                        raise ValueError("Frozen example FASTQ is missing: " + row["sample"])
                    files.append((row["sample"], mate, path))
        return files

    def configuration(self, design, input_files=None):
        self.validate(design)
        pid = design["pipeline_id"]
        binding = self.entry(pid)["delivery_template"]
        _, hashes = REGISTRY.verify_template(
            self.root(pid),
            pid,
            binding["revision"],
            expected_sha256=binding["provenance_sha256"],
            frozen_samples_sha256=binding.get("frozen_samples_sha256"),
            digest=self.hasher,
        )
        for path in [
            Path(__file__),
            Path(TASK.__file__),
            Path(TASK.SOURCES.__file__),
            Path(TASK.__file__).with_name("unified-job-runtime.py"),
            Path(REGISTRY.__file__),
            Path(PREPARED.__file__),
            Path(self.native.__file__),
        ]:
            hashes[str(path)] = REGISTRY.sha(path)
        hashes.update(
            {
                str(Path(TASK.__file__).with_name(name)): REGISTRY.sha(
                    Path(TASK.__file__).with_name(name)
                )
                for name in TASK.RUNTIME_FILES
            }
        )
        if any(self.hasher(Path(path)) != value for path, value in self.binding_inputs.items()):
            raise ValueError("The explicit Web-entry registry changed before task configuration")
        hashes.update(self.binding_inputs)
        digest = TASK.json_sha(hashes)
        custom = design["reference_source"] == "custom"
        if custom:
            metadata = (input_files or {}).get("reference_bundle", {})
            reference_sha = metadata.get("sha256") if isinstance(metadata, dict) else None
        else:
            reference_sha = self.reference(pid, design["species"], include_downloads=False)[
                "manifest_sha256"
            ]
        return dict(
            schema_version="2.0",
            analysis=design["experiment_name"],
            route=self.entry(pid)["route"],
            reference=design["reference"],
            reference_snapshot=design.get("reference_snapshot"),
            reference_revision=design.get("reference_revision"),
            reference_manifest_sha256=reference_sha,
            pipeline_version=digest[:12],
            pipeline_sha256=digest,
            source_sha256=hashes,
            workflow_sha256=REGISTRY.sha(self.root(pid) / "main/Snakefile"),
            analysis_parameters=self.effective(design),
            design=copy.deepcopy(design),
            input_files=input_files or {},
        )

    def make_config(self, directory, design, paths):
        self.validate(design)
        pid, species = design["pipeline_id"], design["species"]
        custom = design["reference_source"] == "custom"
        manifest = self.inspect_bundle(paths["reference_bundle"], design) if custom else None
        contract = None if custom else self.prepared_contract(pid, species)
        return TASK.make_config(
            self.base,
            self.entry(pid),
            directory,
            design,
            paths,
            baseline=self.defaults[pid],
            specs=self.native_specs[pid],
            bindings=self.bindings,
            validate_groups=self.validate_groups,
            prepared_contract=contract,
            local_manifest=manifest,
        )

    def inspect_bundle(self, path, design=None):
        """Validate source-only ZIP shape; never resolve another species or Prepared files."""
        from glycoserver.reference_contracts import required_roles, optional_roles
        from glycoserver.reference_uploads import INDEX_SUFFIXES, MAX_ENTRIES, MAX_EXPANDED

        def safe(name):
            if (
                not isinstance(name, str)
                or not name
                or Path(name).is_absolute()
                or "\\" in name
                or any(v in {"", ".", ".."} for v in name.split("/"))
            ):
                raise ValueError("Reference ZIP paths must stay within their uploaded root")
            return name

        try:
            with zipfile.ZipFile(path) as archive:
                members = archive.infolist()
                if len(members) > MAX_ENTRIES or sum(m.file_size for m in members) > MAX_EXPANDED:
                    raise ValueError("Reference ZIP exceeds expanded size or entry limits")
                names, files = set(), set()
                for member in members:
                    name = safe(member.filename.rstrip("/"))
                    mode = member.external_attr >> 16
                    if (
                        name.casefold() in names
                        or member.flag_bits & 1
                        or stat.S_ISLNK(mode)
                        or stat.S_IFMT(mode) not in (0, stat.S_IFREG, stat.S_IFDIR)
                    ):
                        raise ValueError(
                            "Reference ZIP contains duplicate, encrypted or non-regular entries"
                        )
                    names.add(name.casefold())
                    if not member.is_dir():
                        files.add(name)
                if archive.getinfo("web-reference.json").file_size > 65536:
                    raise ValueError("Uploaded reference manifest is too large")
                manifest = json.loads(archive.read("web-reference.json"))
                from glycoserver.workflow_identity import normalize_reference_manifest

                manifest = normalize_reference_manifest(manifest)
                pid, species = manifest.get("pipeline_id"), manifest.get("species")
                self.entry(pid)
                if (
                    species not in REGISTRY.SPECIES | {"custom"}
                    or manifest.get("contract_version") != 3
                    or not isinstance(manifest.get("assembly"), str)
                    or not 1 <= len(manifest["assembly"]) <= 120
                    or (
                        design
                        and any(
                            manifest.get(k) != design.get(k)
                            for k in ("pipeline_id", "species", "assembly")
                        )
                    )
                ):
                    raise ValueError(
                        "Uploaded reference identity must match the workflow, species and assembly"
                    )
                prefix = safe(manifest.get("reference_root"))
                items = manifest.get("files")
                if not isinstance(items, list) or not items:
                    raise ValueError("Uploaded reference requires source-file roles")
                roles, expected = set(), {"web-reference.json"}
                for item in items:
                    name = safe(item["path"])
                    role = item["role"]
                    if (
                        role in roles
                        or (prefix + "/" + name).casefold() in {x.casefold() for x in expected}
                        or item.get("required") is not True
                        or item.get("format") not in PREPARED.FORMATS
                        or name.lower().endswith(INDEX_SUFFIXES)
                    ):
                        raise ValueError(
                            "Uploaded reference requires unique source roles and no alignment indexes"
                        )
                    roles.add(role)
                    expected.add(prefix + "/" + name)
                required = required_roles(
                    pid,
                    species,
                    manifest.get("reference_snapshot"),
                    manifest.get("reference_revision"),
                )
                optional = optional_roles(pid, manifest.get("reference_snapshot"))
                if files != expected or not set(required) <= roles <= set(required) | set(optional):
                    raise ValueError(
                        "Uploaded reference must contain the complete source-only workflow contract"
                    )
                return manifest
        except (
            zipfile.BadZipFile,
            KeyError,
            TypeError,
            AttributeError,
            UnicodeError,
            json.JSONDecodeError,
        ) as error:
            raise ValueError("Invalid source-reference ZIP: " + str(error)) from error
