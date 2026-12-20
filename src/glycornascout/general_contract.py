"""Public contract projection for the General Pipeline workflow."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import TYPE_CHECKING

from glycornascout.catalog import CORE_SPECIES, GENERAL_PIPELINE
from glycornascout.general_runtime import bundled_general_module

if TYPE_CHECKING:
    from glycornascout.contract import WorkflowContract


GENERAL_PARAMETER_FIELDS = (
    "label",
    "kind",
    "default",
    "minimum",
    "maximum",
    "exclusive_min",
    "exclusive_max",
    "options",
    "formats",
    "group",
    "legacy",
    "applies_to",
    "visible_when",
    "depends_on",
    "mode_options",
    "mode_defaults",
)

_NOOP_PREPROCESSING: dict[str, object] = {
    "version": 1,
    "cutadapt": {
        "umi": {
            "source": "none",
            "read1_length": 0,
            "read2_length": 0,
            "separator": "_",
        },
        "passes": [],
    },
}


def _mapping(value: object, path: str) -> Mapping[str, object]:
    if not isinstance(value, Mapping):
        raise ValueError(f"{path} must be an object")
    return value


def _sequence(value: object, path: str) -> Sequence[object]:
    if not isinstance(value, Sequence) or isinstance(value, (str, bytes, bytearray)):
        raise ValueError(f"{path} must be an array")
    return value


def _module_value(module: object, name: str) -> object:
    if not hasattr(module, name):
        raise ValueError(f"General contract module has no {name}")
    return getattr(module, name)


def project_general_parameters(
    raw_parameters: Mapping[str, object],
) -> dict[str, dict[str, object]]:
    """Project Web-compatible General parameter metadata."""
    projected: dict[str, dict[str, object]] = {}
    for name, raw in sorted(raw_parameters.items()):
        if not isinstance(raw, Mapping):
            raise ValueError(f"General parameter entry is invalid: {name}")
        projected[str(name)] = {
            field: raw[field] for field in GENERAL_PARAMETER_FIELDS if field in raw
        }
    return projected


def general_result_contract() -> dict[str, object]:
    """Return the reviewed General Pipeline result, unit and missing-value contract."""
    return {
        "schema_version": 1,
        "analysis_levels": ["rna"],
        "candidate_identity": {
            "fields": ["candidate_id", "feature_key", "rna_id"],
            "strategy": (
                "feature_key for one analysis group; group_id:feature_key when "
                "multiple groups are present"
            ),
        },
        "units": {
            "count": "fractional estimated molecules from EM candidate allocation",
            "library_total": "EM estimated total molecules for the sample",
            "rpm": "estimated molecules per million EM estimated total",
            "tpm": "RNA-length-normalized estimated molecules per million",
            "enrichment_statistical_counts": (
                "nearest-even integer rounding of fractional estimated counts"
            ),
        },
        "quantification_modes": {
            "enrichment_comparison": {
                "required_conditions": ["input", "enriched"],
                "fold_change_status_values": [
                    "finite",
                    "unbounded_increase",
                    "unbounded_decrease",
                    "not_comparable",
                    "not_applicable",
                ],
                "statistics": {
                    "test": "Fisher exact test on pooled enriched and input counts",
                    "multiple_testing": "independent BH FDR per comparison",
                    "candidate_filter": (
                        "minimum_rpm_fold plus significance_filter/significance_cutoff"
                    ),
                },
            },
            "abundance_detection": {
                "required_conditions": ["input"],
                "candidate_filter": (
                    "per-library minimum_count, minimum_rpm and minimum_tpm, then "
                    "minimum_replicates"
                ),
                "fisher_fields": "not_applicable",
            },
        },
        "qc_fields": {
            "execution": [
                "execution_version",
                "primary_alignments_only",
                "raw_input_reads",
                "raw_input_fragments",
                "retained_fragments",
                "em_iterations",
                "em_convergence_tolerance",
                "em_last_l1_change",
                "em_conservation_error",
                "em_converged",
            ],
            "umi": [
                "valid_umi_units",
                "missing_umi_units",
                "partial_missing_umi_units",
                "invalid_umi_format_units",
                "conflicting_umi_units",
            ],
            "quantification": [
                "candidate_alignment_units",
                "em_groups",
                "em_grouping_basis",
                "usable_umi_groups",
                "ambiguous_groups",
                "estimated_molecules",
            ],
        },
        "result_files": {
            "candidates": "analysis/result/candidates.tsv",
            "evidence": "analysis/result/evidence.tsv",
            "signals": "analysis/result/signals.tsv",
            "qc": "analysis/result/qc.tsv",
            "summary": "analysis/result/summary.json",
            "comparison_status": "analysis/result/comparison-status.json",
            "candidate_annotations": "analysis/result/candidate-annotations.json",
            "rna_distribution": "analysis/result/rna-distribution.json",
        },
        "missing_value_semantics": {
            "abundance_fisher_fields": "not_applicable",
            "no_umi_usable_group_counter": "empty_or_null",
            "umi_grouping_basis": "umi",
            "without_umi_grouping_basis": ["read", "fragment"],
        },
    }


def general_public_contract(
    pipeline: object,
    preprocessing: object,
) -> dict[str, object]:
    """Project the reviewed public General contract from Web-compatible modules."""
    raw_parameters = _mapping(
        _module_value(pipeline, "PARAMETERS"),
        "General PARAMETERS",
    )
    analysis_levels = [
        str(item)
        for item in _sequence(
            _module_value(pipeline, "ANALYSIS_LEVELS"),
            "General ANALYSIS_LEVELS",
        )
    ]
    quantification_modes = [
        str(item)
        for item in _sequence(
            _module_value(pipeline, "QUANTIFICATION_MODES"),
            "General QUANTIFICATION_MODES",
        )
    ]
    read_layouts = [
        str(item)
        for item in _sequence(
            _module_value(pipeline, "READ_LAYOUTS"),
            "General READ_LAYOUTS",
        )
    ]
    conditions = [
        str(item)
        for item in _sequence(
            _module_value(pipeline, "CONDITIONS"),
            "General CONDITIONS",
        )
    ]
    species = [
        str(item)
        for item in _sequence(
            _module_value(pipeline, "SPECIES"),
            "General SPECIES",
        )
    ]
    if tuple(species) != CORE_SPECIES:
        raise ValueError("General species contract differs from the package core species")
    role_rows = _sequence(
        _module_value(pipeline, "REFERENCE_ROLES"),
        "General REFERENCE_ROLES",
    )
    roles: list[dict[str, str]] = []
    for index, raw_role in enumerate(role_rows):
        if not isinstance(raw_role, Sequence) or isinstance(raw_role, str) or len(raw_role) != 2:
            raise ValueError(f"General REFERENCE_ROLES[{index}] is invalid")
        roles.append({"role": str(raw_role[0]), "label": str(raw_role[1])})
    defaults = _module_value(pipeline, "defaults")
    if not callable(defaults):
        raise ValueError("General defaults must be callable")
    parameter_defaults = {
        mode: dict(
            _mapping(
                defaults(
                    {
                        "analysis_level": "rna",
                        "quantification_mode": mode,
                    }
                ),
                f"General defaults[{mode}]",
            )
        )
        for mode in quantification_modes
    }
    validate_preprocessing = _module_value(preprocessing, "validate_preprocessing")
    if not callable(validate_preprocessing):
        raise ValueError("General preprocessing validator must be callable")
    noop = dict(
        _mapping(
            validate_preprocessing(_NOOP_PREPROCESSING, False),
            "General no-op preprocessing",
        )
    )
    rpal_defaults = _module_value(preprocessing, "preprocessing_defaults")
    if not callable(rpal_defaults):
        raise ValueError("General rPAL-compatible defaults must be callable")
    rpal = dict(
        _mapping(
            validate_preprocessing(rpal_defaults(False), False),
            "General rPAL-compatible preprocessing",
        )
    )
    schema = _module_value(preprocessing, "schema")
    if not callable(schema):
        raise ValueError("General preprocessing schema must be callable")
    legacy_versions = [
        str(_module_value(pipeline, "CUTADAPT_EM_LEGACY_EXECUTION_VERSION")),
        str(_module_value(pipeline, "LEGACY_PRIMARY_EXECUTION_VERSION")),
    ]
    return {
        "public_id": GENERAL_PIPELINE,
        "internal_pipeline_id": "general",
        "web_label": "Unified General Pipeline",
        "route": "rna",
        "analysis_levels": analysis_levels,
        "quantification_modes": quantification_modes,
        "read_layouts": read_layouts,
        "conditions": conditions,
        "execution_version": {
            "current": str(_module_value(pipeline, "CURRENT_EXECUTION_VERSION")),
            "legacy_saved_result_only": legacy_versions,
            "new_task_legacy_versions_allowed": False,
        },
        "preprocessing": {
            "version": int(str(_module_value(preprocessing, "VERSION"))),
            "default_preset": "none",
            "presets": {
                "none": noop,
                "rpal-compatible": rpal,
            },
            "single_end_schema": schema(False),
            "paired_end_schema": schema(True),
            "umi_sources": [
                str(item)
                for item in _sequence(
                    _module_value(preprocessing, "UMI_SOURCES"),
                    "General UMI_SOURCES",
                )
            ],
            "pair_filters": [
                str(item)
                for item in _sequence(
                    _module_value(preprocessing, "PAIR_FILTERS"),
                    "General PAIR_FILTERS",
                )
            ],
            "max_passes": int(str(_module_value(preprocessing, "MAX_PASSES"))),
            "max_adapters_per_pass": int(
                str(_module_value(preprocessing, "MAX_ADAPTERS_PER_PASS"))
            ),
        },
        "parameters": project_general_parameters(raw_parameters),
        "parameter_defaults": parameter_defaults,
        "reference": {
            "contract": str(_module_value(pipeline, "REFERENCE")),
            "source": str(_module_value(pipeline, "REFERENCE_SOURCE")),
            "snapshot": str(_module_value(pipeline, "RPAL_SNAPSHOT")),
            "revision": str(_module_value(pipeline, "RPAL_REVISION")),
            "species": species,
            "roles": roles,
            "selection_modes": ["prepared", "custom", "auto-build"],
        },
        "result_contract": general_result_contract(),
    }


def general_workflow_contract() -> WorkflowContract:
    """Build the public General workflow contract from the bundled scientific source."""
    from glycornascout.contract import ParameterHelp, ParameterSpec, WorkflowContract

    pipeline = bundled_general_module("general_pipeline")
    raw_parameters = pipeline.PARAMETERS
    if not isinstance(raw_parameters, dict):
        raise ValueError("Bundled General parameter contract is unavailable")
    kind_map = {"integer": "integer", "number": "number", "choice": "choice"}
    parameters: dict[str, ParameterSpec] = {}
    defaults: dict[str, int | float | str] = {}
    for name, raw in raw_parameters.items():
        if not isinstance(raw, dict):
            raise ValueError(f"Bundled General parameter entry is invalid: {name}")
        kind = kind_map.get(str(raw.get("kind")))
        if kind is None:
            raise ValueError(f"Bundled General parameter kind is invalid: {name}")
        help_payload = raw.get("help")
        if isinstance(help_payload, dict):
            help_value = ParameterHelp.model_validate(help_payload)
        else:
            help_value = ParameterHelp()
        payload = {key: value for key, value in raw.items() if key not in {"help", "kind"}}
        payload["kind"] = kind
        payload["help"] = help_value
        parameter = ParameterSpec.model_validate(payload)
        parameters[str(name)] = parameter
        if raw.get("legacy") is not True:
            defaults[str(name)] = parameter.default
    return WorkflowContract(
        name=GENERAL_PIPELINE,
        route="rna",
        example_species="mouse",
        species=list(CORE_SPECIES),
        sample_roles=[],
        parameter_defaults=defaults,
        parameters=parameters,
    )
