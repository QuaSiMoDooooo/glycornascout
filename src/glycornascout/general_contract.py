"""Public contract projection for the General Pipeline workflow."""

from __future__ import annotations

from typing import TYPE_CHECKING

from glycornascout.catalog import CORE_SPECIES, GENERAL_PIPELINE
from glycornascout.general_runtime import bundled_general_module

if TYPE_CHECKING:
    from glycornascout.contract import WorkflowContract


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
