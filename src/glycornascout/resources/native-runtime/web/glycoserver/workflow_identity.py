"""Public workflow identities, independent of the sealed execution catalogue."""

import json
from pathlib import Path
import re


CATALOGUE = (
    Path(__file__).resolve().parents[1] / "quasar-project/src/utils/workflow-public-identities.json"
)
IDENTITIES = json.loads(CATALOGUE.read_text(encoding="utf-8"))
LEGACY_DEMOS = {row["legacy_demo_id"]: pid for pid, row in IDENTITIES.items()}
PUBLIC_PIPELINES = {row["demo_id"]: pid for pid, row in IDENTITIES.items()}


def normalize_reference_manifest(manifest):
    """Translate one public/native workflow identity at the runtime boundary."""
    if not isinstance(manifest, dict):
        raise ValueError("Reference manifest must be a JSON object")
    public_id = manifest.get("workflow_id")
    native_id = manifest.get("pipeline_id")
    if public_id is not None:
        selected = PUBLIC_PIPELINES.get(public_id)
        if selected is None:
            raise ValueError("Reference manifest workflow_id is not registered")
    elif native_id in IDENTITIES:
        selected = native_id
    else:
        raise ValueError("Reference manifest requires a registered workflow identity")
    if native_id is not None:
        declared = native_id if native_id in IDENTITIES else PUBLIC_PIPELINES.get(native_id)
        if declared != selected:
            raise ValueError("Reference manifest workflow identities disagree")
    normalized = dict(manifest)
    normalized.pop("workflow_id", None)
    normalized["pipeline_id"] = selected
    return normalized


def workflow_name(pipeline_id):
    return IDENTITIES[pipeline_id]["label"]


def demo_job_id(pipeline_id):
    return IDENTITIES[pipeline_id]["demo_id"]


def public_catalogue(rows):
    return [
        dict(row, label=workflow_name(row["id"]), demo_job_id=demo_job_id(row["id"]))
        for row in rows
    ]


def default_workflow_name(pipeline_id, value):
    """Update a generated project name, preserving other caller-supplied names."""
    identity = IDENTITIES.get(pipeline_id)
    if identity and (
        not value
        or isinstance(value, str)
        and re.sub(r"[\s\u2010-\u2015]+", "-", value)
        == identity["legacy_demo_id"].removesuffix("-demo")
    ):
        return identity["label"]
    return value


def public_job_configuration(job, configuration):
    """Label example settings without rewriting the saved configuration."""
    pid = job["design"].get("pipeline_id")
    if pid not in IDENTITIES or not configuration:
        return configuration
    public = dict(configuration)
    if isinstance(public.get("design"), dict):
        public["design"] = public_job_design(job, public["design"])
    if job.get("permanent") and public.get("analysis"):
        public["analysis"] = default_workflow_name(pid, public["analysis"])
    return public


def alias_target(store, job_id):
    """Resolve only registered aliases for the twelve published demos."""
    pipeline_id = LEGACY_DEMOS.get(job_id)
    lookup = getattr(store, "get_alias", None)
    if pipeline_id and lookup is not None:
        canonical = demo_job_id(pipeline_id)
        if lookup(job_id) == canonical:
            return canonical
    return job_id


def generation_source_id(job):
    """Validate the original ID of a migrated immutable generation."""
    job_id = job["_id"]
    source_id = job.get("demo_generation_source_id", job_id)
    if source_id != job_id:
        identity = IDENTITIES.get(job["design"].get("pipeline_id"), {})
        if job_id != identity.get("demo_id") or source_id != identity.get("legacy_demo_id"):
            raise ValueError("Invalid migrated demo generation identity")
    return source_id


def public_job_design(job, design):
    """Project names from metadata without changing the bound execution design."""
    pipeline_id = design.get("pipeline_id")
    if pipeline_id not in IDENTITIES:
        return design
    name = workflow_name(pipeline_id)
    public = dict(design, workflow_name=name)
    if job.get("permanent"):
        public.update(
            project_name=default_workflow_name(pipeline_id, design.get("project_name")),
            experiment_name=default_workflow_name(pipeline_id, design.get("experiment_name")),
        )
    return public
