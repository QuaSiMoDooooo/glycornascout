"""GlycoRNAScout public Python API."""

from importlib.metadata import PackageNotFoundError, version

from glycornascout.api import GlycoRNAScout
from glycornascout.catalog import WORKFLOWS, Workflow, get_workflow
from glycornascout.config import AnalysisConfig, load_analysis_config
from glycornascout.errors import (
    ConfigurationError,
    DependencyError,
    GlycoRNAScoutError,
    ReferenceError,
    ResultError,
    ToolError,
    WorkflowError,
)

try:
    __version__ = version("glycornascout")
except PackageNotFoundError:
    __version__ = "0.1.0"

__all__ = [
    "WORKFLOWS",
    "AnalysisConfig",
    "ConfigurationError",
    "DependencyError",
    "GlycoRNAScout",
    "GlycoRNAScoutError",
    "ReferenceError",
    "ResultError",
    "ToolError",
    "Workflow",
    "WorkflowError",
    "__version__",
    "get_workflow",
    "load_analysis_config",
]
