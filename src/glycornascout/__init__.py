"""GlycoRNAScout public Python API."""

from importlib.metadata import PackageNotFoundError, version

from glycornascout.api import GlycoRNAScout
from glycornascout.autobuild import AutoBuildManager, AutoBuildPlan, SourcePlanItem
from glycornascout.catalog import WORKFLOWS, Workflow, get_workflow
from glycornascout.config import (
    AnalysisConfig,
    AutoBuildOptions,
    MotifConfig,
    ReferenceConfig,
    RuntimeConfig,
    SampleConfig,
    dump_analysis_config,
    load_analysis_config,
)
from glycornascout.engine import AnalysisResult
from glycornascout.errors import (
    ConfigurationError,
    DependencyError,
    GlycoRNAScoutError,
    ReferenceError,
    ResultError,
    ToolError,
    WorkflowError,
)
from glycornascout.prepared_roles import PreparedRoleBuilder
from glycornascout.tools import BlastOptions, BlastTool, MotifTool, SecondaryStructureTool

try:
    __version__ = version("glycornascout")
except PackageNotFoundError:
    __version__ = "0.1.0"

__all__ = [
    "WORKFLOWS",
    "AnalysisConfig",
    "AnalysisResult",
    "AutoBuildManager",
    "AutoBuildOptions",
    "AutoBuildPlan",
    "BlastOptions",
    "BlastTool",
    "ConfigurationError",
    "DependencyError",
    "GlycoRNAScout",
    "GlycoRNAScoutError",
    "MotifConfig",
    "MotifTool",
    "PreparedRoleBuilder",
    "ReferenceConfig",
    "ReferenceError",
    "ResultError",
    "RuntimeConfig",
    "SampleConfig",
    "SecondaryStructureTool",
    "SourcePlanItem",
    "ToolError",
    "Workflow",
    "WorkflowError",
    "__version__",
    "dump_analysis_config",
    "get_workflow",
    "load_analysis_config",
]
