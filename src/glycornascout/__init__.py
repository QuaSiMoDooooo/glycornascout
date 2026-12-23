"""GlycoRNAScout public Python API."""

from importlib.metadata import PackageNotFoundError, version

from glycornascout.api import GlycoRNAScout
from glycornascout.autobuild import AutoBuildManager, AutoBuildPlan, SourcePlanItem
from glycornascout.catalog import WORKFLOWS, Workflow, get_workflow
from glycornascout.config import (
    AnalysisConfig,
    AutoBuildOptions,
    ExportConfig,
    IdentifyConfig,
    MotifConfig,
    ReferenceBuildConfig,
    ReferenceConfig,
    RuntimeConfig,
    SampleConfig,
    ToolConfig,
    dump_analysis_config,
    load_analysis_config,
)
from glycornascout.distribution import UnsupportedPlatformError
from glycornascout.engine import AnalysisResult
from glycornascout.errors import (
    ConfigurationError,
    DependencyError,
    GlycoRNAScoutError,
    MissingReferenceRolesError,
    ReferenceAssemblyConflictError,
    ReferenceError,
    ReferenceProviderUnavailableError,
    ResultError,
    SpeciesResolutionError,
    ToolError,
    WorkflowError,
)
from glycornascout.motif_library import prepare_motif_library
from glycornascout.prepared_roles import PreparedRoleBuilder
from glycornascout.task_plan import OperationPlan, TaskPlan
from glycornascout.tools import BlastOptions, BlastTool, MotifTool, SecondaryStructureTool

try:
    __version__ = version("glycornascout")
except PackageNotFoundError:
    __version__ = "0.1.1"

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
    "ExportConfig",
    "GlycoRNAScout",
    "GlycoRNAScoutError",
    "IdentifyConfig",
    "MissingReferenceRolesError",
    "MotifConfig",
    "MotifTool",
    "OperationPlan",
    "PreparedRoleBuilder",
    "ReferenceAssemblyConflictError",
    "ReferenceBuildConfig",
    "ReferenceConfig",
    "ReferenceError",
    "ReferenceProviderUnavailableError",
    "ResultError",
    "RuntimeConfig",
    "SampleConfig",
    "SecondaryStructureTool",
    "SourcePlanItem",
    "SpeciesResolutionError",
    "TaskPlan",
    "ToolConfig",
    "ToolError",
    "UnsupportedPlatformError",
    "Workflow",
    "WorkflowError",
    "__version__",
    "dump_analysis_config",
    "get_workflow",
    "load_analysis_config",
    "prepare_motif_library",
]
