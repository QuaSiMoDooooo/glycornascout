"""Exception hierarchy for GlycoRNAScout."""


class GlycoRNAScoutError(Exception):
    """Base exception for all package errors."""


class ConfigurationError(GlycoRNAScoutError):
    """Raised when an analysis or auto-build configuration is invalid."""


class DependencyError(GlycoRNAScoutError):
    """Raised when the native runtime or an external executable is unavailable."""


class ReferenceError(GlycoRNAScoutError):
    """Raised when a reference bundle cannot be resolved or verified."""


class SpeciesResolutionError(ReferenceError):
    """Raised when a reference provider cannot resolve the requested species."""


class MissingReferenceRolesError(ReferenceError):
    """Raised when a provider or prepared bundle lacks a required source role."""


class ReferenceProviderUnavailableError(ReferenceError):
    """Raised when an upstream reference provider cannot be reached or trusted."""


class ReferenceAssemblyConflictError(ReferenceError):
    """Raised when the requested and selected reference assemblies disagree."""


class WorkflowError(GlycoRNAScoutError):
    """Raised when a native workflow cannot be configured or executed."""


class TemplateCompatibilityError(WorkflowError):
    """The selected native template does not provide the expected adapter contract."""


class ResultError(GlycoRNAScoutError):
    """Raised when a result directory or selected result record is invalid."""


class ToolError(GlycoRNAScoutError):
    """Raised when BLAST, secondary-structure or motif analysis fails."""
