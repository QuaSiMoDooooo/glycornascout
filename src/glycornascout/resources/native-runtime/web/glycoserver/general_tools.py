# Purpose: Resolve General Pipeline executables from explicit configuration or the active project environment
# Created: 2026-12-18
# Creator: Quasimodo
# Last modified: 2026-12-18
"""Resolve General Pipeline tools without user-specific installation paths."""
from __future__ import annotations

import os
from pathlib import Path
import re
import shutil
import subprocess
import sys


OVERRIDES = {
    'bowtie2': ('GLYCO_BOWTIE2',),
    'bowtie2-build': ('GLYCO_BOWTIE2_BUILD',),
    'cutadapt': ('GLYCO_CUTADAPT',),
}


def _executable(candidate, label):
    if candidate is None or str(candidate).strip() == '':
        return None
    path = Path(candidate).expanduser()
    if not path.is_absolute():
        selected = shutil.which(str(path))
        path = Path(selected) if selected else path
    path = path.resolve()
    if not path.is_file() or not os.access(path, os.X_OK):
        raise FileNotFoundError(f'{label} override is not an executable file: {candidate}')
    return path


def resolve(name, *, explicit=None):
    """Return an executable path for one General Pipeline tool.

    Explicit arguments and documented environment overrides take precedence.
    The active project Python environment is checked before PATH so a web
    worker does not silently move to a different installation.
    """
    if name not in OVERRIDES:
        raise ValueError(f'Unknown General Pipeline tool: {name}')
    if explicit is not None:
        selected = _executable(explicit, name)
        if selected is not None:
            return selected
    for variable in OVERRIDES[name]:
        if variable in os.environ:
            selected = _executable(os.environ[variable], name)
            if selected is not None:
                return selected
    conda_prefix = os.environ.get('GLYCO_CONDA_PREFIX')
    if conda_prefix:
        selected = _executable(Path(conda_prefix) / 'bin' / name, name)
        if selected is not None:
            return selected
    if name == 'bowtie2-build' and os.environ.get('GLYCO_BOWTIE2'):
        parent = Path(os.environ['GLYCO_BOWTIE2']).expanduser().resolve().parent
        selected = _executable(parent / name, name)
        if selected is not None:
            return selected
    environment_bin = Path(sys.prefix) / 'bin' / name
    selected = _executable(environment_bin, name)
    if selected is not None:
        return selected
    found = shutil.which(name)
    selected = _executable(found, name)
    if selected is not None:
        return selected
    raise FileNotFoundError(
        f'{name} is unavailable in the active project environment; '
        f'set one of {", ".join(OVERRIDES[name])} to an executable file'
    )


def version(name):
    """Return a concise tool version string for task provenance."""
    try:
        output = subprocess.check_output(
            [str(resolve(name)), '--version'], text=True, stderr=subprocess.STDOUT, timeout=20
        )
    except (OSError, subprocess.SubprocessError):
        return 'unavailable'
    match = re.search(r'\bversion\s+([0-9]+(?:\.[0-9]+)+)', output, re.IGNORECASE)
    if match:
        return f'{name} version {match.group(1)}'
    match = re.search(r'(?m)^\s*([0-9]+(?:\.[0-9]+)+)\s*$', output)
    if match:
        return match.group(1)
    lines = [
        line.strip() for line in output.splitlines()
        if line.strip() and not line.lstrip().startswith(('[WARNING]', 'WARNING'))
    ]
    return lines[0] if lines else 'unavailable'


def bindings():
    """Return the resolved executable paths and versions used by a task."""
    result = {}
    for name in OVERRIDES:
        path = resolve(name)
        result[name] = dict(path=str(path), version=version(name))
    return result
