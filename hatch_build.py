"""Hatch build hook for the platform-specific GlycoRNAScout wheel."""

from __future__ import annotations

import platform
import sys
from typing import Any

from hatchling.builders.hooks.plugin.interface import BuildHookInterface


class LinuxX86_64BuildHook(BuildHookInterface[Any]):
    """Declare the wheel non-pure and reject unsupported build hosts."""

    PLUGIN_NAME = "custom"

    def initialize(self, version: str, build_data: dict[str, Any]) -> None:
        del version
        if sys.platform != "linux" or platform.machine().casefold() not in {
            "x86_64",
            "amd64",
        }:
            raise RuntimeError(
                "GlycoRNAScout wheels containing native executables must be built "
                "on Linux x86-64"
            )
        build_data["tag"] = "py3-none-manylinux_2_39_x86_64"
        build_data["pure_python"] = False
