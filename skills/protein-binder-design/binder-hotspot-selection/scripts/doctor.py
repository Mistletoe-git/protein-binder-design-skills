#!/usr/bin/env python3
"""Report local dependency availability without installing or launching tools."""

from __future__ import annotations

import argparse
import importlib.metadata
import importlib.util
import json
import platform
import shutil
import sys


def package_status(module: str, distributions: tuple[str, ...]) -> dict:
    try:
        available = importlib.util.find_spec(module) is not None
    except (ImportError, ModuleNotFoundError, ValueError):
        available = False
    version = None
    distribution = None
    for name in distributions:
        try:
            version = importlib.metadata.version(name)
            distribution = name
            break
        except importlib.metadata.PackageNotFoundError:
            continue
    return {"module": module, "available": available,
            "distribution": distribution, "version": version}


def environment_report(pymol_executable: str | None = None) -> dict:
    packages = {
        "Bio": package_status("Bio", ("biopython",)),
        "numpy": package_status("numpy", ("numpy",)),
        "pymol": package_status("pymol", ("pymol-open-source", "pymol", "pymol-bundle")),
    }
    requested_pymol = pymol_executable or "pymol"
    pymol_path = shutil.which(requested_pymol)
    conda_path = shutil.which("conda")
    return {
        "schema_version": "0.1.0",
        "check": "local_availability_only",
        "python": {"version": platform.python_version(), "executable": sys.executable},
        "packages": packages,
        "executables": {
            "pymol": {"requested": requested_pymol, "available": pymol_path is not None, "path": pymol_path},
            "conda": {"available": conda_path is not None, "path": conda_path},
        },
        "structure_dependencies_available": packages["Bio"]["available"] and packages["numpy"]["available"],
        "render_status": "not_tested",
        "note": "Availability is not a runtime, graphics, hardware, or compatibility test. No tools were launched or installed.",
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pymol-executable", help="Optional local executable path or command name to locate")
    args = parser.parse_args(argv)
    print(json.dumps(environment_report(args.pymol_executable), ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
