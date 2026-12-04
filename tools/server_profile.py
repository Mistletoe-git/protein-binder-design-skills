"""Read a deployment inventory for a server where scientific tools are already installed."""
import argparse
from importlib import metadata
from importlib.machinery import PathFinder
import json
import os
from pathlib import Path, PurePosixPath, PureWindowsPath
import re
import sys


COMMANDS = {
    "opendde": "opendde", "rfdiffusion3": "rfd3", "rfd4-proteina": "rfd4-generate",
    "bindcraft2": "bindcraft", "boltz": "boltz", "chai": "chai-lab", "foldseek": "foldseek",
}


def _unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON key {key!r}")
        result[key] = value
    return result


def _absolute(value, field):
    if not isinstance(value, str) or not value.strip() or "\x00" in value:
        raise ValueError(f"{field} must be an absolute filesystem path")
    if not (PurePosixPath(value).is_absolute() or PureWindowsPath(value).is_absolute()):
        raise ValueError(f"{field} must be an absolute filesystem path")
    return value


def load_profile(path):
    """Validate a deployment profile without accessing its server paths."""
    profile = json.loads(Path(path).read_text(encoding="utf-8-sig"), object_pairs_hook=_unique_keys)
    if not isinstance(profile, dict) or not isinstance(profile.get("tools"), dict):
        raise ValueError("Expected a JSON object with a tools object")
    for name, tool in profile["tools"].items():
        if not re.fullmatch(r"[a-z0-9][a-z0-9_-]*", name):
            raise ValueError(f"Invalid tool identifier {name!r}")
        if not isinstance(tool, dict):
            raise ValueError(f"{name} must have a configuration object")
        argv = tool.get("argv")
        if not isinstance(argv, list) or not argv or any(
            not isinstance(token, str) or "\x00" in token for token in argv
        ):
            raise ValueError(f"{name}.argv must be a nonempty array of command tokens")
        _absolute(argv[0], f"{name}.argv[0]")
        _absolute(tool.get("cwd"), f"{name}.cwd")
        env = tool.setdefault("env", {})
        if not isinstance(env, dict) or any(
            not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", key)
            or not isinstance(value, str) or "\x00" in value for key, value in env.items()
        ):
            raise ValueError(f"{name}.env must map environment variable names to string values")
        files = tool.get("files", {})
        if not isinstance(files, dict) or any(not label.strip() for label in files):
            raise ValueError(f"{name}.files must map nonempty labels to absolute file paths")
        for label, value in files.items():
            _absolute(value, f"{name}.files.{label}")
        for key in ("revision", "notes"):
            if key in tool and not isinstance(tool[key], str):
                raise ValueError(f"{name}.{key} must be a string")
    return profile


def _check_path(value, kind):
    # UNC paths can contact a remote machine when stat() is called.
    if value.startswith(("//", "\\\\")):
        return "network-path-unchecked"
    path = Path(value)
    if not path.is_absolute():
        return "other-platform-unchecked"
    if kind == "executable":
        return "found" if path.is_file() and os.access(path, os.X_OK) else "missing-or-not-executable"
    if kind == "file":
        return "found" if path.is_file() else "missing-or-not-file"
    return "found" if path.is_dir() else "missing-or-not-directory"


def describe(profile, check_local=False):
    rows = []
    for name, tool in sorted(profile["tools"].items()):
        row = {"tool": name, "status": "declared", "executable": tool["argv"][0],
               "cwd": tool["cwd"], "env_keys": sorted(tool["env"])}
        if "revision" in tool:
            row["revision"] = tool["revision"]
        if tool.get("files"):
            row["files"] = tool["files"]
        if check_local:
            row["executable_check"] = _check_path(tool["argv"][0], "executable")
            row["cwd_check"] = _check_path(tool["cwd"], "directory")
            row["file_checks"] = {key: _check_path(path, "file") for key, path in tool.get("files", {}).items()}
        rows.append(row)
    return rows


def _esm_runtime():
    """Inspect import locations without importing esm, Torch or any model code."""
    paths = [str(Path(p or ".").absolute()) for p in sys.path
             if not str(p).startswith(("//", "\\\\"))]
    dist = next(iter(metadata.distributions(name="esm", path=paths)), None)
    info = {"distribution_version": dist.version if dist else None,
            "esm_package": None, "esmfold2_module": None}
    spec = PathFinder.find_spec("esm", paths)
    if spec:
        info["esm_package"] = spec.origin or "namespace package"
        for name in ("esm.models", "esm.models.esmfold2"):
            if not spec or not spec.submodule_search_locations:
                return info
            spec = PathFinder.find_spec(name, spec.submodule_search_locations)
        if spec:
            info["esmfold2_module"] = spec.origin or "namespace package"
    return info


def discover(bin_dirs=None):
    """Check named commands in supplied directories (default PATH) and esm in this Python."""
    if bin_dirs is None:
        bin_dirs = [Path(p) for p in os.get_exec_path() if p and Path(p).is_absolute()]
    directories = [Path(p).absolute() for p in bin_dirs if not str(p).startswith(("//", "\\\\"))]
    suffixes = [""] if os.name != "nt" else ["", *os.getenv("PATHEXT", ".EXE;.BAT;.CMD").split(";")]
    working = str(Path.cwd())
    profile = {"notes": "Command names and Python module paths were inspected on this host. "
               "The working directory defaults to the discovery directory. Confirm each model's runtime, "
               "weights, data and GPU allocation before preparing a job.",
               "tools": {}}
    for name, command in COMMANDS.items():
        possible = (d / (command + suffix) for d in directories for suffix in suffixes)
        path = next((p for p in possible if p.is_file() and os.access(p, os.X_OK)), None)
        if path:
            profile["tools"][name] = {"argv": [str(path)], "cwd": working, "env": {},
                                      "notes": f"Located {command} by filename and executable access. "
                                               "Backend identity and version require verification."}
    runtime = _esm_runtime()
    profile["discovery"] = {"esm": runtime, "checkpoint_status": "unverified", "gpu_status": "unverified"}
    if runtime["esmfold2_module"]:
        tool = {"argv": [sys.executable], "cwd": working, "env": {},
                "notes": "Resolved esm.models.esmfold2 in this interpreter. Model import and inference are untested."}
        if runtime["distribution_version"]:
            tool["revision"] = runtime["distribution_version"]
        profile["tools"]["esmfold2"] = tool
    for name, key in (("esmfold2", "ESMFOLD2_MODEL_DIR"), ("opendde", "OPENDDE_ROOT_DIR")):
        value = os.environ.get(key)
        if name in profile["tools"] and value and Path(value).is_absolute():
            profile["tools"][name]["env"][key] = value
    return profile


def discover_cli(arguments):
    parser = argparse.ArgumentParser(prog=f"{Path(__file__).name} discover",
                                     description="Identify local scientific tool entry points on this host.")
    parser.add_argument("--bin-dir", action="append", type=Path,
                        help="Search this directory for named executables. Repeat for multiple directories. Default: PATH.")
    parser.add_argument("--out", type=Path, help="Write an editable profile to a new file. Default: stdout.")
    args = parser.parse_args(arguments)
    try:
        data = json.dumps(discover(args.bin_dir), indent=2) + "\n"
        if args.out:
            with args.out.open("x", encoding="utf-8") as stream:
                stream.write(data)
            print(args.out)
        else:
            print(data, end="")
    except (OSError, ValueError) as error:
        parser.exit(2, f"Discovery failed: {error}\n")
    return 0


def main():
    if sys.argv[1:2] == ["discover"]:
        return discover_cli(sys.argv[2:])
    parser = argparse.ArgumentParser(description=__doc__,
                                     epilog="Use 'discover --help' to build a profile on the current server.")
    parser.add_argument("profile", type=Path, help="Deployment inventory JSON")
    parser.add_argument("--check-local", action="store_true",
                        help="On the deployment host, check the executable, working directory and any named files")
    parser.add_argument("--json", action="store_true", help="Print a machine-readable summary")
    args = parser.parse_args()
    try:
        rows = describe(load_profile(args.profile), args.check_local)
    except (OSError, ValueError) as error:
        parser.exit(2, f"Invalid deployment profile: {error}\n")
    if args.json:
        print(json.dumps(rows, indent=2))
    elif not rows:
        print("No tools declared.")
    else:
        for row in rows:
            print(f"{row['tool']} (declared)  {row['executable']}  cwd={row['cwd']}")
            if args.check_local:
                print(f"  executable={row['executable_check']}  directory={row['cwd_check']}")
            for key, path in row.get("files", {}).items():
                status = f" [{row['file_checks'][key]}]" if args.check_local else ""
                print(f"  {key}={path}{status}")
    return int(args.check_local and any(
        row["executable_check"] != "found" or row["cwd_check"] != "found"
        or any(status != "found" for status in row["file_checks"].values()) for row in rows
    ))


if __name__ == "__main__":
    raise SystemExit(main())
