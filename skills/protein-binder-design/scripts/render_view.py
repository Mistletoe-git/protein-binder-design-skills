"""Create a hash-checked PyMOL view of a Binder Hotspot Selection report and render it locally."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys

EXPORTER = Path(__file__).resolve().parents[1] / "binder-hotspot-selection" / "scripts" / "make_pymol_view.py"


def checked(command, cwd, env, timeout, log):
    result = subprocess.run(command, cwd=cwd, env=env, timeout=timeout,
                            stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    log.write_bytes(result.stdout)
    if result.returncode:
        raise ValueError(f"Exit {result.returncode}. See {log}.")


def render(report, out, executable, timeout):
    source = report.resolve(strict=True)
    editor = shutil.which(str(executable))
    if editor is None:
        raise ValueError(f"PyMOL Python unavailable: {executable}")
    python = Path(editor).resolve()
    out = out.absolute()
    out.mkdir(parents=True, exist_ok=False)
    view = out / "complex.pml"
    checked([sys.executable, str(EXPORTER), "--report", str(source), "--out", str(view)],
            out, os.environ.copy(), timeout, out / "export.log")
    env = os.environ.copy()
    if os.name == "nt" and (python.parent / "Library" / "bin").is_dir():
        env["PATH"] = os.pathsep.join([str(python.parent / "Library" / "bin"), str(python.parent), env.get("PATH", "")])
        if (python.parent / "share" / "pymol").is_dir():
            env["PYMOL_PATH"] = str(python.parent / "share" / "pymol")
    checked([str(python), "-B", "-m", "pymol", "-cq", str(view)], out, env, timeout, out / "render.log")
    png, session = out / "complex.png", out / "complex.pse"
    raw = png.read_bytes()
    if len(raw) < 33 or raw[:8] != b"\x89PNG\r\n\x1a\n" or raw[12:16] != b"IHDR":
        raise ValueError("The renderer did not produce a PNG image.")
    size = struct.unpack(">II", raw[16:24])
    if min(size) == 0 or session.stat().st_size == 0:
        raise ValueError("The rendered image or session is empty.")
    result = {"schema_version": "1.0", "status": "rendered", "png_pixels": size,
              "report_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
              "sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (view, png, session)}}
    (out / "render.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    parser.add_argument("--pymol-python", default=sys.executable, help="Python interpreter in the PyMOL environment")
    parser.add_argument("--timeout", type=int, default=180, help="Maximum seconds per stage")
    args = parser.parse_args()
    if args.timeout <= 0:
        parser.error("--timeout must be positive")
    try:
        print(json.dumps(render(args.report, args.out, args.pymol_python, args.timeout)))
    except (OSError, ValueError, subprocess.TimeoutExpired) as exc:
        parser.exit(2, f"Render failed: {exc}\n")
