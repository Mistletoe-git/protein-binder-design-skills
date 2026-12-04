#!/usr/bin/env python3
"""Export a PyMOL inspection script; do not claim that a view was rendered.

The report and selected_model.cif must come from inspect_structure.py. Residue
identifiers are data, never fragments of a PyMOL selection expression.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _hotspot(record: dict) -> dict:
    if not isinstance(record, dict):
        raise ValueError("Each selected_hotspots entry must be an object.")
    for key in ("chain", "icode", "resname"):
        if not isinstance(record.get(key), str):
            raise ValueError(f"A hotspot needs a string {key} field.")
        if "\x00" in record[key]:
            raise ValueError(f"A hotspot {key} cannot contain a null character.")
    number = record.get("resseq")
    if isinstance(number, bool) or not isinstance(number, int):
        raise ValueError("A hotspot resseq must be an integer author residue number.")
    result = {key: record[key] for key in ("chain", "resseq", "icode", "resname")}
    result["chain"] = result["chain"].strip()
    result["icode"] = result["icode"].strip()
    result["resname"] = result["resname"].strip()
    if not result["resname"]:
        raise ValueError("A hotspot resname cannot be empty.")
    return result


def _residue_key(record: dict) -> tuple[str, int, str, str]:
    return record["chain"], record["resseq"], record["icode"], record["resname"]


def _validate_model(model_path: Path, hotspots: list[dict]) -> None:
    try:
        from Bio.PDB import MMCIFParser
    except ImportError as exc:
        raise ValueError("Biopython is required to verify the selected mmCIF model.") from exc
    try:
        structure = MMCIFParser(QUIET=True, auth_chains=True, auth_residues=True).get_structure(
            "bp_check", str(model_path)
        )
        models = list(structure.get_models())
    except Exception as exc:
        raise ValueError(f"Cannot parse selected mmCIF model: {exc}") from exc
    if len(models) != 1:
        raise ValueError("The selected model must contain exactly one coordinate model.")
    if not any(True for _ in models[0].get_atoms()):
        raise ValueError("The selected model contains no atoms.")
    available: set[tuple[str, int, str, str]] = set()
    for chain in models[0]:
        for residue in chain:
            available.add((str(chain.id).strip(), int(residue.id[1]),
                           str(residue.id[2]).strip(), residue.resname.strip()))
    missing = [_residue_key(item) for item in hotspots if _residue_key(item) not in available]
    if missing:
        raise ValueError(f"Hotspot residue(s) absent from selected_model.cif: {missing!r}")


def build_pml(report_path: Path, output_path: Path, neighborhood_angstrom: float | None = None) -> tuple[str, dict]:
    """Use the report's neighborhood radius when omitted, or 10 A if absent.

    An explicitly supplied zero disables neighborhood highlighting.
    """
    report_path = report_path.expanduser().resolve()
    if output_path.expanduser().is_symlink():
        raise ValueError("Choose a new view name instead of an existing symbolic link.")
    output_path = output_path.expanduser().resolve()
    if not report_path.is_file():
        raise ValueError(f"Report not found: {report_path}")
    report = json.loads(report_path.read_text(encoding="utf-8"))
    if not isinstance(report, dict):
        raise ValueError("The structure report must be a JSON object.")
    if neighborhood_angstrom is None:
        parameters = report.get("parameters", {})
        if not isinstance(parameters, dict):
            raise ValueError("Report parameters must be an object when provided.")
        neighborhood_angstrom = parameters.get("neighborhood_radius_A", 10.0)
    if (isinstance(neighborhood_angstrom, bool)
            or not isinstance(neighborhood_angstrom, (int, float))
            or not math.isfinite(neighborhood_angstrom)
            or neighborhood_angstrom < 0.0):
        raise ValueError("Neighborhood distance must be finite and nonnegative.")
    neighborhood_angstrom = float(neighborhood_angstrom)
    outputs = report.get("output_files")
    if not isinstance(outputs, dict) or not isinstance(outputs.get("selected_model"), str):
        raise ValueError("Report must contain output_files.selected_model.")
    model_path = Path(outputs["selected_model"]).expanduser()
    if not model_path.is_absolute():
        model_path = report_path.parent / model_path
    model_path = model_path.resolve()
    if not model_path.is_file():
        raise ValueError(f"Selected model not found: {model_path}")
    if model_path.suffix.lower() not in {".cif", ".mmcif"}:
        raise ValueError("output_files.selected_model must identify an mmCIF file.")
    model_hash = _sha256(model_path)
    output_hashes = report.get("output_sha256", {})
    if not isinstance(output_hashes, dict):
        raise ValueError("output_sha256 must be an object when provided.")
    expected_hash = output_hashes.get("selected_model")
    if expected_hash is not None and expected_hash != model_hash:
        raise ValueError("Selected model SHA256 differs from the inspection report; rerun the inspection.")
    records = report.get("selected_hotspots", [])
    if not isinstance(records, list):
        raise ValueError("selected_hotspots must be a list.")
    hotspots = [_hotspot(record) for record in records]
    if len({_residue_key(record) for record in hotspots}) != len(hotspots):
        raise ValueError("selected_hotspots contains duplicate residue identifiers.")
    _validate_model(model_path, hotspots)
    session_path = output_path.with_suffix(".pse")
    png_path = output_path.with_suffix(".png")
    if output_path in {report_path, model_path} or session_path in {report_path, model_path}:
        raise ValueError("Output filenames must not overwrite the input report or model.")
    for path in (output_path, session_path, png_path):
        if path.exists() or path.is_symlink():
            raise ValueError(f"Output already exists: {path}. Choose a new view name.")
    config = {
        "model_path": str(model_path),
        "model_sha256": model_hash,
        "report_path": str(report_path),
        "hotspots": hotspots,
        "neighborhood_angstrom": neighborhood_angstrom,
        "session_path": str(session_path),
        "png_path": str(png_path),
    }
    # ensure_ascii + repr keeps newlines, quotes and command-like identifiers
    # inside a Python string. No user-controlled text enters selection syntax.
    payload = repr(json.dumps(config, ensure_ascii=True, separators=(",", ":")))
    body = r'''import hashlib
import json
from pathlib import Path
from pymol import cmd

bp_config = json.loads(__PAYLOAD__)
bp_model = Path(bp_config["model_path"])
if not bp_model.is_file():
    raise RuntimeError("Selected model is missing; regenerate the view at its new local location.")
if hashlib.sha256(bp_model.read_bytes()).hexdigest() != bp_config["model_sha256"]:
    raise RuntimeError("Selected model changed after export; rerun the structure inspection and exporter.")
if cmd.get_names("objects"):
    raise RuntimeError("Run this inspection script in an empty PyMOL session to keep the saved session self-contained.")
for bp_output in (bp_config["session_path"], bp_config["png_path"]):
    bp_destination = Path(bp_output)
    if bp_destination.exists() or bp_destination.is_symlink():
        raise RuntimeError("Render output already exists: " + str(bp_destination))

# Official PyMOL setting: retain author chain/residue IDs and insertion codes.
cmd.set("cif_use_auth", 1)
cmd.load(str(bp_model), "bp_target", format="cif", state=1)
bp_atoms = cmd.get_model("bp_target", state=1).atom
if not bp_atoms:
    raise RuntimeError("PyMOL loaded no atoms from the selected model.")

bp_lookup = {}
bp_chain_atoms = {}
for bp_atom in bp_atoms:
    bp_key = (str(bp_atom.chain).strip(), str(bp_atom.resi).strip(), str(bp_atom.resn).strip())
    bp_lookup.setdefault(bp_key, []).append(int(bp_atom.index))
    bp_chain_atoms.setdefault(str(bp_atom.chain).strip(), []).append(int(bp_atom.index))
bp_hotspot_indices = []
for bp_record in bp_config["hotspots"]:
    bp_key = (bp_record["chain"], str(bp_record["resseq"]) + bp_record["icode"], bp_record["resname"])
    if bp_key not in bp_lookup:
        raise RuntimeError("PyMOL author-residue mapping could not resolve hotspot: " + repr(bp_key))
    bp_hotspot_indices.extend(bp_lookup[bp_key])

cmd.hide("everything", "bp_target")
cmd.show("cartoon", "bp_target and polymer.protein")
cmd.show("lines", "bp_target and not polymer.protein")
cmd.show("sticks", "bp_target and hetatm")
cmd.show("nonbonded", "bp_target and hetatm")
cmd.show("spheres", "bp_target and inorganic")
cmd.set("sphere_scale", 0.3, "bp_target and inorganic")
bp_palette = [(0.68, 0.72, 0.76), (0.50, 0.56, 0.60), (0.79, 0.78, 0.74), (0.61, 0.66, 0.65)]
for bp_number, bp_indices in enumerate(bp_chain_atoms.values()):
    bp_selection = "bp_chain_" + str(bp_number)
    bp_color = "bp_neutral_" + str(bp_number)
    cmd.select_list(bp_selection, "bp_target", bp_indices, state=1, mode="index")
    cmd.set_color(bp_color, bp_palette[bp_number % len(bp_palette)])
    cmd.color(bp_color, bp_selection)
    cmd.disable(bp_selection)
if bp_hotspot_indices:
    cmd.select_list("bp_hotspots", "bp_target", sorted(set(bp_hotspot_indices)), state=1, mode="index")
    if bp_config["neighborhood_angstrom"] > 0:
        bp_distance = float(bp_config["neighborhood_angstrom"])
        cmd.select("bp_neighbors", "(byres (bp_target within %.3f of bp_hotspots)) and not bp_hotspots" % bp_distance)
        cmd.show("sticks", "bp_neighbors")
        cmd.color("yellow", "bp_neighbors")
        cmd.disable("bp_neighbors")
    cmd.show("sticks", "bp_hotspots")
    cmd.color("red", "bp_hotspots")
    cmd.disable("bp_hotspots")
cmd.bg_color("white")
cmd.set("ray_opaque_background", 1)
cmd.set("antialias", 2)
cmd.orient("bp_target")
cmd.zoom("bp_target", buffer=5)
cmd.save(bp_config["session_path"])
cmd.png(bp_config["png_path"], width=1600, height=1200, dpi=150, ray=1, quiet=1)
for bp_output in (bp_config["session_path"], bp_config["png_path"]):
    if not Path(bp_output).is_file() or Path(bp_output).stat().st_size == 0:
        raise RuntimeError("PyMOL did not create the expected nonempty output: " + bp_output)
print(json.dumps({"status": "rendered", "session": bp_config["session_path"], "png": bp_config["png_path"], "interpretation": "Geometry inspection only; no binding or affinity prediction."}))
'''.replace("__PAYLOAD__", payload)
    compile(body, str(output_path), "exec")
    pml = ("# Binder Hotspot Selection coordinate annotation.\n"
           "# Supplied residue selections are red. Distance neighbors are yellow.\n"
           "# Existing hetero atoms remain visible. No structure atoms are removed here.\n"
           "# Open this file in an empty PyMOL session to save .pse and .png.\n"
           "python\n" + body + "python end\n")
    return pml, config


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", required=True, type=Path, help="structure_report.json from inspect_structure.py")
    parser.add_argument("--out", required=True, type=Path, help="Output PyMOL .pml script")
    parser.add_argument("--neighborhood-angstrom", type=float, default=None,
                        help="Visual distance neighborhood; 0 disables it. If omitted, use the report's neighborhood_radius_A, or 10.0 if absent.")
    args = parser.parse_args(argv)
    try:
        if args.out.suffix.lower() != ".pml":
            raise ValueError("--out must end in .pml.")
        pml, config = build_pml(args.report, args.out, args.neighborhood_angstrom)
        output_path = args.out.expanduser().resolve()
        output_path.parent.mkdir(parents=True, exist_ok=True)
        with output_path.open("x", encoding="utf-8") as stream:
            stream.write(pml)
        print(json.dumps({
            "status": "pml_generated", "pml": str(output_path),
            "selected_model": config["model_path"],
            "selected_model_sha256": config["model_sha256"],
            "hotspot_count": len(config["hotspots"]),
            "render_status": "not_run",
            "expected_session": config["session_path"], "expected_png": config["png_path"],
            "note": "Run the generated script in your local PyMOL; rendering has not been tested by this command.",
        }, ensure_ascii=False, indent=2))
        return 0
    except (OSError, ValueError) as exc:
        print(json.dumps({"status": "error", "error": str(exc)}, ensure_ascii=False), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
