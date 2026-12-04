"""Exercise export and availability checks without pretending to render PyMOL."""

from __future__ import annotations

import ast
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from Bio.PDB import Atom, Chain, MMCIFIO, Model, Residue, Structure
import pytest


ROOT = Path(__file__).resolve().parents[1]
EXPORTER = ROOT / "scripts" / "make_pymol_view.py"
DOCTOR = ROOT / "scripts" / "doctor.py"


def make_report(tmp_path: Path, chain_id: str = "A") -> Path:
    structure = Structure.Structure("synthetic")
    model = Model.Model(0)
    structure.add(model)
    chain = Chain.Chain(chain_id)
    model.add(chain)
    for offset, (number, insertion, name) in enumerate([(-7, "A", "ALA"), (-7, "B", "GLY")]):
        residue = Residue.Residue((" ", number, insertion), name, "")
        chain.add(residue)
        residue.add(Atom.Atom("CA", np.array([offset * 3.5, 0.0, 0.0]), 10.0,
                             1.0, " ", " CA ", offset + 1, element="C"))
    hetero = Residue.Residue(("H_ZN", 1, " "), "ZN", "")
    chain.add(hetero)
    hetero.add(Atom.Atom("ZN", np.array([2.0, 2.0, 0.0]), 10.0,
                         1.0, " ", " ZN ", 3, element="ZN"))
    model_path = tmp_path / "selected_model.cif"
    writer = MMCIFIO()
    writer.set_structure(structure)
    writer.save(str(model_path))
    report_path = tmp_path / "structure_report.json"
    report_path.write_text(json.dumps({
        "schema_version": "0.1.0",
        "source": {"path": str(model_path), "sha256": hashlib.sha256(model_path.read_bytes()).hexdigest()},
        "output_files": {"selected_model": model_path.name},
        "output_sha256": {"selected_model": hashlib.sha256(model_path.read_bytes()).hexdigest()},
        "selected_hotspots": [{"chain": chain_id, "resseq": -7, "icode": "A", "resname": "ALA"}],
    }), encoding="utf-8")
    return report_path


def python_body(path: Path) -> str:
    text = path.read_text(encoding="utf-8")
    return text.split("\npython\n", 1)[1].rsplit("python end\n", 1)[0]


def read_payload(body: str) -> dict:
    tree = ast.parse(body)
    assignment = next(node for node in tree.body if isinstance(node, ast.Assign)
                      and any(isinstance(target, ast.Name) and target.id == "bp_config" for target in node.targets))
    return json.loads(ast.literal_eval(assignment.value.args[0]))


def run_export(report: Path, output: Path, *extra: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(EXPORTER), "--report", str(report),
                           "--out", str(output), *extra], text=True, capture_output=True,
                          cwd=str(ROOT), check=False)


def test_valid_auth_ids_insertions_and_relative_model_path(tmp_path):
    report = make_report(tmp_path)
    output = tmp_path / "view.pml"
    result = run_export(report, output)
    assert result.returncode == 0, result.stderr
    summary = json.loads(result.stdout)
    assert summary["render_status"] == "not_run"
    assert summary["hotspot_count"] == 1
    assert not output.with_suffix(".png").exists()
    assert not output.with_suffix(".pse").exists()
    body = python_body(output)
    compile(body, str(output), "exec")
    payload = read_payload(body)
    assert payload["hotspots"] == [{"chain": "A", "resseq": -7, "icode": "A", "resname": "ALA"}]
    assert payload["model_path"] == str(tmp_path / "selected_model.cif")
    assert payload["neighborhood_angstrom"] == 10.0
    assert 'cmd.set("cif_use_auth", 1)' in body
    assert 'mode="index"' in body
    assert 'cmd.show("sticks", "bp_target and hetatm")' in body
    assert "cmd.remove(" not in body and "cmd.delete(" not in body


@pytest.mark.parametrize("radius, extra, expected", [
    (7.5, (), 7.5), (150.0, (), 150.0), (7.5, ("--neighborhood-angstrom", "0"), 0.0),
])
def test_neighborhood_radius_inherits_report_unless_explicitly_overridden(tmp_path, radius, extra, expected):
    report = make_report(tmp_path)
    data = json.loads(report.read_text())
    data["parameters"] = {"neighborhood_radius_A": radius}
    report.write_text(json.dumps(data), encoding="utf-8")
    output = tmp_path / "view.pml"
    result = run_export(report, output, *extra)
    assert result.returncode == 0, result.stderr
    assert read_payload(python_body(output))["neighborhood_angstrom"] == expected


def test_command_like_identifiers_and_quoted_paths_remain_data(tmp_path):
    chain_id = "A); delete all; #"
    report = make_report(tmp_path, chain_id=chain_id)
    output = tmp_path / "view'; invalid command.pml"
    result = run_export(report, output)
    assert result.returncode == 0, result.stderr
    body = python_body(output)
    compile(body, str(output), "exec")
    assert read_payload(body)["hotspots"][0]["chain"] == chain_id
    # No report identifier is copied into a PyMOL selection expression.
    tree = ast.parse(body)
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr in {"select", "select_list"}:
            assert chain_id not in ast.unparse(node)
    assert not output.with_suffix(".png").exists()


def test_missing_model_is_a_clear_error_without_output(tmp_path):
    report = make_report(tmp_path)
    (tmp_path / "selected_model.cif").unlink()
    output = tmp_path / "view.pml"
    result = run_export(report, output)
    assert result.returncode == 2
    assert "Selected model not found" in json.loads(result.stderr)["error"]
    assert not output.exists()


def test_missing_hotspot_is_rejected_instead_of_silently_showing_empty_selection(tmp_path):
    report = make_report(tmp_path)
    data = json.loads(report.read_text())
    data["selected_hotspots"][0]["icode"] = "Z"
    report.write_text(json.dumps(data), encoding="utf-8")
    output = tmp_path / "view.pml"
    result = run_export(report, output)
    assert result.returncode == 2
    assert "Hotspot residue(s) absent" in json.loads(result.stderr)["error"]
    assert not output.exists()


def test_stale_model_hash_is_rejected_before_export(tmp_path):
    report = make_report(tmp_path)
    model = tmp_path / "selected_model.cif"
    model.write_text(model.read_text() + "# model changed\n", encoding="utf-8")
    output = tmp_path / "view.pml"
    result = run_export(report, output)
    assert result.returncode == 2
    assert "SHA256 differs" in json.loads(result.stderr)["error"]
    assert not output.exists()


def test_inspector_cli_output_exports_without_schema_adaptation(tmp_path):
    seed_report = make_report(tmp_path)
    original = json.loads(seed_report.read_text())
    hotspots = tmp_path / "hotspots.json"
    hotspots.write_text(json.dumps(original["selected_hotspots"]), encoding="utf-8")
    run_dir = tmp_path / "inspected"
    inspect = subprocess.run([
        sys.executable, str(ROOT / "scripts" / "inspect_structure.py"),
        str(tmp_path / "selected_model.cif"), "--outdir", str(run_dir),
        "--target-chains", "A", "--hotspots", str(hotspots),
    ], capture_output=True, text=True, check=False)
    assert inspect.returncode == 0, inspect.stderr
    inspected_report = run_dir / "structure_report.json"
    output = run_dir / "view.pml"
    exported = run_export(inspected_report, output)
    assert exported.returncode == 0, exported.stderr
    payload = read_payload(python_body(output))
    report = json.loads(inspected_report.read_text())
    assert payload["model_sha256"] == report["output_sha256"]["selected_model"]
    assert payload["hotspots"] == original["selected_hotspots"]
    assert json.loads(exported.stdout)["render_status"] == "not_run"


@pytest.mark.parametrize("distance", ["nan", "-1", "inf"])
def test_invalid_neighborhood_distance_is_rejected(tmp_path, distance):
    report = make_report(tmp_path)
    output = tmp_path / "view.pml"
    result = run_export(report, output, "--neighborhood-angstrom", distance)
    assert result.returncode == 2
    assert not output.exists()


def test_doctor_missing_optional_pymol_is_availability_only(tmp_path):
    missing = str(tmp_path / "not-installed-pymol")
    result = subprocess.run([sys.executable, str(DOCTOR), "--pymol-executable", missing],
                            capture_output=True, text=True, check=False)
    assert result.returncode == 0
    data = json.loads(result.stdout)
    assert data["python"]["version"]
    assert data["packages"]["Bio"]["available"]
    assert data["packages"]["numpy"]["available"]
    assert data["executables"]["pymol"] == {"requested": missing, "available": False, "path": None}
    assert data["render_status"] == "not_tested"
    assert data["check"] == "local_availability_only"
