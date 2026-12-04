"""Scientific invariants and numbering/selection regressions for the inspector."""
import importlib.util
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
from Bio.PDB import MMCIFIO, MMCIFParser, PDBIO
from Bio.PDB.Atom import Atom, DisorderedAtom
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue, DisorderedResidue
from Bio.PDB.Structure import Structure

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "inspect_structure.py"
spec = importlib.util.spec_from_file_location("inspect_structure", SCRIPT)
inspector = importlib.util.module_from_spec(spec)
spec.loader.exec_module(inspector)


def atom(name, xyz, element=None, alt=" ", occ=1.0, serial=1):
    return Atom(name, np.array(xyz, dtype=float), 90.0, occ, alt, name.rjust(4),
                serial, element=element or name[0])


def residue(number, name="ALA", insertion=" ", x=0.0):
    r = Residue((" ", number, insertion), name, "")
    for i, (a, dx) in enumerate((("N", 0), ("CA", 1.0), ("C", 2.0), ("O", 2.5))):
        r.add(atom(a, [x + dx, 0, 0], serial=i + 1))
    return r


def structure(chains, second_model=False):
    s = Structure("synthetic")
    m = Model(0, serial_num=1)
    s.add(m)
    for name, residues in chains.items():
        c = Chain(name)
        for r in residues:
            c.add(r)
        m.add(c)
    if second_model:
        m2 = m.copy()
        m2.id, m2.serial_num = 1, 2
        for a in m2.get_atoms():
            a.coord += [100, 0, 0]
        s.add(m2)
    return s


class InspectorTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def save(self, s, suffix=".pdb"):
        path = self.root / ("fixture" + suffix)
        io = MMCIFIO() if suffix == ".cif" else PDBIO()
        io.set_structure(s)
        io.save(str(path))
        return path

    def run_inspect(self, path, **kwargs):
        return inspector.run_inspection(path, self.root / "out", ["A"], **kwargs)

    def test_blank_author_chain_cli_to_pymol_export(self):
        path = self.save(structure({" ": [residue(1)]}))
        hotspots = self.root / "hotspots.json"
        hotspots.write_text(json.dumps([{"chain": " ", "resseq": 1, "icode": ""}]))
        out = self.root / "blank_out"
        subprocess.run([sys.executable, str(SCRIPT), str(path), "--target-chains", "",
                        "--hotspots", str(hotspots), "--outdir", str(out)],
                       check=True, capture_output=True, text=True)
        report = json.loads((out / "structure_report.json").read_text())
        model = MMCIFParser(QUIET=True).get_structure("roundtrip", out / "selected_model.cif")
        self.assertEqual(report["selected_hotspots"][0]["chain"], " ")
        self.assertEqual(next(iter(model[0])).id, " ")
        pml = self.root / "blank_view.pml"
        subprocess.run([sys.executable, str(SCRIPT.with_name("make_pymol_view.py")),
                        "--report", str(out / "structure_report.json"), "--out", str(pml)],
                       check=True, capture_output=True, text=True)
        self.assertTrue(pml.is_file())

    def test_output_aliases_cannot_modify_source(self):
        path = self.save(structure({"A": [residue(1)]}))
        before = path.read_bytes()
        for number, name in enumerate(("selected_model.cif", "residue_mapping.csv",
                                       "hotspot_neighborhood.csv", "structure_report.json")):
            for kind in ("symlink", "hardlink"):
                with self.subTest(name=name, kind=kind):
                    out = self.root / (kind + str(number))
                    out.mkdir()
                    link = out / name
                    if kind == "symlink":
                        link.symlink_to(path)
                    else:
                        os.link(path, link)
                    with self.assertRaisesRegex(ValueError, "aliases the source"):
                        inspector.run_inspection(path, out, ["A"])
                    self.assertEqual(path.read_bytes(), before)

    def test_existing_output_links_are_replaced_without_following(self):
        path = self.save(structure({"A": [residue(1)]}))
        other = self.root / "unrelated.txt"
        other.write_text("unrelated original content")
        out = self.root / "out"
        out.mkdir()
        (out / "selected_model.cif").symlink_to(other)
        os.link(other, out / "residue_mapping.csv")
        report = self.run_inspect(path)
        self.assertEqual(other.read_text(), "unrelated original content")
        self.assertFalse((out / "selected_model.cif").is_symlink())
        self.assertFalse((out / "residue_mapping.csv").samefile(other))
        self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), report["source"]["sha256"])

    def test_insertions_neighborhood_models_and_cli(self):
        path = self.save(structure({"A": [residue(12), residue(12, insertion="A", x=3.3)],
                                    "B": [residue(1, x=6.6)]}, second_model=True))
        hotspot = {"chain": "A", "resseq": 12, "icode": "A", "resname": "ALA"}
        report = self.run_inspect(path, hotspots=[hotspot], radius=4)
        self.assertEqual(report["source"]["model_count"], 2)
        self.assertEqual(report["selected_hotspots"][0]["icode"], "A")
        self.assertTrue(any("2 models" in w for w in report["warnings"]))
        output = MMCIFParser(QUIET=True).get_structure("out", self.root / "out" / "selected_model.cif")
        self.assertEqual(len(output), 1)
        self.assertIn((" ", 12, "A"), output[0]["A"])
        import csv
        with (self.root / "out" / "hotspot_neighborhood.csv").open() as f:
            neighbors = list(csv.DictReader(f))
        self.assertTrue(any(r["chain"] == "B" for r in neighbors))
        check = subprocess.run([sys.executable, str(SCRIPT), str(path), "--outdir", str(self.root / "cli"),
                                "--target-chains", "A", "--model-index", "1"], capture_output=True, text=True)
        self.assertEqual(check.returncode, 0, check.stderr)
        self.assertTrue(json.loads(check.stdout)["report"].endswith("structure_report.json"))

    def test_coherent_altloc_does_not_mix_highest_atom_choices(self):
        r = residue(1)
        for name, occupancy_a, occupancy_b in [("CB", .9, .1), ("CG", .2, .8)]:
            d = DisorderedAtom(name)
            d.disordered_add(atom(name, [3, 0, 0], alt="A", occ=occupancy_a))
            d.disordered_add(atom(name, [30, 0, 0], alt="B", occ=occupancy_b))
            r.add(d)
        path = self.save(structure({"A": [r]}))
        report = self.run_inspect(path)
        self.assertEqual(report["transformations"]["altloc_resolutions"][0]["chosen_label"], "A")
        output = MMCIFParser(QUIET=True).get_structure("o", self.root / "out" / "selected_model.cif")
        self.assertEqual(float(output[0]["A"][1]["CG"].coord[0]), 3.0)

    def test_mmCIF_author_and_label_ids_retained_separately(self):
        path = self.save(structure({"LongChain": [residue(88, insertion="B")]}), ".cif")
        report = inspector.run_inspection(path, self.root / "out", ["LongChain"])
        row = report["residues"][0]
        self.assertEqual((row["chain"], row["resseq"], row["icode"]), ("LongChain", 88, "B"))
        self.assertEqual(row["label_asym_id"], "A")
        self.assertEqual(row["label_seq_id"], "1")
        for key, filename in report["output_files"].items():
            self.assertEqual(report["output_sha256"][key], hashlib.sha256((self.root / "out" / filename).read_bytes()).hexdigest())

    def test_sequon_requires_observed_peptide_connectivity(self):
        path = self.save(structure({"A": [residue(1, "ASN", x=0), residue(2, "ALA", x=3.3),
                                         residue(3, "SER", x=6.6), residue(4, "ASN", x=40),
                                         residue(5, "ALA", x=70), residue(6, "THR", x=100)]}))
        report = self.run_inspect(path)
        self.assertEqual(len(report["chains"][0]["potential_N_glycosylation_sequons"]), 1)
        self.assertEqual(report["chains"][0]["potential_N_glycosylation_sequons"][0]["sequence"], "NAS")

    def test_bad_hotspots_models_and_radius_fail(self):
        path = self.save(structure({"A": [residue(1)]}))
        for hotspot in [{"chain": "A", "resseq": 1, "icode": "", "resname": "GLY"},
                        {"chain": "A", "resseq": 99, "icode": ""},
                        {"chain": "A", "resseq": 1.0, "icode": ""},
                        {"chain": "A", "resseq": 1}]:
            with self.assertRaises(ValueError):
                self.run_inspect(path, hotspots=[hotspot])
        for kwargs in [{"model_index": -1}, {"model_index": 2}, {"radius": float("nan")}, {"radius": 0}]:
            with self.assertRaises(ValueError):
                self.run_inspect(path, **kwargs)
        with self.assertRaises(ValueError):
            self.run_inspect(path, hotspots={})

    def test_export_preserves_evaluated_coordinate_precision(self):
        s = structure({"A": [residue(1)]})
        s[0]["A"][1]["CA"].coord[0] = 1.12345678
        path = self.root / "precision.cif"
        inspector._save_model(s, path)
        self.run_inspect(path)
        original = MMCIFParser(QUIET=True).get_structure("i", path)
        output = MMCIFParser(QUIET=True).get_structure("o", self.root / "out" / "selected_model.cif")
        np.testing.assert_array_equal(original[0]["A"][1]["CA"].coord, output[0]["A"][1]["CA"].coord)

    def test_sasa_analytic_single_sphere_and_context(self):
        r = Residue((" ", 1, " "), "ALA", "")
        r.add(atom("CA", [0, 0, 0], element="C"))
        path = self.save(structure({"A": [r]}))
        report = self.run_inspect(path, sasa=True)
        expected = 4 * math.pi * (1.7 + 1.4) ** 2
        self.assertAlmostEqual(report["residues"][0]["sasa_provided_context_A2"], expected, places=8)
        self.assertAlmostEqual(report["residues"][0]["sasa_isolation_minus_context_A2"], 0, places=8)
        other = r.copy()
        other["CA"].coord = np.array([3, 0, 0], dtype=float)
        path = self.save(structure({"A": [r.copy()], "B": [other]}))
        report = self.run_inspect(path, sasa=True)
        self.assertGreater(report["residues"][0]["sasa_isolation_minus_context_A2"], 0)

    def test_water_hydrogen_removed_unknown_radius_rejected(self):
        r = residue(1)
        r.add(atom("H", [0, 1, 0], "H"))
        w = Residue(("W", 2, " "), "HOH", "")
        w.add(atom("O", [5, 5, 5], "O"))
        path = self.save(structure({"A": [r, w]}))
        report = self.run_inspect(path)
        self.assertEqual(report["transformations"]["water_residues_removed"], 1)
        self.assertEqual(report["transformations"]["hydrogen_atoms_removed"], 1)
        r2 = Residue(("H_COB", 3, " "), "COB", "")
        r2.add(atom("CO", [10, 10, 10], "CO"))
        path = self.save(structure({"A": [residue(1), r2]}))
        with self.assertRaisesRegex(ValueError, "explicit supported radius"):
            self.run_inspect(path, sasa=True)

    def test_alternative_residue_identity_is_explicit_error(self):
        dr = DisorderedResidue((" ", 1, " "))
        for name, alt in [("ALA", "A"), ("GLY", "B")]:
            r = Residue((" ", 1, " "), name, "")
            r.add(atom("CA", [0, 0, 0], alt=alt, occ=.5))
            dr.disordered_add(r)
        path = self.save(structure({"A": [dr]}))
        with self.assertRaisesRegex(ValueError, "Alternative residue identities"):
            self.run_inspect(path)


if __name__ == "__main__":
    unittest.main()
