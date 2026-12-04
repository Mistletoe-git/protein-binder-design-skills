"""Behavior checks for the independent coordinate-identity inventory."""
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SKILL = Path(__file__).resolve().parents[1] / "skills" / "protein-binder-design"
sys.path.insert(0, str(SKILL / "scripts"))
import structure_review as review

PDB = SKILL / "examples" / "numbering.pdb"
CIF = SKILL / "examples" / "numbering.cif"


class StructureReviewTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="review with spaces ")
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.out = self.root / "output"

    def test_identity_includes_insertions_blank_chain_and_alternate_locations(self):
        result = review.inspect(PDB, self.out, model=2)
        self.assertEqual(result["available_models"], [1, 2])
        self.assertEqual(result["source_model"], 2)
        insertion = next(r for r in result["residues"] if r["insertion_code"] == "A")
        self.assertEqual((insertion["auth_asym_id"], insertion["auth_seq_id"]), ("", "7"))
        self.assertEqual(insertion["alternate_locations"], {"": 1, "A": 1, "B": 1})
        self.assertEqual(insertion["source_rows"], [12, 13, 14])
        self.assertTrue(any(r["record"] == "HETATM" for r in result["residues"]))
        self.assertEqual(result["residues"][0]["auth_seq_id"], "-1")
        self.assertEqual(result["source_sha256"], hashlib.sha256(PDB.read_bytes()).hexdigest())
        self.assertEqual(json.loads((self.out / "mapping.json").read_text()), result)
        snapshot = (self.out / "model.pdb").read_bytes()
        self.assertEqual(result["snapshot_sha256"], hashlib.sha256(snapshot).hexdigest())
        self.assertNotIn(b"  3.000   0.000", snapshot)
        self.assertEqual(result["render_status"], "not_run")
        self.assertFalse(list(self.out.glob("render-*")))

    def test_repeated_id_after_chain_terminator(self):
        line = next(s for s in PDB.read_text().splitlines() if s.startswith("ATOM"))
        src = self.root / "segments.ent"
        src.write_text("\n".join((line, "TER", line, "END")))
        rows = review.inspect(src, self.out)["residues"]
        self.assertEqual([r["segment"] for r in rows], [1, 2])

    def test_invalid_model_coordinates_and_output_reuse(self):
        with self.assertRaisesRegex(ValueError, "No coordinate records"):
            review.inspect(PDB, self.out, model=3)
        self.assertFalse(self.out.exists())
        src = self.root / "invalid.pdb"
        src.write_text(PDB.read_text().replace("   1.230", "     nan", 1))
        with self.assertRaisesRegex(ValueError, "Cartesian"):
            review.inspect(src, self.out)
        self.out.mkdir()
        original = self.out / "model.pdb"
        original.write_bytes(PDB.read_bytes())
        with self.assertRaises(FileExistsError):
            review.inspect(original, self.out)
        self.assertEqual(original.read_bytes(), PDB.read_bytes())

    def test_generated_pml_validates_snapshot_before_loading(self):
        review.inspect(PDB, self.out)
        pml = (self.out / "view.pml").read_text()
        self.assertEqual(pml.splitlines()[0], "python")
        self.assertEqual(pml.splitlines()[-1], "python end")
        body = "\n".join(pml.splitlines()[1:-1])
        # An altered coordinate file must stop even when PyMOL is unavailable.
        from types import ModuleType
        from unittest.mock import patch
        module = ModuleType("pymol")
        module.cmd = module.util = object()
        (self.out / "model.pdb").write_bytes(b"changed")
        with patch.dict(sys.modules, {"pymol": module}), patch.object(Path, "cwd", return_value=self.out):
            with self.assertRaisesRegex(ValueError, "hash mismatch"):
                exec(compile(body, "view.pml", "exec"), {})

    def test_cli_reports_missing_optional_parser(self):
        run = subprocess.run([sys.executable, "-S", str(SKILL / "scripts" / "structure_review.py"),
                              str(CIF), "--model", "7", "--out", str(self.out)],
                             capture_output=True, text=True, timeout=20)
        self.assertEqual(run.returncode, 2)
        self.assertIn("needs Biopython", run.stderr)
        self.assertFalse(self.out.exists())

    @unittest.skipUnless(importlib.util.find_spec("Bio"), "requires optional Biopython")
    def test_mmcif_author_label_pairs_and_reversible_snapshot(self):
        report = review.inspect(CIF, self.out, model=7)
        ser, water = report["residues"]
        self.assertEqual((ser["auth_asym_id"], ser["label_asym_id"]), ("ALPHA", "L"))
        self.assertEqual((ser["auth_seq_id"], ser["label_seq_id"], ser["insertion_code"]), ("45", "2", "A"))
        self.assertEqual(ser["alternate_locations"], {"A": 1, "B": 1})
        self.assertEqual(water["label_seq_id"], ".")
        again = review.inspect(self.out / "model.cif", self.root / "second")
        self.assertEqual(again["residues"], report["residues"])


if __name__ == "__main__":
    unittest.main()

