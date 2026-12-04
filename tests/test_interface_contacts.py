"""Distance, model selection, namespace mapping and filesystem regressions."""
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest

SKILL = Path(__file__).resolve().parents[1] / "skills" / "protein-binder-design"
sys.path.insert(0, str(SKILL / "scripts"))
import interface_contacts as contacts


@unittest.skipUnless(importlib.util.find_spec("Bio") and importlib.util.find_spec("numpy"),
                     "requires optional Biopython and NumPy")
class InterfaceContactTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="contacts spaced ")
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_altloc_source_hash_and_export(self):
        src = SKILL / "examples" / "numbering.pdb"
        report = contacts.analyze(src, ["", "Q"], 2, 3.0)
        self.assertEqual(report["source_sha256"], hashlib.sha256(src.read_bytes()).hexdigest())
        self.assertEqual(report["source_model"], 2)
        self.assertEqual(report["atom_pair_count"], 1)
        self.assertEqual(report["altloc_resolutions"][0]["chosen_label"], "A")
        row, = report["contacts"]
        self.assertEqual((row["left_auth_seq_id"], row["left_insertion_code"], row["left_atom"],
                          row["right_auth_asym_id"], row["right_atom"]), ("7", "A", "CA", "Q", "CA"))
        self.assertAlmostEqual(row["minimum_distance_A"], 2.46, places=5)
        out = self.root / "run"
        contacts.export_report(report, out)
        with (out / "contacts.csv").open(newline="") as f:
            self.assertEqual(len(list(csv.DictReader(f))), 1)
        self.assertEqual(json.loads((out / "contacts.json").read_text()), report)
        before = (out / "contacts.csv").read_bytes()
        with self.assertRaises(FileExistsError):
            contacts.export_report(report, out)
        self.assertEqual((out / "contacts.csv").read_bytes(), before)

    def test_inclusive_distance_and_input_alias(self):
        lines = (SKILL / "examples" / "numbering.pdb").read_text().splitlines()
        left = next(s for s in lines if s.startswith("ATOM") and s[21] == " ")
        right = next(s for s in lines if s.startswith("ATOM") and s[21] == "Q")
        left = left[:30] + "   0.000   0.000   0.000" + left[54:]
        right = right[:30] + "   3.000   4.000   0.000" + right[54:]
        src = self.root / "pair.pdb"
        src.write_text(left + "\n" + right + "\nEND\n")
        raw = src.read_bytes()
        report = contacts.analyze(src, ["", "Q"], 1, 5.0)
        self.assertEqual(report["contacts"][0]["minimum_distance_A"], 5.0)
        self.assertEqual(contacts.analyze(src, ["", "Q"], 1, 4.99)["residue_pair_count"], 0)
        with self.assertRaises(FileExistsError):
            contacts.export_report(report, src)
        self.assertEqual(src.read_bytes(), raw)

    def test_mmcif_partner_names_remain_separate(self):
        template = (SKILL / "examples" / "numbering.cif").read_text()
        water = next(s for s in template.splitlines() if s.startswith("HETATM"))
        partner = "ATOM 3 C CA . GLY R 2 1 ? 4.0 3.0 2.0 1.0 20.0 14 GLY BETA CA 7"
        source = self.root / "pair.cif"
        source.write_text(template.replace(water, partner))
        report = contacts.analyze(source, ["ALPHA", "BETA"], 7, 3.0)
        row, = report["contacts"]
        self.assertEqual((row["left_auth_asym_id"], row["left_label_asym_id"], row["right_label_seq_id"]),
                         ("ALPHA", "L", "1"))
        self.assertEqual((row["minimum_distance_A"], report["atom_pair_count"]), (3.0, 1))
        with self.assertRaisesRegex(ValueError, "No coordinates"):
            contacts.analyze(source, ["ALPHA", "BETA"], 1, 3.0)

    def test_1rsu_fixture_expected_totals(self):
        source = SKILL / "examples" / "1rsu.pdb"
        report = contacts.analyze(source, ["B", "P"], 1, 5.0)
        self.assertEqual((report["residue_pair_count"], report["atom_pair_count"]), (38, 391))
        row = min(report["contacts"], key=lambda entry: entry["minimum_distance_A"])
        self.assertAlmostEqual(row["minimum_distance_A"], 2.60811, places=4)


if __name__ == "__main__":
    unittest.main()

