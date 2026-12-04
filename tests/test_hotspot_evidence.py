"""Exercise the fixed 1RSU evidence report from the public coordinate-review command."""
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SKILLS = Path(__file__).resolve().parents[1] / "skills"
CORE = SKILLS / "protein-binder-design"
EVIDENCE = SKILLS / "binder-hotspot-selection/scripts/pocket_evidence.py"


@unittest.skipUnless(importlib.util.find_spec("numpy"), "the fixed pocket overlay needs NumPy")
class PocketStateTests(unittest.TestCase):
    def test_receptor_fit_keeps_tag_and_biotin_out_of_alignment(self):
        script = SKILLS / "binder-hotspot-selection/scripts/compare_pocket_states.py"
        data = json.loads(subprocess.check_output([sys.executable, "-B", script]))
        self.assertEqual(data["matched_receptor_ca"], 112)
        self.assertAlmostEqual(data["receptor_ca_rmsd_A"], 0.345, places=3)
        self.assertEqual((data["tag_heavy_atoms"], data["biotin_heavy_atoms"]), (76, 16))
        self.assertEqual(data["distance_cutoff_exclusive_A"], 2.0)
        self.assertEqual(data["tag_biotin_atom_pairs_below_cutoff"], 34)
        self.assertEqual((data["closest_tag_atom"], data["closest_biotin_atom"]), ("GLN P6 CD", "BTN A300 S1"))
        self.assertAlmostEqual(data["closest_distance_A"], 0.386, places=3)


@unittest.skipUnless(importlib.util.find_spec("Bio") and importlib.util.find_spec("numpy"),
                     "the coordinate review needs Biopython and NumPy")
class HotspotEvidenceTests(unittest.TestCase):
    def test_deposited_contacts_and_rejected_mismatch(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            review = root / "complex review"
            subprocess.run([sys.executable, "-B", CORE / "scripts/review_complex.py",
                            CORE / "examples/1rsu.pdb", "--left-chain", "P", "--right-chain", "B",
                            "--out", review], capture_output=True, check=True)
            target = root / "evidence.md"
            cmd = [sys.executable, "-B", EVIDENCE, review, "--out", target]
            subprocess.run(cmd, capture_output=True, check=True)
            text = target.read_text(encoding="utf-8")
            self.assertIn("ARG B84 NH1 / GLU P8 OE1 | 2.950 Å", text)
            self.assertIn("SER B27 OG / LYS P9 CB | 2.608 Å", text)
            report = review / "interface/contacts.json"
            self.assertIn(sha256(report.read_bytes()).hexdigest(), text)

            self.assertNotEqual(subprocess.run(cmd, capture_output=True).returncode, 0)
            self.assertEqual(target.read_text(encoding="utf-8"), text)
            raw = json.loads(report.read_text(encoding="utf-8"))
            raw["source_sha256"] = "0" * 64
            report.write_text(json.dumps(raw), encoding="utf-8")
            other = root / "wrong-source.md"
            invalid = subprocess.run([*cmd[:-1], other], capture_output=True)
            self.assertNotEqual(invalid.returncode, 0)
            self.assertFalse(other.exists())


if __name__ == "__main__":
    unittest.main()
