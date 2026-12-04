"""Exercise the combined report as a user would from another directory."""
import importlib.util
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

SKILL = Path(__file__).resolve().parents[1] / "skills" / "protein-binder-design"


@unittest.skipUnless(importlib.util.find_spec("Bio") and importlib.util.find_spec("numpy"),
                     "requires optional Biopython and NumPy")
class ComplexReviewTests(unittest.TestCase):
    def test_example_and_failed_reruns(self):
        with tempfile.TemporaryDirectory(prefix="complex review ") as temp:
            root = Path(temp)
            src = root / "input with spaces.pdb"
            shutil.copyfile(SKILL / "examples" / "1rsu.pdb", src)
            cmd = [sys.executable, "-B", str(SKILL / "scripts" / "review_complex.py"), src.name,
                   "--left-chain", "B", "--model", "1", "--cutoff", "5", "--right-chain"]
            def run(chain, name):
                return subprocess.run(cmd + [chain, "--out", name], cwd=root, timeout=60,
                                      text=True, capture_output=True)
            good = run("P", "report with spaces")
            self.assertEqual(good.returncode, 0, good.stderr)
            out = root / "report with spaces"
            contacts = json.loads((out / "interface/contacts.json").read_text())
            self.assertEqual((contacts["residue_pair_count"], contacts["atom_pair_count"]), (38, 391))
            summary = (out / "review.md").read_text(encoding="utf-8")
            links = re.findall(r"\]\(([^)]+)\)", summary)
            self.assertEqual(len(links), 5)
            self.assertTrue(all((out / link).is_file() for link in links))
            self.assertIn("2.608", summary)
            self.assertEqual(run("P", out.name).returncode, 2)
            self.assertEqual((out / "review.md").read_text(encoding="utf-8"), summary)
            self.assertEqual(run("INVALID", "missing chain").returncode, 2)
            self.assertFalse((root / "missing chain").exists())
            self.assertFalse(list(root.glob(".complex-review-*")))


if __name__ == "__main__":
    unittest.main()

