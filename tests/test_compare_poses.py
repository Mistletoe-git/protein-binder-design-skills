import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SKILL = Path(__file__).resolve().parents[1] / "skills/protein-binder-design"


def fixture(chain1, chain2, transform=False):
    rows = []
    for chain, points in ((chain1, [(0,0,0), (2,0,0), (0,3,0)]), (chain2, [(1,0,2), (2,2,2)])):
        for i,(x,y,z) in enumerate(points, 1):
            icode = "A" if i == 2 else " "
            if transform:
                x,y,z = -y+5, x+3, z+2+(4 if chain == chain2 else 0)
            rows.append(f"ATOM  {len(rows)+1:5d}  CA  ALA {chain}{i:4d}{icode}   {x:8.3f}{y:8.3f}{z:8.3f}  1.00 10.00           C")
    return "\n".join(rows) + "\nEND\n"


@unittest.skipUnless(importlib.util.find_spec("numpy"), "optional NumPy dependency unavailable")
class PoseTests(unittest.TestCase):
    def run_cli(self, ref, mobile, align, measure, kind, *extra):
        return subprocess.run([sys.executable, "-B", str(SKILL/"scripts/compare_poses.py"), str(ref), str(mobile),
                               "--align", *align, "--measure", *measure, "--reference-kind", kind, *extra],
                              capture_output=True, text=True, encoding="utf-8", timeout=30)

    def test_experimental_self_comparison(self):
        p = SKILL/"examples/1rsu.pdb"
        result = self.run_cli(p, p, ["B","B"], ["P","P"], "experimental",
                              "--reference-altloc", "B", "--mobile-altloc", "B")
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads(result.stdout)
        self.assertLess(report["evaluation"]["ca_rmsd_angstrom"], 1e-10)
        self.assertEqual(report["alignment"]["matched_ca"], 123)
        self.assertEqual(report["alignment"]["reference_selected_ca_altlocs"],
                         [{"author_number": 55, "insertion_code": "", "altloc": "B"}])
        self.assertEqual(report["evaluation"]["matched_ca"], 8)
        self.assertEqual(set(report["evaluation"]["reference_excluded_HETATM_residue_counts"]), {"HOH"})
        self.assertEqual([row["author_number"] for row in report["evaluation"]["mapped_residues"]], list(range(2,10)))
        missing_choice = self.run_cli(p, p, ["B","B"], ["P","P"], "experimental")
        self.assertEqual(missing_choice.returncode, 2)
        self.assertIn("alternate", missing_choice.stderr)

    def test_rotated_and_translated_chains(self):
        with tempfile.TemporaryDirectory() as td:
            r, m = Path(td)/"ref.pdb", Path(td)/"moving.pdb"
            r.write_text(fixture("A","B"), encoding="ascii")
            m.write_text(fixture("G","H",True), encoding="ascii")
            result = self.run_cli(r, m, ["A","G"], ["B","H"], "synthetic")
            self.assertEqual(result.returncode, 0, result.stderr)
            report = json.loads(result.stdout)
            self.assertAlmostEqual(report["alignment"]["ca_rmsd_angstrom"], 0)
            self.assertAlmostEqual(report["evaluation"]["ca_rmsd_angstrom"], 4)
            self.assertEqual(report["evaluation"]["mapped_residues"][1]["insertion_code"], "A")

    def test_mismatch_altloc_missing_ca_and_numbering_fail_explicitly(self):
        with tempfile.TemporaryDirectory() as td:
            r, m = Path(td)/"ref.pdb", Path(td)/"moving.pdb"
            base = fixture("A","B")
            r.write_text(base, encoding="ascii")
            for old,new in [("ALA B", "GLY B"), (" CA  ALA B", " CB  ALA B"),
                            (" CA  ALA B"," CA AALA B"), ("B   2A", "B   9A")]:
                with self.subTest(new=new):
                    m.write_text(base.replace(old,new), encoding="ascii")
                    result = self.run_cli(r, m, ["A","A"], ["B","B"], "synthetic")
                    self.assertEqual(result.returncode, 2)
                    self.assertEqual(result.stdout, "")


if __name__ == "__main__":
    unittest.main()
