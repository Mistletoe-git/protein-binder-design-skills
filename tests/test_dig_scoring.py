import csv
import importlib.util
import io
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SKILL = Path(__file__).resolve().parents[1] / "skills/de-novo-binder-scoring"
EXAMPLES = SKILL / "examples"
CONF = ["confidence", EXAMPLES / "1rsu-confidence.json", "--receptor", "B", "--partner", "P",
        "--case-id", "1RSU", "--sample-id", "demo", "--evidence", "synthetic"]


def run(*args, ok=True):
    result = subprocess.run([sys.executable, "-B", str(SKILL / "scripts/score.py"), *map(str, args)],
                            capture_output=True, text=True)
    if ok and result.returncode:
        raise AssertionError(result.stderr)
    if not ok and not result.returncode:
        raise AssertionError("Unexpected success")
    return result


def record(*args):
    return next(csv.DictReader(io.StringIO(run(*args).stdout)))


class DigScoringTests(unittest.TestCase):
    def test_fixture_and_upstream_parity(self):
        row = record(*CONF, "--summary", EXAMPLES / "1rsu-summary.json", "--chain-order", "B", "P", "X",
                     "--protein-ipsae-cutoff", "10")
        # Fixed synthetic matrix. Pair-level reference values follow the upstream DigBioLab implementation.
        expected = {"ipae_angstrom": 6.75, "lis": 0.4375, "lis_receptor_to_partner": 0.625,
                    "lis_partner_to_receptor": 0.25, "token_pairs_per_direction": 4,
                    "protein_ipsae": 0.313074, "af3_iptm": 0.62, "af3_pair_iptm_partner_receptor": 0.60}
        for key, value in expected.items():
            self.assertAlmostEqual(float(row[key]), value, places=6)
        self.assertEqual(row["sample_id"], "demo")
        self.assertEqual(row["confidence_evidence"], "synthetic")
        self.assertEqual(len(row["confidence_sha256"]), 64)

    def test_boundaries_and_unsupported_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            file = Path(tmp) / "matrix.json"
            file.write_text(json.dumps({"token_chain_ids": ["B","P"], "pae": [[0,12],[13,0]]}))
            args = ["confidence", file, *CONF[2:]]
            row = record(*args, "--protein-ipsae-cutoff", "12")
            self.assertEqual(float(row["protein_ipsae"]), 0)
            self.assertEqual(row["lis_pairs_receptor_to_partner"], "1")
            self.assertEqual(row["lis_pairs_partner_to_receptor"], "0")
            self.assertEqual(record(*args)["protein_ipsae"], "")
            file.write_text(json.dumps({"token_chain_ids": ["B","P"], "pae": [[1,2],[3,False]]}))
            self.assertIn("nonnumeric", run(*args, ok=False).stderr)
            file.write_text(json.dumps({"token_chain_ids": ["B","P"], "pae": [[1],[3,0]]}))
            self.assertIn("columns", run(*args, ok=False).stderr)
            file.write_text(json.dumps({"token_chain_ids": ["B","X"], "pae": [[0,1],[2,0]]}))
            self.assertIn("Missing requested chain", run(*args, ok=False).stderr)

    def test_native_summary_chain_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            file = Path(tmp) / "summary.json"
            src = json.loads((EXAMPLES / "1rsu-summary.json").read_text())
            file.write_text(json.dumps(src))
            self.assertIn("chain-order", run(*CONF, "--summary", file, ok=False).stderr)
            src["chain_ids"] = ["X","P","B"]
            file.write_text(json.dumps(src))
            row = record(*CONF, "--summary", file)
            self.assertEqual(float(row["af3_pair_iptm_receptor_partner"]), 0.16)
            self.assertIn("disagrees", run(*CONF, "--summary", file, "--chain-order", "B","P","X", ok=False).stderr)
            src["chain_ids"] = ["B","B","X"]
            file.write_text(json.dumps(src))
            self.assertIn("every token chain", run(*CONF, "--summary", file, ok=False).stderr)

    def test_one_to_one_join(self):
        with tempfile.TemporaryDirectory() as tmp:
            rank, meta = Path(tmp) / "scores.csv", Path(tmp) / "meta.csv"
            run(*CONF, "--out", rank)
            meta.write_text("case_id,sample_id,member\n1RSU,demo,tag-review\n")
            self.assertEqual(record("merge", rank, meta)["member"], "tag-review")
            for body, err in [
                ("case_id,sample_id,member\n1RSU,demo,tag\n1RSU,demo,tag2\n","duplicate key"),
                ("case_id,sample_id,member\n1RSU,other,tag\n","unmatched keys"),
                ("case_id,sample_id,lis\n1RSU,demo,1\n","repeated measurement"),
                ("case_id,sample_id,member,member\n1RSU,demo,a,b\n","repeated header"),
            ]:
                meta.write_text(body)
                self.assertIn(err, run("merge", rank, meta, ok=False).stderr)
            original = rank.read_bytes()
            run(*CONF, "--out", rank, ok=False)
            self.assertEqual(rank.read_bytes(), original)

    @unittest.skipUnless(importlib.util.find_spec("numpy"), "NumPy required for coordinate alignment")
    def test_1rsu_coordinate_self_comparison(self):
        pdb = EXAMPLES / "1rsu.pdb"
        row = record("pose", pdb, pdb, "--align", "B","B", "--measure", "P","P", "--reference-altloc", "B",
                     "--mobile-altloc", "B", "--reference-kind", "experimental", "--mobile-kind", "experimental",
                     "--case-id", "1RSU", "--sample-id", "self")
        self.assertEqual((row["fit_ca_count"], row["partner_ca_count"]), ("123","8"))
        self.assertLess(float(row["partner_ca_rmsd_after_receptor_fit_angstrom"]), 1e-10)
        self.assertEqual(row["reference_sha256"], row["mobile_sha256"])


if __name__ == "__main__":
    unittest.main()

