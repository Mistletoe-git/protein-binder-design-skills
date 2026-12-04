"""Verify fixed-sequence cofold preparation via the installed job writer."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
WRITER = ROOT / "scripts/write_server_task.py"
REMOTE_RUN = "/scratch/fixed sequence check"
PURPOSE = "Compare two supplied molecules; keep this text in the manifest."
TARGET = """REMARK   1 SYNTHETIC SEQUENCE AND NUMBERING FIXTURE
SEQRES   1 X    2  GLY SER
MODEL        1
ATOM      1  CA  GLY X  17       1.000   2.000   3.000  1.00 10.00           C
ATOM      2  CA  SER X  17A      4.000   5.000   6.000  1.00 10.00           C
ENDMDL
END
"""


class CustomCofoldJobTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.profile = ROOT / "examples/server-profile.json"
        self.target = self.root / "sample target.pdb"
        self.target.write_text(TARGET, encoding="ascii")
        self.partner = self.root / "known partner.fasta"
        self.partner.write_text(">supplied_partner\nAT\n", encoding="ascii")
        self.custom = ["--target", self.target, "--target-chain", "X",
                       "--target-model", "1", "--partner-fasta", self.partner]

    def write_job(self, tool, out, *extra):
        return subprocess.run([
            sys.executable, "-B", str(WRITER), "--profile", str(self.profile),
            "--task", "structure-prediction", "--tool", tool,
            "--skill-root", "/srv/skills/protein-binder-design", "--run-dir", REMOTE_RUN,
            "--out", str(out), *map(str, extra)
        ], capture_output=True, text=True, timeout=30)

    def test_user_pair_reaches_each_native_predictor(self):
        expected = [{"id": "A", "sequence": "GS"}, {"id": "B", "sequence": "AT"}]
        tools = json.loads(self.profile.read_text(encoding="utf-8"))["tools"]
        for tool in ("esmfold2", "opendde"):
            with self.subTest(tool=tool):
                out = self.root / tool
                result = self.write_job(tool, out, *self.custom, "--purpose", PURPOSE)
                self.assertEqual(result.returncode, 0, result.stderr)
                pair = json.loads((out / "inputs/pair.json").read_text(encoding="utf-8"))
                self.assertEqual(pair["name"], "user_pair")
                self.assertEqual(pair["sequences"], expected)
                mapping = pair["mapping"]
                self.assertEqual(mapping["source_model"], 1)
                self.assertEqual(mapping["author_chain"], "X")
                self.assertEqual(mapping["target_prediction_chain"], "A")
                self.assertEqual(mapping["partner_prediction_chain"], "B")
                self.assertEqual(
                    [(str(r["auth_seq_id"]), r["insertion_code"], r["prediction_position"])
                     for r in mapping["observed_residues"]],
                    [("17", "", 1), ("17", "A", 2)],
                )
                manifest = json.loads((out / "task.json").read_text(encoding="utf-8"))
                self.assertEqual(manifest["case"], "user_pair")
                self.assertEqual(manifest["purpose"], PURPOSE)
                self.assertNotIn(PURPOSE, (out / "run.sh").read_text(encoding="utf-8"))
                for name, digest in manifest["input_sha256"].items():
                    self.assertEqual(hashlib.sha256((out / "inputs" / name).read_bytes()).hexdigest(), digest)
                entry = tools[tool]
                native, = [step for step in manifest["steps"] if step["cwd"] == entry["cwd"]]
                cmd = native["argv"]
                self.assertEqual(cmd[:len(entry["argv"])], entry["argv"])
                if tool == "esmfold2":
                    self.assertEqual(cmd[cmd.index("--pair-json") + 1], REMOTE_RUN + "/inputs/pair.json")
                    self.assertEqual(cmd[cmd.index("--model-dir") + 1], entry["env"]["ESMFOLD2_MODEL_DIR"])
                else:
                    self.assertEqual(cmd[cmd.index("-i") + 1], REMOTE_RUN + "/inputs/input.json")
                    job, = json.loads((out / "inputs/input.json").read_text(encoding="utf-8"))
                    self.assertEqual(job["name"], pair["name"])
                    self.assertEqual(job["modelSeeds"], [101])
                    self.assertEqual([r["proteinChain"] for r in job["sequences"]],
                                     [{"id": ["A"], "count": 1, "sequence": "GS"},
                                      {"id": ["B"], "count": 1, "sequence": "AT"}])
                    result_args = [arg for s in manifest["steps"] for arg in s["argv"]]
                    self.assertTrue(any(arg.endswith("/user_pair_sample_0.cif") for arg in result_args))

    def test_sample_requires_explicit_selection_and_partial_input_fails(self):
        out = self.root / "job"
        for invalid in ([], ["--target", self.target], [*self.custom, "--demo-1rsu"],
                        ["--target", self.target, "--target-chain", "Z", "--partner-fasta", self.partner]):
            with self.subTest(args=invalid):
                result = self.write_job("opendde", out, *invalid)
                self.assertNotEqual(result.returncode, 0)
                self.assertFalse(out.exists())
        result = self.write_job("opendde", out, "--demo-1rsu")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads((out / "task.json").read_text(encoding="utf-8"))["case"], "1RSU")

    def test_user_target_fasta_must_agree_with_deposited_chain(self):
        construct = self.root / "target.fasta"
        out = self.root / "cofold"
        construct.write_text(">target_construct\nAA\n", encoding="ascii")
        result = self.write_job("opendde", out, *self.custom, "--target-fasta", construct)
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(out.exists())
        construct.write_text(">target_construct\nGS\n", encoding="ascii")
        result = self.write_job("opendde", out, *self.custom, "--target-fasta", construct)
        self.assertEqual(result.returncode, 0, result.stderr)
        pair = json.loads((out / "inputs/pair.json").read_text(encoding="utf-8"))
        self.assertEqual(pair["sequences"][0], {"id": "A", "sequence": "GS"})


if __name__ == "__main__":
    unittest.main()
