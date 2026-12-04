import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
MODULE = ROOT / "skills/opendde"
SCRIPT = MODULE / "scripts/prepare_1rsu.py"
EXAMPLE = MODULE / "examples/1rsu/input.json"


class OpenDDEInputTests(unittest.TestCase):
    def cli(self, *arguments, expected=0):
        proc = subprocess.run([sys.executable, "-B", str(SCRIPT), *map(str, arguments)],
                              capture_output=True, text=True)
        self.assertEqual(proc.returncode, expected, proc.stderr)
        return proc

    def test_native_job_matches_deposition_and_example(self):
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp) / "paired input"
            self.cli("--out", directory)
            self.cli("--check-input", directory / "input.json")
            read = lambda name: json.loads((directory / name).read_text(encoding="utf-8"))
            job, = read("input.json")
            self.assertEqual([job], json.loads(EXAMPLE.read_text(encoding="utf-8")))
            self.assertEqual(job["name"], "1rsu_bp")
            self.assertEqual(job["modelSeeds"], [101])
            self.assertEqual([p["proteinChain"]["id"] for p in job["sequences"]], [["B"], ["P"]])
            chains = read("chains.json")["chains"]
            for record, entity in zip(chains, job["sequences"]):
                self.assertEqual(record["seqres"], entity["proteinChain"]["sequence"])
                self.assertEqual(entity["proteinChain"]["count"], 1)
            self.assertEqual([len(c["seqres"]) for c in chains], [127, 10])
            self.assertEqual(chains[1]["seqres"], "SNWSHPQFEK")
            self.assertEqual(len(chains[1]["observed_atom_residues"]), 8)
            digest = hashlib.sha256((directory / "input.json").read_bytes()).hexdigest()
            self.assertEqual(read("manifest.json")["input_sha256"], digest)
            self.cli("--out", directory, expected=2)

    def test_rejects_changed_input_even_for_equal_numeric_value(self):
        with tempfile.TemporaryDirectory() as temp:
            changed = Path(temp) / "input.json"
            jobs = json.loads(EXAMPLE.read_text(encoding="utf-8"))
            jobs[0]["sequences"][1]["proteinChain"]["count"] = True
            changed.write_text(json.dumps(jobs), encoding="utf-8")
            self.cli("--check-input", changed, expected=2)
            jobs[0]["sequences"][1]["proteinChain"] = {"id":["P"], "count":1, "sequence":"WSHPQFEK"}
            changed.write_text(json.dumps(jobs), encoding="utf-8")
            self.cli("--check-input", changed, expected=2)


if __name__ == "__main__":
    unittest.main()
