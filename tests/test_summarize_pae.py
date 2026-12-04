import copy
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SKILL = Path(__file__).resolve().parents[1] / "skills" / "protein-binder-design"
SCRIPT = SKILL / "scripts" / "summarize_pae.py"
FIXTURE = SKILL / "examples" / "pae-fixture.json"
sys.path.insert(0, str(SCRIPT.parent))
from summarize_pae import summarize


class SummarizePaeTests(unittest.TestCase):
    def setUp(self):
        self.raw = FIXTURE.read_bytes()
        self.data = json.loads(self.raw)

    def test_noncontiguous_indices_and_direction_have_known_answers(self):
        result = summarize(self.raw, "B", "P")
        self.assertEqual(result["chain_token_counts"], {"B": 2, "P": 2, "X": 1})
        self.assertEqual(result["input_sha256"], hashlib.sha256(self.raw).hexdigest())
        a, b = result["directions"]
        self.assertEqual((a["alignment_frame_chain"], a["evaluated_token_chain"]), ("B", "P"))
        self.assertEqual((a["token_pair_count"], a["min"], a["median"], a["mean"], a["max"]), (4, 1, 4, 4.5, 9))
        self.assertEqual((b["token_pair_count"], b["min"], b["median"], b["mean"], b["max"]), (4, 6, 9, 9, 12))
        self.assertEqual(summarize(self.raw, "P", "B")["directions"], [b, a])

    def test_counts_tokens_without_inferring_residue_numbers(self):
        data = {"token_chain_ids": ["B", "PP", "B", "B"], "token_res_ids": [5, 9, 5, 5],
                "pae": [[0, 1, 2, 3], [4, 0, 6, 7], [8, 9, 0, 11], [12, 13, 14, 0]]}
        rows = summarize(json.dumps(data).encode(), "PP", "B")["directions"]
        self.assertEqual(rows[0]["token_pair_count"], 3)
        self.assertEqual(rows[0]["median"], 6)
        self.assertEqual(rows[1]["median"], 9)

    def test_rejects_ambiguous_missing_and_same_chain(self):
        for a, b, message in [("B", "B", "distinct"), ("b", "P", "unknown"), ("P", "D", "unknown")]:
            with self.subTest(a=a, b=b), self.assertRaisesRegex(ValueError, message):
                summarize(self.raw, a, b)
        for value in (None, [], "", ["B", "   "], ["B", 1]):
            data = dict(self.data, token_chain_ids=value)
            with self.subTest(value=value), self.assertRaisesRegex(ValueError, "token_chain_ids"):
                summarize(json.dumps(data).encode(), "B", "P")

    def test_rejects_summary_and_invalid_matrix_dimensions(self):
        wrong = [self.data["pae"][:-1], self.data["pae"] + [[1]], None, "array",
                 [[0, 1] for _ in range(5)], [None for _ in range(5)]]
        for matrix in wrong:
            data = dict(self.data, pae=matrix)
            with self.subTest(matrix=matrix), self.assertRaisesRegex(ValueError, "pae"):
                summarize(json.dumps(data).encode(), "B", "P")
        with self.assertRaisesRegex(ValueError, "full confidence JSON"):
            summarize(b'{"chain_ids":["B","P"],"chain_pair_pae_min":[[0,1],[2,0]]}', "B", "P")

    def test_rejects_invalid_entries_even_outside_selected_blocks(self):
        for value in (True, "1.3", -1, None, float("nan"), float("inf"), 10**400):
            data = copy.deepcopy(self.data)
            data["pae"][2][2] = value
            with self.subTest(value=value), self.assertRaises(ValueError):
                summarize(json.dumps(data).encode(), "B", "P")
        with self.assertRaisesRegex(ValueError, "finite"):
            summarize(b'{"token_chain_ids":["B","P"],"pae":[[1e999,1],[1,0]]}', "B", "P")

    def test_command_stdout_output_file_and_overwrite_protection(self):
        with tempfile.TemporaryDirectory(prefix="PAE fixture ") as loc:
            src = Path(loc) / "confidences with spaces.json"
            src.write_bytes(self.raw)
            cmd = [sys.executable, "-B", str(SCRIPT), str(src), "--chain-a", "B", "--chain-b", "P"]
            stdout = subprocess.run(cmd, capture_output=True, text=True, check=True, timeout=20)
            summary = json.loads(stdout.stdout)
            dest = Path(loc) / "review.json"
            subprocess.run(cmd + ["--out", str(dest)], capture_output=True, check=True, timeout=20)
            self.assertEqual(json.loads(dest.read_bytes()), summary)
            for existing in (src, dest):
                result = subprocess.run(cmd + ["--out", str(existing)], capture_output=True, text=True, timeout=20)
                self.assertEqual(result.returncode, 2)
                self.assertIn("exists", result.stderr)
            self.assertEqual(src.read_bytes(), self.raw)
            self.assertEqual(json.loads(dest.read_bytes()), summary)

    def test_hardlink_alias_protects_input(self):
        with tempfile.TemporaryDirectory(prefix="PAE alias ") as loc:
            src = Path(loc) / "input.json"
            src.write_bytes(self.raw)
            alias = Path(loc) / "input-alias.json"
            try:
                os.link(src, alias)
            except OSError as error:
                self.skipTest(f"could not create fixture hard link: {error.strerror}")
            command = [sys.executable, "-B", str(SCRIPT), str(src), "--chain-a", "B",
                       "--chain-b", "P", "--out", str(alias)]
            result = subprocess.run(command, capture_output=True, timeout=20)
            self.assertEqual(result.returncode, 2)
            self.assertEqual(src.read_bytes(), self.raw)


if __name__ == "__main__":
    unittest.main()
