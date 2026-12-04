import csv
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "skills/protein-binder-design/scripts/sequence_profile.py"


class SequenceProfileTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.work = Path(temp.name)
        self.fasta = self.work / "input records.fa"

    def run_cli(self, *args):
        return subprocess.run([sys.executable, str(SCRIPT), *map(str, args)], cwd=self.work,
                              capture_output=True, text=True, encoding="utf-8", timeout=20)

    def test_source_ids_hashes_and_scientific_fields(self):
        self.fasta.write_text(">one/two description\nac\nWY*\n>other\nACWY\n", encoding="utf-8")
        out = self.work / "profile records.csv"
        result = self.run_cli(self.fasta, "--out", out)
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = list(csv.DictReader(io.StringIO(out.read_text(encoding="utf-8"))))
        self.assertEqual([(r["name"], r["source_id"]) for r in rows],
                         [("one_two", "one/two"), ("other", "other")])
        self.assertEqual([r["sequence_sha256"] for r in rows], [hashlib.sha256(b"ACWY").hexdigest()] * 2)
        self.assertEqual((rows[0]["length"], rows[0]["ext_coeff_280_reduced_M1cm1"]), ("4", "6990"))

    def test_duplicate_or_normalized_id_collision_rejects_all_rows(self):
        out = self.work / "never created.csv"
        for ids in [("same", "same", "same__2"), ("one/two", "one_two"),
                    ("x" * 81 + "a", "x" * 81 + "b")]:
            with self.subTest(ids=ids):
                self.fasta.write_text("".join(f">{name}\nAG\n" for name in ids), encoding="utf-8")
                result = self.run_cli(self.fasta, "--out", out)
                self.assertEqual(result.returncode, 2)
                self.assertIn("collision", result.stderr)
                self.assertFalse(out.exists())

    def test_existing_outputs_are_preserved(self):
        self.fasta.write_bytes(b">original\nAG\n")
        unrelated = self.work / "existing.csv"
        unrelated.write_bytes(b"previous report")
        for target in [self.fasta, unrelated]:
            with self.subTest(target=target):
                result = self.run_cli(self.fasta, "--out", target)
                self.assertEqual(result.returncode, 2)
                self.assertEqual(self.fasta.read_bytes(), b">original\nAG\n")
                self.assertEqual(unrelated.read_bytes(), b"previous report")

    def test_hardlink_alias_is_preserved(self):
        self.fasta.write_bytes(b">original\nAG\n")
        alias = self.work / "alternate path.fa"
        try:
            os.link(self.fasta, alias)
        except OSError as exc:
            self.skipTest(f"the temporary filesystem does not allow a hard link: {exc}")
        result = self.run_cli(self.fasta, "--out", alias)
        self.assertEqual(result.returncode, 2)
        self.assertEqual(alias.read_bytes(), b">original\nAG\n")

    def test_formula_like_id_requires_json_for_literal_roundtrip(self):
        self.fasta.write_text(">=identifier\nACY\n", encoding="utf-8")
        rejected = self.run_cli(self.fasta)
        self.assertEqual(rejected.returncode, 2)
        self.assertEqual(rejected.stdout, "")
        accepted = self.run_cli(self.fasta, "--json")
        self.assertEqual(accepted.returncode, 0, accepted.stderr)
        self.assertEqual(json.loads(accepted.stdout)[0]["source_id"], "=identifier")

    def test_missing_header_and_mixed_formats(self):
        for content in ("AG\n>new\nACWY\n", ">\nAG\n", ">a\n>b\nACWY\n"):
            with self.subTest(content=content):
                self.fasta.write_text(content, encoding="utf-8")
                result = self.run_cli(self.fasta)
                self.assertEqual(result.returncode, 2)
                self.assertEqual(result.stdout, "")

    def test_upstream_self_test(self):
        result = self.run_cli("--self-test")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("self-test passed", result.stdout)


if __name__ == "__main__":
    unittest.main()
