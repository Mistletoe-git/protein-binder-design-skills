import csv
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SKILL = Path(__file__).resolve().parents[1] / "skills" / "protein-binder-design"
SCRIPT = SKILL / "scripts" / "review_records.py"
FIXTURE = SKILL / "examples" / "review-fixture.json"
SPEC = importlib.util.spec_from_file_location("review_records", SCRIPT)
review = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(review)


class ReviewRecordsTests(unittest.TestCase):
    def setUp(self):
        self.data = json.loads(FIXTURE.read_text(encoding="utf-8"))
        self.schema = review.read_json(review.SCHEMA_PATH.read_bytes())

    def validate(self):
        review.validate(self.data, self.schema)

    def test_preserves_candidate_without_metrics_and_nulls(self):
        files = review.make_outputs(FIXTURE.read_bytes(), review.SCHEMA_PATH.read_bytes())
        def records(key):
            return list(csv.DictReader(io.StringIO(files[key].decode("utf-8")), delimiter="\t"))
        self.assertEqual(len(records("candidates.tsv")), 2)
        empty = next(row for row in records("measurements.tsv") if row["status"] == "not_run")
        self.assertEqual(empty["value"], "")
        self.assertTrue(empty["reason"])
        self.assertIn("No measurement rows supplied.", files["dossier.md"].decode("utf-8"))
        self.assertEqual(FIXTURE.read_bytes(), files["review-input.json"])
        manifest = json.loads(files["manifest.json"])
        for name, digest in manifest["sha256"].items():
            self.assertEqual(hashlib.sha256(files[name]).hexdigest(), digest)

    def test_duplicate_measurements_and_ids_fail(self):
        for table in ("measurements", "candidates", "runs", "metric_definitions", "evidence", "decisions"):
            with self.subTest(table=table):
                self.data[table].append(self.data[table][0])
                with self.assertRaisesRegex(ValueError, "duplicate"):
                    self.validate()
                self.data[table].pop()

    def test_orphaned_links_and_transposed_pairs(self):
        row = self.data["measurements"][0]
        for name in ("candidate_id", "run_id", "metric_id"):
            with self.subTest(name=name):
                original = row[name]
                row[name] = "absent"
                with self.assertRaisesRegex(ValueError, "unknown"):
                    self.validate()
                row[name] = original
        definition = self.data["metric_definitions"][0]
        definition["pair_order"] = "B to P"
        other = dict(definition, metric_id="reverse-direction", pair_order="P to B")
        self.data["metric_definitions"].append(other)
        self.data["measurements"].append(dict(row, metric_id=other["metric_id"], value=0.80))
        self.validate()
        row["evidence_ids"] = ["missing-note"]
        with self.assertRaisesRegex(ValueError, "unknown evidence"):
            self.validate()

    def test_missing_status_never_accepts_zero_or_an_absent_reason(self):
        row = self.data["measurements"][1]
        for status in ("missing", "unsupported", "not_run", "failed"):
            row["status"] = status
            row["value"] = 0
            with self.subTest(status=status), self.assertRaisesRegex(ValueError, "null value"):
                self.validate()
        row["value"] = None
        del row["reason"]
        with self.assertRaisesRegex(ValueError, "reason"):
            self.validate()

    def test_reported_zero_requires_source_and_stays_a_number(self):
        row = self.data["measurements"][0]
        row["value"] = 0
        self.validate()
        row["evidence_ids"] = []
        with self.assertRaisesRegex(ValueError, "evidence ID"):
            self.validate()

    def test_experimental_claims_require_empirical_provenance(self):
        run = self.data["runs"][0]
        evidence = self.data["evidence"][0]
        self.data["measurements"].pop(1)
        self.data["measurements"][0]["metric_id"] = "binding-kd"
        run["role"] = "screening"
        with self.assertRaisesRegex(ValueError, "synthetic"):
            self.validate()
        evidence.update(source_kind="computational_record", evidence_kind="computational_inference")
        with self.assertRaisesRegex(ValueError, "experimental assay"):
            self.validate()
        run["role"] = "experimental_assay"
        with self.assertRaisesRegex(ValueError, "empirical evidence"):
            self.validate()
        evidence.update(source_kind="experimental_record", evidence_kind="direct_observation")
        self.validate()

    def test_duplicate_json_fields_invalid_dates_and_nonfinite_values(self):
        with self.assertRaisesRegex(ValueError, "duplicate JSON"):
            review.read_json(b'{"a": 1, "a": 2}')
        for value in ("Infinity", "NaN"):
            with self.subTest(value=value), self.assertRaisesRegex(ValueError, "invalid JSON number"):
                review.read_json(value.encode())
        self.data["evidence"][0]["record_date"] = "2026-02-31"
        with self.assertRaisesRegex(ValueError, "calendar date"):
            self.validate()
        self.data["evidence"][0]["record_date"] = "2026-02-28"
        self.data["measurements"][0]["value"] = review.read_json(b"1e999")
        with self.assertRaisesRegex(ValueError, "finite"):
            self.validate()

    def test_markdown_keeps_source_text_inert(self):
        self.data["evidence"][0]["claim"] = "![track](https://example.invalid/img) <img>\n# injected"
        dossier = review.dossier(self.data, review.validate(self.data, self.schema))
        self.assertNotIn("![track](", dossier)
        self.assertNotIn("<img>", dossier)
        self.assertNotIn("\n# injected", dossier)

    def test_cli_path_with_spaces_rerun_and_changed_outputs(self):
        with tempfile.TemporaryDirectory(prefix="record tests ") as tmp:
            output = Path(tmp) / "report with spaces"
            command = [sys.executable, "-B", str(SCRIPT), str(FIXTURE), "--out", str(output)]
            first = subprocess.run(command, capture_output=True, text=True, timeout=20)
            self.assertEqual(first.returncode, 0, first.stderr)
            same = subprocess.run(command, capture_output=True, text=True, timeout=20)
            self.assertEqual(same.returncode, 0, same.stderr)
            self.assertIn("already current", same.stdout)
            (output / "candidates.tsv").write_text("local edit", encoding="utf-8")
            changed = subprocess.run(command, capture_output=True, text=True, timeout=20)
            self.assertEqual(changed.returncode, 2)
            self.assertEqual((output / "candidates.tsv").read_text(), "local edit")


if __name__ == "__main__":
    unittest.main()
