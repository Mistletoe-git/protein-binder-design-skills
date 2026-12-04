import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


SKILL = Path(__file__).resolve().parents[1] / "skills" / "bindcraft2"
SCRIPT = SKILL / "scripts" / "review_bindcraft2.py"
FIXTURE = SKILL / "examples" / "synthetic-1rsu"
SPEC = importlib.util.spec_from_file_location("bc2_review", SCRIPT)
review = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(review)


class BindCraft2ReviewTests(unittest.TestCase):
    def setUp(self):
        tree = tempfile.TemporaryDirectory(prefix="BC2 test ")
        self.addCleanup(tree.cleanup)
        self.root = Path(tree.name)
        self.campaign = shutil.copytree(FIXTURE, self.root / "source")
        self.output = self.root / "out"
        self.refolded = self.campaign / review.STAGES["refolded"][0]

    def test_real_cli_from_independent_copied_skill(self):
        isolated = shutil.copytree(SKILL, self.root / "installed skill")
        ran = subprocess.run([sys.executable, "-B", str(isolated / "scripts" / SCRIPT.name),
                              str(isolated / "examples/synthetic-1rsu"), "--out", str(self.output)],
                             cwd=self.root, capture_output=True, timeout=20)
        self.assertEqual(ran.returncode, 0, ran.stderr)
        dossier = (self.output / "dossier.md").read_text(encoding="utf-8")
        self.assertIn("Synthetic fixture", dossier)
        self.assertIn("rejected", dossier)
        records = [json.loads(line) for line in (self.output / "records.jsonl").read_text(encoding="utf-8").splitlines()]
        manifest = json.loads((self.output / "manifest.json").read_bytes())
        self.assertEqual(manifest["stage_rows"], {"trajectories": 2, "refolded": 2, "ranked": 1})
        self.assertEqual(manifest["refolded_outcomes"], {"passed": 1, "rejected": 1})
        self.assertEqual(len(records), 5)
        for name, digest in manifest["source_sha256"].items():
            self.assertEqual(hashlib.sha256((self.campaign / name).read_bytes()).hexdigest(), digest)
        grouped = [r["fields"] for r in records if r["fields"]["hash"] == "beef122023"]
        self.assertEqual(len(grouped), 4)
        self.assertEqual(len({r["design"] for r in grouped}), 4)

    def test_missing_stage_is_unknown_and_header_only_stage_is_zero(self):
        ranked = self.campaign / review.STAGES["ranked"][0]
        ranked.unlink()
        self.refolded.write_text("design,hash,outcome,failed_filters\n", encoding="utf-8")
        manifest, _, _ = review.read_campaign(self.campaign)
        self.assertIsNone(manifest["stage_rows"]["ranked"])
        self.assertEqual(manifest["stage_rows"]["refolded"], 0)

    def test_target_slots_preserve_interior_blanks_and_common_scalars(self):
        row = {"design": "x", "hash": "shared", "targets": "B;B-again;third",
               "i_pTM": "0;;0.8", "pLDDT": "0.5"}
        data = list(review.metric_rows("refolded", row))
        self.assertEqual([(r[4], r[6], r[7]) for r in data], [
            ("B", "reported", "0"), ("B-again", "missing", ""), ("third", "reported", "0.8"),
            ("", "reported", "0.5")])
        for bad in ("0.1;0.2", "0.1;NaN;0.3", "0;wrong;0"):
            with self.subTest(value=bad), self.assertRaises(ValueError):
                list(review.metric_rows("refolded", dict(row, i_pTM=bad)))

    def test_extra_native_columns_survive_and_duplicate_names_fail(self):
        self.refolded.write_text('design,hash,outcome,failed_filters,extra\nx,q,rejected,"x,y",hello\n', encoding="utf-8")
        _, rows, _ = review.read_campaign(self.campaign)
        actual = next(r["fields"] for r in rows if r["stage"] == "refolded")
        self.assertEqual((actual["extra"], actual["failed_filters"]), ("hello", "x,y"))
        with self.refolded.open("a", encoding="utf-8") as out:
            out.write("x,q,passed,,another\n")
        with self.assertRaisesRegex(ValueError, "duplicate"):
            review.write_dossier(self.campaign, self.output)
        self.assertFalse(self.output.exists())

    def test_malformed_header_status_and_oversized_rows_fail(self):
        for text in ("design,hash,outcome,outcome,failed_filters\n",
                     "design,hash,outcome,failed_filters\nx,h,success,\n",
                     "design,hash,outcome,failed_filters\nx,h,passed,,extra\n"):
            with self.subTest(text=text), self.assertRaises(ValueError):
                self.refolded.write_text(text, encoding="utf-8")
                review.read_campaign(self.campaign)

    def test_metadata_snapshots_and_source_output_protection(self):
        for version, path in [("one", "campaign_metadata.json"), ("two", "campaign_metadata_123456789abc.json")]:
            (self.campaign / path).write_text(json.dumps({"version": version, "settings_path": "/private/path"}))
        manifest, _, _ = review.read_campaign(self.campaign)
        self.assertEqual([m["version"] for m in manifest["metadata_snapshots"]], ["one", "two"])
        self.assertNotIn("/private/path", json.dumps(manifest))
        with self.assertRaisesRegex(ValueError, "outside"):
            review.write_dossier(self.campaign, self.campaign / "out")
        self.output.mkdir()
        with self.assertRaisesRegex(ValueError, "new output"):
            review.write_dossier(self.campaign, self.output)


if __name__ == "__main__":
    unittest.main()
