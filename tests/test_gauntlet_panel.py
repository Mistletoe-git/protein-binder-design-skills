"""Exercise standalone evidence review and typed handoffs without predictor installations."""
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


SKILLS = Path(__file__).resolve().parents[1] / "skills"
SKILL = SKILLS / "binder-gauntlet"
PANEL = SKILL / "examples/1rsu/panel.json"


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


class GauntletReviewTests(unittest.TestCase):
    def setUp(self):
        self.sandbox = tempfile.TemporaryDirectory()
        self.addCleanup(self.sandbox.cleanup)
        self.root = Path(self.sandbox.name)
        self.panel = json.loads(PANEL.read_text(encoding="utf-8"))

    def run_review(self, *extra, skill=SKILL, output="review", expect_success=True):
        panel = self.root / "input.json"
        panel.write_text(json.dumps(self.panel), encoding="utf-8")
        output = self.root / output
        run = subprocess.run([sys.executable, "-B", str(skill / "scripts/review_panel.py"),
                              str(panel), "--out", str(output), *map(str, extra)], capture_output=True, text=True)
        if expect_success:
            self.assertEqual(run.returncode, 0, run.stderr)
        else:
            self.assertNotEqual(run.returncode, 0)
            self.assertNotIn("Traceback", run.stderr)
        return output

    def test_standalone_review_tracks_synthetic_conflict_and_chain_sequence(self):
        installed = self.root / "standalone module"
        shutil.copytree(SKILL, installed)
        out = self.run_review(skill=installed)
        checks = {(r["subject"], r["check"]): r["status"] for r in rows(out / "checks.csv")}
        self.assertEqual(checks["tag-review", "pocket_pose"], "disagreement")
        self.assertEqual(checks["tag-review", "held_out_prediction"], "missing")
        self.assertEqual(checks["pose-review", "selection_history"], "shared_family")
        self.assertEqual(checks["tag-review,tag-reference", "shared_sequence"], "duplicate")
        profiles = rows(out / "developability.csv")
        self.assertEqual(profiles[0]["sequence_sha256"], hashlib.sha256(b"SNWSHPQFEK").hexdigest())
        self.assertEqual((profiles[0]["length"], profiles[0]["pI"]), ("10", "6.47"))
        manifest = json.loads((out / "manifest.json").read_text(encoding="utf-8"))
        for filename, digest in manifest["artifacts"].items():
            self.assertEqual(hashlib.sha256((out / filename).read_bytes()).hexdigest(), digest)

    def test_selection_context_and_controls_require_matched_real_prediction(self):
        # The observed and hypothetical records in this fixture exercise the matching rules.
        for obs in self.panel["observations"]:
            obs["evidence"] = "prediction"
        self.panel["protocols"][1]["family"] = "other-method"
        out = self.run_review()
        checks = {(r["subject"], r["check"]): r["status"] for r in rows(out / "checks.csv")}
        self.assertEqual(checks["pose-review", "selection_history"], "distinct_family_declared")
        self.assertEqual(checks["tag-review", "held_out_prediction"], "supplied")
        self.assertEqual(checks["tag-review", "matched_positive_control"], "supplied")
        self.assertEqual(checks["tag-review", "matched_negative_control"], "missing")
        self.panel["observations"][-1]["unit"] = "nm"
        out = self.run_review(output="changed")
        flags = {(r["subject"], r["check"]): r["status"] for r in rows(out / "checks.csv")}
        self.assertEqual(flags["tag-review", "matched_positive_control"], "missing")

    def test_invalid_or_duplicate_inputs_do_not_publish_partial_outputs(self):
        self.panel["observations"].append(self.panel["observations"][0].copy())
        self.assertFalse(self.run_review(expect_success=False).exists())
        self.panel["observations"].pop()
        self.panel["observations"][0]["value"] = float("nan")
        self.assertFalse(self.run_review(expect_success=False).exists())
        self.panel["observations"].clear()
        existing = self.run_review()
        marker = existing / "preserve.txt"
        marker.write_text("keep", encoding="utf-8")
        self.run_review(expect_success=False)
        self.assertEqual(marker.read_text(), "keep")

    def test_ingest_sibling_scorer_and_detect_wrong_token_chain(self):
        score = SKILLS / "de-novo-binder-scoring"
        path = self.root / "scores.csv"
        args = [sys.executable, "-B", str(score / "scripts/score.py"), "confidence",
                str(score / "examples/1rsu-confidence.json"), "--receptor", "B", "--partner", "P",
                "--case-id", "1RSU", "--sample-id", "demo", "--evidence", "synthetic", "--out", str(path)]
        run = subprocess.run(args, capture_output=True, text=True)
        self.assertEqual(run.returncode, 0, run.stderr)
        out = self.run_review("--scores", path, "--score-protocol", "matrix-review")
        imported = {r["metric"]: r for r in rows(out / "observations.csv") if r["sample"] == "demo"}
        self.assertEqual(imported["lis"]["value"], "0.4375")
        self.assertEqual(imported["ipae_angstrom"]["value"], "6.75")
        self.assertEqual(imported["lis"]["evidence"], "synthetic")
        self.assertEqual(imported["lis"]["source_sha256"], hashlib.sha256((score / "examples/1rsu-confidence.json").read_bytes()).hexdigest())
        self.panel["score_token_chains"].reverse()
        self.assertFalse(self.run_review("--scores", path, "--score-protocol", "matrix-review",
                                         output="mismatched", expect_success=False).exists())

    def test_coordinate_handoff_checks_source_counts_and_namespace(self):
        source = self.panel["coordinate_reference"]
        contact = {"source_sha256": source["sha256"], "source_model": 1, "source_file": "1rsu.pdb",
                   "chain_pair": ["B", "P"], "cutoff_A_inclusive": 5.0, "residue_pair_count": 1,
                   "atom_pair_count": 2, "contacts": [{"minimum_distance_A": 3.0, "heavy_atom_pairs": 2}]}
        path = self.root / "contacts.json"
        path.write_text(json.dumps(contact), encoding="utf-8")
        out = self.run_review("--contacts", path)
        obs = {r["metric"]: r for r in rows(out / "observations.csv") if r["sample"] == "coordinates"}
        self.assertEqual(obs["heavy_atom_pairs"]["value"], "2")
        self.assertEqual(obs["closest_atom_distance"]["evidence"], "deposited")
        contact["atom_pair_count"] = 1
        path.write_text(json.dumps(contact), encoding="utf-8")
        self.assertFalse(self.run_review("--contacts", path, output="count-mismatch", expect_success=False).exists())
        contact["atom_pair_count"] = 2
        contact["chain_pair"] = ["A", "B"]
        path.write_text(json.dumps(contact), encoding="utf-8")
        self.assertFalse(self.run_review("--contacts", path, output="chain-mismatch", expect_success=False).exists())

    def test_self_comparison_cannot_be_labelled_a_prediction(self):
        source = self.panel["coordinate_reference"]["sha256"]
        metadata = {"source_sha256": source, "model": 1, "filename": "1rsu.pdb"}
        report = {"reference_kind": "experimental", "reference": metadata, "mobile": metadata}
        for section, chain, n in [("alignment", "B", 3), ("evaluation", "P", 1)]:
            report[section] = {"reference_chain": chain, "mobile_chain": chain, "matched_ca": n,
                               "ca_rmsd_angstrom": 0.0, "mapped_residues": [{}] * n}
        path = self.root / "comparison.json"
        path.write_text(json.dumps(report), encoding="utf-8")
        out = self.run_review("--pose", "identity", path)
        self.assertEqual(sum(r["sample"] == "identity" for r in rows(out / "observations.csv")), 4)
        self.panel["pose_samples"]["identity"]["evidence"] = "prediction"
        self.assertFalse(self.run_review("--pose", "identity", path, output="self", expect_success=False).exists())

    def test_all_upstream_verbatim_blobs_and_local_mappings(self):
        mapping = json.loads((SKILL / "references/source-map.json").read_text(encoding="utf-8"))
        paths = {entry["path"] for entry in mapping["entries"]}
        self.assertEqual(len(paths), len(mapping["entries"]))
        self.assertEqual({entry["path"] for entry in mapping["entries"] if entry["disposition"] == "verbatim"},
                         {"LICENSE.txt", "references/dossier-template.md", "references/honest-limits.md"})
        self.assertIn("scripts/sequence_profile.py", paths)
        for entry in mapping["entries"]:
            for target in entry["included_files"]:
                self.assertTrue((SKILL / target).is_file(), target)
            if entry["disposition"] == "verbatim":
                # Reconstitute Git's bytes on platforms with automatic checkout EOL conversion.
                data = (SKILL / entry["included_files"][0]).read_bytes().replace(b"\r\n", b"\n")
                header = f"blob {len(data)}\0".encode("ascii")
                self.assertEqual(hashlib.sha1(header + data).hexdigest(), entry["git_blob"], entry["path"])


if __name__ == "__main__":
    unittest.main()
