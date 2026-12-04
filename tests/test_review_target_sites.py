import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "skills/protein-binder-design/examples"
sys.path.insert(0, str(ROOT / "scripts"))
from review_target_sites import review


def group(name, sites):
    return {"name": name, "rationale": f"Check the recorded positions for {name}.", "sites": sites}


class TestSiteReview(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.out = self.root / "result"
        self.hypotheses = self.root / "requests.json"

    def request(self, *groups):
        self.hypotheses.write_text(json.dumps({"purpose": "Check deposited identifiers", "hypotheses": groups}),
                                   encoding="utf-8")

    def test_multiple_groups_and_numbering(self):
        model = self.root / "my target.pdb"
        lines = (FIXTURES / "numbering.pdb").read_text().splitlines()
        # Add an insertion variant of Q7 to model 1 only.
        line = next(row for row in lines if row.startswith("ATOM") and row[21] == "Q")
        lines.insert(lines.index("ENDMDL"), line[:6] + "   88" + line[11:26] + "A" + line[27:])
        model.write_text("\n".join(lines) + "\n", encoding="ascii")
        first = group("identity", [{"chain": "", "number": -1, "resname": "GLY"},
                                   {"chain": "", "number": 7, "insertion": "A", "resname": "TYR"},
                                   {"chain": "Q", "number": 31}])
        second = group("insertion variants", [{"chain": "Q", "number": "7"}, {"chain": "Q", "number": 7, "insertion": ""}])
        self.request(first, second, group("empty", []))
        review(model, self.hypotheses, self.out, 1)
        report = json.loads((self.out / "site-review.json").read_text())
        self.assertEqual(report["source_sha256"], hashlib.sha256(model.read_bytes()).hexdigest())
        self.assertTrue((self.out / report["coordinate_map"]).is_file())
        a, b, empty = report["hypotheses"]
        self.assertEqual([a["rationale"], b["rationale"]], [first["rationale"], second["rationale"]])
        self.assertEqual([s["status"] for s in a["sites"]], ["matched", "resname_mismatch", "missing"])
        self.assertEqual(a["sites"][1]["observed"][0]["auth_comp_id"], "SER")
        self.assertEqual([s["status"] for s in b["sites"]], ["ambiguous", "matched"])
        self.assertEqual({r["insertion_code"] for r in b["sites"][0]["observed"]}, {"", "A"})
        self.assertEqual(empty["sites"], [])
        with self.assertRaises(FileExistsError):
            review(model, self.hypotheses, self.out, 2)
        self.assertEqual(json.loads((self.out / "site-review.json").read_text())["source_model"], 1)

    @unittest.skipUnless(importlib.util.find_spec("Bio"), "mmCIF needs Biopython")
    def test_cif_uses_author_ids_and_retains_label_ids(self):
        self.request(group("chain names", [{"chain": "ALPHA", "number": 45, "resname": "SER"},
                                           {"chain": "L", "number": 2}]))
        review(FIXTURES / "numbering.cif", self.hypotheses, self.out, 7)
        report = json.loads((self.out / "site-review.json").read_text())
        self.assertEqual(report["source_model"], 7)
        matched, absent = report["hypotheses"][0]["sites"]
        self.assertEqual((matched["status"], absent["status"]), ("matched", "missing"))
        row, = matched["observed"]
        self.assertEqual((row["label_asym_id"], row["label_seq_id"], row["insertion_code"]), ("L", "2", "A"))

    def test_invalid_request_or_model_leaves_no_results(self):
        source = FIXTURES / "numbering.pdb"
        for groups in [(), (group("same", []), group("same", [])),
                       (group("bad", [{"chain": "Q", "number": True}]),),
                       (group("typo", [{"chain": "Q", "number": 7, "insertion_code": "Z"}]),)]:
            with self.subTest(groups=groups):
                self.request(*groups)
                with self.assertRaises(ValueError):
                    review(source, self.hypotheses, self.out, 1)
                self.assertFalse(self.out.exists())
        self.request(group("empty", []))
        with self.assertRaisesRegex(ValueError, "No coordinate records"):
            review(source, self.hypotheses, self.out, 99)
        self.assertEqual(list(self.root.iterdir()), [self.hypotheses])


if __name__ == "__main__":
    unittest.main()
