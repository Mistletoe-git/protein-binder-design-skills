import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

SKILL = Path(__file__).resolve().parents[1] / "skills" / "rfdiffusion3"
spec = importlib.util.spec_from_file_location("rfd3_archive", SKILL / "scripts" / "archive_outputs.py")
reader = importlib.util.module_from_spec(spec)
spec.loader.exec_module(reader)


class RFD3ArchiveTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="rfd3 archive ")
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.data = self.root / "native output"
        self.out = self.root / "archive"
        shutil.copytree(SKILL / "examples" / "mock-output", self.data)
        self.cif = next(self.data.glob("*.cif.gz"))
        self.meta = next(self.data.glob("*.json"))
        self.ref = SKILL / "examples" / "reference" / "1rsu-excerpt.pdb"

    @unittest.skipUnless(importlib.util.find_spec("Bio"), "optional Biopython parser")
    def test_independent_installed_copy_and_byte_preservation(self):
        installed = self.root / "installed skills" / "rfdiffusion3"
        shutil.copytree(SKILL, installed)
        run = subprocess.run([sys.executable, "-B", "scripts/archive_outputs.py", "examples/mock-output",
                              "--reference", "examples/reference/1rsu-excerpt.pdb", "--out", str(self.out)],
                             cwd=installed, capture_output=True, text=True, timeout=30)
        self.assertEqual(run.returncode, 0, run.stderr)
        m = json.loads((self.out / "manifest.json").read_text())
        row, = m["samples"]
        self.assertEqual((row["pair_status"], row["coordinates"]["atom_site_rows"], row["seed_state"]),
                         ("complete", 4, "null"))
        self.assertEqual([(x["source_token"], x["output_token"]) for x in m["mappings"]], [("B84", "R1"), ("P8", "T1")])
        self.assertTrue(all(x["source_status"] == x["output_status"] == "matched" for x in m["mappings"]))
        self.assertEqual((self.out / "raw" / self.cif.name).read_bytes(), self.cif.read_bytes())
        self.assertEqual(m["input_reference"]["sha256"], hashlib.sha256(self.ref.read_bytes()).hexdigest())
        with self.assertRaises(FileExistsError):
            reader.archive(self.data, self.out)

    def test_missing_coordinate_seed_and_names(self):
        self.cif.unlink()
        self.meta.unlink()
        (self.data/"trial_group_3_model_12.json").write_text('{"seed": 7, "diffused_index_map": {"B84": "R1"}}')
        (self.data/"misspelled_model_final.json").write_text("{}")
        m = reader.archive(self.data, self.out)
        sample, = m["samples"]
        self.assertEqual((sample["batch_index"],sample["model_index"],sample["seed"]), (3, 12, 7))
        self.assertEqual(sample["pair_status"],"missing_coordinates")
        self.assertEqual(m["mappings"][0]["output_status"],"not_checked")
        self.assertEqual(m["ignored_entries"], ["misspelled_model_final.json"])

    @unittest.skipUnless(importlib.util.find_spec("Bio"), "optional Biopython parser")
    def test_trajectory_is_separate_and_missing_map_is_explicit(self):
        self.meta.unlink()
        trajectory = self.cif.with_name(self.cif.name.replace("_model_", "_denoised_model_"))
        shutil.copyfile(self.cif, trajectory)
        m = reader.archive(self.data, self.out)
        sample, = m["samples"]
        self.assertEqual(sample["pair_status"], "missing_metadata")
        self.assertEqual((sample["seed_state"], sample["mapping_state"]), ("absent", "absent"))
        self.assertEqual({f["role"] for f in sample["artifacts"]}, {"denoised", "coordinates"})

    @unittest.skipUnless(importlib.util.find_spec("Bio"), "optional Biopython parser")
    def test_ambiguous_reference_and_absent_destination(self):
        copy = self.root / "ins.pdb"
        line = next(l for l in self.ref.read_text().splitlines() if l.startswith("ATOM") and l[21] == "B")
        copy.write_text(line+"\n"+line[:26]+"A"+line[27:]+"\n")
        self.meta.write_text('{"diffused_index_map": {"B84": "Z19"}}')
        m = reader.archive(self.data, self.out, copy)
        self.assertEqual((m["mappings"][0]["source_status"],m["mappings"][0]["output_status"]), ("ambiguous","absent"))

    def test_duplicate_names_and_input_overwrite_rejected(self):
        (self.data / self.cif.name[:-3]).write_bytes(gzip.decompress(self.cif.read_bytes()))
        with self.assertRaisesRegex(ValueError, "Conflicting coordinates"):
            reader.archive(self.data,self.out)
        with self.assertRaises(FileExistsError):
            reader.archive(self.data,self.cif)
        self.assertFalse(self.out.exists())


if __name__ == "__main__":
    unittest.main()

