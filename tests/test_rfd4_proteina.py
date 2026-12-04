import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SKILL = Path(__file__).resolve().parents[1] / "skills/rfd4-proteina"
CLI = SKILL / "scripts/import_result.py"
SOURCE = SKILL / "examples/strep_tag_generated.cif"


@unittest.skipUnless(importlib.util.find_spec("gemmi"), "RFD4-Proteina importer requires Gemmi")
class ResultImportTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.work = Path(folder.name)
        self.raw = SOURCE.read_bytes()

    def run_import(self, path, destination, chain="P"):
        return subprocess.run([sys.executable,"-B",str(CLI),str(path),"--chain",chain,"--out",str(destination)],
                              text=True,capture_output=True,timeout=20)

    def test_coordinate_identity_sequence_and_hashes(self):
        out = self.work / "an import"
        run = self.run_import(SOURCE,out)
        self.assertEqual(run.returncode,0,run.stderr)
        report = json.loads((out/"provenance.json").read_text())
        self.assertEqual((out/"result.cif").read_bytes(),self.raw)
        self.assertEqual((out/"observed.fasta").read_text().splitlines(),[">observed_chain","WSHPQFEK"])
        self.assertEqual(report["coordinate_sha256"],hashlib.sha256(self.raw).hexdigest())
        self.assertEqual(report["fasta_sha256"],hashlib.sha256((out/"observed.fasta").read_bytes()).hexdigest())
        self.assertEqual(report["atom_rows"],91)
        self.assertEqual([v["auth_seq_id"] for v in report["observed_residues"]],list(map(str,range(2,10))))
        self.assertEqual(report["origin"],"input_declares_synthetic_adapter_fixture")
        self.assertIsNone(report["checkpoint"])

    def test_compressed_source_and_existing_output(self):
        path = self.work / "tag_generated.cif.gz"
        data = gzip.compress(self.raw)
        path.write_bytes(data)
        out = self.work / "export"
        self.assertEqual(self.run_import(path,out).returncode,0)
        meta = json.loads((out/"provenance.json").read_text())
        self.assertEqual(meta["input_sha256"],hashlib.sha256(data).hexdigest())
        self.assertNotEqual(meta["input_sha256"],meta["coordinate_sha256"])
        before = (out/"provenance.json").read_bytes()
        self.assertEqual(self.run_import(path,out).returncode,2)
        self.assertEqual((out/"provenance.json").read_bytes(),before)

    def test_bad_chain_or_renamed_input(self):
        for filename,chain in [("input.cif","P"),("tag_generated.cif","absent")]:
            with self.subTest(filename=filename):
                path=self.work/filename
                path.write_bytes(self.raw)
                dest=self.work/"never-created"
                self.assertEqual(self.run_import(path,dest,chain).returncode,2)
                self.assertFalse(dest.exists())

    def test_zstd_round_trip_and_invalid_stream(self):
        try:
            from compression import zstd
            compress = zstd.compress
        except ImportError:
            try:
                import zstandard
                compress = zstandard.ZstdCompressor().compress
            except ImportError:
                self.skipTest("Zstd codec unavailable")
        path = self.work / "tag_generated.cif.zst"
        path.write_bytes(compress(self.raw))
        dest = self.work / "zstd-import"
        success = self.run_import(path, dest)
        self.assertEqual(success.returncode,0,success.stderr)
        self.assertEqual((dest/"result.cif").read_bytes(),self.raw)
        path.write_bytes(b"this is not a Zstd frame")
        failure = self.run_import(path, self.work/"unused")
        self.assertEqual(failure.returncode,2)
        self.assertNotIn("Traceback",failure.stderr)

    def test_reject_invalid_scientific_records(self):
        lines=self.raw.decode("ascii").splitlines()
        start=next(i for i,v in enumerate(lines) if v.startswith("ATOM "))
        for issue in ("nan","duplicate","mutation","gap","second-model","truncated"):
            with self.subTest(issue=issue):
                content=lines.copy()
                row=content[start].split()
                if issue=="nan":
                    row[9]="nan"
                elif issue=="duplicate":
                    content.insert(start,content[start])
                elif issue=="mutation":
                    row[5]="ALA"
                elif issue=="gap":
                    content=[v for v in content if not(v.startswith("ATOM ") and v.split()[8]=="4")]
                elif issue=="second-model":
                    row[14]="2"
                else:
                    row.pop()
                content[start]=" ".join(row)
                path=self.work/"bad_generated.cif"
                path.write_text("\n".join(content)+"\n")
                dest=self.work/"never-created"
                result=self.run_import(path,dest)
                self.assertEqual(result.returncode,2,result.stderr)
                self.assertFalse(dest.exists())


if __name__=="__main__":
    unittest.main()
