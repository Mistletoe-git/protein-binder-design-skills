"""Exercise exported 1RSU inputs and two readers through their public command lines."""
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
PDB = ROOT / "skills/protein-binder-design/examples/1rsu.pdb"
CROSSREFS = ROOT / "skills/uniprot/scripts/read_crossrefs.py"
SAMPLES = ROOT / "skills/proteinmpnn/scripts/read_samples.py"
RECEPTOR = ("MEAGITGTWYNQLGSTFIVTAGADGALTGTYESAVGNAESRYVLTGRYDSAPATDGSGTALGWTV"
            "AWKNNYRNAHSATTWSGQYVGGAEARINTQWLLTSGTTEANAWKSTLVGHDTFTKVKPSAAS")
PEPTIDE = "SNWSHPQFEK"


class PocketInputTests(unittest.TestCase):
    def cli(self, *args, ok=True):
        result = subprocess.run([sys.executable, "-B", *map(str, args)], capture_output=True, text=True, timeout=30)
        if ok:
            self.assertEqual(result.returncode, 0, result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0)
        return result

    def test_chain_identity_in_all_four_predictor_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "prepared inputs"
            self.cli(ROOT / "scripts/prepare_pocket.py", "--out", out)
            manifest = json.loads((out / "manifest.json").read_text())
            self.assertEqual(manifest["entity_order"], ["B","P"])
            self.assertEqual(manifest["source_sha256"], hashlib.sha256(PDB.read_bytes()).hexdigest())
            self.assertEqual(set(manifest["sha256"]), {p.name for p in out.iterdir()} - {"manifest.json"})
            for filename, digest in manifest["sha256"].items():
                self.assertEqual(digest, hashlib.sha256((out / filename).read_bytes()).hexdigest(), filename)

            seqs = [(item["author_chain"], item["seqres"]) for item in json.loads((out / "chains.json").read_text())["chains"]]
            self.assertEqual(seqs, [("B", RECEPTOR), ("P", PEPTIDE)])
            self.assertEqual((out / "pair.fasta").read_text().splitlines(), [">B", RECEPTOR, ">P", PEPTIDE])
            af3 = json.loads((out / "alphafold3.json").read_text())
            self.assertEqual((af3["dialect"], af3["version"]), ("alphafold3", 1))
            self.assertEqual(af3["modelSeeds"], [1])
            self.assertEqual(af3["sequences"], [
                {"protein":{"id":chain, "sequence":seq, "unpairedMsa":"", "pairedMsa":"", "templates":[]}}
                for chain,seq in seqs
            ])
            boltz = (out / "boltz.yaml").read_text().splitlines()
            expected = ["version: 1","sequences:"]
            for chain, seq in seqs:
                expected.extend(["  - protein:",f"      id: {chain}",f"      sequence: {seq}","      msa: empty"])
            self.assertEqual(boltz, expected)
            self.assertEqual((out / "chai.fasta").read_text().splitlines(),
                             [">protein|name=B",RECEPTOR,">protein|name=P",PEPTIDE])
            protenix = json.loads((out / "protenix.json").read_text())
            self.assertEqual(protenix[0]["sequences"],
                             [{"proteinChain":{"sequence":seq, "count":1}} for _, seq in seqs])
            self.assertIn("entity 1 = B, entity 2 = P", manifest["protenix_mapping"])

            source = PDB.read_text(encoding="ascii").splitlines()
            filtered = (out / "receptor-B.pdb").read_text(encoding="ascii").splitlines()
            self.assertEqual(filtered[-2:], ["TER", "END"])
            selected = [line for line in source if (line.startswith("ATOM  ") and line[21] == "B")
                        or (line.startswith("SEQRES") and line[11] == "B")]
            self.assertEqual(filtered[:-2], selected)
            self.assertTrue(any(line.startswith("ATOM") and line[16] == "B" for line in filtered))
            self.assertTrue(any(line.startswith("ATOM") and line[21] == "P" for line in source))
            before = (out / "manifest.json").read_bytes()
            self.cli(ROOT / "scripts/prepare_pocket.py", "--out", out, ok=False)
            self.assertEqual((out / "manifest.json").read_bytes(), before)

    def test_author_chain_dbref_and_uniprot_json(self):
        rows = json.loads(self.cli(CROSSREFS, PDB).stdout)
        observed = [(r["pdb_id"],r["author_chain"],r["database"],r["accession"],
                     r["pdb_begin"],r["pdb_end"],r["db_begin"],r["db_end"]) for r in rows]
        self.assertEqual(observed, [("1RSU","B","UNP","P22629","14","139","38","163"),
                                    ("1RSU","P","PDB","1RSU","0","9","0","9")])
        with tempfile.TemporaryDirectory() as tmp:
            saved = Path(tmp) / "record"
            fixture = {"primaryAccession":"P22629", "uniProtKBCrossReferences":[
                {"database":"Gene3D", "id":"example"},
                {"database":"PDB", "id":"1RSU", "properties":[{"key":"Method","value":"X-ray"},
                                                               {"key":"Chains","value":"B=38-163"}]},
            ]}
            saved.write_text(json.dumps(fixture), encoding="utf-8-sig")
            self.assertEqual(json.loads(self.cli(CROSSREFS,saved).stdout),
                             [{"accession":"P22629","pdb_id":"1RSU","properties":{"Method":"X-ray","Chains":"B=38-163"}}])
            for payload in ["DBREF1 1RSU B\n", "END\n", '{"primaryAccession"', '{"entryType":"fixture"}']:
                saved.write_text(payload)
                self.assertIn("Cross-reference error", self.cli(CROSSREFS, saved, ok=False).stderr)

    def test_mpnn_native_header_and_sampled_multichain_format(self):
        # The original ProteinMPNN writer emits these two different header layouts.
        native = "1rsu, score=1.1000, global_score=1.2500, fixed_chains=[], designed_chains=['B', 'P'], model_name=example, git_hash=fixture, seed=1"
        sampled = "T=0.1, sample=7, score=1.2000, global_score=1.3000, seq_recovery=1.0000"
        with tempfile.TemporaryDirectory() as tmp:
            file = Path(tmp) / "sample.fa"
            file.write_text(f">{native}\n{RECEPTOR}/{PEPTIDE}\n>{sampled}\n{RECEPTOR}/\n{PEPTIDE}\n")
            rows = list(csv.DictReader(io.StringIO(self.cli(SAMPLES,file).stdout)))
            self.assertEqual([(r["record"],r["segment"],r["sample"]) for r in rows],
                             [("1","1",""),("1","2",""),("2","1","7"),("2","2","7")])
            for i, row in enumerate(rows):
                seq = (RECEPTOR, PEPTIDE)[i % 2]
                self.assertEqual(row["sequence_sha256"], hashlib.sha256(seq.encode()).hexdigest())
                self.assertEqual(int(row["length"]), len(seq))
                self.assertEqual(row["source_header"], native if i < 2 else sampled)
            self.assertEqual((rows[0]["score"],rows[0]["global_score"]), ("1.1000","1.2500"))
            self.assertEqual((rows[2]["score"],rows[2]["global_score"]), ("1.2000","1.3000"))
            for payload in ["", "AA\n", ">sample\n", ">sample\nAB//CD\n", ">sample\nAB*\n"]:
                file.write_text(payload)
                self.assertIn("FASTA error", self.cli(SAMPLES,file,ok=False).stderr)


if __name__ == "__main__":
    unittest.main()

