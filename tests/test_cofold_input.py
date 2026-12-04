"""Check the author-to-sequence mapping independently of any model installation."""
import hashlib
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from cofold_input import prepare_pair

EXAMPLES = ROOT / "skills" / "protein-binder-design" / "examples"


class SequenceMappingTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)
        self.partner = self.directory / "partner.fa"
        self.partner.write_bytes(b">prior_partner lab sample\r\nASD\r\n")
        self.target_fasta = self.directory / "target.fa"

    def test_supplied_construct_maps_missing_positions_and_blank_author_chain(self):
        source = EXAMPLES / "numbering.pdb"
        self.target_fasta.write_text(">construct\nAGCS\n", encoding="ascii")
        pair = prepare_pair(source, "@blank", 2, self.partner, self.target_fasta)
        self.assertEqual(pair["sequences"], [{"id": "A", "sequence": "AGCS"}, {"id": "B", "sequence": "ASD"}])
        m = pair["mapping"]
        self.assertEqual((m["source_model"], m["author_chain"]), (2, ""))
        self.assertEqual([(r["auth_seq_id"], r["insertion_code"], r["prediction_position"])
                          for r in m["observed_residues"]], [("-1", "", 2), ("7", "A", 4)])
        self.assertEqual(m["unobserved_positions"], [1, 3])
        self.assertEqual(m["source_sha256"], hashlib.sha256(source.read_bytes()).hexdigest())
        self.assertEqual(m["partner_fasta"]["id"], "prior_partner")
        self.assertEqual(m["partner_fasta"]["file_sha256"], hashlib.sha256(self.partner.read_bytes()).hexdigest())
        self.assertEqual(m["partner_fasta"]["sequence_sha256"], hashlib.sha256(b"ASD").hexdigest())
        self.assertEqual(m["target_fasta"]["id"], "construct")

    def test_coordinate_only_requires_continuity_and_labels_uncertainty(self):
        source = EXAMPLES / "numbering.pdb"
        pair = prepare_pair(source, "Q", 1, self.partner)
        self.assertEqual(pair["sequences"][0]["sequence"], "G")
        self.assertIn("terminal completeness unknown", pair["mapping"]["sequence_basis"])
        with self.assertRaisesRegex(ValueError, "unresolved"):
            prepare_pair(source, "@blank", 1, self.partner)
        for chain, model in [("missing", 1), ("Q", 8)]:
            with self.subTest(chain=chain, model=model), self.assertRaises(ValueError):
                prepare_pair(source, chain, model, self.partner)

    def test_pdb_declaration_preferred_and_ambiguous_alignment_refused(self):
        source = self.directory / "declared.pdb"
        atoms = (EXAMPLES / "numbering.pdb").read_bytes()
        source.write_bytes(b"SEQRES   1 Q    3  ALA GLY SER\n" + atoms)
        pair = prepare_pair(source, "Q", 1, self.partner)
        self.assertEqual(pair["sequences"][0]["sequence"], "AGS")
        self.assertEqual(pair["mapping"]["unobserved_positions"], [1, 3])
        self.assertEqual(pair["mapping"]["observed_residues"][0]["prediction_position"], 2)
        self.target_fasta.write_text(">target\nAG\n", encoding="ascii")
        with self.assertRaisesRegex(ValueError, "disagrees"):
            prepare_pair(source, "Q", 1, self.partner, self.target_fasta)
        source.write_bytes(b"SEQRES   1 Q    3  GLY GLY SER\n" + atoms)
        with self.assertRaisesRegex(ValueError, "Ambiguous"):
            prepare_pair(source, "Q", 1, self.partner)

    def test_nondeterministic_or_noncanonical_sequences_refused(self):
        source = self.directory / "modified.pdb"
        atoms = (EXAMPLES / "numbering.pdb").read_bytes()
        source.write_bytes(atoms.replace(b"ATOM      5  CA  GLY Q", b"HETATM    5  CA  MSE Q"))
        # The modified component is the only polymer residue on Q.
        with self.assertRaises(ValueError):
            prepare_pair(source, "Q", 1, self.partner)
        source.write_bytes(b"SEQRES   1 Q    2  GLY MSE\n" + atoms)
        with self.assertRaisesRegex(ValueError, "nonstandard"):
            prepare_pair(source, "Q", 1, self.partner)
        for fastatext in [">one\nAG\n>two\nSC\n", ">unknown\nAX\n"]:
            self.partner.write_text(fastatext, encoding="ascii")
            with self.subTest(fastatext=fastatext), self.assertRaises(ValueError):
                prepare_pair(EXAMPLES / "numbering.pdb", "Q", 1, self.partner)

    def test_supplied_construct_cannot_drop_an_explicitly_unobserved_residue(self):
        source = self.directory / "missing.pdb"
        source.write_bytes(b"REMARK 465     ALA Q     8\n" + (EXAMPLES / "numbering.pdb").read_bytes())
        self.target_fasta.write_text(">chain\nG\n", encoding="ascii")
        with self.assertRaisesRegex(ValueError, "disagree"):
            prepare_pair(source, "Q", 1, self.partner, self.target_fasta)
        self.target_fasta.write_text(">chain\nGA\n", encoding="ascii")
        pair = prepare_pair(source, "Q", 1, self.partner, self.target_fasta)
        self.assertEqual(pair["mapping"]["unobserved_positions"], [2])

    @unittest.skipUnless(importlib.util.find_spec("Bio"), "mmCIF support uses Biopython")
    def test_mmcif_deposited_positions_and_author_identifiers(self):
        source = self.directory / "custom.cif"
        atoms = (EXAMPLES / "numbering.cif").read_text(encoding="ascii")
        for category in [
            "_entity_poly_seq.entity_id\n_entity_poly_seq.num\n_entity_poly_seq.mon_id\n1 1 ALA\n1 2 SER\n1 3 GLY",
            "_pdbx_poly_seq_scheme.asym_id\n_pdbx_poly_seq_scheme.seq_id\n_pdbx_poly_seq_scheme.mon_id\n"
            "L 1 ALA\nL 2 SER\nL 3 GLY",
        ]:
            with self.subTest(category=category.splitlines()[0]):
                source.write_text(atoms.replace("loop_", f"loop_\n{category}\n#\nloop_", 1), encoding="ascii")
                pair = prepare_pair(source, "ALPHA", 7, self.partner)
                self.assertEqual(pair["sequences"][0]["sequence"], "ASG")
                self.assertEqual(pair["mapping"]["unobserved_positions"], [1, 3])
                row, = pair["mapping"]["observed_residues"]
                self.assertEqual((row["auth_asym_id"], row["auth_seq_id"], row["insertion_code"]), ("ALPHA", "45", "A"))
                self.assertEqual((row["label_asym_id"], row["label_seq_id"], row["prediction_position"]), ("L", "2", 2))
                with self.assertRaisesRegex(ValueError, "author chain"):
                    prepare_pair(source, "L", 7, self.partner)
        source.write_text(atoms, encoding="ascii")
        with self.assertRaisesRegex(ValueError, "target FASTA"):
            prepare_pair(source, "ALPHA", 7, self.partner)
        self.target_fasta.write_text(">construct\nASG\n", encoding="ascii")
        pair = prepare_pair(source, "ALPHA", 7, self.partner, self.target_fasta)
        self.assertEqual(pair["mapping"]["unobserved_positions"], [1, 3])


if __name__ == "__main__":
    unittest.main()
