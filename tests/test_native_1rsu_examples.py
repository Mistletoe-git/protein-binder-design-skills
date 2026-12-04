"""Check every input atom and the semantics of the three bundled native model examples."""
import importlib.util
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SKILLS = Path(__file__).resolve().parents[1] / "skills"
DEPOSITION = SKILLS / "protein-binder-design/examples/1rsu.pdb"


def pdb_atoms(file, author_offset=None):
    atoms = {}
    for row in file.read_text(encoding="ascii").splitlines():
        if not row.startswith("ATOM  ") or row[16] not in " A" or row[76:78].strip() in {"H", "D"}:
            continue
        chain = row[21]
        number = int(row[22:26]) + (author_offset or {}).get(chain, 0)
        key = chain, number, row[17:20], row[12:16].strip()
        if key in atoms:
            raise ValueError(f"Duplicate atom {key}")
        atoms[key] = tuple(float(row[i:i + 8]) for i in (30, 38, 46))
    return atoms


class NativeExampleTests(unittest.TestCase):
    def setUp(self):
        self.source = pdb_atoms(DEPOSITION)

    def test_rfd3_fixed_sequence_with_free_peptide_coordinates(self):
        folder = SKILLS / "rfdiffusion3/examples/1rsu"
        cfg = json.loads((folder / "design.json").read_text())["streptag_pose"]
        self.assertEqual(cfg["contig"], "B1-123,/0,P1-8")
        self.assertEqual(cfg["select_fixed_atoms"], "B1-123")
        self.assertIs(cfg["select_unfixed_sequence"], False)
        self.assertEqual(pdb_atoms(folder / cfg["input"], {"B": 12, "P": 1}), self.source)
        self.assertEqual(len(self.source), 996)

    @unittest.skipUnless(importlib.util.find_spec("gemmi"), "Gemmi is required for native CIF checks")
    def test_rfd4_coordinates_and_label_to_author_ids(self):
        import gemmi

        folder = SKILLS / "rfd4-proteina/examples/1rsu"
        cfg = json.loads((folder / "conditions.json").read_text())["streptag_pose"]
        self.assertEqual(cfg["contig"], "B1-123, /0, P1-8")
        self.assertEqual(cfg["conditions"]["C_SEQ"]["true"], [{"select": "sel('B')"}, {"select": "sel('P')"}])
        self.assertEqual(cfg["conditions"]["C_CRD"]["true"], [{"select": "sel('B') and not has_nan_coord()"}])
        block = gemmi.cif.read_file(str(folder / cfg["input"])).sole_block()
        rows = block.find("_atom_site.", ["label_asym_id", "label_seq_id", "auth_asym_id",
                          "auth_seq_id", "label_comp_id", "label_atom_id", "Cartn_x", "Cartn_y", "Cartn_z"])
        atoms = {}
        for chain, label, author_chain, author_id, comp, atom, x, y, z in rows:
            self.assertEqual(chain, author_chain)
            self.assertEqual(int(label) + {"B": 12, "P": 1}[chain], int(author_id))
            atoms[chain, int(author_id), comp, atom] = tuple(map(float, (x, y, z)))
        self.assertEqual(len(rows), len(atoms))
        self.assertEqual(atoms, self.source)

    def test_bindcraft2_prepared_receptor_and_observed_contact(self):
        skill = SKILLS / "bindcraft2"
        folder = skill / "examples/1rsu"
        cfg = json.loads((folder / "campaign.json").read_text())
        target, = cfg["targets"]
        self.assertEqual((target["chains"], target["hotspots"]), ("B", "B84"))
        self.assertEqual((cfg["modality"], cfg["binder_lengths"]), ("peptide", [12, 12]))
        self.assertEqual((cfg["max_trajectories"], cfg["number_of_final_designs"]), (1, 1))
        native = folder / target["target_path"]
        self.assertEqual(pdb_atoms(native), {k: v for k, v in self.source.items() if k[0] == "B"})
        arg = [v for k, v in self.source.items() if k[:3] == ("B", 84, "ARG")]
        peptide = [v for k, v in self.source.items() if k[0] == "P"]
        self.assertAlmostEqual(min(math.dist(a, b) for a in arg for b in peptide), 2.95, places=2)
        with tempfile.TemporaryDirectory() as scratch:
            generated = Path(scratch) / "regenerated.pdb"
            subprocess.run([sys.executable, "-B", str(skill / "scripts/prepare_1rsu_target.py"),
                            str(DEPOSITION), str(generated)], check=True, capture_output=True)
            self.assertEqual(generated.read_text(), native.read_text())


if __name__ == "__main__":
    unittest.main()
