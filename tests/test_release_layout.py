"""Exercise portable installation and the taught PDB-to-FASTA workflow."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

REPO = Path(__file__).resolve().parents[1]
MODULES = ("bindcraft2", "rfdiffusion3", "rfd4-proteina", "binder-gauntlet", "de-novo-binder-scoring", "proteinmpnn", "foldseek")


class PortableInstallTests(unittest.TestCase):
    def run_cli(self, *args):
        return subprocess.run([sys.executable, "-B", *map(str, args)], capture_output=True, text=True, timeout=60)

    def test_project_layouts_and_independent_copies(self):
        with tempfile.TemporaryDirectory() as temp:
            project = Path(temp) / "test project"
            for agent, folder in [("claude-code", ".claude"), ("deepseek-harness", ".dsh"),
                                  ("codex", ".agents"), ("opencode", ".opencode")]:
                result = self.run_cli(REPO / "tools/install_skill.py", "--agent", agent, "--project", project)
                self.assertEqual(result.returncode, 0, result.stderr)
                parent = project / folder / "skills"
                self.assertEqual([p.name for p in parent.iterdir()], ["protein-binder-design"])
                installed = parent / "protein-binder-design"
                self.assertEqual((installed / "SKILL.md").read_bytes(), (REPO / "SKILL.md").read_bytes())
                for name in MODULES:
                    card = Path("skills") / name / "SKILL.md"
                    self.assertEqual((installed / card).read_bytes(), (REPO / card).read_bytes())

    def test_custom_single_install_can_repeat_and_protects_edits(self):
        with tempfile.TemporaryDirectory() as temp:
            cmd = [REPO / "tools/install_skill.py", "--dest", temp, "--skill", "protein-binder-design"]
            for _ in range(2):
                r = self.run_cli(*cmd)
                self.assertEqual(r.returncode, 0, r.stderr)
            root = Path(temp) / "protein-binder-design"
            self.assertFalse((Path(temp) / "bindcraft2").exists())
            (root / "SKILL.md").write_text("Local changes", encoding="utf-8")
            self.assertNotEqual(self.run_cli(*cmd).returncode, 0)
            self.assertEqual((root / "SKILL.md").read_text(), "Local changes")

    def test_1rsu_seqres_and_observed_atoms(self):
        skill = REPO / "skills/protein-binder-design"
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp) / "chains"
            cmd = [skill / "scripts/export_chain_sequences.py", skill / "examples/1rsu.pdb",
                   "--chain", "P", "--chain", "B", "--out", out]
            r = self.run_cli(*cmd)
            self.assertEqual(r.returncode, 0, r.stderr)
            data = json.loads((out / "chains.json").read_text())
            tag, receptor = data["chains"]
            self.assertEqual(tag["seqres"], "SNWSHPQFEK")
            self.assertEqual(tag["sequence_sha256"], hashlib.sha256(b"SNWSHPQFEK").hexdigest())
            self.assertEqual(len(tag["observed_atom_residues"]), 8)
            self.assertEqual(receptor["seqres_length"], 127)
            self.assertEqual((out / "chains.fasta").read_text(), (skill / "examples/sequence-profile.fasta").read_text())
            self.assertNotEqual(self.run_cli(*cmd).returncode, 0)
