"""Exercise fixed-pair preparation and local deployment boundaries for ESMFold2."""
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

ROOT = Path(__file__).resolve().parents[1]
RUNNER = ROOT / "skills/esmfold2/scripts/fold_pocket.py"


class EsmFold2PocketTests(unittest.TestCase):
    def run_cli(self, *args):
        return subprocess.run([sys.executable, "-I", "-B", str(RUNNER), *map(str, args)],
                              text=True, capture_output=True, timeout=30)

    def test_weight_free_input_and_protection(self):
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp) / "1RSU input"
            self.assertNotEqual(self.run_cli("prepare", "--out", out).returncode, 0)
            self.assertFalse(out.exists())
            result = self.run_cli("prepare", "--demo-1rsu", "--out", out)
            self.assertEqual(result.returncode, 0, result.stderr)
            data = json.loads((out / "input.json").read_text(encoding="utf-8"))
            chains = data["sequences"]
            self.assertEqual([(p["id"], len(p["sequence"])) for p in chains], [("B", 127), ("P", 10)])
            self.assertEqual(chains[1]["sequence"], "SNWSHPQFEK")
            self.assertEqual(data["pdb_sha256"], "929e5249829134d8ef8488b1a8cb2efa0b8a5210ef19b4e558ce61557d7a0e5e")
            self.assertFalse((out / "complex.cif").exists())
            self.assertNotEqual(self.run_cli("prepare", "--demo-1rsu", "--out", out).returncode, 0)

    def test_supplied_pair_and_mapping_survive_preparation(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            pair = root / "input pair.json"
            data = {"name": "user_pair", "sequences": [
                {"id": "A", "sequence": "GAS"}, {"id": "B", "sequence": "QE"}],
                "mapping": {"author_chain": "XX", "insertion_code": "C"}}
            pair.write_text(json.dumps(data), encoding="utf-8")
            out = root / "result"
            result = self.run_cli("prepare", "--pair-json", pair, "--out", out)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(json.loads((out / "input.json").read_text(encoding="utf-8")), data)

    def test_invalid_supplied_pairs_leave_no_output(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            pair = root / "pair.json"
            out = root / "result"
            good = {"id": "X", "sequence": "AGS"}
            invalid = ["{", "[]", json.dumps({"name": "../unsafe", "sequences": []})]
            for other in (good, {"id": "Y", "sequence": "AX"}, {"id": "", "sequence": "G"}, None):
                invalid.append(json.dumps({"name": "user_pair", "sequences": [good, other]}))
            invalid.append(json.dumps({"name": "user_pair", "sequences": [good]}))
            for text in invalid:
                with self.subTest(pair=text):
                    pair.write_text(text, encoding="utf-8")
                    result = self.run_cli("prepare", "--pair-json", pair, "--out", out)
                    self.assertEqual(result.returncode, 2, result.stderr)
                    self.assertFalse(out.exists())

    def test_prediction_receives_user_sequences_and_complex_id(self):
        spec = importlib.util.spec_from_file_location("test_esmfold2_driver", RUNNER)
        driver = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(driver)
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            pair = root / "pair.json"
            data = {"name": "user_pair", "sequences": [
                {"id": "A", "sequence": "GA"}, {"id": "B", "sequence": "T"}]}
            pair.write_text(json.dumps(data), encoding="utf-8")
            (root / "config.json").write_text("{}", encoding="utf-8")
            (root / "ccd.pkl").touch()
            pkg = MagicMock()
            pkg.ProteinInput.side_effect = dict
            pkg.StructurePredictionInput.side_effect = dict
            fold = pkg.ESMFold2InputBuilder.return_value.fold
            result = fold.return_value
            result.complex.chain_id = [0, 0, 1]
            result.complex.metadata.chain_lookup = {0: "A", 1: "B"}
            result.complex.to_mmcif.return_value = "data_mock\n"
            result.complex.plddt.tolist.return_value = [90, 90, 90]
            result.pae, result.ptm, result.iptm = None, 0.5, 0.4
            torch = MagicMock()
            torch.__version__ = "mock"
            out = root / "prediction"
            cmd = [str(RUNNER), "predict", "--pair-json", str(pair), "--model-dir", str(root), "--out", str(out)]
            with patch.dict(sys.modules, {"torch": torch, "esm.models.esmfold2": pkg}), \
                 patch.object(driver, "version", return_value="mock"), patch.dict(driver.os.environ), \
                 patch.object(sys, "argv", cmd):
                driver.main()
            self.assertEqual(fold.call_args.args[1]["sequences"], data["sequences"])
            self.assertEqual(fold.call_args.kwargs["complex_id"], "user_pair")
            run = json.loads((out / "run.json").read_text(encoding="utf-8"))
            self.assertEqual(run["complex_id"], "user_pair")

    def test_missing_model_and_ccd_do_not_publish_a_result(self):
        with tempfile.TemporaryDirectory() as temp:
            folder = Path(temp)
            cmd = ["predict", "--demo-1rsu", "--model-dir", folder, "--out", folder / "result"]
            self.assertIn("config.json", self.run_cli(*cmd).stderr)
            (folder / "config.json").write_text("{}", encoding="utf-8")
            self.assertIn("CCD file missing", self.run_cli(*cmd).stderr)
            self.assertFalse((folder / "result").exists())
            self.assertIn("positive loops", self.run_cli(*cmd, "--loops", "0").stderr)


if __name__ == "__main__":
    unittest.main()
