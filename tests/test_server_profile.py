import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from server_profile import describe, load_profile


class InventoryTests(unittest.TestCase):
    def test_versions_launcher_tokens_and_optional_environment(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "profile.json"
            tool = {"argv": [sys.executable, "-B"], "cwd": temp, "revision": "lab build"}
            path.write_text(json.dumps({"tools": {"native-tool": tool}}), encoding="utf-8")
            profile = load_profile(path)
            self.assertEqual(profile["tools"]["native-tool"], {**tool, "env": {}})
            report = describe(profile, True)[0]
            self.assertEqual((report["executable_check"], report["cwd_check"]), ("found", "found"))

    def test_duplicate_tool_names_and_malformed_declarations(self):
        good = {"argv": ["/path/to/python"], "cwd": "/work"}
        invalid = [
            '{"tools": {"same": {}, "same": {}}}',
            json.dumps({"tools": {"tool": {**good, "argv": "python -B"}}}),
            json.dumps({"tools": {"tool": {**good, "cwd": "relative"}}}),
            json.dumps({"tools": {"tool": {**good, "env": {"BAD-KEY": "value"}}}}),
            json.dumps({"tools": {"tool": {**good, "files": {"checkpoint": "relative/model.pt"}}}}),
        ]
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "bad.json"
            for data in invalid:
                with self.subTest(data=data):
                    path.write_text(data, encoding="utf-8")
                    with self.assertRaises(ValueError):
                        load_profile(path)

    def test_local_check_does_not_run_declared_command(self):
        with tempfile.TemporaryDirectory() as temp:
            base = Path(temp)
            path = base / "profile.json"
            tool = {"argv": [sys.executable, "-c", "raise SystemExit(49)"], "cwd": temp,
                    "env": {"MARKER": "hidden-value"}}
            path.write_text(json.dumps({"tools": {"test": tool}}), encoding="utf-8")
            cmd = [sys.executable, "-B", str(ROOT/"tools/server_profile.py"), str(path), "--json", "--check-local"]
            result = subprocess.run(cmd, check=True, capture_output=True, text=True)
            self.assertNotIn("hidden-value", result.stdout)
            self.assertEqual(json.loads(result.stdout)[0]["executable_check"], "found")
            tool["argv"][0] = str(base / "missing-python")
            path.write_text(json.dumps({"tools": {"test": tool}}), encoding="utf-8")
            self.assertEqual(subprocess.run(cmd, capture_output=True).returncode, 1)

    def test_example_is_offline_and_requires_no_existing_paths(self):
        report = describe(load_profile(ROOT/"examples/server-profile.json"))
        self.assertEqual([row["tool"] for row in report], [
            "bindcraft2", "esmfold2", "opendde", "pocket-overlap", "rfd4-proteina", "rfdiffusion3"])
        self.assertTrue(all("executable_check" not in row for row in report))

    def test_file_checks_distinguish_existing_file_missing_file_and_directory(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            weights = root / "model weights.pt"
            weights.touch()
            path = root / "profile.json"
            files = {"weights": str(weights), "script": str(root / "missing.py"), "directory": temp}
            tool = {"argv": [sys.executable], "cwd": temp, "files": files}
            path.write_text(json.dumps({"tools": {"example": tool}}), encoding="utf-8")
            cmd = [sys.executable, "-B", str(ROOT/"tools/server_profile.py"), str(path), "--json", "--check-local"]
            result = subprocess.run(cmd, capture_output=True)
            self.assertEqual(result.returncode, 1)
            self.assertEqual(json.loads(result.stdout)[0]["file_checks"], {
                "weights": "found", "script": "missing-or-not-file", "directory": "missing-or-not-file"})
            tool["files"] = {"weights": str(weights)}
            path.write_text(json.dumps({"tools": {"example": tool}}), encoding="utf-8")
            self.assertEqual(subprocess.run(cmd, capture_output=True).returncode, 0)

    def test_discover_recognizes_named_executables_and_an_esmfold2_module_without_running_them(self):
        with tempfile.TemporaryDirectory() as temp:
            base = Path(temp)
            binary = base / ("opendde.exe" if os.name == "nt" else "opendde")
            binary.write_bytes(b"Not an actual program.")
            binary.chmod(0o755)
            models = base / "esm" / "models"
            models.mkdir(parents=True)
            for file in (models.parent / "__init__.py", models / "__init__.py"):
                file.write_text("raise RuntimeError('module import must not run')", encoding="utf-8")
            cli = [sys.executable, "-B", str(ROOT / "tools/server_profile.py"), "discover", "--bin-dir", temp]
            env = dict(os.environ, PYTHONPATH=temp)
            first = json.loads(subprocess.run(cli, check=True, capture_output=True, text=True, env=env).stdout)
            self.assertEqual(list(first["tools"]), ["opendde"])
            self.assertIsNotNone(first["discovery"]["esm"]["esm_package"])
            (models / "esmfold2.py").write_text("raise RuntimeError('unexpected import')", encoding="utf-8")
            report = base / "server.json"
            subprocess.run([*cli, "--out", report], check=True, capture_output=True, env=env)
            data = load_profile(report)
            self.assertEqual(data["tools"]["esmfold2"]["argv"], [sys.executable])
            self.assertEqual(Path(data["tools"]["opendde"]["argv"][0]), binary)
            self.assertEqual(data["discovery"]["gpu_status"], "unverified")
            self.assertEqual(data["discovery"]["checkpoint_status"], "unverified")


if __name__ == "__main__":
    unittest.main()
