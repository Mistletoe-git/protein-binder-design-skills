"""Check generated jobs against native inputs and execute a real CPU-only review job."""
from hashlib import sha256
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]


class ServerJobs(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.profile = self.base / "profile.json"
        names = ["bindcraft2","rfd4-proteina","rfdiffusion3","esmfold2","opendde"]
        data = {n: {"argv":["/opt/server tools/" + n], "cwd":"/srv/installed tools", "env":{}}
                for n in names}
        self.profile.write_text(json.dumps({"tools":data}),encoding="utf-8")

    def write(self, task, name, *extra, server="/srv/test project", run=None, expect=0):
        dest = self.base / name
        argv = [sys.executable,"-B",str(ROOT/"scripts/write_server_task.py"),"--profile",str(self.profile),
                "--task",task,"--skill-root",server,"--run-dir",str(run or "/scratch/1rsu pocket"),
                "--out",str(dest),*extra]
        result = subprocess.run(argv,text=True,capture_output=True)
        self.assertEqual(result.returncode,expect,result.stderr)
        return dest

    def test_native_configs_and_commands(self):
        for task, tool in [("structure-prediction","opendde"),("structure-prediction","esmfold2"),
                           ("peptide-pose","rfdiffusion3"),("peptide-pose","rfd4-proteina"),("peptide-design","bindcraft2")]:
            more = ["--model-dir","/srv/model data"] if tool=="esmfold2" else []
            folder = self.write(task,tool,"--tool",tool,"--demo-1rsu",*more)
            spec=json.loads((folder/"task.json").read_text())
            script=(folder/"run.sh").read_text()
            self.assertEqual(spec["method"],tool)
            for stage in spec["steps"]:
                self.assertIn(shlex.join(stage["argv"]),script)
            for filename,digest in spec["input_sha256"].items():
                self.assertEqual(sha256((folder/"inputs"/filename).read_bytes()).hexdigest(),digest)
            if tool=="bindcraft2":
                cfg=json.loads((folder/"inputs/campaign.json").read_text())
                self.assertEqual(cfg["targets"][0]["target_path"],"/scratch/1rsu pocket/inputs/receptor.pdb")
            if os.name=="posix":
                subprocess.run(["bash","-n",folder/"run.sh"],check=True)

    def test_ambiguity_and_absent_backend(self):
        self.write("structure-prediction","ambiguous",expect=2)
        self.profile.write_text('{"tools":{}}')
        self.write("peptide-design","absent","--tool","bindcraft2",expect=2)
        self.assertFalse((self.base/"absent").exists())

    @unittest.skipUnless(os.name=="posix" and shutil.which("bash"), "Requires a Linux/POSIX Bash execution host")
    def test_execute_screening_job_for_an_existing_panel(self):
        run=self.base/"actual panel result"
        source=ROOT/"skills/binder-gauntlet/examples/1rsu/panel.json"
        job=self.write("candidate-review","review job","--panel",str(source),"--utility-python",sys.executable,
                       server=str(ROOT),run=run)
        result=subprocess.run(["bash",job/"run.sh"],text=True,capture_output=True)
        self.assertEqual(result.returncode,0,result.stderr+result.stdout)
        followup=(run/"validation.md").read_text()
        self.assertIn("tag-review",followup)
        self.assertIn("matched_negative_control",followup)
        self.assertTrue((run/"panel/dossier.md").is_file())
        repeat=subprocess.run(["bash", job/"run.sh"],capture_output=True)
        self.assertNotEqual(repeat.returncode,0)


if __name__ == "__main__":
    unittest.main()
