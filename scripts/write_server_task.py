"""Write a server job for a supplied sequence pair, a saved panel or an explicit demo."""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import shlex
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from server_profile import load_profile
from cofold_input import opendde_job, prepare_pair

METHODS = {
    "structure-prediction": ("esmfold2", "opendde"),
    "peptide-pose": ("rfdiffusion3", "rfd4-proteina"),
    "peptide-design": ("bindcraft2",),
    "candidate-review": ("binder-gauntlet",),
}


def posix_path(value):
    if not isinstance(value, str) or not value.startswith("/") or any(c in value for c in "\0\r\n"):
        raise ValueError(f"Use an absolute Linux server path: {value!r}")
    path = PurePosixPath(value)
    if ".." in path.parts:
        raise ValueError("Use resolved server paths.")
    return path


def choose(tools, task, requested):
    options = [name for name in METHODS[task] if name in tools]
    if requested:
        if requested not in options:
            raise ValueError(f"{requested!r} is not declared for {task}. Available: {', '.join(options) or 'none'}.")
        return requested
    if len(options) == 1:
        return options[0]
    if not options:
        raise ValueError(f"No deployment for {task}. Supported methods: {', '.join(METHODS[task])}.")
    raise ValueError("Choose --tool from the available methods: " + ", ".join(options))


def requested_pair(args):
    supplied = any(value is not None for value in (
        args.target, args.target_chain, args.target_model, args.target_fasta, args.partner_fasta,
    ))
    if args.task == "candidate-review":
        if args.demo_1rsu or supplied:
            raise ValueError("Candidate review reads --panel. Supply target coordinates with a structure-prediction job.")
        return None
    if args.demo_1rsu:
        if supplied:
            raise ValueError("Choose the demo or your own target inputs.")
        return None
    if args.task != "structure-prediction":
        raise ValueError("This job writer supplies a --demo-1rsu example for that task. "
                         "Review your own target and proposed sites with review_target_sites.py.")
    if args.target is None or args.target_chain is None or args.partner_fasta is None:
        raise ValueError("Supply --target, --target-chain and --partner-fasta, or explicitly choose --demo-1rsu.")
    return prepare_pair(args.target, args.target_chain, args.target_model if args.target_model is not None else 1,
                        args.partner_fasta, args.target_fasta)


def json_bytes(value):
    return (json.dumps(value, indent=2, allow_nan=False) + "\n").encode("utf-8")


def job(args):
    profile = load_profile(args.profile)
    instance = posix_path(args.skill_root)
    run = posix_path(args.run_dir)
    if args.task == "candidate-review":
        if not args.panel or bool(args.scores) != bool(args.score_protocol) or args.tool not in (None, "binder-gauntlet"):
            raise ValueError("Use --panel for candidate-review. Pair --scores with --score-protocol.")
        tool = "binder-gauntlet"
        entry = {"argv": [args.utility_python], "env": {}, "cwd": str(run)}
    else:
        if args.panel or args.scores or args.contacts or args.score_protocol:
            raise ValueError("Panel artifacts belong to --task candidate-review.")
        tool = choose(profile["tools"], args.task, args.tool)
        entry = profile["tools"][tool]
    if args.model_dir and tool != "esmfold2":
        raise ValueError("--model-dir selects a local ESMFold2 checkpoint.")
    posix_path(entry["cwd"])
    if run == instance or instance in run.parents:
        raise ValueError("Use a server run directory outside the installed skill.")
    code = instance / "skills" / tool
    results = run / "native"
    target = args.out
    if target.exists() or target.is_symlink():
        raise ValueError("Choose a new local job directory.")
    pair = requested_pair(args)
    exe = entry["argv"]
    cpu = args.utility_python
    steps = []
    assets = {}
    if pair is not None:
        assets["pair.json"] = json_bytes(pair)
    def step(label, cwd, argv):
        steps.append({"stage": label, "cwd": str(cwd), "argv": list(map(str, argv))})
    if tool == "binder-gauntlet":
        params = [cpu, code/"scripts/review_panel.py", posix_path(args.panel), "--out", run/"panel"]
        if args.scores:
            params += ["--scores",posix_path(args.scores),"--score-protocol",args.score_protocol]
        if args.contacts:
            params += ["--contacts",posix_path(args.contacts)]
        step("review-existing-candidates",run,params)
        step("report-outstanding-validation",run,[cpu,instance/"scripts/validation_gaps.py",run/"panel",
                                                  "--out",run/"validation.md"])
    elif tool == "esmfold2":
        model = args.model_dir or entry["env"].get("ESMFOLD2_MODEL_DIR")
        if not model:
            raise ValueError("Provide --model-dir or set ESMFOLD2_MODEL_DIR in the tool profile.")
        predict = [*exe, code/"scripts/fold_pocket.py", "predict", "--model-dir", posix_path(model), "--out", results]
        if pair is not None:
            predict.extend(["--pair-json", run/"inputs/pair.json"])
        else:
            predict.append("--demo-1rsu")
        step("predict-known-pair", entry["cwd"], predict)
        step("inventory-returned-chains", run, [cpu, instance/"skills/protein-binder-design/scripts/structure_review.py",
                                                results/"complex.cif", "--out", run/"coordinate-map"])
    elif tool == "opendde":
        if pair is None:
            step("prepare-known-pair", run, [cpu, code/"scripts/prepare_1rsu.py", "--out", run/"prepared"])
            source = run/"prepared/input.json"
            name = "1rsu_bp"
        else:
            name = pair["name"]
            assets["input.json"] = json_bytes(opendde_job(name, pair["sequences"]))
            source = run/"inputs/input.json"
        step("predict-known-pair", entry["cwd"], [*exe,"pred","-i",source,"-o",results,
                                                  "-n","opendde_v2","--use_msa","false","--use_template","false",
                                                  "--use_rna_msa","false","--sample","1","--step","25","--cycle","10"])
        predicted = results/name/"seed_101/predictions"/f"{name}_sample_0.cif"
        step("inventory-returned-chains",run,[cpu,instance/"skills/protein-binder-design/scripts/structure_review.py",
                                              predicted,"--out",run/"coordinate-map"])
    else:
        inputs = ROOT/"skills"/tool/"examples/1rsu"
        if tool == "bindcraft2":
            cfg = json.loads((inputs/"campaign.json").read_text(encoding="utf-8"))
            cfg["targets"][0]["target_path"] = str(run/"inputs/receptor.pdb")
            cfg["project_folder"] = str(results)
            assets["receptor.pdb"] = (inputs/"receptor.pdb").read_bytes()
            assets["campaign.json"] = (json.dumps(cfg,indent=2)+"\n").encode()
            step("generate-pocket-peptide", entry["cwd"], [*exe,"design",run/"inputs/campaign.json"])
            step("review-native-stages", run, [cpu,code/"scripts/review_bindcraft2.py",results,"--out",run/"stage-review"])
        else:
            rfd3 = tool == "rfdiffusion3"
            config = "design.json" if rfd3 else "conditions.json"
            coordinates = "complex.pdb" if rfd3 else "complex.cif"
            cfg = json.loads((inputs/config).read_text(encoding="utf-8"))
            cfg["streptag_pose"]["input"] = str(run/"inputs"/coordinates)
            assets[config] = (json.dumps(cfg,indent=2)+"\n").encode()
            assets[coordinates] = (inputs/coordinates).read_bytes()
            # Hydra string values need their own quoting in addition to shell token quoting.
            io = ["inputs=" + json.dumps(str(run/"inputs"/config)), "out_dir=" + json.dumps(str(results))]
            native = [*exe,"design",*io,"n_batches=1","diffusion_batch_size=1","prevalidate_inputs=true"] if rfd3 else [
                      *exe,*io,"num_replicates=1","~metrics","compile_lengths=null"]
            step("reconstruct-known-sequence-pose",entry["cwd"],native)
    case = "user-supplied panel" if tool == "binder-gauntlet" else "1RSU"
    spec = {"case": pair["name"] if pair is not None else case,
            "task": args.task, "method": tool, "declared_revision": entry.get("revision"),
            "skill_root": str(instance), "run_dir": str(run), "environment_keys": sorted(entry["env"]),
            "steps": steps, "input_sha256": {k: hashlib.sha256(v).hexdigest() for k,v in assets.items()}}
    if args.purpose is not None:
        spec["purpose"] = args.purpose
    q = shlex.quote
    script = ["#!/usr/bin/env bash", "set -euo pipefail", "",
              "# Generated for the declared Linux installation. The output directory must be new.",
              'job_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"',
              f"run_dir={q(str(run))}", 'mkdir -p -- "$(dirname -- "$run_dir")"', 'mkdir -- "$run_dir"',
              'exec > >(tee -a "$run_dir/job.log") 2>&1', 'cp -- "$job_dir/task.json" "$run_dir/task.json"']
    if assets:
        script.append('cp -R -- "$job_dir/inputs" "$run_dir/inputs"')
    for key,val in sorted(entry["env"].items()):
        script.append(f"export {key}={q(val)}")
    for stage in steps:
        script += ["", "# " + stage["stage"], "cd -- " + q(stage["cwd"]), shlex.join(stage["argv"])]
    script += ["", "printf '%s\\n' 'All scripted stages finished.'", ""]
    target.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as temp:
        staged = Path(temp)/"job"
        staged.mkdir()
        for name, data in assets.items():
            (staged/"inputs").mkdir(exist_ok=True)
            (staged/"inputs"/name).write_bytes(data)
        (staged/"task.json").write_text(json.dumps(spec,indent=2)+"\n",encoding="utf-8")
        (staged/"run.sh").write_bytes("\n".join(script).encode())
        (staged/"run.sh").chmod(0o755)
        staged.rename(target)
    return spec


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile",type=Path,required=True)
    parser.add_argument("--task",required=True,choices=METHODS)
    parser.add_argument("--tool",choices=[t for group in METHODS.values() for t in group])
    parser.add_argument("--skill-root",required=True,help="Absolute installed skill root on the Linux server")
    parser.add_argument("--run-dir",required=True,help="Fresh absolute analysis directory on the server")
    parser.add_argument("--model-dir",help="Existing ESMFold2 checkpoint directory on the server")
    parser.add_argument("--target",type=Path,help="Local target PDB or mmCIF for a known sequence pair")
    parser.add_argument("--target-chain",help="Exact target author chain ID; use @blank for an empty PDB chain")
    parser.add_argument("--target-model",type=int,help="Deposited model number (default 1 for own-target input)")
    parser.add_argument("--target-fasta",type=Path,help="Optional FASTA for the known target construct")
    parser.add_argument("--partner-fasta",type=Path,help="Single FASTA record for an existing candidate sequence")
    parser.add_argument("--purpose",help="Research question recorded verbatim as job metadata")
    parser.add_argument("--demo-1rsu",action="store_true",help="Use the bundled streptavidin demonstration inputs")
    parser.add_argument("--panel",help="Existing panel JSON on the server for candidate-review")
    parser.add_argument("--scores",help="Optional existing sample-keyed score CSV on the server")
    parser.add_argument("--score-protocol",help="Protocol ID in the provided panel for the score observations")
    parser.add_argument("--contacts",help="Optional existing coordinate contact report on the server")
    parser.add_argument("--utility-python",default="python3",help="Server Python for the bundled CPU tools")
    parser.add_argument("--out",type=Path,required=True,help="New local directory for the job files")
    args=parser.parse_args()
    try:
        spec=job(args)
    except (OSError, ValueError, KeyError, ImportError) as exc:
        parser.exit(2,f"Cannot write server job: {exc}\n")
    print(f"{spec['method']}: {args.out / 'run.sh'}")


if __name__ == "__main__":
    main()
