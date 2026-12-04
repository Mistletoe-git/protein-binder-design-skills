"""Prepare or predict a supplied pair of protein sequences or the deposited 1RSU example."""
import argparse
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import re
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
from prepare_pocket import CORE, PDB_HASH
from export_chain_sequences import extract


def pocket_input():
    source = CORE / "examples/1rsu.pdb"
    mapped = extract(source, ["B", "P"], 1)
    if mapped["source_sha256"] != PDB_HASH:
        raise ValueError("The 1RSU coordinate file differs from the deposited example.")
    return {"pdb": "1RSU", "pdb_sha256": PDB_HASH, "sequences": [
        {"id": c["author_chain"], "sequence": c["seqres"]} for c in mapped["chains"]]}


def user_pair(path):
    data = json.loads(path.read_text(encoding="utf-8-sig"))
    identifier = r"[A-Za-z0-9][A-Za-z0-9_.-]*"
    if not isinstance(data, dict) or not isinstance(data.get("name"), str) or not re.fullmatch(identifier, data["name"]):
        raise ValueError("The pair JSON needs a nonempty identifier in name.")
    chains = data.get("sequences")
    if not isinstance(chains, list) or len(chains) != 2:
        raise ValueError("The pair JSON needs two fixed protein sequences.")
    for chain in chains:
        if not isinstance(chain, dict) or not isinstance(chain.get("id"), str) or not re.fullmatch(identifier, chain["id"]):
            raise ValueError("Each sequence needs a chain identifier.")
        if not isinstance(chain.get("sequence"), str) or not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", chain["sequence"]):
            raise ValueError("Supply a nonempty sequence of uppercase, standard amino acids for each chain.")
    if chains[0]["id"] == chains[1]["id"]:
        raise ValueError("The supplied sequences need distinct chain identifiers.")
    return data


def save_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def prediction(stage, data, args):
    model_dir = args.model_dir.resolve()
    config = model_dir / "config.json"
    if not config.is_file():
        raise ValueError("--model-dir must contain a local ESMFold2 config.json and checkpoint.")
    ccd_path = (args.ccd or model_dir / "ccd.pkl").resolve()
    if not ccd_path.is_file():
        raise ValueError("Local CCD file missing. Pass --ccd /path/to/ccd.pkl.")
    os.environ["HF_HUB_OFFLINE"] = "1"
    os.environ["ESMCFOLD_CCD_PATH"] = str(ccd_path)
    import torch
    from esm.models.esmfold2 import ESMFold2InputBuilder, EsmFold2Model, ProteinInput, StructurePredictionInput

    native_input = StructurePredictionInput(sequences=[
        ProteinInput(id=p["id"], sequence=p["sequence"]) for p in data["sequences"]])
    complex_id = data.get("name", "1rsu_pair")
    model = EsmFold2Model.from_pretrained(str(model_dir), device=args.device, local_files_only=True).eval()
    with torch.inference_mode():
        result = ESMFold2InputBuilder().fold(
            model, native_input, num_loops=args.loops, num_sampling_steps=args.steps,
            num_diffusion_samples=1, seed=args.seed, complex_id=complex_id)
    (stage / "complex.cif").write_text(result.complex.to_mmcif(), encoding="utf-8")
    chain_names = result.complex.metadata.chain_lookup
    tokens = [chain_names[int(i)] for i in result.complex.chain_id]
    expected = [p["id"] for p in data["sequences"] for _ in p["sequence"]]
    if tokens != expected:
        raise ValueError(f"The predicted token order differs from the input chain mapping for {complex_id}.")
    if result.pae is not None and tuple(result.pae.shape) != (len(tokens), len(tokens)):
        raise ValueError(f"The predicted PAE dimensions differ from the input token mapping for {complex_id}.")
    save_json(stage / "confidence.json", {
        "evidence": "prediction", "model": "ESMFold2", "token_chain_ids": tokens,
        "ptm": result.ptm, "iptm": result.iptm,
        "plddt_native": result.complex.plddt.tolist(),
        "pae": None if result.pae is None else result.pae.tolist()})
    save_json(stage / "run.json", {
        "backend": "esm", "esm_version": version("esm"), "torch_version": torch.__version__, "complex_id": complex_id,
        "model_directory": str(model_dir), "config_sha256": hashlib.sha256(config.read_bytes()).hexdigest(),
        "ccd_file": str(ccd_path), "device": args.device, "seed": args.seed, "num_loops": args.loops,
        "num_sampling_steps": args.steps, "num_diffusion_samples": 1, "msa": "single sequence per chain",
        "input_sha256": hashlib.sha256((stage / "input.json").read_bytes()).hexdigest(),
        "mmcif_sha256": hashlib.sha256((stage / "complex.cif").read_bytes()).hexdigest()})


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    action = cli.add_subparsers(dest="command", required=True)
    prepare = action.add_parser("prepare", help="Write the two labeled protein sequences without weights.")
    predict = action.add_parser("predict", help="Run one structure prediction with local ESMFold2 weights.")
    for parser in (prepare, predict):
        parser.add_argument("--out", type=Path, required=True, help="Fresh output directory.")
        source = parser.add_mutually_exclusive_group(required=True)
        source.add_argument("--pair-json", type=Path, help="Supplied fixed sequence pair with name and sequences.")
        source.add_argument("--demo-1rsu", action="store_true", help="Use the deposited 1RSU example pair.")
    predict.add_argument("--model-dir", type=Path, required=True, help="Local ESMFold2 checkpoint directory.")
    predict.add_argument("--ccd", type=Path, help="Local Biohub CCD pickle. Defaults to MODEL_DIR/ccd.pkl.")
    predict.add_argument("--device", default="cuda", help="PyTorch device available to this process.")
    predict.add_argument("--loops", type=int, default=20, help="ESMFold2 folding loops (default 20).")
    predict.add_argument("--steps", type=int, default=100, help="Diffusion steps (default 100).")
    predict.add_argument("--seed", type=int, default=0, help="Seed for input preparation and folding (default 0).")
    args = cli.parse_args()
    try:
        if args.command == "predict" and (min(args.steps, args.loops) < 1 or not 0 <= args.seed < 2**32):
            raise ValueError("Use positive loops and steps and a seed in [0, 2**32).")
        if args.out.exists() or args.out.is_symlink():
            raise ValueError("Choose a fresh output directory.")
        data = user_pair(args.pair_json) if args.pair_json is not None else pocket_input()
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=args.out.parent) as tmp:
            stage = Path(tmp) / "result"
            stage.mkdir()
            save_json(stage / "input.json", data)
            if args.command == "predict":
                prediction(stage, data, args)
            stage.rename(args.out)
    except (ValueError, ImportError, OSError, RuntimeError) as exc:
        cli.exit(2, f"ESMFold2 {args.command} failed: {exc}\n")
    print(args.out)


if __name__ == "__main__":
    main()
