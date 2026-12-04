"""Prepare or check a native OpenDDE co-folding job for the deposited 1RSU B/P pair."""

import argparse
import hashlib
import json
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
from prepare_pocket import CORE, PDB_HASH, extract, write_json
from cofold_input import opendde_job


def reference_input():
    source = CORE / "examples" / "1rsu.pdb"
    chains = extract(source, ["B", "P"], 1)
    if chains["source_sha256"] != PDB_HASH:
        raise ValueError("The packaged 1RSU coordinate checksum does not match the reference.")
    sequences = [{"id": chain["author_chain"], "sequence": chain["seqres"]} for chain in chains["chains"]]
    return opendde_job("1rsu_bp", sequences), chains


def prepare(directory, job, chains):
    if directory.exists() or directory.is_symlink():
        raise ValueError(f"Choose a new output directory: {directory}")
    directory.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=directory.parent) as temp:
        stage = Path(temp) / "opendde-input"
        stage.mkdir()
        write_json(stage / "input.json", job)
        write_json(stage / "chains.json", chains)
        write_json(stage / "manifest.json", {
            "coordinate_reference": "1RSU",
            "coordinate_sha256": chains["source_sha256"],
            "input_sha256": hashlib.sha256((stage / "input.json").read_bytes()).hexdigest(),
            "job": "1rsu_bp",
            "seed": 101,
            "requested_chain_ids": ["B", "P"],
            "selection": "One deposited receptor and one deposited peptide, using their full SEQRES sequences.",
        })
        stage.rename(directory)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path, help="Create a new directory with input.json, chains.json and manifest.json.")
    mode.add_argument("--check-input", type=Path, help="Compare an existing JSON job with the bundled 1RSU reference.")
    args = parser.parse_args()
    try:
        job, chains = reference_input()
        if args.check_input:
            existing = json.loads(args.check_input.read_text(encoding="utf-8"))
            if json.dumps(existing, sort_keys=True) != json.dumps(job, sort_keys=True):
                raise ValueError("The job differs from the packaged 1RSU fixed-sequence example.")
            print("Verified 1RSU B/P input, two protein entities, seed 101.")
        else:
            prepare(args.out, job, chains)
            print(args.out / "input.json")
    except (ValueError, OSError) as exc:
        parser.exit(2, f"OpenDDE preparation failed: {exc}\n")


if __name__ == "__main__":
    main()
