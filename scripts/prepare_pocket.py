"""Export a deposited receptor, chain map and predictor inputs for the 1RSU crystal pair."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
CORE = ROOT / "skills" / "protein-binder-design"
sys.path.insert(0, str(CORE / "scripts"))
from export_chain_sequences import extract

PDB_HASH = "929e5249829134d8ef8488b1a8cb2efa0b8a5210ef19b4e558ce61557d7a0e5e"


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def prepare(out):
    """Stage the fixed example in a new directory and record every generated file."""
    source = CORE / "examples" / "1rsu.pdb"
    raw = source.read_bytes()
    if hashlib.sha256(raw).hexdigest() != PDB_HASH:
        raise ValueError("The deposited 1RSU example has changed.")
    chains = extract(source, ["B", "P"], 1)
    if out.exists() or out.is_symlink():
        raise ValueError("Choose a new output directory.")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "prepared"
        stage.mkdir()
        write_json(stage / "chains.json", chains)
        records = [(r["author_chain"], r["seqres"]) for r in chains["chains"]]
        rows = raw.decode("ascii").splitlines()
        receptor = [r for r in rows if (r.startswith("ATOM  ") and r[21:22] == "B")
                    or (r.startswith("SEQRES") and r[11:12] == "B")]
        (stage / "receptor-B.pdb").write_text("\n".join(receptor + ["TER", "END", ""]), encoding="ascii")
        (stage / "pair.fasta").write_text("".join(f">{c}\n{s}\n" for c, s in records), encoding="ascii")
        (stage / "chai.fasta").write_text("".join(f">protein|name={c}\n{s}\n" for c, s in records), encoding="ascii")
        boltz = ["version: 1", "sequences:"]
        for chain, seq in records:
            boltz.extend(["  - protein:", f"      id: {chain}", f"      sequence: {seq}", "      msa: empty"])
        (stage / "boltz.yaml").write_text("\n".join(boltz) + "\n", encoding="ascii")
        write_json(stage / "alphafold3.json", {"name": "1rsu_pair", "dialect": "alphafold3", "version": 1,
                   "modelSeeds": [1], "sequences": [{"protein": {"id": c, "sequence": s, "unpairedMsa": "",
                                                                   "pairedMsa": "", "templates": []}} for c, s in records]})
        write_json(stage / "protenix.json", [{"name": "1rsu_pair",
                   "sequences": [{"proteinChain": {"sequence": s, "count": 1}} for _, s in records]}])
        files = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(stage.iterdir())}
        write_json(stage / "manifest.json", {"pdb_id": "1RSU", "source_sha256": PDB_HASH,
                   "entity_order": ["B", "P"], "scope": "One chain pair from the deposited asymmetric unit",
                   "receptor_selection": "Chain B polymer ATOM and SEQRES only, retaining deposited author numbering and altlocs.",
                   "model_inputs": "Both deposited SEQRES sequences. No inference performed.",
                   "protenix_mapping": "Input entity 1 = B, entity 2 = P. Check chain IDs assigned by the backend.",
                   "sha256": files})
        stage.rename(out)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    try:
        prepare(args.out)
    except (OSError, ValueError) as exc:
        cli.exit(2, f"Preparation failed: {exc}\n")
    print(args.out / "manifest.json")
