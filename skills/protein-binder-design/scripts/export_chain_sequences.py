"""Export deposited PDB SEQRES sequences and separately report observed coordinate residues."""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile

from structure_review import parse_pdb

THREE = "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR"
ONE = dict(zip(THREE.split(), "ACDEFGHIKLMNPQRSTVWY"))


def extract(path, requested, model):
    raw = path.read_bytes()
    lines = raw.decode("ascii").splitlines()
    chains = {chain: [] for chain in requested}
    lengths = {}
    for row in lines:
        if not row.startswith("SEQRES") or row[11:12].strip() not in chains:
            continue
        chain = row[11:12].strip()
        count = int(row[13:17])
        if chain in lengths and count != lengths[chain]:
            raise ValueError(f"Inconsistent declared SEQRES length for {chain!r}.")
        lengths[chain] = count
        if int(row[7:10]) != len(chains[chain]) + 1:
            raise ValueError(f"Missing or duplicate SEQRES row for {chain!r}.")
        chains[chain].append(row[19:70].split())
    _, sites, _ = parse_pdb(raw, model)
    result = []
    for chain, chunks in chains.items():
        names = [name for chunk in chunks for name in chunk]
        if not names or len(names) != lengths.get(chain):
            raise ValueError(f"Missing or incomplete SEQRES for author chain {chain!r}.")
        unknown = sorted(set(names) - ONE.keys())
        if unknown:
            raise ValueError(f"Non-canonical SEQRES components in {chain!r}: {unknown}. A residue mapping is required.")
        seq = "".join(ONE[x] for x in names)
        rows = [r for r in sites.values() if r["auth_asym_id"] == chain and r["record"] == "ATOM"]
        if not rows:
            raise ValueError(f"No ATOM residues for author chain {chain!r} in model {model}.")
        positions = [{k: row[k] for k in ("auth_seq_id", "insertion_code", "auth_comp_id", "segment")} for row in rows]
        result.append({"id": "chain-" + (chain or "blank"), "author_chain": chain,
                       "seqres": seq, "seqres_length": len(seq),
                       "sequence_sha256": hashlib.sha256(seq.encode("ascii")).hexdigest(),
                       "observed_atom_residues": positions})
    return {"source": path.name, "source_sha256": hashlib.sha256(raw).hexdigest(),
            "model_number": model, "chains": result,
            "selection": "Full SEQRES for FASTA. ATOM author identities for observed positions. HETATM excluded from this list."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdb", type=Path)
    parser.add_argument("--chain", action="append", required=True, help="PDB author chain ID, repeatable. Use @blank for blank.")
    parser.add_argument("--model", type=int, default=1, help="Deposited model number")
    parser.add_argument("--out", type=Path, required=True, help="New destination directory")
    args = parser.parse_args()
    chains = ["" if x == "@blank" else x for x in args.chain]
    if len(chains) != len(set(chains)) or any(len(x)>1 or (x and not x.isalnum()) for x in chains):
        parser.error("Supply distinct one-character alphanumeric PDB chain IDs or @blank.")
    try:
        data = extract(args.pdb, chains, args.model)
        if args.out.exists() or args.out.is_symlink():
            raise ValueError("Choose a new output directory.")
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=args.out.parent) as temp:
            staged = Path(temp) / "export"
            staged.mkdir()
            fasta = "".join(f">{r['id']}\n{r['seqres']}\n" for r in data["chains"])
            (staged / "chains.fasta").write_text(fasta, encoding="ascii")
            (staged / "chains.json").write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
            staged.rename(args.out)
        for record in data["chains"]:
            print(f"{record['id']}: {record['seqres_length']} in SEQRES, {len(record['observed_atom_residues'])} observed ATOM residues.")
    except (ValueError, KeyError, OSError) as exc:
        parser.exit(2, f"Export failed: {exc}\n")


if __name__ == "__main__":
    main()
