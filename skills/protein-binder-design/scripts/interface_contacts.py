"""Measure observed heavy-atom contacts between two specified protein chains."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import io
import json
import math
from pathlib import Path
import sys
import warnings

from structure_review import parse_cif, parse_pdb, sha256

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "binder-hotspot-selection" / "scripts"))
IDENTITY = ("auth_asym_id", "auth_seq_id", "insertion_code", "auth_comp_id",
            "label_asym_id", "label_seq_id", "label_comp_id", "segment")
FIELDS = tuple(f"{side}_{name}" for side in ("left", "right") for name in IDENTITY) + (
    "left_atom", "right_atom", "minimum_distance_A", "heavy_atom_pairs")


def normalized_insertion(value):
    return "" if value in {None, "?", "."} else value


def analyze(source, chain_ids, model_number, cutoff):
    if len(chain_ids) != 2 or chain_ids[0] == chain_ids[1]:
        raise ValueError("Specify two distinct author chain IDs")
    if not math.isfinite(cutoff) or cutoff <= 0 or model_number < 1:
        raise ValueError("The model number and finite distance cutoff must be positive")
    try:
        import Bio
        from Bio.PDB import Chain, MMCIFParser, Model, NeighborSearch, PDBParser
        from Bio.PDB.PDBExceptions import PDBConstructionException
        from Bio.PDB.Polypeptide import is_aa
        from inspect_structure import _evaluated_model
    except ImportError as exc:
        raise ValueError("Use an environment with Biopython 1.84+ and NumPy for contact analysis") from exc
    raw = source.read_bytes()
    extension = source.suffix.lower()
    if extension in {".pdb", ".ent"}:
        models, inventory, snapshot = parse_pdb(raw, model_number)
        parser = PDBParser(PERMISSIVE=False)
        component = "auth_comp_id"
    elif extension in {".mmcif", ".cif"}:
        models, inventory, snapshot = parse_cif(raw, model_number)
        parser = MMCIFParser(auth_chains=True, auth_residues=True)
        component = "label_comp_id"
    else:
        raise ValueError("Expected an uncompressed PDB or mmCIF file")
    if model_number not in models or not inventory:
        raise ValueError(f"No coordinates in requested source model {model_number}; available: {models}")
    # Resolve report rows to the exact coordinate-file namespace; fail on ambiguous
    # TER segments or colliding author identities in different mmCIF label chains.
    observed = {}
    for row in inventory.values():
        if row["record"] != "ATOM" or row["auth_asym_id"] not in chain_ids:
            continue
        if row["auth_seq_id"] in {None, ".", "?"}:
            raise ValueError("Missing author residue identifier for the requested chain")
        key = (row["auth_asym_id"], int(row["auth_seq_id"]), normalized_insertion(row["insertion_code"]), row[component])
        if key in observed:
            raise ValueError(f"Ambiguous source residue identity {key!r}")
        observed[key] = {name: row[name] for name in IDENTITY}
    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("always")
        try:
            structure = parser.get_structure("observed", io.StringIO(snapshot.decode("utf-8")))
        except (PDBConstructionException, TypeError) as exc:
            raise ValueError(f"Unable to resolve coordinate identities: {exc}") from exc
    notes = [str(w.message) for w in captured]
    selected = Model.Model(0)
    exclusions = {}
    for chain_id in chain_ids:
        parsed_id = " " if chain_id == "" else chain_id
        if parsed_id not in structure[0]:
            raise ValueError(f"No coordinates for author chain {chain_id!r} in model {model_number}")
        output_chain = Chain.Chain(parsed_id)
        omitted = Counter()
        for residue in structure[0][parsed_id]:
            if residue.id[0] != " " or not is_aa(residue, standard=False):
                omitted[residue.resname] += 1
                continue
            output_chain.add(residue.copy())
        if not len(output_chain):
            raise ValueError(f"No recognized ATOM amino-acid residues in chain {chain_id!r}")
        selected.add(output_chain)
        exclusions[chain_id] = dict(sorted(omitted.items()))
    evaluated, transformations = _evaluated_model(selected, notes)
    chains = []
    chains_info = {}
    for chain_id in chain_ids:
        atoms = []
        excluded_occupancy = 0
        parsed_id = " " if chain_id == "" else chain_id
        if parsed_id not in evaluated[0]:
            raise ValueError(f"No heavy atoms in chain {chain_id!r}")
        for residue in evaluated[0][parsed_id]:
            _, number, insertion = residue.id
            key = (chain_id, number, insertion.strip(), residue.resname)
            if key not in observed:
                raise ValueError(f"Parser cannot map residue back to source {key!r}")
            for atom in residue:
                if atom.occupancy is None or not math.isfinite(atom.occupancy) or atom.occupancy < 0:
                    raise ValueError(f"Invalid occupancy for {key!r} atom {atom.name}")
                if atom.occupancy == 0:
                    excluded_occupancy += 1
                    continue
                if atom.element in {"X", "", "T"}:
                    raise ValueError(f"Unsupported atom element {atom.element!r} for {key!r}")
                atoms.append(atom)
        if not atoms:
            raise ValueError(f"No positive-occupancy heavy atoms in chain {chain_id!r}")
        chains.append(atoms)
        chains_info[chain_id] = {"included_heavy_atoms": len(atoms), "zero_occupancy_atoms_excluded": excluded_occupancy,
                                 "residues_excluded_by_component": exclusions[chain_id]}
    lookup = NeighborSearch(chains[1])
    pairs = {}
    for left in chains[0]:
        for right in lookup.search(left.coord, cutoff):
            distance = math.dist(left.coord, right.coord)
            if distance > cutoff:
                continue
            identifiers = []
            for chain_id, atom in zip(chain_ids, (left, right)):
                residue = atom.get_parent()
                identifiers.append((chain_id, residue.id[1], residue.id[2].strip(), residue.resname))
            pair = tuple(identifiers)
            nearest = (distance, left.name, right.name)
            if pair not in pairs:
                pairs[pair] = [nearest, 0]
            pairs[pair][0] = min(pairs[pair][0], nearest)
            pairs[pair][1] += 1
    rows = []
    for (left_key, right_key), (nearest, count) in sorted(pairs.items()):
        distance, left_atom, right_atom = nearest
        row = {f"{side}_{field}": value for side, key in (("left", left_key), ("right", right_key))
               for field, value in observed[key].items()}
        row.update(left_atom=left_atom, right_atom=right_atom, minimum_distance_A=distance, heavy_atom_pairs=count)
        rows.append(row)
    return {"schema_version": "1.0", "source_file": source.name, "source_sha256": sha256(raw),
            "source_model": model_number, "chain_pair": list(chain_ids), "cutoff_A_inclusive": cutoff,
            "engine": f"Bio.PDB.NeighborSearch / Biopython {Bio.__version__}", "chain_inventory": chains_info,
            "selection": "Recognized amino acids in ATOM records; positive-occupancy heavy atoms only.",
            "altloc_policy": "One label per residue, highest mean heavy-atom occupancy, lexical tie break. Shared blank atoms retained; no mixing of other labels.",
            "altloc_resolutions": transformations["altloc_resolutions"], "warnings": notes,
            "residue_pair_count": len(rows), "atom_pair_count": sum(row["heavy_atom_pairs"] for row in rows),
            "contacts": rows}


def export_report(report, out):
    out.mkdir(parents=True, exist_ok=False)
    with (out / "contacts.csv").open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(report["contacts"])
    with (out / "contacts.json").open("x", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write("\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--left-chain", required=True, help="author chain ID; use @blank for a blank PDB chain")
    parser.add_argument("--right-chain", required=True, help="author chain ID; use @blank for a blank PDB chain")
    parser.add_argument("--model", type=int, default=1, help="deposited model number (default: 1)")
    parser.add_argument("--cutoff", type=float, default=5.0, help="inclusive heavy-atom distance in angstroms (default: 5)")
    parser.add_argument("--out", type=Path, required=True, help="new output directory")
    args = parser.parse_args(argv)
    is_pdb = args.source.suffix.lower() in {".pdb", ".ent"}
    chain_ids = ["" if is_pdb and val == "@blank" else val for val in (args.left_chain, args.right_chain)]
    try:
        report = analyze(args.source, chain_ids, args.model, args.cutoff)
        export_report(report, args.out)
    except (OSError, ValueError, KeyError, IndexError) as exc:
        parser.exit(2, f"Contact analysis failed: {exc}\n")
    print(f"{report['residue_pair_count']} residue pairs, {report['atom_pair_count']} atom pairs; {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

