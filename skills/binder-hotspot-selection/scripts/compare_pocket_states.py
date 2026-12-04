"""Compare Strep-tag II (1RSU) and biotin (1STP) at one streptavidin binding site."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


MODULE = Path(__file__).resolve().parents[1]
TAG_FILE = MODULE.parent / "protein-binder-design" / "examples" / "1rsu.pdb"
BIOTIN_FILE = MODULE / "references" / "1stp-pocket-reference.pdb"
TAG_HASH = "929e5249829134d8ef8488b1a8cb2efa0b8a5210ef19b4e558ce61557d7a0e5e"
BIOTIN_HASH = "af28bb9c523ab6da358bba93f7be8292e9bb8157990ff82049c98740358869ae"


def coordinates(path, expected_hash, receptor_chain):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != expected_hash:
        raise ValueError(f"Coordinate fingerprint differs for {path.name}")
    receptor, partner = {}, {}
    for line in raw.decode("ascii").splitlines():
        record = line[:6].strip()
        if record not in {"ATOM", "HETATM"}:
            continue
        chain, residue = line[21], line[17:20]
        number, insertion = int(line[22:26]), line[26].strip()
        atom = line[12:16].strip()
        if record == "ATOM" and chain == receptor_chain and atom == "CA":
            # Matched author positions in the aligned P22629 sequence. Omit the mobile lid.
            if not (14 <= number <= 139) or 45 <= number <= 52:
                continue
            dest, key = receptor, (number, insertion, residue)
        elif (record == "ATOM" and chain == "P") or (
            record == "HETATM" and (chain, number, residue) == ("A", 300, "BTN")
        ):
            if line[76:78].strip() in {"H", "D"}:
                continue
            dest, key = partner, (chain, number, insertion, residue, atom)
        else:
            continue
        rank = (-float(line[54:60]), line[16])
        if key not in dest or rank < dest[key][0]:
            xyz = tuple(float(line[i:i + 8]) for i in (30, 38, 46))
            dest[key] = (rank, xyz)

    return ({key: value[1] for key, value in receptor.items()},
            {key: value[1] for key, value in partner.items()})


def atom_label(key):
    chain, number, insertion, residue, atom = key
    return f"{residue} {chain}{number}{insertion} {atom}"


def compare():
    mobile, tag = coordinates(TAG_FILE, TAG_HASH, "B")
    fixed, biotin = coordinates(BIOTIN_FILE, BIOTIN_HASH, "A")
    match = sorted(mobile.keys() & fixed.keys())
    x = np.array([mobile[key] for key in match])
    y = np.array([fixed[key] for key in match])
    x0, y0 = x.mean(axis=0), y.mean(axis=0)
    u, _, vt = np.linalg.svd((x - x0).T @ (y - y0))
    handedness = np.sign(np.linalg.det(u @ vt))
    rotation = u @ np.diag([1.0, 1.0, handedness]) @ vt
    residuals = (x - x0) @ rotation - (y - y0)
    rmsd = np.sqrt(np.mean(np.sum(residuals ** 2, axis=1)))

    tag_ids, biotin_ids = sorted(tag), sorted(biotin)
    aligned_tag = (np.array([tag[key] for key in tag_ids]) - x0) @ rotation + y0
    fixed_biotin = np.array([biotin[key] for key in biotin_ids])
    distances = np.linalg.norm(aligned_tag[:, None] - fixed_biotin, axis=2)
    i, j = np.unravel_index(distances.argmin(), distances.shape)
    cutoff = 2.0
    return {
        "mobile_structure": "1RSU author B (streptavidin) and P (Strep-tag II)",
        "fixed_structure": "1STP author A (streptavidin) and BTN A300 (biotin)",
        "matched_receptor_ca": len(match),
        "receptor_ca_rmsd_A": round(float(rmsd), 3),
        "tag_heavy_atoms": len(tag_ids),
        "biotin_heavy_atoms": len(biotin_ids),
        "distance_cutoff_exclusive_A": cutoff,
        "tag_biotin_atom_pairs_below_cutoff": int(np.count_nonzero(distances < cutoff)),
        "closest_tag_atom": atom_label(tag_ids[i]),
        "closest_biotin_atom": atom_label(biotin_ids[j]),
        "closest_distance_A": round(float(distances[i, j]), 3),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="write JSON to a new file (default: stdout)")
    args = parser.parse_args()
    try:
        content = json.dumps(compare(), indent=2)
        if args.out:
            with args.out.open("x", encoding="utf-8") as dest:
                print(content, file=dest)
        else:
            print(content)
    except (ValueError, OSError) as exc:
        parser.exit(2, f"Cannot compare the two pocket states: {exc}\n")


if __name__ == "__main__":
    main()
