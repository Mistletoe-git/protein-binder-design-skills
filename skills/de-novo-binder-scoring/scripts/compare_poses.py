"""Align one pair of chains and measure a second pair in two existing PDB complexes."""
import argparse
from collections import Counter
import json
from pathlib import Path
import sys

from structure_review import parse_pdb, sha256


STANDARD = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())


def load_structure(path, model):
    if path.suffix.lower() not in {".pdb", ".ent"}:
        raise ValueError("Pose comparison accepts uncompressed PDB files (.pdb/.ent).")
    source = path.read_bytes()
    models, residues, _ = parse_pdb(source, model)
    if model not in models:
        raise ValueError(f"{path.name}: missing model {model}")
    return list(residues.values()), source.decode("ascii").splitlines(), {
        "filename": path.name, "source_sha256": sha256(source), "model": model,
    }


def chain_ca(data, chain, altloc):
    rows, lines, meta = data
    atoms = {}
    excluded = Counter()
    selected_alternates = []
    for residue in rows:
        if residue["auth_asym_id"] != chain:
            continue
        name = residue["auth_comp_id"]
        if residue["record"] == "HETATM":
            excluded[name] += 1
            continue
        key = int(residue["auth_seq_id"]), residue["insertion_code"]
        label = f"{meta['filename']}, model {meta['model']}, chain {chain!r}, residue {key}"
        if residue["segment"] != 1 or name not in STANDARD or key in atoms:
            raise ValueError(f"{label}: ambiguous segment, nonstandard ATOM residue or duplicate identity")
        ca = [lines[i-1] for i in residue["source_rows"] if lines[i-1][12:16].strip() == "CA"]
        labels = [line[16].strip() for line in ca]
        if ca and labels != [""]:
            if not altloc or "" in labels or len(set(labels)) != len(labels) or altloc not in labels:
                raise ValueError(f"{label}: C-alpha alternate locations {labels!r} require an explicit matching choice")
            ca = [line for line in ca if line[16] == altloc]
            selected_alternates.append({"author_number": key[0], "insertion_code": key[1], "altloc": altloc})
        if len(ca) != 1 or ca[0][76:78].strip() not in {"", "C"}:
            raise ValueError(f"{label}: expected exactly one unambiguous carbon alpha atom")
        line = ca[0]
        atoms[key] = (name, [float(line[start:start+8]) for start in (30, 38, 46)])
    if not atoms:
        raise ValueError(f"{meta['filename']}: no supported ATOM residues for chain {chain!r}")
    return atoms, dict(sorted(excluded.items())), selected_alternates


def matched_pair(ref, mobile, chains, np, ref_altloc, mobile_altloc):
    left, left_excluded, left_alts = chain_ca(ref, chains[0], ref_altloc)
    right, right_excluded, right_alts = chain_ca(mobile, chains[1], mobile_altloc)
    if left.keys() != right.keys():
        raise ValueError(f"Unequal observed residue identities for chains {chains!r}. "
                         f"Reference-only {sorted(left.keys()-right.keys())[:5]}, "
                         f"mobile-only {sorted(right.keys()-left.keys())[:5]}.")
    keys = sorted(left)
    for key in keys:
        if left[key][0] != right[key][0]:
            raise ValueError(f"Residue mismatch for chains {chains!r}, {key}: {left[key][0]} vs {right[key][0]}")
    info = {"reference_chain": chains[0], "mobile_chain": chains[1], "matched_ca": len(keys),
            "observed_reference_ATOM_residues": len(left), "observed_mobile_ATOM_residues": len(right),
            "reference_excluded_HETATM_residue_counts": left_excluded,
            "mobile_excluded_HETATM_residue_counts": right_excluded,
            "reference_selected_ca_altlocs": left_alts, "mobile_selected_ca_altlocs": right_alts,
            "mapped_residues": [{"author_number": n, "insertion_code": i, "component": left[(n,i)][0]}
                                for n,i in keys]}
    return np.array([left[key][1] for key in keys]), np.array([right[key][1] for key in keys]), info


def compare(ref_path, mobile_path, align, measure, kind, ref_model, mobile_model, ref_altloc=None, mobile_altloc=None):
    try:
        import numpy as np
    except ImportError as exc:
        raise ValueError("Pose comparison requires NumPy in the selected Python environment.") from exc
    if any(a == b for a, b in zip(align, measure)):
        raise ValueError("Alignment and measurement chains must be distinct in each complex.")
    for altloc in (ref_altloc, mobile_altloc):
        if altloc is not None and (len(altloc) != 1 or not altloc.isascii() or not altloc.isalnum()):
            raise ValueError("Specify a single ASCII letter or digit for a C-alpha alternate location.")
    ref = load_structure(ref_path, ref_model)
    mobile = load_structure(mobile_path, mobile_model)
    y, x, fit = matched_pair(ref, mobile, align, np, ref_altloc, mobile_altloc)
    eval_y, eval_x, evaluation = matched_pair(ref, mobile, measure, np, ref_altloc, mobile_altloc)
    x_mean, y_mean = x.mean(axis=0), y.mean(axis=0)
    covariance = (x - x_mean).T @ (y - y_mean)
    if len(x) < 3 or np.linalg.matrix_rank(covariance) < 2:
        raise ValueError("Alignment requires at least three noncollinear matched C-alpha atoms.")
    u, _, vt = np.linalg.svd(covariance)
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    rot = u @ vt
    shift = y_mean - x_mean @ rot
    def rmsd(moving, fixed):
        return float(np.sqrt(np.mean(np.sum((moving @ rot + shift - fixed)**2, axis=1))))
    fit["ca_rmsd_angstrom"] = rmsd(x, y)
    evaluation["ca_rmsd_angstrom"] = rmsd(eval_x, eval_y)
    return {"schema_version": "1.0", "reference_kind": kind, "reference": ref[2], "mobile": mobile[2],
            "numpy_version": np.__version__, "alignment": fit, "evaluation": evaluation,
            "transform_convention": "reference_frame_xyz = mobile_xyz @ rotation + translation_angstrom",
            "rotation": rot.tolist(), "translation_angstrom": shift.tolist(),
            "scope": "Matched observed standard ATOM residues only. No sequence-gap inference or refit of the evaluation chain."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("mobile", type=Path)
    parser.add_argument("--align", nargs=2, required=True, metavar=("REF_CHAIN", "MOBILE_CHAIN"))
    parser.add_argument("--measure", nargs=2, required=True, metavar=("REF_CHAIN", "MOBILE_CHAIN"))
    parser.add_argument("--reference-kind", required=True, choices=("experimental", "design", "prediction", "synthetic"))
    parser.add_argument("--reference-model", type=int, default=1)
    parser.add_argument("--mobile-model", type=int, default=1)
    parser.add_argument("--reference-altloc", help="C-alpha alternate ID for the reference, where required")
    parser.add_argument("--mobile-altloc", help="C-alpha alternate ID for the mobile structure, where required")
    parser.add_argument("--out", type=Path, help="new JSON file (default stdout)")
    args = parser.parse_args()
    def chains(ids):
        return ["" if i == "{blank}" else i for i in ids]
    try:
        result = compare(args.reference, args.mobile, chains(args.align), chains(args.measure),
                         args.reference_kind, args.reference_model, args.mobile_model,
                         args.reference_altloc, args.mobile_altloc)
        encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
        if args.out:
            with args.out.open("x", encoding="utf-8") as handle:
                handle.write(encoded)
        else:
            sys.stdout.write(encoded)
    except (ValueError, OSError) as exc:
        parser.exit(2, f"Pose comparison failed: {exc}\n")


if __name__ == "__main__":
    main()
