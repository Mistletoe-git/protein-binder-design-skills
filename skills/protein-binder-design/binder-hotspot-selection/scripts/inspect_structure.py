#!/usr/bin/env python3
"""Inspect an observed structure without inferring biological completeness.

Requires Biopython and NumPy. Preserve the original input; report author IDs and
source mmCIF labels, and export exactly the heavy-atom model evaluated here.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import sys
import tempfile
import warnings as pywarnings

import Bio
import numpy as np
from Bio.PDB import MMCIFIO, MMCIFParser, PDBParser
from Bio.PDB.Chain import Chain
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Model import Model
from Bio.PDB.Polypeptide import is_aa, protein_letters_3to1_extended
from Bio.PDB.PDBExceptions import PDBConstructionException
from Bio.PDB.Residue import Residue
from Bio.PDB.SASA import ATOMIC_RADII, ShrakeRupley
from Bio.PDB.Structure import Structure

SCHEMA_VERSION = "0.1.0"
KEY_FIELDS = ("chain", "resseq", "icode", "resname", "hetflag")
WATER_NAMES = {"HOH", "WAT", "DOD", "H2O"}


def residue_key(residue):
    """Use author identifiers; retain hetero identity to avoid collisions."""
    return {"chain": residue.parent.id, "resseq": int(residue.id[1]),
            "icode": residue.id[2].strip(), "resname": residue.resname,
            "hetflag": residue.id[0].strip()}


def compact_key(row):
    return tuple(row[k] for k in KEY_FIELDS)


def _read_source(path):
    is_cif = path.suffix.lower() in {".cif", ".mmcif"}
    if path.suffix.lower() not in {".cif", ".mmcif", ".pdb", ".ent"}:
        raise ValueError("Input must be a .pdb, .ent, .cif or .mmcif file.")
    parser = (MMCIFParser(auth_chains=True, auth_residues=True, QUIET=False)
              if is_cif else PDBParser(PERMISSIVE=False, QUIET=False))
    with pywarnings.catch_warnings(record=True) as caught:
        pywarnings.simplefilter("always")
        structure = parser.get_structure("input", str(path))
    return structure, [str(w.message) for w in caught], is_cif


def _label_mapping(path, model_number):
    """Read both mmCIF numbering systems without re-numbering the source."""
    data = MMCIF2Dict(str(path))
    n = len(data.get("_atom_site.id", []))

    def column(name, fallback=None):
        result = data.get("_atom_site." + name)
        if result is None and fallback:
            result = data.get("_atom_site." + fallback)
        return result if result is not None else [None] * n

    columns = [column("auth_asym_id", "label_asym_id"),
               column("auth_seq_id", "label_seq_id"),
               column("pdbx_PDB_ins_code"), column("label_comp_id"),
               column("label_asym_id"), column("label_seq_id"),
               column("pdbx_PDB_model_num")]
    result = {}
    for chain, seq, ins, name, label_chain, label_seq, model in zip(*columns):
        if model is not None and str(model) != str(model_number):
            continue
        try:
            seq = int(seq)
        except (TypeError, ValueError):
            continue
        ins = "" if ins in {None, ".", "?"} else ins
        label_seq = None if label_seq in {None, ".", "?"} else label_seq
        result.setdefault((chain, seq, ins, name), set()).add((label_chain, label_seq))
    return result


def _evaluated_model(source_model, messages):
    """Choose a single coherent residue conformer; keep shared blank atoms."""
    output = Structure("evaluated")
    model = Model(0, serial_num=1)
    output.add(model)
    transformations = {"selected_input_model_id": source_model.id,
                       "selected_input_model_serial": source_model.serial_num,
                       "output_model_serial": 1, "water_residues_removed": 0,
                       "atom_serials": "regenerated sequentially in the exported model",
                       "coordinates": "preserved at the precision read by the structure parser",
                       "altloc_output_labels": "resolved atoms exported with blank altloc labels",
                       "hydrogen_atoms_removed": 0, "altloc_resolutions": []}
    serial = 1
    for source_chain in source_model:
        chain = Chain(source_chain.id)
        for source_residue in source_chain:
            if source_residue.is_disordered() == 2:
                raise ValueError("Alternative residue identities require explicit resolution: "
                                 + str(residue_key(source_residue)))
            if source_residue.id[0] == "W" or source_residue.resname in WATER_NAMES:
                transformations["water_residues_removed"] += 1
                continue
            atoms = source_residue.get_unpacked_list()
            heavy = []
            for atom in atoms:
                if atom.element.upper() in {"H", "D"}:
                    transformations["hydrogen_atoms_removed"] += 1
                else:
                    heavy.append(atom)
            if not heavy:
                continue
            labels = sorted({a.altloc.strip() for a in heavy if a.altloc.strip()})
            scores = {}
            for label in labels:
                occupancy = [a.occupancy for a in heavy if a.altloc.strip() == label]
                if any(v is None or not math.isfinite(v) for v in occupancy):
                    messages.append("Unknown altloc occupancy treated as zero for "
                                    + str(residue_key(source_residue)))
                values = [v if v is not None and math.isfinite(v) else 0.0
                          for v in occupancy]
                scores[label] = sum(values) / len(values)
            chosen = sorted(labels, key=lambda label: (-scores[label], label))[0] if labels else ""
            names = list(dict.fromkeys(a.name for a in heavy))
            selected, missing = [], []
            for name in names:
                options = [a for a in heavy if a.name == name]
                match = [a for a in options if a.altloc.strip() == chosen] if chosen else []
                match = match or [a for a in options if not a.altloc.strip()]
                if len(match) > 1:
                    raise ValueError("Duplicate atom in a selected residue conformer.")
                if match:
                    selected.append(match[0])
                else:
                    missing.append(name)
            if missing:
                messages.append("Incomplete selected conformer; atoms not borrowed from other "
                                "labels: " + str(residue_key(source_residue)) + " " + str(missing))
            if labels:
                transformations["altloc_resolutions"].append({
                    **residue_key(source_residue), "chosen_label": chosen,
                    "mean_occupancy_by_label": scores,
                    "atoms_omitted": len(heavy) - len(selected),
                    "missing_atom_names_in_selected_conformer": missing})
            residue = Residue(source_residue.id, source_residue.resname, source_residue.segid)
            for atom in selected:
                if not np.isfinite(atom.coord).all():
                    raise ValueError("Non-finite atomic coordinates in input.")
                copied = atom.copy()
                copied.set_altloc(" ")
                copied.disordered_flag = 0
                copied.set_serial_number(serial)
                serial += 1
                residue.add(copied)
            chain.add(residue)
        if len(chain):
            model.add(chain)
    if not list(model.get_atoms()):
        raise ValueError("No heavy atoms remain after removing water and hydrogen.")
    return output, transformations


def _chain_info(chain):
    amino = [r for r in chain if is_aa(r, standard=False)]
    discontinuities, breaks, sequons = [], [], []
    connected = []
    for left, right in zip(amino, amino[1:]):
        if right.id[1] not in {left.id[1], left.id[1] + 1}:
            discontinuities.append({"left": residue_key(left), "right": residue_key(right)})
        distance = float(np.linalg.norm(left["C"].coord - right["N"].coord)) if "C" in left and "N" in right else None
        linked = distance is not None and 1.0 <= distance <= 1.8
        connected.append(linked)
        if not linked:
            breaks.append({"left": residue_key(left), "right": residue_key(right),
                           "observed_C_N_distance_A": distance})
    sequence = "".join(protein_letters_3to1_extended.get(r.resname, "X") for r in amino)
    for i in range(len(amino) - 2):
        triplet = sequence[i:i + 3]
        if (triplet[0] == "N" and triplet[1] not in {"P", "X"}
                and triplet[2] in {"S", "T"} and connected[i] and connected[i + 1]):
            sequons.append({"sequence": triplet,
                            "residues": [residue_key(r) for r in amino[i:i + 3]],
                            "interpretation": "potential N-X-S/T sequon only; occupancy unknown"})
    return {"chain": chain.id, "residue_count": len(chain),
            "heavy_atom_count": sum(1 for _ in chain.get_atoms()),
            "observed_amino_acid_sequence": sequence,
            "numbering_discontinuities": discontinuities,
            "observed_peptide_breaks": breaks, "potential_N_glycosylation_sequons": sequons}


def _validate_hotspots(hotspots, records, targets):
    if not isinstance(hotspots, list):
        raise ValueError("Hotspots JSON must be a list of residue objects.")
    selected = []
    seen = set()
    for request in hotspots:
        if not isinstance(request, dict) or not {"chain", "resseq", "icode"} <= request.keys():
            raise ValueError("Each hotspot needs chain, integer resseq and icode (empty if none).")
        if (not isinstance(request["chain"], str) or not isinstance(request["icode"], str)
                or type(request["resseq"]) is not int):
            raise ValueError("Hotspot chain/icode must be strings and resseq must be an integer.")
        if request["chain"] not in targets:
            raise ValueError("Hotspot chain is not among --target-chains.")
        matches = [r for r in records if all(r[k] == request[k] for k in ("chain", "resseq", "icode"))]
        if "resname" in request:
            matches = [r for r in matches if r["resname"] == request["resname"]]
        if len(matches) != 1:
            raise ValueError("Hotspot is absent, ambiguous, or has a resname mismatch: " + str(request))
        row = matches[0]
        if not row["is_amino_acid"]:
            raise ValueError("Hotspots must identify observed amino-acid residues.")
        key = compact_key(row)
        if key not in seen:
            selected.append(dict(row))
            seen.add(key)
    return selected


def _sasa(model, records, targets):
    radii = dict(ATOMIC_RADII)  # Never permit the defaultdict's unknown-element fallback.
    unknown = sorted({a.element for a in model.get_atoms() if a.element not in radii})
    if unknown:
        raise ValueError("SASA needs an explicit supported radius for these elements: " + ", ".join(unknown))
    calculator = ShrakeRupley(probe_radius=1.4, n_points=960, radii_dict=radii)
    calculator.compute(model, level="R")
    contextual = {compact_key(residue_key(r)): float(r.sasa) for r in model.get_residues()}
    isolated = {}
    for chain_id in targets:
        chain = model[chain_id].copy()
        calculator.compute(chain, level="R")
        isolated.update({compact_key(residue_key(r)): float(r.sasa) for r in chain})
    for row in records:
        key = compact_key(row)
        row["sasa_provided_context_A2"] = contextual[key]
        row["sasa_isolated_target_chain_A2"] = isolated.get(key)
        row["sasa_isolation_minus_context_A2"] = (isolated[key] - contextual[key]
                                                  if key in isolated else None)
    return {"engine": "Bio.PDB.SASA.ShrakeRupley", "probe_radius_A": 1.4,
            "n_points": 960, "atom_policy": "evaluated heavy atoms; water excluded",
            "radii_A": radii, "unknown_elements": "fail; no default-radius substitution",
            "interpretation": "geometric exposure in provided coordinates, not experimental accessibility or affinity"}


def _csv(path, rows, fields):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: json.dumps(v, ensure_ascii=False) if isinstance(v, (dict, list)) else v
                             for k, v in row.items()})


def _save_model(structure, path):
    """Avoid MMCIFIO's default three-decimal coordinate rounding."""
    writer = MMCIFIO()
    writer.set_structure(structure)
    buffer = io.StringIO()
    writer.save(buffer, preserve_atom_numbering=True)
    buffer.seek(0)
    data = MMCIF2Dict(buffer)
    atoms = list(structure.get_atoms())
    if data["_atom_site.id"] != [str(a.serial_number) for a in atoms]:
        raise ValueError("Internal atom-order mismatch while exporting the evaluated model.")
    # MMCIFIO replaces a blank PDB author chain with '.', which changes identity.
    # Its dictionary writer quotes whitespace correctly; keep the source ID.
    data["_atom_site.auth_asym_id"] = [a.parent.parent.id for a in atoms]
    for i, axis in enumerate("xyz"):
        data["_atom_site.Cartn_" + axis] = [repr(float(a.coord[i])) for a in atoms]
    writer.set_dict(data)
    writer.save(str(path))


def run_inspection(input_path, outdir, target_chains, model_index=0,
                   hotspots=None, radius=10.0, sasa=False):
    path, outdir = Path(input_path).resolve(), Path(outdir).resolve()
    if not path.is_file():
        raise ValueError("Input structure file does not exist.")
    output_names = ("selected_model.cif", "residue_mapping.csv",
                    "hotspot_neighborhood.csv", "structure_report.json")
    for name in output_names:
        destination = outdir / name
        if destination.resolve() == path or (destination.exists() and destination.samefile(path)):
            raise ValueError("Output " + name + " aliases the source structure; choose another output directory.")
    if not math.isfinite(radius) or radius <= 0:
        raise ValueError("Neighborhood radius must be finite and positive.")
    if type(model_index) is not int or model_index < 0:
        raise ValueError("model_index must be a nonnegative integer.")
    targets = list(dict.fromkeys(target_chains))
    if not targets or any(not isinstance(x, str) for x in targets):
        raise ValueError("At least one explicit author target-chain ID is required.")
    source, messages, is_cif = _read_source(path)
    models = list(source)
    if model_index >= len(models):
        raise ValueError("Requested model index is out of range.")
    if len(models) > 1:
        messages.append(f"Input has {len(models)} models; evaluated zero-based model index {model_index} only.")
    clean, transformations = _evaluated_model(models[model_index], messages)
    model = clean[0]
    missing_chains = sorted(set(targets) - {c.id for c in model})
    if missing_chains:
        raise ValueError("Target chains absent from evaluated model: " + repr(missing_chains))
    labels = _label_mapping(path, models[model_index].serial_num) if is_cif else {}
    records, residues = [], list(model.get_residues())
    for residue in residues:
        row = residue_key(residue)
        label_values = labels.get((row["chain"], row["resseq"], row["icode"], row["resname"]), set())
        mappings = sorted(label_values, key=lambda v: (str(v[0]), str(v[1])))
        row.update({"label_asym_id": mappings[0][0] if len(mappings) == 1 else None,
                    "label_seq_id": mappings[0][1] if len(mappings) == 1 else None,
                    "source_label_mappings": [{"label_asym_id": a, "label_seq_id": b} for a, b in mappings],
                    "is_target_chain": residue.parent.id in targets,
                    "is_amino_acid": is_aa(residue, standard=False),
                    "heavy_atom_count": len(residue),
                    "missing_backbone_atoms": [a for a in ("N", "CA", "C", "O") if a not in residue]
                    if is_aa(residue, standard=False) else []})
        if row["missing_backbone_atoms"]:
            messages.append("Observed amino acid lacks backbone atoms: " + str(residue_key(residue)))
        if len(mappings) > 1:
            messages.append("Author residue maps to multiple mmCIF label identifiers: " + str(residue_key(residue)))
        records.append(row)
    sasa_parameters = _sasa(model, records, targets) if sasa else None
    selected = _validate_hotspots([] if hotspots is None else hotspots, records, targets)
    by_key = {compact_key(row): residue for row, residue in zip(records, residues)}
    neighbors = []
    for hotspot in selected:
        coordinates = np.asarray([a.coord for a in by_key[compact_key(hotspot)]])
        for row, residue in zip(records, residues):
            other = np.asarray([a.coord for a in residue])
            distance = float(np.sqrt(np.min(np.sum((coordinates[:, None, :] - other[None, :, :]) ** 2, axis=2))))
            if distance <= radius:
                neighbors.append({**{"hotspot_" + k: hotspot[k] for k in KEY_FIELDS},
                                  **row, "min_heavy_atom_distance_A": distance})
    chains = [_chain_info(chain) for chain in model]
    report = {
        "schema_version": SCHEMA_VERSION,
        "source": {"path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                   "format": "mmCIF" if is_cif else "PDB", "model_count": len(models)},
        "parameters": {"target_chains": targets, "model_index": model_index,
                       "neighborhood_radius_A": radius,
                       "neighborhood_interpretation": "analysis neighborhood; not an optimal design radius",
                       "altloc_policy": "per-residue highest mean nonblank-label occupancy; lexical tie break; shared blank atoms",
                       "peptide_link_C_N_distance_range_A": [1.0, 1.8],
                       "sasa": sasa_parameters,
                       "b_factor_semantics": "source-dependent and unknown; never interpreted as pLDDT"},
        "software": {"python": sys.version.split()[0], "biopython": Bio.__version__, "numpy": np.__version__},
        "transformations": transformations,
        "chains": chains, "residues": records, "selected_hotspots": selected,
        "warnings": list(dict.fromkeys(messages)),
        "unknowns": ["Biological assembly and relevant oligomeric state are not established by this inspection.",
                     "Construct completeness, sequence omissions and UniProt numbering need independent sequence mapping.",
                     "Glycosylation occupancy and unmodeled glycan coverage are unknown; sequons are potential only.",
                     "Membrane orientation, partner proteins and conformational state require external evidence.",
                     "Numbering discontinuities are not proof of missing residues; apparent C-N links are geometric observations.",
                     "Geometric proximity and SASA do not establish binding, affinity, stability or experimental accessibility."],
        "output_files": {"selected_model": "selected_model.cif", "residue_mapping": "residue_mapping.csv",
                         "hotspot_neighborhood": "hotspot_neighborhood.csv"}}
    outdir.mkdir(parents=True, exist_ok=True)
    fields = list(KEY_FIELDS) + ["label_asym_id", "label_seq_id", "is_target_chain", "is_amino_acid",
                               "heavy_atom_count", "missing_backbone_atoms", "sasa_provided_context_A2",
                               "sasa_isolated_target_chain_A2", "sasa_isolation_minus_context_A2"]
    # Stage fresh files, then replace directory entries. Never truncate through
    # pre-existing symlinks or hardlinks, even when they point outside this run.
    with tempfile.TemporaryDirectory(prefix=".stage-", dir=outdir) as temporary:
        stage = Path(temporary)
        _save_model(clean, stage / "selected_model.cif")
        _csv(stage / "residue_mapping.csv", records, fields)
        _csv(stage / "hotspot_neighborhood.csv", neighbors,
             ["hotspot_" + k for k in KEY_FIELDS] + list(KEY_FIELDS) + ["min_heavy_atom_distance_A", "is_target_chain"])
        report["output_sha256"] = {key: hashlib.sha256((stage / filename).read_bytes()).hexdigest()
                                  for key, filename in report["output_files"].items()}
        (stage / "structure_report.json").write_text(json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
        for name in output_names:
            (stage / name).replace(outdir / name)
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="PDB or mmCIF input (original preserved)")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--target-chains", required=True, help="Comma-separated author chain IDs; empty token denotes blank PDB chain")
    parser.add_argument("--model-index", type=int, default=0)
    parser.add_argument("--hotspots", help="JSON list of {chain,resseq,icode,resname(optional)}")
    parser.add_argument("--radius", type=float, default=10.0)
    parser.add_argument("--sasa", action="store_true")
    args = parser.parse_args(argv)
    try:
        hotspots = json.loads(Path(args.hotspots).read_text(encoding="utf-8")) if args.hotspots else []
        report = run_inspection(args.input, args.outdir, [x.strip() or " " for x in args.target_chains.split(",")],
                                args.model_index, hotspots, args.radius, args.sasa)
    except (ValueError, OSError, KeyError, PDBConstructionException) as error:
        parser.exit(2, "Inspection failed: " + str(error) + "\n")
    print(json.dumps({"report": str(Path(args.outdir).resolve() / "structure_report.json"),
                      "residues": len(report["residues"]), "warnings": len(report["warnings"])}, ensure_ascii=False))


if __name__ == "__main__":
    main()
