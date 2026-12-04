"""Inventory deposited atom records in one coordinate model and prepare a static view."""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
from pathlib import Path
import re
import sys


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def check_xyz(values, location):
    try:
        valid = all(math.isfinite(float(value)) for value in values)
    except ValueError:
        valid = False
    if not valid:
        raise ValueError(f"Invalid Cartesian coordinates at {location}")


def add_atom(residues, identity, alt, source_row):
    key = tuple(identity.values())
    if key not in residues:
        residues[key] = {**identity, "alternate_locations": {}, "source_rows": []}
    row = residues[key]
    row["alternate_locations"][alt] = row["alternate_locations"].get(alt, 0) + 1
    row["source_rows"].append(source_row)


def parse_pdb(source, chosen):
    lines = source.decode("ascii").splitlines()
    explicit = any(line.startswith("MODEL ") for line in lines)
    current = None if explicit else 1
    models = [] if explicit else [1]
    segments, residues, snapshot = {}, {}, []
    previous_chain = None
    for number, line in enumerate(lines, 1):
        record = line[:6].strip()
        if record == "MODEL":
            if current is not None:
                raise ValueError(f"Nested or malformed MODEL on PDB line {number}")
            current = int(line[10:14])
            if current in models or current < 1:
                raise ValueError(f"Repeated or invalid MODEL on PDB line {number}")
            models.append(current)
            continue
        if record == "ENDMDL":
            if not explicit or current is None:
                raise ValueError(f"Unmatched ENDMDL on PDB line {number}")
            current = None
            continue
        if record in {"ATOM", "HETATM"} and current is None:
            raise ValueError(f"Coordinate outside MODEL on PDB line {number}")
        if current != chosen:
            continue
        if record == "TER":
            if previous_chain is not None:
                segments[previous_chain] = segments.get(previous_chain, 1) + 1
            previous_chain = None
            snapshot.append(line)
            continue
        if record not in {"ATOM", "HETATM"}:
            continue
        if len(line) < 54 or not line[12:16].strip() or not line[17:20].strip():
            raise ValueError(f"Incomplete coordinate record on PDB line {number}")
        check_xyz([line[30:38], line[38:46], line[46:54]], f"PDB line {number}")
        chain = line[21].strip()
        seq = line[22:26].strip()
        if not re.fullmatch(r"-?\d+", seq):
            raise ValueError(f"Unsupported residue numbering on PDB line {number}")
        identity = {"record": record, "auth_asym_id": chain, "auth_seq_id": seq,
                    "insertion_code": line[26].strip(), "auth_comp_id": line[17:20].strip(),
                    "label_asym_id": None, "label_seq_id": None, "label_comp_id": None,
                    "segment": segments.get(chain, 1)}
        add_atom(residues, identity, line[16].strip(), number)
        snapshot.append(line)
        previous_chain = chain
    if explicit and current is not None:
        raise ValueError("Unterminated MODEL in PDB input")
    return models, residues, ("\n".join(snapshot + ["END", ""])).encode("ascii")


def parse_cif(source, chosen):
    try:
        from Bio.PDB import MMCIFIO
        from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    except ImportError as exc:
        raise ValueError("mmCIF review needs Biopython in the selected Python environment") from exc
    content = source.decode("utf-8-sig")
    # MMCIF2Dict handles one data block. Conservatively reject ambiguous input.
    if len(re.findall(r"(?im)^\s*data_\S+", content)) != 1:
        raise ValueError("mmCIF review requires exactly one data block")
    data = MMCIF2Dict(io.StringIO(content))
    columns = {k.removeprefix("_atom_site."): v for k, v in data.items() if k.startswith("_atom_site.")}
    required = {"id", "group_PDB", "label_asym_id", "label_comp_id", "label_atom_id", "type_symbol",
                "label_seq_id", "label_alt_id", "Cartn_x", "Cartn_y", "Cartn_z"}
    missing = required - columns.keys()
    if missing:
        raise ValueError("Unsupported mmCIF input; missing atom_site fields: " + ", ".join(sorted(missing)))
    size = len(columns["id"])
    if any(len(col) != size for col in columns.values()):
        raise ValueError("Unequal atom_site column lengths")
    if len(set(columns["id"])) != size:
        raise ValueError("Repeated atom_site.id in input")
    serials = [int(v) for v in columns.get("pdbx_PDB_model_num", ["1"] * size)]
    if any(v < 1 for v in serials):
        raise ValueError("mmCIF model numbers must be positive integers")
    indices = [i for i, model in enumerate(serials) if model == chosen]
    residues = {}
    for i in indices:
        def get(key):
            return columns[key][i] if key in columns else None

        record = get("group_PDB")
        if record not in {"ATOM", "HETATM"}:
            raise ValueError(f"Unsupported record at atom_site row {i + 1}")
        if all(get(key) in {None, ".", "?"} for key in ("auth_seq_id", "label_seq_id")):
            raise ValueError(f"Ambiguous residue numbering at atom_site row {i + 1}")
        check_xyz([get("Cartn_x"), get("Cartn_y"), get("Cartn_z")], f"atom_site row {i + 1}")
        identity = {"record": record, "auth_asym_id": get("auth_asym_id"), "auth_seq_id": get("auth_seq_id"),
                    "insertion_code": get("pdbx_PDB_ins_code"), "auth_comp_id": get("auth_comp_id"),
                    "label_asym_id": get("label_asym_id"), "label_seq_id": get("label_seq_id"),
                    "label_comp_id": get("label_comp_id"), "segment": None}
        add_atom(residues, identity, get("label_alt_id"), i + 1)
    snapshot = io.StringIO()
    if indices:
        table = {"_atom_site." + key: [col[i] for i in indices] for key, col in columns.items()}
        # A single-state view uses model 1; mapping.json retains the source model number.
        table["_atom_site.pdbx_PDB_model_num"] = ["1"] * len(indices)
        writer = MMCIFIO()
        writer.set_dict({"data_": "review", **table})
        writer.save(snapshot)
    return list(dict.fromkeys(serials)), residues, snapshot.getvalue().encode("utf-8")


# All embedded paths and selections are fixed bundle-relative constants. Source
# identifiers and user paths never enter PyMOL command or selection expressions.
PML = '''python
from pathlib import Path
import hashlib, json, tempfile
from pymol import cmd, util
root = Path.cwd()
coordinates = root / "MODEL_FILE"
if hashlib.sha256(coordinates.read_bytes()).hexdigest() != "SNAPSHOT_DIGEST":
    raise ValueError("Coordinate snapshot hash mismatch")
if cmd.get_names("all"):
    raise ValueError("Open a fresh PyMOL session before running view.pml")
cmd.load(str(coordinates), "review_model", format="MODEL_FORMAT")
if not cmd.count_atoms("review_model"):
    raise ValueError("PyMOL did not load any atoms")
cmd.hide("everything", "review_model")
cmd.show("sticks", "review_model")
cmd.show("spheres", "review_model")
cmd.set("sphere_scale", 0.25, "review_model")
util.cbc("review_model")
cmd.bg_color("white")
cmd.orient("review_model")
render = Path(tempfile.mkdtemp(prefix="render-", dir=root))
cmd.save(str(render / "view.pse"))
cmd.png(str(render / "view.png"), width=1000, height=750, ray=1)
if (render / "view.png").read_bytes()[:8] != bytes.fromhex("89504e470d0a1a0a") or not (render / "view.pse").stat().st_size:
    raise RuntimeError("Missing session or invalid PNG")
(render / "render.json").write_text(json.dumps({"render_status": "rendered", "pymol_version": cmd.get_version()[0], "snapshot_sha256": "SNAPSHOT_DIGEST"}), encoding="utf-8")
print("Rendered view in", render)
python end
'''


def inspect(source_path, out, model=1):
    if model < 1:
        raise ValueError("--model specifies a positive source model number")
    raw = source_path.read_bytes()
    ext = source_path.suffix.lower()
    if ext in {".pdb", ".ent"}:
        fmt = "pdb"
        models, residues, snapshot = parse_pdb(raw, model)
        basis = "PDB line number (one-based)"
    elif ext in {".mmcif", ".cif"}:
        fmt = "cif"
        models, residues, snapshot = parse_cif(raw, model)
        basis = "source _atom_site row (one-based)"
    else:
        raise ValueError("Expected a local uncompressed PDB (.pdb/.ent) or mmCIF (.cif/.mmcif)")
    if model not in models or not residues:
        raise ValueError(f"No coordinate records for model {model}; recorded model numbers: {models}")
    filename = "model." + fmt
    digest = sha256(snapshot)
    report = {"schema_version": "1.0", "source_file": source_path.name, "source_sha256": sha256(raw),
              "source_format": fmt, "source_model": model, "available_models": models,
              "snapshot_file": filename, "snapshot_sha256": digest, "row_basis": basis,
              "alternate_location_policy": "Count all observed atom records separately by source altloc.",
              "scope": "Observed coordinate records in one deposited model; assembly and sequence gaps unresolved.",
              "render_status": "not_run", "residues": list(residues.values())}
    view = PML.replace("MODEL_FILE", filename).replace("MODEL_FORMAT", fmt).replace("SNAPSHOT_DIGEST", digest)
    out.mkdir(parents=True, exist_ok=False)
    (out / filename).write_bytes(snapshot)
    (out / "view.pml").write_text(view, encoding="utf-8")
    # Consumers use the mapping as the completion record, so write it last.
    with (out / "mapping.json").open("x", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2, ensure_ascii=False)
        handle.write("\n")
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--model", type=int, default=1, help="source model number (default: 1)")
    parser.add_argument("--out", type=Path, required=True, help="new output directory")
    args = parser.parse_args(argv)
    try:
        report = inspect(args.source, args.out, args.model)
    except (OSError, ValueError, KeyError, IndexError) as exc:
        parser.exit(2, f"Structure review failed: {exc}\n")
    print(f"Mapped {len(report['residues'])} residue identities; {args.out / 'mapping.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

