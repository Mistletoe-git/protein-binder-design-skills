"""Map a selected protein chain and a supplied partner FASTA to a two-sequence cofold input."""
from hashlib import sha256
import io
from pathlib import Path
import re
import sys

CORE = Path(__file__).resolve().parents[1] / "skills" / "protein-binder-design" / "scripts"
sys.path.insert(0, str(CORE))
from export_chain_sequences import ONE
from structure_review import parse_cif, parse_pdb


def opendde_job(name, sequences):
    """Serialize the two fixed chains as one OpenDDE structure-prediction job."""
    chains = [{"proteinChain": {"id": [item["id"]], "count": 1, "sequence": item["sequence"]}}
              for item in sequences]
    return [{"name": name, "modelSeeds": [101], "sequences": chains}]


def fasta_record(path):
    raw = path.read_bytes()
    lines = [s.strip() for s in raw.decode("utf-8-sig").splitlines() if s.strip()]
    if not lines or not lines[0].startswith(">") or not lines[0][1:].strip():
        raise ValueError(f"{path.name} must contain one named FASTA record.")
    sequence = "".join(lines[1:]).upper()
    if not sequence or not set(sequence) <= set(ONE.values()):
        raise ValueError(f"{path.name} must contain one sequence using the 20 standard amino acids.")
    info = {"file": path.name, "id": lines[0][1:].split()[0], "header": lines[0][1:].strip(),
            "file_sha256": sha256(raw).hexdigest(), "sequence_sha256": sha256(sequence.encode()).hexdigest()}
    return sequence, info


def sequence_of(names):
    try:
        return "".join(ONE[name] for name in names)
    except KeyError as exc:
        raise ValueError(f"Unresolved or nonstandard polymer component {exc.args[0]!r}.") from exc


def unique_positions(observed, full):
    # Earliest and latest subsequence matches agree exactly when the mapping is unique.
    earliest, latest = [], []
    index = -1
    for aa in observed:
        index = full.find(aa, index + 1)
        if index < 0:
            raise ValueError("Observed residues disagree with the supplied construct sequence.")
        earliest.append(index + 1)
    index = len(full)
    for aa in reversed(observed):
        index = full.rfind(aa, 0, index)
        latest.append(index + 1)
    if earliest != latest[::-1]:
        raise ValueError("Ambiguous residue-to-sequence alignment. Use mmCIF with polymer sequence positions.")
    return earliest


def pdb_sequence(raw, rows, chain):
    chunks, expected = [], None
    lines = raw.decode("ascii").splitlines()
    for line in lines:
        if line.startswith("SEQRES") and line[11:12].strip() == chain:
            length = int(line[13:17])
            if int(line[7:10]) != len(chunks) + 1 or expected not in (None, length):
                raise ValueError("Inconsistent SEQRES records for the selected chain.")
            expected = length
            chunks.append(line[19:70].split())
        if line.startswith("MODRES") and line[16:17].strip() == chain:
            raise ValueError("Modified residues in the selected chain need an explicit chemical mapping.")
    for row in rows:
        if row["record"] != "HETATM":
            continue
        # A polymer-like alpha carbon can expose an undeclared modified residue in a coordinate-only PDB.
        for number in row["source_rows"]:
            line = lines[number - 1]
            if row["auth_comp_id"] in ONE or (line[12:16] == " CA " and line[76:78].strip() in ("", "C")):
                raise ValueError("Polymer-like HETATM residue in the selected PDB chain needs chemical review.")
    seq = sequence_of(name for chunk in chunks for name in chunk)
    if expected is not None and (not seq or len(seq) != expected):
        raise ValueError("Incomplete SEQRES records for the selected chain.")
    return seq


def cif_sequence(raw, label_chain):
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    data = MMCIF2Dict(io.StringIO(raw.decode("utf-8-sig")))

    def columns(*keys):
        cols = [data.get(key, []) for key in keys]
        if len({len(col) for col in cols}) != 1:
            raise ValueError(f"Incomplete mmCIF sequence metadata in {keys[0]}.")
        return zip(*cols)

    entities = {entity for asym, entity in columns("_struct_asym.id", "_struct_asym.entity_id")
                if asym == label_chain}
    if "_atom_site.label_entity_id" in data:
        entities.update(entity for asym, entity in columns("_atom_site.label_asym_id", "_atom_site.label_entity_id")
                        if asym == label_chain and entity not in {".", "?"})
    if len(entities) > 1:
        raise ValueError("The selected label chain has inconsistent polymer entity IDs.")
    if "_entity_poly.type" in data:
        for eid, polymer_type in columns("_entity_poly.entity_id", "_entity_poly.type"):
            if eid in entities and polymer_type != "polypeptide(L)":
                raise ValueError(f"Unsupported polymer type for a canonical protein chain: {polymer_type}.")
    positions = {}
    if "_entity_poly_seq.entity_id" in data:
        if not entities:
            raise ValueError("Cannot associate the selected chain with a declared polymer sequence.")
        for entity, position, monomer in columns("_entity_poly_seq.entity_id", "_entity_poly_seq.num",
                                                 "_entity_poly_seq.mon_id"):
            if entity in entities:
                position = int(position)
                if position in positions:
                    raise ValueError("Microheterogeneous or duplicated entity polymer position.")
                positions[position] = monomer
    if not positions and "_pdbx_poly_seq_scheme.asym_id" in data:
        for asym, position, monomer in columns("_pdbx_poly_seq_scheme.asym_id", "_pdbx_poly_seq_scheme.seq_id",
                                                "_pdbx_poly_seq_scheme.mon_id"):
            if asym == label_chain:
                position = int(position)
                if position in positions:
                    raise ValueError("Microheterogeneous or duplicated polymer scheme position.")
                positions[position] = monomer
    if positions:
        if sorted(positions) != list(range(1, len(positions) + 1)):
            raise ValueError("Incomplete entity polymer sequence numbering.")
        return sequence_of(positions[i] for i in sorted(positions))
    if "_entity_poly.pdbx_seq_one_letter_code" in data:
        sequences = [re.sub(r"\s+", "", seq) for eid, seq in
                     columns("_entity_poly.entity_id", "_entity_poly.pdbx_seq_one_letter_code") if eid in entities]
        if len(sequences) != 1 or not sequences[0] or set(sequences[0]) - set(ONE.values()):
            raise ValueError("Missing or nonstandard mmCIF polymer sequence for the selected chain.")
        return sequences[0]
    return ""


def continuous_pdb(rows):
    last = None
    for row in rows:
        current = (int(row["auth_seq_id"]), row["insertion_code"])
        if last:
            number, code = current
            last_number, last_code = last
            next_number = number == last_number + 1 and not code
            next_insertion = number == last_number and len(code) == 1 and (
                code == "A" if not last_code else ord(code) == ord(last_code) + 1)
            if not (next_number or next_insertion):
                return False
        last = current
    return True


def pdb_missing_residues(raw, chain, model):
    """Read residue entries from PDB REMARK 465 in the requested model and author chain."""
    missing = {}
    for line in raw.decode("ascii").splitlines():
        if not line.startswith("REMARK 465") or line[19:20].strip() != chain:
            continue
        seq_id = line[21:26].strip()
        if not re.fullmatch(r"-?\d+", seq_id):
            continue
        model_field = line[11:14].strip()
        if model_field and model_field != str(model):
            continue
        key = (int(seq_id), line[26:27].strip())
        if key in missing:
            raise ValueError("Duplicate REMARK 465 entry in the selected chain.")
        missing[key] = sequence_of([line[15:18].strip()])
    return missing


def prepare_pair(target: Path, author_chain: str, model: int, partner_fasta: Path, target_fasta: Path | None = None):
    """Return two canonical fixed sequences and traceable numbering for the selected target chain."""
    if model < 1:
        raise ValueError("Choose a positive deposited model number.")
    raw = target.read_bytes()
    cif = target.suffix.lower() in {".cif", ".mmcif"}
    if not cif and target.suffix.lower() not in {".pdb", ".ent"}:
        raise ValueError("Expected a local uncompressed PDB or mmCIF target.")
    chain = "" if not cif and author_chain == "@blank" else author_chain
    models, sites, _ = (parse_cif if cif else parse_pdb)(raw, model)
    if model not in models:
        raise ValueError(f"Model {model} was not found in {target.name}.")
    selected = [r for r in sites.values() if r["auth_asym_id"] == chain]
    if cif and any(r["record"] == "HETATM" and r["label_seq_id"] not in (None, ".", "?") for r in selected):
        raise ValueError("A polymer HETATM residue needs an explicit chemical mapping.")
    rows = [r for r in selected if r["record"] == "ATOM"]
    if not rows:
        raise ValueError(f"No polymer ATOM records for author chain {chain!r} in model {model}.")
    if len({(r["label_asym_id"], r["segment"]) for r in rows}) != 1:
        raise ValueError("The author chain identifies multiple polymer segments in this model.")
    if any(r["auth_seq_id"] in (None, ".", "?") for r in rows):
        raise ValueError("Author residue numbers are missing in the selected chain.")
    def insertion(r):
        return "" if r["insertion_code"] in (None, ".", "?") else r["insertion_code"]

    ids = [(r["auth_seq_id"], insertion(r)) for r in rows]
    if len(set(ids)) != len(ids):
        raise ValueError("Multiple residues occupy the same author position and insertion code.")

    observed = sequence_of(r["label_comp_id"] if cif else r["auth_comp_id"] for r in rows)
    if cif:
        for r in rows:
            if r["auth_comp_id"] not in (None, ".", "?", r["label_comp_id"]):
                raise ValueError("Author and label monomer names disagree in the selected chain.")
        declared = cif_sequence(raw, rows[0]["label_asym_id"])
    else:
        declared = pdb_sequence(raw, selected, chain)
    target_info = None
    if target_fasta is not None:
        full, target_info = fasta_record(target_fasta)
        if declared and full != declared:
            raise ValueError("Target FASTA disagrees with the deposited polymer sequence.")
        basis = "supplied target FASTA"
    elif declared:
        full, basis = declared, "declared polymer sequence"
    else:
        full, basis = observed, "coordinate-observed residues only; terminal completeness unknown"

    if cif:
        try:
            positions = [int(r["label_seq_id"]) for r in rows]
        except (TypeError, ValueError) as exc:
            raise ValueError("Missing mmCIF label_seq_id for the selected polymer.") from exc
        if min(positions) < 1 or len(set(positions)) != len(positions):
            raise ValueError("Invalid or duplicate label sequence positions.")
        if not (declared or target_info):
            if sorted(positions) != list(range(1, len(positions) + 1)):
                raise ValueError("The mmCIF lacks a full polymer sequence. Supply the target FASTA to resolve missing positions.")
            full = "".join(aa for _, aa in sorted(zip(positions, observed)))
        if max(positions) > len(full) or any(full[i - 1] != aa for i, aa in zip(positions, observed)):
            raise ValueError("The mmCIF polymer positions disagree with the target sequence.")
    else:
        missing = pdb_missing_residues(raw, chain, model)
        if not (declared or target_info) and (missing or not continuous_pdb(rows)):
            raise ValueError("The PDB has unresolved sequence positions. Supply a full target FASTA or mmCIF.")
        if missing:
            observed_keys = [(int(number), code) for number, code in ids]
            if observed_keys != sorted(observed_keys) or missing.keys() & set(observed_keys):
                raise ValueError("Cannot reconcile author numbering with REMARK 465. Use deposited mmCIF.")
            components = {**dict(zip(observed_keys, observed)), **missing}
            ordered = sorted(components)
            aligned = unique_positions("".join(components[key] for key in ordered), full)
            by_key = dict(zip(ordered, aligned))
            positions = [by_key[key] for key in observed_keys]
        else:
            positions = unique_positions(observed, full)

    keys = ("auth_asym_id", "auth_seq_id", "auth_comp_id", "label_asym_id", "label_seq_id", "label_comp_id")
    mapped = [{**{k: r[k] for k in keys}, "insertion_code": insertion(r), "prediction_position": pos}
              for r, pos in zip(rows, positions)]
    partner, partner_info = fasta_record(partner_fasta)
    occupied = set(positions)
    return {"name": "user_pair", "sequences": [{"id": "A", "sequence": full}, {"id": "B", "sequence": partner}],
            "mapping": {"source_file": target.name, "source_sha256": sha256(raw).hexdigest(), "source_model": model,
                        "author_chain": chain, "target_prediction_chain": "A", "partner_prediction_chain": "B",
                        "sequence_basis": basis, "target_sequence_sha256": sha256(full.encode()).hexdigest(),
                        "target_fasta": target_info, "partner_fasta": partner_info,
                        "observed_residues": sorted(mapped, key=lambda r: r["prediction_position"]),
                        "unobserved_positions": [i for i in range(1, len(full) + 1) if i not in occupied]}}
