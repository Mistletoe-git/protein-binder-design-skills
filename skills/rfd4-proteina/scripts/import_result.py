"""Import one completed native RFD4-Proteina coordinate artifact for local review."""
import argparse
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import sys


AA = dict(zip("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
              "ARNDCQEGHILKMFPSTWYV"))
FIELDS = ("group_PDB", "id", "type_symbol", "label_atom_id", "label_comp_id", "label_asym_id",
          "label_seq_id", "Cartn_x", "Cartn_y", "Cartn_z")
LIMIT = 128 * 1024 * 1024
REVISION = "bc004fe61811225b83ef5a815963dfed47dd3639"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_artifact(path):
    endings = ("_generated.cif", "_generated.cif.gz", "_generated.cif.zst")
    if not path.name.endswith(endings):
        raise ValueError("expected a native *_generated.cif, .cif.gz or .cif.zst artifact")
    if not path.is_file() or path.stat().st_size > LIMIT:
        raise ValueError("expected a local file up to 128 MiB")
    encoded = path.read_bytes()
    if path.suffix == ".gz":
        opener = gzip.open
        decoding_error = gzip.BadGzipFile
    elif path.suffix == ".zst":
        try:
            from compression import zstd
            opener = zstd.open
            decoding_error = zstd.ZstdError
        except ImportError:
            try:
                import zstandard
            except ImportError as exc:
                raise ValueError("Zstd decoding requires Python 3.14+ or the zstandard package") from exc
            opener = zstandard.open
            decoding_error = zstandard.ZstdError
    else:
        return encoded, encoded
    try:
        with opener(io.BytesIO(encoded), "rb") as stream:
            payload = stream.read(LIMIT + 1)
    except decoding_error as exc:
        raise ValueError("invalid compressed coordinate input") from exc
    if len(payload) > LIMIT:
        raise ValueError("decompressed coordinate exceeds 128 MiB")
    return encoded, payload


def inspect_cif(raw, chain):
    try:
        import gemmi
    except ImportError as exc:
        raise ValueError("install the parser with: python -m pip install -r requirements.txt") from exc
    document = gemmi.cif.read_string(raw, check_level=2)
    if len(document) != 1:
        raise ValueError("expected one named mmCIF data block")
    block = document.sole_block()
    table = block.find_mmcif_category("_atom_site.")
    columns = {tag.split(".",1)[1].lower(): i for i,tag in enumerate(table.tags)}
    missing = [key for key in FIELDS if key.lower() not in columns]
    if not len(table) or missing:
        raise ValueError(f"missing atom_site data or required fields: {missing}")
    models, ids, atom_keys, residues = set(), set(), set(), {}
    annotations = [key for key in columns if key.startswith("annotation_") or key=="is_unindexed_insertion"]
    counters = {}
    for line, row in enumerate(table, 1):
        def value(key, fallback=""):
            idx = columns.get(key.lower())
            return fallback if idx is None else gemmi.cif.as_string(row[idx])
        group, serial = value("group_PDB"), value("id")
        asym, comp, atom = value("label_asym_id"), value("label_comp_id"), value("label_atom_id")
        if group not in {"ATOM","HETATM"} or not all((serial,asym,comp,atom,value("type_symbol"))) or serial in ids:
            raise ValueError(f"invalid group, missing identity or duplicate atom ID at atom_site row {line}")
        ids.add(serial)
        xyz = [float(value(k)) for k in ("Cartn_x","Cartn_y","Cartn_z")]
        if not all(math.isfinite(n) for n in xyz):
            raise ValueError(f"nonfinite coordinate at atom_site row {line}")
        model = int(value("pdbx_PDB_model_num","1"))
        if model < 1:
            raise ValueError(f"invalid model serial at row {line}")
        models.add(model)
        counters[asym] = counters.get(asym,0)+1
        if asym != chain:
            continue
        raw_seq = value("label_seq_id")
        if group=="HETATM" and not raw_seq:
            continue
        if group != "ATOM" or comp not in AA or not raw_seq.isascii() or not raw_seq.isdigit() or int(raw_seq)<1:
            raise ValueError(f"selected chain has an unsupported polymer residue or label_seq_id at row {line}")
        seq_id = int(raw_seq)
        alt = value("label_alt_id")
        key = (seq_id, atom, alt)
        if key in atom_keys:
            raise ValueError(f"duplicate selected atom identity at row {line}")
        atom_keys.add(key)
        identity = (comp, value("auth_asym_id"), value("auth_seq_id"), value("pdbx_PDB_ins_code"))
        record = residues.setdefault(seq_id, {"identity": identity, "ca_locations": set()})
        if record["identity"] != identity:
            raise ValueError(f"conflicting residue identity at label position {seq_id}")
        if atom == "CA":
            if value("type_symbol").upper() != "C":
                raise ValueError(f"non-carbon C-alpha at row {line}")
            record["ca_locations"].add(alt)
    if len(models)!=1:
        raise ValueError("multi-model result requires an explicit model export before importing")
    if not residues:
        raise ValueError(f"no standard protein residues in label_asym_id {chain!r}. Available chains: {sorted(counters)}")
    ordered = sorted(residues)
    if ordered[-1]-ordered[0]+1 != len(ordered):
        raise ValueError("gap in observed label_seq_id values; cannot export a contiguous observed FASTA")
    mapping = []
    for seq_id in ordered:
        item = residues[seq_id]
        if not item["ca_locations"] or ("" in item["ca_locations"] and len(item["ca_locations"])>1):
            raise ValueError(f"missing or ambiguous C-alpha at label position {seq_id}")
        comp, author_chain, author_id, insertion = item["identity"]
        mapping.append({"label_seq_id":seq_id, "label_comp_id":comp, "auth_asym_id":author_chain or None,
                        "auth_seq_id":author_id or None, "insertion_code":insertion or None})
    sequence = "".join(AA[v["label_comp_id"]] for v in mapping)
    meta = {"data_block":block.name, "model":next(iter(models)), "atom_rows":len(table),
            "atom_counts_by_label_chain":counters, "selected_label_asym_id":chain, "observed_residues":mapping,
            "atom_site_provenance_columns":sorted(annotations), "sequence_sha256":sha(sequence.encode("ascii")),
            "sequence_basis":"contiguous observed standard protein residues, ordered by label_seq_id",
            "gemmi_version":gemmi.__version__, "origin":"unverified_completed_file",
            "source_code_revision":None, "checkpoint":None, "backend_execution":"not_observed"}
    if block.find_value("_local_fixture.kind") == "synthetic_adapter_fixture":
        meta["origin"] = "input_declares_synthetic_adapter_fixture"
    return sequence, meta


def import_result(source, chain, out):
    encoded, raw = read_artifact(source)
    sequence, meta = inspect_cif(raw, chain)
    fasta = (">observed_chain\n"+sequence+"\n").encode("ascii")
    meta.update(source_filename=source.name, input_sha256=sha(encoded), coordinate_sha256=sha(raw),
                fasta_sha256=sha(fasta), reader_contract_revision=REVISION,
                artifacts={"coordinates":"result.cif","observed_sequence":"observed.fasta"})
    outputs = {"result.cif":raw, "observed.fasta":fasta,
               "provenance.json":(json.dumps(meta,ensure_ascii=True,indent=2)+"\n").encode("utf-8")}
    out.mkdir(exist_ok=False)
    # The provenance record is written last so incomplete exports can be identified.
    for name, content in outputs.items():
        with (out / name).open("xb") as handle:
            handle.write(content)
    return meta


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("--chain",required=True,help="exact mmCIF label_asym_id for observed protein FASTA")
    parser.add_argument("--out",required=True,type=Path,help="new directory in an existing parent")
    args=parser.parse_args()
    try:
        meta=import_result(args.source,args.chain,args.out)
    except (ValueError,RuntimeError,OSError,EOFError) as exc:
        parser.exit(2,f"Import failed: {exc}\n")
    print(f"Imported {len(meta['observed_residues'])} residues and {meta['atom_rows']} coordinate rows.")


if __name__=="__main__":
    main()
