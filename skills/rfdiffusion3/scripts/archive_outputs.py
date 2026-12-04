"""Archive existing Foundry RFD3 output files and check coordinate provenance locally."""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

PIN = "1acc43ad5dc5124988a15b0aaa5a4bc5e9082bcb"
NAME = re.compile(r"(?P<prefix>.+)_(?P<batch>0|[1-9]\d*)_(?:(?P<traj>denoised|noisy)_)?model_(?P<sample>0|[1-9]\d*)\.(?P<ext>cif(?:\.gz)?|json)")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def keys_without_duplicates(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON key {key!r}")
        result[key] = value
    return result


def add_identity(lookup, chain, number, insertion, identifier, namespace):
    if chain in {None, "?", "."} or number in {None, "?", ".", ""}:
        return
    for token in {chain + number, chain + number + insertion}:
        lookup.setdefault(token, {}).setdefault(identifier, set()).add(namespace)


def parse_cif(data):
    try:
        from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    except ImportError as exc:
        raise ValueError("Install Biopython in the Python environment used to read mmCIF coordinates") from exc
    text = data.decode("utf-8-sig")
    if len(re.findall(r"(?im)^\s*data_\S+", text)) != 1:
        raise ValueError("Expected a single mmCIF data block")
    parsed = MMCIF2Dict(io.StringIO(text))
    cols = {k.removeprefix("_atom_site."): v for k, v in parsed.items() if k.startswith("_atom_site.")}
    required = {"id", "label_asym_id", "label_comp_id", "label_seq_id", "Cartn_x", "Cartn_y", "Cartn_z"}
    absent = required - cols.keys()
    if absent:
        raise ValueError("Missing mmCIF atom_site fields: " + ", ".join(sorted(absent)))
    n = len(cols["id"])
    if not n or any(len(column) != n for column in cols.values()):
        raise ValueError("Empty coordinates or unequal atom_site column lengths")
    if len(set(cols["id"])) != n:
        raise ValueError("Repeated atom_site.id in the coordinate file")
    lookup, labels, authors, states = {}, set(), set(), set()
    for i in range(n):
        def get(key):
            return cols[key][i] if key in cols else None
        if not all(math.isfinite(float(get("Cartn_" + axis))) for axis in "xyz"):
            raise ValueError(f"Nonfinite coordinate at atom_site row {i + 1}")
        state = get("pdbx_PDB_model_num") or "1"
        if not state.isdecimal() or int(state) < 1:
            raise ValueError(f"Invalid model number at atom_site row {i + 1}")
        states.add(state)
        label = (get("label_asym_id"), get("label_seq_id"), get("label_comp_id"))
        auth = (get("auth_asym_id"), get("auth_seq_id"), get("auth_comp_id"))
        ins = get("pdbx_PDB_ins_code")
        insertion = "" if ins in {None, ".", "?"} else ins
        identity = json.dumps([state, *auth, insertion, *label], ensure_ascii=False)
        add_identity(lookup, auth[0], auth[1], insertion, identity, "author")
        add_identity(lookup, label[0], label[1], "", identity, "label")
        labels.add(label[0])
        if auth[0] is not None:
            authors.add(auth[0])
    return {"atom_site_rows": n, "model_numbers": sorted(states), "label_chains": sorted(labels),
            "author_chains": sorted(authors)}, lookup


def read_reference(path):
    raw = path.read_bytes()
    lookup = {}
    if path.suffix.lower() == ".pdb":
        model, seen, explicit = "1", set(), False
        segments, last_chain = {}, None
        for line in raw.decode("ascii").splitlines():
            record = line[:6].strip()
            if record == "MODEL":
                explicit = True
                model = str(int(line[10:14]))
                segments, last_chain = {}, None
            elif record == "ENDMDL":
                model = None
            elif record == "TER" and last_chain is not None:
                segments[last_chain] = segments.get(last_chain, 1) + 1
                last_chain = None
            elif record in {"ATOM", "HETATM"}:
                if explicit and model is None:
                    raise ValueError("Coordinate outside MODEL in reference PDB")
                seen.add(model)
                chain, number, insertion = line[21].strip(), line[22:26].strip(), line[26].strip()
                last_chain = chain
                identity = json.dumps([model, chain, number, insertion, line[17:20].strip(), record, segments.get(chain, 1)])
                add_identity(lookup, chain, number, insertion, identity, "author")
        if not seen or len(seen) != 1:
            raise ValueError("Supply a single coordinate model in the PDB reference")
    elif path.name.lower().endswith((".cif", ".mmcif", ".cif.gz")):
        decoded = gzip.decompress(raw) if path.suffix.lower() == ".gz" else raw
        summary, lookup = parse_cif(decoded)
        if len(summary["model_numbers"]) != 1:
            raise ValueError("Supply a single coordinate model in the mmCIF reference")
    else:
        raise ValueError("Reference must be PDB, mmCIF, or .cif.gz")
    return {"name": path.name, "sha256": digest(raw)}, lookup


def token_match(token, lookup):
    if lookup is None:
        return "not_checked", []
    matches = lookup.get(token, {})
    status = "matched" if len(matches) == 1 else "ambiguous" if matches else "absent"
    return status, [{"identity": json.loads(key), "namespaces": sorted(value)} for key, value in matches.items()]


def write_table(path, headers, rows):
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=headers, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def archive(directory, out, reference=None):
    if os.path.lexists(out):
        raise FileExistsError(f"Choose a new output directory: {out}")
    if not directory.is_dir():
        raise ValueError("Pass one existing, flat Foundry output directory")
    if directory.resolve() in out.resolve().parents:
        raise ValueError("Place the archive outside its source directory")
    reference_info, input_lookup = read_reference(reference) if reference else (None, None)
    groups, ignored = {}, []
    for path in sorted(directory.iterdir()):
        match = NAME.fullmatch(path.name)
        if path.is_symlink() or not path.is_file() or not match:
            ignored.append(path.name)
            continue
        fields = match.groupdict()
        key = (fields["prefix"], fields["batch"], fields["sample"])
        role = fields["traj"] or ("metadata" if fields["ext"] == "json" else "coordinates")
        if fields["traj"] and fields["ext"] == "json":
            raise ValueError(f"Unexpected trajectory JSON {path.name}")
        files = groups.setdefault(key, {})
        if role in files:
            raise ValueError(f"Conflicting {role} files for {key}")
        files[role] = path
    if not groups:
        raise ValueError("No matching RFD3 final outputs or trajectories found")
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".rfd3-", dir=out.parent) as temporary:
        stage = Path(temporary)
        raw_dir = stage / "raw"
        raw_dir.mkdir()
        samples, mappings, metrics = [], [], []
        for (prefix, batch, index), files in groups.items():
            stem = f"{prefix}_{batch}_model_{index}"
            meta, coordinates, lookup, artifacts = {}, None, None, []
            for role, path in files.items():
                raw = path.read_bytes()
                (raw_dir / path.name).write_bytes(raw)
                artifacts.append({"role": role, "name": path.name, "sha256": digest(raw), "bytes": len(raw)})
                if role == "coordinates":
                    cif = gzip.decompress(raw) if path.name.endswith(".gz") else raw
                    coordinates, lookup = parse_cif(cif)
                    if len(coordinates["model_numbers"]) != 1:
                        raise ValueError(f"Multi-model final coordinate file: {path.name}")
                elif role == "metadata":
                    meta = json.loads(raw, object_pairs_hook=keys_without_duplicates)
                    if not isinstance(meta, dict):
                        raise ValueError(f"Expected a JSON metadata object in {path.name}")
            seed = meta.get("seed")
            if seed is not None and type(seed) is not int:
                raise ValueError(f"Unsupported top-level seed value for {stem}")
            seed_state = "recorded" if seed is not None else "null" if "seed" in meta else "absent"
            metric_keys, mapping = meta.get("metrics", {}), meta.get("diffused_index_map", {})
            if not isinstance(metric_keys, dict) or not isinstance(mapping, dict):
                raise ValueError(f"Unsupported metric or index-map object for {stem}")
            for key, value in metric_keys.items():
                metrics.append({"sample_id": stem, "native_metric_key": key,
                                "raw_json_value": json.dumps(value, ensure_ascii=False)})
            for src, dst in mapping.items():
                if not isinstance(dst, str):
                    raise ValueError(f"Non-string index-map destination in {stem}")
                src_status, src_matches = token_match(src, input_lookup)
                dst_status, dst_matches = token_match(dst, lookup)
                mappings.append({"sample_id": stem, "source_token": src, "output_token": dst,
                                 "source_status": src_status, "output_status": dst_status,
                                 "source_matches": src_matches, "output_matches": dst_matches})
            missing = [role for role in ("coordinates", "metadata") if role not in files]
            samples.append({"sample_id": stem, "prefix": prefix, "batch_index": int(batch), "model_index": int(index),
                            "pair_status": "complete" if not missing else "missing_" + "_and_".join(missing),
                            "seed_state": seed_state, "seed": seed, "coordinates": coordinates,
                            "mapping_state": "recorded" if "diffused_index_map" in meta else "absent",
                            "mapping_entries": len(mapping), "metric_keys": sorted(metric_keys), "artifacts": artifacts})
        manifest = {"schema_version": "1.0", "writer_reference_commit": PIN, "producer_commit": None,
                    "input_reference": reference_info, "samples": samples, "mappings": mappings,
                    "ignored_entries": ignored, "inference_executed": False}
        write_table(stage/"samples.tsv", ["sample_id", "prefix", "batch_index", "model_index", "pair_status", "seed_state", "seed", "mapping_state", "mapping_entries"], samples)
        write_table(stage/"mappings.tsv", ["sample_id", "source_token", "output_token", "source_status", "output_status"], mappings)
        write_table(stage/"metrics.tsv", ["sample_id", "native_metric_key", "raw_json_value"], metrics)
        (stage/"manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        out.mkdir(exist_ok=False)
        moved = []
        try:
            for name in ("raw", "samples.tsv", "mappings.tsv", "metrics.tsv", "manifest.json"):
                (stage/name).rename(out/name)
                moved.append(name)
        except OSError:
            for name in reversed(moved):
                (out/name).rename(stage/name)
            out.rmdir()
            raise
    return manifest


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="existing directory of native output files")
    parser.add_argument("--out", type=Path, required=True, help="new archive directory")
    parser.add_argument("--reference", type=Path, help="optional local single-model input PDB or mmCIF for ID checks")
    args = parser.parse_args(argv)
    try:
        manifest = archive(args.directory, args.out, args.reference)
    except (OSError, EOFError, ValueError, IndexError, KeyError) as exc:
        parser.exit(2, f"RFD3 archive failed: {exc}\n")
    print(f"Archived {len(manifest['samples'])} sample IDs into {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

