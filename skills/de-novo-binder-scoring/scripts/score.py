"""Compute retrospective confidence/pose metrics or join existing score tables."""
import argparse
import csv
import hashlib
import io
import json
import math
import sys
from pathlib import Path

from digbiolab_metrics import measure_direction

KEY = ("case_id", "sample_id")


def label(value):
    if not value or value.strip() != value or any(c in value for c in "\r\n\t"):
        raise ValueError("Provide a nonempty identifier without surrounding whitespace or control characters.")
    return value


def number(value, name, maximum=None):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"{name} contains a non-finite or nonnumeric value")
    if value < 0 or (maximum is not None and value > maximum):
        raise ValueError(f"{name} contains an out-of-range value: {value}")
    return value


def square(matrix, size, name, maximum=None):
    if not isinstance(matrix, list) or len(matrix) != size:
        raise ValueError(f"{name} must have {size} rows")
    for row in matrix:
        if not isinstance(row, list) or len(row) != size:
            raise ValueError(f"{name} must have {size} columns in each row")
        for value in row:
            number(value, name, maximum)
    return matrix


def json_input(path):
    data = path.read_bytes()
    result = json.loads(data)
    if not isinstance(result, dict):
        raise ValueError(f"{path.name} must contain a JSON object")
    return result, hashlib.sha256(data).hexdigest()


def confidence(args):
    record, digest = json_input(args.input)
    ids = record.get("token_chain_ids")
    if not isinstance(ids, list) or not ids or any(not isinstance(i, str) or not i.strip() for i in ids):
        raise ValueError("Full-confidence JSON needs one nonempty token_chain_ids string per PAE row")
    if args.receptor == args.partner:
        raise ValueError("Choose two distinct token chains")
    matrix = square(record.get("pae"), len(ids), "pae")
    rows = [i for i, chain in enumerate(ids) if chain == args.receptor]
    cols = [i for i, chain in enumerate(ids) if chain == args.partner]
    if not rows or not cols:
        raise ValueError("Missing requested chain in token_chain_ids")
    cutoff = args.protein_ipsae_cutoff
    if cutoff is not None and (not math.isfinite(cutoff) or cutoff <= 0):
        raise ValueError("A protein ipSAE PAE cutoff must be positive and finite")
    forward = measure_direction(matrix, rows, cols, cutoff)
    reverse = measure_direction(matrix, cols, rows, cutoff)
    row = {
        "case_id": label(args.case_id), "sample_id": label(args.sample_id),
        "confidence_evidence": args.evidence, "confidence_source": args.input.name,
        "confidence_sha256": digest, "receptor_token_chain": args.receptor,
        "partner_token_chain": args.partner, "token_pairs_per_direction": len(rows) * len(cols),
        "pae_receptor_to_partner_angstrom": forward["mean_pae"],
        "pae_partner_to_receptor_angstrom": reverse["mean_pae"],
        "ipae_angstrom": (forward["mean_pae"] + reverse["mean_pae"]) / 2,
        "lis_receptor_to_partner": forward["lis"], "lis_partner_to_receptor": reverse["lis"],
        "lis_pairs_receptor_to_partner": forward["lis_pairs"], "lis_pairs_partner_to_receptor": reverse["lis_pairs"],
        "lis": (forward["lis"] + reverse["lis"]) / 2,
        "protein_ipsae_pae_cutoff_angstrom": cutoff, "protein_ipsae_receptor_to_partner": forward["ipsae"],
        "protein_ipsae_partner_to_receptor": reverse["ipsae"],
        "protein_ipsae": max(forward["ipsae"], reverse["ipsae"]) if cutoff is not None else None,
        "af3_iptm": None, "af3_ptm": None, "af3_pair_iptm_receptor_partner": None,
        "af3_pair_iptm_partner_receptor": None, "summary_source": None, "summary_sha256": None,
        "summary_chain_order": None,
    }
    if args.summary is None:
        if args.chain_order:
            raise ValueError("--chain-order requires --summary")
        return row
    summary, sha = json_input(args.summary)
    if not any(field in summary for field in ("iptm", "ptm", "chain_pair_iptm")):
        raise ValueError("Summary JSON must include at least one of iptm, ptm, chain_pair_iptm")
    row.update(summary_source=args.summary.name, summary_sha256=sha)
    for field in ("iptm", "ptm"):
        if field in summary:
            row["af3_" + field] = number(summary[field], field, 1)
    native_order = summary.get("chain_ids")
    if "chain_ids" in summary and (not isinstance(native_order, list) or
                                   any(not isinstance(chain, str) or not chain for chain in native_order)):
        raise ValueError("Summary chain_ids must be an array of chain labels")
    if native_order is not None and args.chain_order is not None and args.chain_order != native_order:
        raise ValueError("--chain-order disagrees with the summary's own chain_ids")
    order = native_order if native_order is not None else args.chain_order
    if order is not None and (len(order) != len(set(order)) or set(order) != set(ids)):
        raise ValueError("The explicit summary chain order must contain every token chain exactly once")
    if "chain_pair_iptm" in summary:
        if not order:
            raise ValueError("This summary lacks chain_ids; supply --chain-order in its actual row order")
        pairs = square(summary["chain_pair_iptm"], len(order), "chain_pair_iptm", 1)
        i, j = order.index(args.receptor), order.index(args.partner)
        row["af3_pair_iptm_receptor_partner"] = pairs[i][j]
        row["af3_pair_iptm_partner_receptor"] = pairs[j][i]
    if order:
        row["summary_chain_order"] = json.dumps(order)
    return row


def pose(args):
    from compare_poses import compare
    report = compare(args.reference, args.mobile, args.align, args.measure, args.reference_kind,
                     args.reference_model, args.mobile_model, args.reference_altloc, args.mobile_altloc)
    fit = report["alignment"]
    partner = report["evaluation"]
    return {
        "case_id": label(args.case_id), "sample_id": label(args.sample_id),
        "reference_kind": args.reference_kind, "mobile_kind": args.mobile_kind,
        "reference_source": args.reference.name, "reference_sha256": report["reference"]["source_sha256"],
        "mobile_source": args.mobile.name, "mobile_sha256": report["mobile"]["source_sha256"],
        "reference_model": args.reference_model, "mobile_model": args.mobile_model,
        "reference_altloc": args.reference_altloc, "mobile_altloc": args.mobile_altloc,
        "fit_chain_reference": fit["reference_chain"], "fit_chain_mobile": fit["mobile_chain"],
        "partner_chain_reference": partner["reference_chain"], "partner_chain_mobile": partner["mobile_chain"],
        "fit_ca_count": fit["matched_ca"], "partner_ca_count": partner["matched_ca"],
        "fit_ca_rmsd_angstrom": fit["ca_rmsd_angstrom"],
        "partner_ca_rmsd_after_receptor_fit_angstrom": partner["ca_rmsd_angstrom"],
    }


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, strict=True)
        fields = reader.fieldnames or []
        if len(set(fields)) != len(fields) or any(not name.strip() for name in fields):
            raise ValueError(f"{path.name}: blank or repeated header")
        if not set(KEY).issubset(fields):
            raise ValueError(f"{path.name} requires case_id and sample_id")
        indexed = {}
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{path.name}:{reader.line_num}: wrong field count")
            key = tuple(label(row[name]) for name in KEY)
            if key in indexed:
                raise ValueError(f"{path.name}:{reader.line_num}: duplicate key {key}")
            indexed[key] = row
    if not indexed:
        raise ValueError(f"{path.name}: empty table")
    return fields, indexed


def merge(args):
    fields, rows = table(args.tables[0])
    for path in args.tables[1:]:
        more_fields, right = table(path)
        if right.keys() != rows.keys():
            raise ValueError(f"{path.name}: unmatched keys, missing {sorted(rows.keys() - right.keys())[:3]}, "
                             f"extra {sorted(right.keys() - rows.keys())[:3]}")
        extra = [f for f in more_fields if f not in KEY]
        overlap = sorted(set(fields).intersection(extra))
        if overlap:
            raise ValueError(f"{path.name}: repeated measurement column(s) {overlap}")
        fields.extend(extra)
        for key, row in rows.items():
            row.update({f: right[key][f] for f in extra})
    return fields, rows.values()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(required=True, dest="action")
    conf = sub.add_parser("confidence", help="Existing AF3-style full-confidence JSON")
    conf.add_argument("input", type=Path)
    conf.add_argument("--receptor", required=True, help="Alignment chain as recorded in the token array")
    conf.add_argument("--partner", required=True)
    conf.add_argument("--evidence", choices=("synthetic", "prediction"), required=True)
    conf.add_argument("--summary", type=Path, help="Optional AF3 summary JSON from the same prediction sample")
    conf.add_argument("--chain-order", nargs="+", help="Actual row/column chain order of the summary matrix")
    conf.add_argument("--protein-ipsae-cutoff", type=float, help="Compute protein ipSAE at this PAE cutoff (Å); "
                      "asserts each token in both selected chains corresponds to one canonical amino acid")
    struct = sub.add_parser("pose", help="Receptor-aligned C-alpha RMSD between two existing structures (NumPy)")
    struct.add_argument("reference", type=Path)
    struct.add_argument("mobile", type=Path)
    struct.add_argument("--align", required=True, nargs=2, metavar=("REFERENCE_CHAIN", "MOBILE_CHAIN"))
    struct.add_argument("--measure", required=True, nargs=2, metavar=("REFERENCE_CHAIN", "MOBILE_CHAIN"))
    for role in ("reference", "mobile"):
        struct.add_argument(f"--{role}-kind", required=True, choices=("experimental", "design", "prediction", "synthetic"))
        struct.add_argument(f"--{role}-model", type=int, default=1)
        struct.add_argument(f"--{role}-altloc")
    for command in (conf, struct):
        command.add_argument("--case-id", required=True)
        command.add_argument("--sample-id", required=True)
    join = sub.add_parser("merge", help="One-to-one merge on case_id and sample_id")
    join.add_argument("tables", type=Path, nargs="+")
    for item in (conf, struct, join):
        item.add_argument("--out", type=Path, help="New CSV file (default: standard output)")
    args = parser.parse_args()
    try:
        if args.action == "merge":
            if len(args.tables) < 2:
                raise ValueError("Provide two or more distinct input tables")
            fields, rows = merge(args)
        else:
            row = confidence(args) if args.action == "confidence" else pose(args)
            fields, rows = list(row), [row]
        output = io.StringIO(newline="")
        writer = csv.DictWriter(output, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        if args.out:
            with args.out.open("x", encoding="utf-8", newline="") as handle:
                handle.write(output.getvalue())
        else:
            sys.stdout.write(output.getvalue())
    except (ValueError, OSError, csv.Error) as exc:
        parser.exit(2, f"Scoring failed: {exc}\n")


if __name__ == "__main__":
    main()

