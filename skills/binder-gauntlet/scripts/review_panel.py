#!/usr/bin/env python3
"""Review an existing panel of model outputs, controls and sequence descriptors."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import shutil
import statistics
import sys
import tempfile

from sequence_profile import profile_records

OBS_FIELDS = ("member", "protocol", "sample", "metric", "unit", "value", "evidence",
              "source", "source_sha256", "claim", "interpretation", "reason")
CHECK_FIELDS = ("subject", "check", "status", "detail")
KINDS = {"prediction", "synthetic", "measurement", "deposited"}
STAGES = {"selection", "held_out", "reference", "unknown"}
ROLES = {"candidate", "positive_control", "negative_control", "reference"}
SCORE_FIELDS = {
    "ipae_angstrom": "A", "lis": "fraction", "pae_receptor_to_partner_angstrom": "A",
    "pae_partner_to_receptor_angstrom": "A", "lis_receptor_to_partner": "fraction",
    "lis_partner_to_receptor": "fraction", "af3_iptm": "fraction", "af3_ptm": "fraction",
    "af3_pair_iptm_receptor_partner": "fraction", "af3_pair_iptm_partner_receptor": "fraction",
    "lis_pairs_receptor_to_partner": "count", "lis_pairs_partner_to_receptor": "count",
    "token_pairs_per_direction": "count",
    "protein_ipsae_pae_cutoff_angstrom": "A", "protein_ipsae_receptor_to_partner": "fraction",
    "protein_ipsae_partner_to_receptor": "fraction", "protein_ipsae": "fraction",
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def token(value, label):
    if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", value):
        raise ValueError(f"{label} must start with a letter or digit and use letters, digits, _, . or -")
    return value


def words(value, label):
    if not isinstance(value, str) or not value.strip() or not value.isprintable():
        raise ValueError(f"{label} must contain printable text on one line")
    return value


def choice(value, allowed, label):
    if not isinstance(value, str) or value not in allowed:
        raise ValueError(f"{label} must be one of {', '.join(sorted(allowed))}")
    return value


def hash_value(value):
    if not isinstance(value, str) or not re.fullmatch(r"[a-f0-9]{64}", value):
        raise ValueError("expected a lowercase SHA-256 digest")
    return value


def records(value, label):
    if not isinstance(value, list) or not all(isinstance(row, dict) for row in value):
        raise ValueError(f"{label} must be a list of objects")
    return value


def by_id(rows, label):
    result = {}
    for row in records(rows, label):
        name = token(row["id"], label)
        if name in result:
            raise ValueError(f"duplicate {label} ID: {name}")
        result[name] = row
    if not result:
        raise ValueError(f"at least one {label} is required")
    return result


def finite(value):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"expected a finite numeric measurement, got {value!r}")
    return value


def load_panel(panel):
    token(panel["case_id"], "case_id")
    words(panel["title"], "title")
    members = by_id(panel["members"], "member")
    protocols = by_id(panel["protocols"], "protocol")
    for member in members.values():
        choice(member["role"], ROLES, "member role")
        words(member["source"], "member source")
        if not isinstance(member.get("sequence"), str):
            raise ValueError(f"missing sequence for {member['id']}")
    for protocol in protocols.values():
        choice(protocol["stage"], STAGES, "protocol stage")
        token(protocol["family"], "method family")
        words(protocol["settings"], "protocol settings")
    return members, protocols


def observation(row, members, protocols):
    for key, allowed in (("member", members), ("protocol", protocols)):
        if row[key] not in allowed:
            raise ValueError(f"unknown {key}: {row[key]}")
    for key in ("sample", "metric"):
        token(row[key], key)
    for key in ("unit", "source"):
        words(row[key], key)
    choice(row["evidence"], KINDS, "evidence kind")
    finite(row["value"])
    if row.get("source_sha256"):
        hash_value(row["source_sha256"])
    if any(row.get(k) for k in ("claim", "interpretation", "reason")):
        token(row["claim"], "claim")
        choice(row["interpretation"], {"supports", "conflicts", "unresolved"}, "interpretation")
        words(row["reason"], "interpretation reason")
    return {k: row.get(k, "") for k in OBS_FIELDS}


def imported_scores(raw, panel, protocol):
    """Consume the sibling scoring skill's CSV by explicit sample and token-chain mappings."""
    bindings = panel["score_samples"]
    if not isinstance(bindings, dict):
        raise ValueError("score_samples must map input sample IDs to panel member IDs")
    expected_pair = panel["score_token_chains"]
    rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
    if not rows:
        raise ValueError("score table has no data rows")
    observations, seen = [], set()
    for row in rows:
        sample = row["sample_id"]
        if row["case_id"] != panel["case_id"] or sample not in bindings or sample in seen:
            raise ValueError(f"case/sample mismatch or duplicate in score table: {row['case_id']} / {sample}")
        seen.add(sample)
        if [row["receptor_token_chain"], row["partner_token_chain"]] != expected_pair:
            raise ValueError(f"score token chains differ from panel for {sample}")
        evidence = choice(row["confidence_evidence"], {"synthetic", "prediction"}, "confidence_evidence")
        if not row["ipae_angstrom"] or not row["lis"]:
            raise ValueError(f"score row {sample} needs both iPAE and LIS")
        for metric, unit in SCORE_FIELDS.items():
            if not row.get(metric):
                continue
            is_summary = metric.startswith("af3_")
            source_prefix = "summary" if is_summary else "confidence"
            source = words(row[source_prefix + "_source"], "score source")
            sha = hash_value(row[source_prefix + "_sha256"])
            value = finite(float(row[metric]))
            if value < 0 or (unit == "fraction" and value > 1) or (unit == "count" and not value.is_integer()):
                raise ValueError(f"unexpected value for {metric}: {value}")
            observations.append(dict(member=bindings[sample], protocol=protocol, sample=sample, metric=metric,
                                     unit=unit, value=value, evidence=evidence, source=source, source_sha256=sha))
    return observations


def imported_contacts(raw, ref):
    report = json.loads(raw)
    if (hash_value(report["source_sha256"]) != hash_value(ref["sha256"])
            or report["source_model"] != ref["model"] or report["chain_pair"] != ref["author_chains"]
            or report["cutoff_A_inclusive"] != ref["cutoff_A"]):
        raise ValueError("coordinate digest, model, ordered author chains or cutoff differs from the panel")
    contacts = records(report["contacts"], "coordinate contacts")
    counts = [x["heavy_atom_pairs"] for x in contacts]
    if any(type(n) is not int or n < 1 for n in counts) or len(contacts) != report["residue_pair_count"] or sum(counts) != report["atom_pair_count"]:
        raise ValueError("coordinate report has inconsistent contact counts")
    distances = [finite(x["minimum_distance_A"]) for x in contacts]
    if any(d < 0 or d > ref["cutoff_A"] for d in distances):
        raise ValueError("unexpected coordinate contact distance")
    metrics = [("residue_pairs", "count", len(contacts)), ("heavy_atom_pairs", "count", sum(counts))]
    if distances:
        metrics.append(("closest_atom_distance", "A", min(distances)))
    return [dict(member=ref["member"], protocol=ref["protocol"], sample="coordinates", metric=m, unit=u,
                 value=v, evidence="deposited", source=report["source_file"], source_sha256=report["source_sha256"])
            for m, u, v in metrics]


def imported_pose(raw, sample, ref, mapping):
    """Bring an existing receptor-frame comparison into the evidence ledger."""
    report = json.loads(raw)
    reference, mobile = report["reference"], report["mobile"]
    if (report["reference_kind"] != "experimental" or reference["source_sha256"] != hash_value(ref["sha256"])
            or reference["model"] != ref["model"] or mobile["source_sha256"] != hash_value(mapping["mobile_sha256"])
            or mobile["model"] != mapping["mobile_model"]):
        raise ValueError(f"pose reference or mobile digest/model mismatch for {sample}")
    self_check = reference["source_sha256"] == mobile["source_sha256"] and reference["model"] == mobile["model"]
    evidence = choice(mapping["evidence"], {"prediction", "synthetic", "deposited"}, "pose evidence")
    for pair in (ref["author_chains"], mapping["mobile_chains"]):
        if not isinstance(pair, list) or len(pair) != 2 or not all(isinstance(chain, str) for chain in pair) or pair[0] == pair[1]:
            raise ValueError("pose mappings need two distinct ordered chain identifiers")
    if self_check and evidence == "prediction":
        raise ValueError("a same-file same-model comparison cannot be a held-out prediction")
    rows = []
    for idx, section in enumerate(("alignment", "evaluation")):
        result = report[section]
        if (result["reference_chain"] != ref["author_chains"][idx]
                or result["mobile_chain"] != mapping["mobile_chains"][idx]):
            raise ValueError("pose chain mapping differs from the panel")
        count = result["matched_ca"]
        value = finite(result["ca_rmsd_angstrom"])
        if type(count) is not int or count < (3 if idx == 0 else 1) or value < 0 or count != len(result["mapped_residues"]):
            raise ValueError("invalid pose atom counts or RMSD")
        for metric, unit, number in ((section + "_ca_rmsd", "A", value), (section + "_matched_ca", "count", count)):
            rows.append(dict(member=mapping["member"], protocol=mapping["protocol"], sample=sample,
                             metric=metric, unit=unit, value=number, evidence=evidence,
                             source=mobile["filename"], source_sha256=mobile["source_sha256"]))
    return rows


def assess(members, protocols, observations, descriptors):
    checks = []

    def note(subject, check, status, detail):
        checks.append(dict(subject=subject, check=check, status=status, detail=detail))

    selection_families = {p["family"] for p in protocols.values() if p["stage"] == "selection"}
    unknown_history = any(p["stage"] == "unknown" for p in protocols.values())
    for pid, p in protocols.items():
        if p["stage"] != "held_out":
            note(pid, "selection_history", p["stage"], p["settings"])
        elif p["family"] in selection_families:
            note(pid, "selection_history", "shared_family", "A method family also participated in selection.")
        elif not selection_families or unknown_history or p["family"] == "unknown" or "unknown" in selection_families:
            note(pid, "selection_history", "incomplete_history", "Method-family separation cannot be assessed.")
        else:
            note(pid, "selection_history", "distinct_family_declared", "Selection history is user-declared. Training-data overlap may persist.")

    hashes = defaultdict(list)
    for row in descriptors:
        hashes[row["sequence_sha256"]].append(row["source_id"])
    for ids in hashes.values():
        if len(ids) > 1:
            note(",".join(ids), "shared_sequence", "duplicate", "These records describe the same sequence.")

    groups = defaultdict(list)
    for row in observations:
        groups[(row["member"], row["protocol"], row["metric"], row["unit"], row["evidence"])].append(row)
    for member, rec in members.items():
        if rec["role"] != "candidate":
            continue
        held = [r for r in observations if r["member"] == member
                and protocols[r["protocol"]]["stage"] == "held_out" and r["evidence"] == "prediction"]
        note(member, "held_out_prediction", "supplied" if held else "missing",
             "Review the protocol history and pose correspondence." if held else "No actual held-out prediction was supplied.")
        for role in ("positive_control", "negative_control"):
            # A control is matched only to actual predictions under the same protocol, metric and units.
            matched = {(r["protocol"], r["metric"], r["unit"]) for r in held
                       if any((c, r["protocol"], r["metric"], r["unit"], "prediction") in groups
                              for c, entry in members.items() if entry["role"] == role)}
            note(member, "matched_" + role, "supplied" if matched else "missing",
                 f"{len(matched)} compatible protocol/metric/unit combinations among actual predictions.")

    claims = defaultdict(set)
    for row in observations:
        if row["claim"]:
            claims[(row["member"], row["claim"], row["evidence"])].add(row["interpretation"])
    for (member, claim, evidence), values in sorted(claims.items()):
        disagreement = {"supports", "conflicts"}.issubset(values)
        note(member, claim, "disagreement" if disagreement else ",".join(sorted(values)),
             f"{evidence} evidence. See per-observation reasons.")
    return checks, groups


def safe_cell(value):
    if isinstance(value, (dict, list)):
        return json.dumps(value, ensure_ascii=False)
    if isinstance(value, str) and value.lstrip().startswith(("=", "+", "-", "@")):
        return "'" + value
    return value


def write_csv(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: safe_cell(v) for k, v in row.items()})


def markdown(value):
    import html
    return html.escape(str(value)).replace("|", "&#124;")


def table(rows):
    return ["| " + " | ".join(markdown(x) for x in row) + " |" for row in rows]


def dossier(panel, members, protocols, profiles, checks, groups):
    lines = ["# " + markdown(panel["title"]), "", "## Panel and protocol history", ""]
    lines += table([("Member", "Role", "Sequence source"), ("---", "---", "---"),
                    *((m, r["role"], r["source"]) for m, r in members.items())])
    lines += [""] + table([("Protocol", "Role in selection", "Family", "Settings"), ("---", "---", "---", "---"),
                           *((p, r["stage"], r["family"], r["settings"]) for p, r in protocols.items())])
    lines += ["", "## Existing observations", "",
              "Statistics use supplied samples from a single member, protocol, evidence class, metric and unit.",
              "Synthetic values demonstrate the file format. Seed counts describe repeated outputs from a protocol.", ""]
    lines += table([("Member", "Protocol", "Evidence", "Metric", "Unit", "Samples", "Min", "Median", "Max"),
                    ("---",) * 9])
    for (member, protocol, metric, unit, evidence), rows in sorted(groups.items()):
        values = [row["value"] for row in rows]
        lines += table([(member, protocol, evidence, metric, unit, len(values), min(values), statistics.median(values), max(values))])
    if not groups:
        lines += ["", "No quantitative observations were supplied."]
    lines += ["", "## Controls, agreement and missing evidence", ""]
    lines += table([("Subject", "Check", "Result", "Detail"), ("---",) * 4,
                    *((c["subject"], c["check"], c["status"], c["detail"]) for c in checks)])
    lines += ["", "## Sequence developability", "",
              "Free-peptide estimates use the supplied full sequence. Exposure, expression and aggregation require separate evidence.", ""]
    lines += table([("Member", "Length", "pI", "Charge at pH 7.4", "GRAVY", "A280 coefficient (M⁻¹ cm⁻¹)"), ("---",) * 6,
                    *((p["source_id"], p["length"], p["pI"], p["net_charge_pH7_4"], p["gravy"],
                       p["ext_coeff_280_reduced_M1cm1"]) for p in profiles)])
    lines += ["", "## Scope and open questions", ""]
    for topic, explanation in panel["review_notes"].items():
        lines += ["- **" + markdown(topic) + "** — " + markdown(explanation)]
    lines += ["", "## Data files", "", "Per-sample values, sequence descriptors, review checks and input checksums accompany this dossier.", ""]
    return "\n".join(lines)


def review(args):
    panel_bytes = args.panel.read_bytes()
    panel = json.loads(panel_bytes)
    members, protocols = load_panel(panel)
    notes = panel["review_notes"]
    if not isinstance(notes, dict) or not notes:
        raise ValueError("review_notes must describe open questions and coverage")
    for topic, explanation in notes.items():
        words(topic, "review topic")
        words(explanation, "review note")
    sources = {"panel": {"name": args.panel.name, "sha256": digest(panel_bytes)}}
    observations = list(records(panel["observations"], "observations"))
    if bool(args.scores) != bool(args.score_protocol):
        raise ValueError("--scores and --score-protocol must be provided together")
    if args.scores:
        if args.score_protocol not in protocols:
            raise ValueError("score protocol is absent from the panel")
        raw = args.scores.read_bytes()
        observations.extend(imported_scores(raw, panel, args.score_protocol))
        sources["scores"] = {"name": args.scores.name, "sha256": digest(raw), "protocol": args.score_protocol}
    if args.contacts:
        raw = args.contacts.read_bytes()
        observations.extend(imported_contacts(raw, panel["coordinate_reference"]))
        sources["contacts"] = {"name": args.contacts.name, "sha256": digest(raw)}
    if args.pose:
        sources["poses"] = {}
    for sample, filename in args.pose:
        if sample not in panel.get("pose_samples", {}) or sample in sources["poses"]:
            raise ValueError(f"unknown or repeated pose sample: {sample}")
        path = Path(filename)
        raw = path.read_bytes()
        observations.extend(imported_pose(raw, sample, panel["coordinate_reference"], panel["pose_samples"][sample]))
        sources["poses"][sample] = {"name": path.name, "sha256": digest(raw)}
    observations = [observation(row, members, protocols) for row in observations]
    keys = Counter(tuple(row[k] for k in ("member", "protocol", "sample", "metric")) for row in observations)
    if any(count > 1 for count in keys.values()):
        raise ValueError("duplicate member/protocol/sample/metric key")
    profiles = profile_records([(m, r["sequence"]) for m, r in members.items()], json_output=True)
    checks, groups = assess(members, protocols, observations, profiles)
    if os.path.lexists(args.out):
        raise ValueError(f"output path exists: {args.out}")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=".panel-review-", dir=args.out.parent))
    try:
        write_csv(stage / "observations.csv", OBS_FIELDS, observations)
        write_csv(stage / "developability.csv", tuple(profiles[0]), profiles)
        write_csv(stage / "checks.csv", CHECK_FIELDS, checks)
        (stage / "dossier.md").write_text(dossier(panel, members, protocols, profiles, checks, groups), encoding="utf-8")
        manifest = {"case_id": panel["case_id"], "inputs": sources, "members": len(members),
                    "observations": len(observations),
                    "artifacts": {p.name: digest(p.read_bytes()) for p in sorted(stage.iterdir())}}
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        stage.rename(args.out)
    finally:
        if stage.exists():
            shutil.rmtree(stage)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path, help="panel JSON with membership, protocol history and existing observations")
    parser.add_argument("--scores", type=Path, help="de-novo-binder-scoring confidence CSV")
    parser.add_argument("--score-protocol", help="panel protocol ID for the confidence CSV")
    parser.add_argument("--contacts", type=Path, help="interface_contacts.py contacts.json for the declared deposited reference")
    parser.add_argument("--pose", nargs=2, action="append", default=[], metavar=("SAMPLE", "JSON"),
                        help="existing compare_poses.py result for a mapped sample; repeat for additional samples")
    parser.add_argument("--out", type=Path, required=True, help="new dossier directory")
    args = parser.parse_args()
    try:
        review(args)
    except (KeyError, TypeError, ValueError, OSError, csv.Error) as exc:
        parser.exit(2, f"review_panel: {exc}\n")


if __name__ == "__main__":
    main()
