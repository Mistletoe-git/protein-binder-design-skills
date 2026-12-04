"""Validate and report an existing review record. Uses only the standard library."""

import argparse
import csv
import datetime
import hashlib
import html
import io
import json
import math
from pathlib import Path
import re
import tempfile


SCHEMA_PATH = Path(__file__).resolve().parents[1] / "schemas" / "review-v1.schema.json"
REPORT_VERSION = "1.0"
TABLES = {
    "candidates": ("candidate", "candidate_id"),
    "runs": ("run", "run_id"),
    "evidence": ("evidence", "evidence_id"),
    "metric_definitions": ("metric", "metric_id"),
    "measurements": ("measurement", None),
    "decisions": ("decision", "decision_id"),
    "experience": ("experience", "experience_id"),
}


def unique_keys(pairs):
    row = {}
    for key, value in pairs:
        if key in row:
            raise ValueError(f"duplicate JSON key {key!r}")
        row[key] = value
    return row


def read_json(data):
    def reject_constant(value):
        raise ValueError(f"invalid JSON number {value}")
    return json.loads(data.decode("utf-8-sig"), object_pairs_hook=unique_keys,
                      parse_constant=reject_constant)


def check_shape(value, spec, definitions, path):
    """Check the types, vocabulary, field sets and formats used by this schema."""
    if "$ref" in spec:
        spec = definitions[spec["$ref"].split("/")[-1]]
    if "const" in spec and value != spec["const"]:
        raise ValueError(f"{path} must be {spec['const']!r}")
    types = spec.get("type", [])
    if isinstance(types, str):
        types = [types]
    actual = {dict: "object", list: "array", str: "string", int: "number",
              float: "number", type(None): "null"}.get(type(value), "boolean")
    if types and actual not in types:
        raise ValueError(f"{path} must have type {' or '.join(types)}")
    if "enum" in spec and value not in spec["enum"]:
        raise ValueError(f"{path} must be one of {spec['enum']}")
    if isinstance(value, dict):
        fields = spec["properties"]
        extra = set(value) - set(fields)
        absent = set(spec["required"]) - set(value)
        if extra or absent:
            raise ValueError(f"{path} has extra fields {sorted(extra)} and missing fields {sorted(absent)}")
        for key, member in value.items():
            check_shape(member, fields[key], definitions, f"{path}.{key}")
    elif isinstance(value, list):
        if len(value) < spec.get("minItems", 0):
            raise ValueError(f"{path} has too few entries")
        for index, member in enumerate(value):
            check_shape(member, spec["items"], definitions, f"{path}[{index}]")
        if spec.get("uniqueItems") and len(set(value)) != len(value):
            raise ValueError(f"duplicate value at {path}")
    elif isinstance(value, str):
        if "pattern" in spec:
            pattern = spec["pattern"]
            match = re.fullmatch(pattern, value) if pattern.startswith("^") else re.search(pattern, value)
            if not match:
                raise ValueError(f"{path} has invalid text or identifier")
        if len(value) < spec.get("minLength", 0):
            raise ValueError(f"{path} is too short")
        if spec.get("format") == "date":
            try:
                if not re.fullmatch(r"[0-9]{4}-[0-9]{2}-[0-9]{2}", value):
                    raise ValueError()
                datetime.date.fromisoformat(value)
            except ValueError as error:
                raise ValueError(f"{path} must be a calendar date YYYY-MM-DD") from error
    elif isinstance(value, float) and not math.isfinite(value):
        raise ValueError(f"{path} must be finite")


def validate(bundle, schema):
    check_shape(bundle, schema, schema["$defs"], "record")
    indexes = {}
    for table, (_, id_field) in TABLES.items():
        if id_field:
            indexes[table] = {row[id_field]: row for row in bundle[table]}
            if len(indexes[table]) != len(bundle[table]):
                raise ValueError(f"duplicate {id_field} in {table}")

    def require(table, key):
        if key not in indexes[table]:
            raise ValueError(f"unknown {table} key {key!r}")
        return indexes[table][key]

    for item in bundle["evidence"]:
        if (item["source_kind"] == "synthetic_fixture") != (item["evidence_kind"] == "synthetic_example"):
            raise ValueError("a synthetic source and a synthetic assertion must be labeled together")
    for table in ("measurements", "decisions", "experience"):
        for row in bundle[table]:
            if "candidate_id" in row:
                require("candidates", row["candidate_id"])
            for evidence_id in row["evidence_ids"]:
                require("evidence", evidence_id)
    seen = set()
    for row in bundle["measurements"]:
        key = tuple(row[k] for k in ("candidate_id", "run_id", "metric_id"))
        if key in seen:
            raise ValueError(f"duplicate measurement key {key}")
        seen.add(key)
        run = require("runs", row["run_id"])
        metric = require("metric_definitions", row["metric_id"])
        if row["status"] != "reported":
            if row["value"] is not None or not row.get("reason"):
                raise ValueError(f"{key} requires a null value and a reason")
            continue
        if row["value"] is None or not row["evidence_ids"]:
            raise ValueError(f"{key} requires a numeric value and at least one evidence ID")
        sources = [require("evidence", ref) for ref in row["evidence_ids"]]
        synthetic = [s["source_kind"] == "synthetic_fixture" for s in sources]
        if any(synthetic) != all(synthetic) or all(synthetic) != (run["role"] == "fixture"):
            raise ValueError(f"{key} mixes synthetic examples and real observations")
        if metric["category"].startswith("experimental_") and run["role"] != "fixture":
            empirical = any(s["source_kind"] in {"publication", "experimental_record"} and
                            s["evidence_kind"] in {"direct_observation", "experimental_interpretation"}
                            for s in sources)
            if run["role"] != "experimental_assay" or not empirical:
                raise ValueError(f"{key} requires an experimental assay and empirical evidence")
    return indexes


def md(value):
    """Show supplied strings as inert Markdown text on one line."""
    flat = " ".join(str(value).split())
    escaped = html.escape(flat, quote=False)
    escaped = re.sub(r"([\\`*_{}\[\]()#!|~])", r"\\\1", escaped)
    return re.sub(r"^(\d+)?([.+-])(?=\s|$)", r"\1\\\2", escaped)


def dossier(bundle, indexes):
    task = bundle["task"]
    lines = ["# Existing binder result review", "", md(task["question"]), "",
             f"{md(task['target_label'])} · construct {md(task['target_construct_id'])} · state {md(task['target_state_id'])}.",
             "", "## Candidate records", ""]
    for item in bundle["candidates"]:
        key = item["candidate_id"]
        lines.extend([f"### {md(key)}", "", f"{md(item['original_name'])} · binder construct {md(item['binder_construct_id'])}.", ""])
        measures = [r for r in bundle["measurements"] if r["candidate_id"] == key]
        if not measures:
            lines.append("No measurement rows supplied.")
        for row in measures:
            metric = indexes["metric_definitions"][row["metric_id"]]
            run = indexes["runs"][row["run_id"]]
            reading = f"{row['value']} {md(metric['unit'])}" if row["status"] == "reported" else md(row["status"])
            reason = f" — {md(row['reason'])}" if "reason" in row else ""
            evidence = ", ".join(md(s) for s in row["evidence_ids"]) or "none supplied"
            lines.append(f"- **{md(metric['label'])}** ({md(metric['metric_id'])}) — {reading}{reason}. "
                         f"Run {md(run['run_id'])} ({md(run['role'])}) · evidence {evidence}.")
        lines.append("")
        for row in bundle["decisions"]:
            if row["candidate_id"] == key:
                sources = ", ".join(md(s) for s in row["evidence_ids"]) or "none supplied"
                lines.extend([f"**{md(row['outcome'])}** ({md(row['record_date'])}). "
                              f"{md(row['rationale'])} Linked evidence — {sources}.", ""])
    lines.extend(["## Metric definitions", ""])
    for row in bundle["metric_definitions"]:
        lines.extend([f"### {md(row['metric_id'])}", "", f"{md(row['label'])} ({md(row['category'])}).", "",
                      "| Attribute | Definition |", "| --- | --- |",
                      f"| Unit | {md(row['unit'])} |", f"| Scale | {md(row['scale'])} |",
                      f"| Implementation | {md(row['implementation'])} |",
                      f"| Structural scope | {md(row['scope'])} |", f"| Selection | {md(row['selection'])} |",
                      f"| Ordered pair | {md(row['pair_order'])} |", f"| Reference | {md(row['reference'])} |",
                      f"| Aggregation | {md(row['aggregation'])} |", f"| Preferred direction | {md(row['preferred_direction'])} |", ""])
    lines.extend(["## Evidence and limitations", ""])
    for row in bundle["evidence"]:
        lines.extend([f"### {md(row['evidence_id'])}", "", f"{md(row['claim'])}", "",
                      f"- {md(row['source'])} · {md(row['locator'])}.",
                      f"- {md(row['source_kind'])} · {md(row['evidence_kind'])}.",
                      f"- {md(row['limitations'])}", ""])
    lines.extend(["## Experience records", ""])
    if not bundle["experience"]:
        lines.append("No experience entries supplied.")
    for row in bundle["experience"]:
        sources = ", ".join(md(s) for s in row["evidence_ids"])
        lines.extend([f"### {md(row['experience_id'])}", "", md(row["outcome"]), "",
                      f"- **Scope** — {md(row['scope'])}", f"- **Limitations** — {md(row['limitations'])}",
                      f"- **Evidence** — {sources}", ""])
    return "\n".join(lines).rstrip() + "\n"


def tsv(rows, fields):
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({key: json.dumps(value, ensure_ascii=False) if isinstance(value, list) else value
                         for key, value in row.items()})
    return buffer.getvalue().encode("utf-8")


def json_bytes(value):
    return (json.dumps(value, indent=2, ensure_ascii=False) + "\n").encode("utf-8")


def make_outputs(raw, schema_data):
    bundle = read_json(raw)
    schema = read_json(schema_data)
    indexes = validate(bundle, schema)
    files = {"review-input.json": raw, "dossier.md": dossier(bundle, indexes).encode("utf-8")}
    for name, (kind, _) in TABLES.items():
        fields = list(schema["$defs"][kind]["properties"])
        files[name + ".tsv"] = tsv(bundle[name], fields)
    files["manifest.json"] = json_bytes({
        "report_version": REPORT_VERSION, "schema_version": bundle["schema_version"],
        "task_id": bundle["task"]["task_id"], "schema_sha256": hashlib.sha256(schema_data).hexdigest(),
        "row_counts": {name: len(bundle[name]) for name in TABLES},
        "sha256": {name: hashlib.sha256(content).hexdigest() for name, content in files.items()},
    })
    return files


def is_current(path, files):
    return (path.is_dir() and not path.is_symlink()
            and {p.name for p in path.iterdir()} == set(files)
            and all(not (path / name).is_symlink() and (path / name).is_file() and
                    (path / name).read_bytes() == data for name, data in files.items()))


def review(source, destination):
    files = make_outputs(source.read_bytes(), SCHEMA_PATH.read_bytes())
    if destination.exists() or destination.is_symlink():
        if is_current(destination, files):
            return "already current"
        raise ValueError("output destination already exists and differs; choose a new directory")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".review-", dir=destination.parent) as staging:
        report = Path(staging) / "report"
        report.mkdir()
        for name, data in files.items():
            (report / name).write_bytes(data)
        try:
            report.rename(destination)
        except OSError:
            if is_current(destination, files):
                return "already current"
            raise
    return "written"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="UTF-8 JSON review record")
    parser.add_argument("--out", type=Path, required=True, help="directory for this review")
    args = parser.parse_args()
    try:
        status = review(args.source, args.out)
    except (OSError, ValueError) as error:
        parser.exit(2, f"review error: {error}\n")
    print(f"{status}: {args.out / 'dossier.md'}")


if __name__ == "__main__":
    main()
