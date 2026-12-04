"""Read native BindCraft2 stage tables into an offline evidence dossier."""

import argparse
import csv
import hashlib
import html
import io
import json
import math
from pathlib import Path
import re
import tempfile


STAGES = {
    "trajectories": ("1_Trajectories/!_Trajectories.csv", {"design", "hash", "terminated"}),
    "refolded": ("2_Refolded/!_Refolded.csv", {"design", "hash", "outcome", "failed_filters"}),
    "ranked": ("3_Ranked/!_Ranked.csv", {"design", "hash", "rank"}),
}
METRICS = {
    "i_pTM": "fraction", "i_pDAE": "fraction", "i_pAE": "normalized_by_31_angstrom",
    "pLDDT": "fraction", "Target_pLDDT": "fraction", "Unbound_Binder_pLDDT": "fraction",
    "Interface_BuriedArea": "angstrom_squared_binder_side",
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_stage(path, required):
    raw = path.read_bytes()
    reader = csv.reader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    header = next(reader, [])
    if any(not name for name in header) or len(set(header)) != len(header) or required - set(header):
        raise ValueError(f"{path.name}: missing required or invalid column names (required {sorted(required)})")
    rows, names = [], set()
    for record, values in enumerate(reader, 1):
        if len(values) != len(header):
            raise ValueError(f"{path.name}, record {record}: wrong number of cells")
        row = dict(zip(header, values))
        if not row["design"].strip() or not row["hash"].strip() or row["design"] in names:
            raise ValueError(f"{path.name}, record {record}: missing identity or duplicate design")
        rows.append(row)
        names.add(row["design"])
    return rows, digest(raw)


def metric_rows(stage, row):
    states = row.get("targets", "").split(";") if row.get("targets") else []
    if any(not state for state in states) or len(states) != len(set(states)):
        raise ValueError(f"{row['design']}: invalid or repeated target names")
    for metric, unit in METRICS.items():
        if metric not in row:
            continue
        raw = row[metric]
        parts = raw.split(";")
        if len(parts) > 1:
            if len(states) != len(parts):
                raise ValueError(f"{row['design']}: {metric} has {len(parts)} slots for {len(states)} targets")
            labels = states
        else:
            labels = states if len(states) == 1 else [""]
        for state, cell in zip(labels, parts):
            if cell:
                try:
                    number = float(cell)
                except ValueError as exc:
                    raise ValueError(f"{row['design']}: invalid numeric {metric} {cell!r}") from exc
                if not math.isfinite(number):
                    raise ValueError(f"{row['design']}: nonfinite {metric}")
            yield [stage, row["design"], row["hash"], metric, state, unit,
                   "reported" if cell else "missing", cell]


def read_campaign(campaign):
    if not campaign.is_dir():
        raise ValueError("campaign must be a native BindCraft2 project directory")
    files, counts, outcomes, records, observations = {}, {}, {}, [], []
    for stage, (name, required) in STAGES.items():
        path = campaign / name
        if not path.exists():
            counts[stage] = None
            continue
        rows, files[name] = read_stage(path, required)
        counts[stage] = len(rows)
        for offset, row in enumerate(rows, 1):
            if stage == "refolded":
                label = row["outcome"]
                if label not in ("passed", "rejected"):
                    raise ValueError(f"{name}: unknown candidate outcome {label!r}")
                outcomes[label] = outcomes.get(label, 0) + 1
            if stage == "ranked" and (not row["rank"].isascii() or not row["rank"].isdecimal() or int(row["rank"]) < 1):
                raise ValueError(f"{name}: invalid rank {row['rank']!r}")
            records.append({"stage": stage, "source": name, "record": offset, "fields": row})
            observations.extend(metric_rows(stage, row))
    if not files:
        raise ValueError("no supported native stage CSV files found")
    if len({int(r["fields"]["rank"]) for r in records if r["stage"] == "ranked"}) != (counts["ranked"] or 0):
        raise ValueError("ranked table contains duplicate ranks")
    metadata = []
    for path in sorted(campaign.glob("campaign_metadata*.json")):
        if path.name != "campaign_metadata.json" and not path.stem.startswith("campaign_metadata_"):
            continue
        raw = path.read_bytes()
        obj = json.loads(raw)
        if not isinstance(obj, dict):
            raise ValueError(f"{path.name}: expected a metadata object")
        files[path.name] = digest(raw)
        metadata.append({"file": path.name, **{name: obj.get(name) for name in ("version", "revision", "settings_digest")}})
    return {"source_sha256": files, "stage_rows": counts, "refolded_outcomes": outcomes,
            "metadata_snapshots": metadata}, records, observations


def markdown_cell(value):
    plain = html.escape(" ".join(str(value).split()), quote=False)
    return re.sub(r"([\\`*_\[\]()|])", r"\\\1", plain)


def write_dossier(campaign, output):
    campaign = campaign.resolve()
    if output.exists() or output.is_symlink():
        raise ValueError("choose a new output directory")
    if campaign == output.resolve() or campaign in output.resolve().parents:
        raise ValueError("choose an output directory outside the source campaign")
    manifest, records, metrics = read_campaign(campaign)
    counts = manifest["stage_rows"]
    text = ["# BindCraft2 campaign review", ""]
    if records and all(r["fields"].get("meta_evidence") == "synthetic_fixture" for r in records):
        text.extend(["**Synthetic fixture.** All rows are explicitly labeled as invented examples. "
                     "No BindCraft2 prediction or physical measurement supplied these values.", ""])
    text.extend(["| Native table | Recorded rows |", "| --- | ---: |"])
    for stage, count in counts.items():
        text.append(f"| {stage} | {count if count is not None else 'file absent'} |")
    if counts["refolded"] is not None:
        outcomes = manifest["refolded_outcomes"]
        text.extend(["", f"Recorded filter outcomes — passed {outcomes.get('passed', 0)}, "
                     f"rejected {outcomes.get('rejected', 0)}."])
    text.extend(["", "The ranked table records computationally retained sequences. A passing refold can remain outside that table.",
                 "", "Use the stage, design name and recipe hash in `records.jsonl` to trace each reported value "
                 "to its original table and record number. The sequence and failed-filter fields stay attached to the native row.",
                 "", "`metrics.tsv` preserves the order of target-specific readings. Empty target labels denote values "
                 "with no target assignment in the input cell. Physical binding and affinity require separate assay evidence.",
                 "", "## Native outcomes", "", "| Stage | Design | Recorded result |", "| --- | --- | --- |"])
    for record in records:
        row = record["fields"]
        if record["stage"] == "ranked":
            result = "Retained at rank " + row["rank"]
        elif record["stage"] == "refolded":
            result = row["outcome"] + (" — " + row["failed_filters"] if row["failed_filters"] else "")
        else:
            result = "Stopped at " + row["terminated"] if row["terminated"] else "Trajectory completed"
        text.append(f"| {record['stage']} | {markdown_cell(row['design'])} | {markdown_cell(result)} |")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".bc2-", dir=output.parent) as tmp:
        stage_dir = Path(tmp) / "report"
        stage_dir.mkdir()
        (stage_dir / "dossier.md").write_text("\n".join(text) + "\n", encoding="utf-8")
        (stage_dir / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        with (stage_dir / "records.jsonl").open("w", encoding="utf-8") as saved:
            for row in records:
                saved.write(json.dumps(row, ensure_ascii=False) + "\n")
        with (stage_dir / "metrics.tsv").open("w", encoding="utf-8", newline="") as saved:
            writer = csv.writer(saved, delimiter="\t", lineterminator="\n")
            writer.writerow(["stage", "design", "hash", "metric", "target", "unit", "status", "native_value"])
            writer.writerows(metrics)
        stage_dir.rename(output)
    return output / "dossier.md"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("--out", type=Path, required=True, help="new directory outside the campaign")
    args = parser.parse_args()
    try:
        print(write_dossier(args.campaign, args.out))
    except (csv.Error, OSError, ValueError) as error:
        parser.exit(2, f"review error: {error}\n")


if __name__ == "__main__":
    main()
