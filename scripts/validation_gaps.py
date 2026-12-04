"""Turn a local Gauntlet panel's evidence checks into a candidate validation report."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

ACTIONS = {
    "selection_history": "Identify the model family, checkpoint and whether its outputs were used to select candidates. Mark shared-family results as correlated evidence.",
    "shared_sequence": "Match the constructs and tags. Track records of the same sequence together when counting independent candidates.",
    "held_out_prediction": "Review the exact candidate and target with a held-out method if available. Retain the original prediction, chain map and selection history.",
    "matched_positive_control": "Add a known binding reference evaluated under the same protocol, endpoint and units.",
    "matched_negative_control": "Add a documented negative or irrelevant partner under the matched protocol. Preserve the rationale for its expected behavior.",
    "pocket_pose": "Inspect the conflicting poses after receptor alignment. Compare interface coverage, chain mapping and model provenance for this sample.",
}
CONCERNS = {"missing", "disagreement", "shared_family", "incomplete_history", "duplicate"}


def cell(value):
    return str(value).replace("\r"," ").replace("\n"," ").replace("|", "\\|")


def report(panel):
    manifest = json.loads((panel/"manifest.json").read_text(encoding="utf-8"))
    raw = (panel/"checks.csv").read_bytes()
    if hashlib.sha256(raw).hexdigest() != manifest["artifacts"]["checks.csv"]:
        raise ValueError("checks.csv differs from the panel manifest.")
    src = csv.DictReader(io.StringIO(raw.decode("utf-8-sig")))
    if not {"subject","check","status","detail"}.issubset(src.fieldnames or []):
        raise ValueError("Missing Gauntlet check fields.")
    checks = list(src)
    lines = [f"# Validation review for {cell(manifest['case_id'])}", "",
             "The findings below come from the recorded panel. A missing observation means the requested evidence was absent from that panel.",
             "", "| Candidate or protocol | Finding | Follow-up |", "| --- | --- | --- |"]
    issues = [row for row in checks if row["status"] in CONCERNS]
    for row in issues:
        action = ACTIONS.get(row["check"], "Review the observation-level evidence and resolve the discrepancy or record it as unresolved.")
        lines.append(f"| {cell(row['subject'])} | {cell(row['check'])} ({cell(row['status'])}). {cell(row['detail'])} | {action} |")
    if not issues:
        lines.append("| Panel | No flagged findings in the covered checks | Review experimental coverage and the construct-specific questions below. |")
    lines.extend(["", "## Questions for the experimental handoff", "",
                  "- Does the intended construct have the same sequence, tags, oligomeric state and accessible binding site as the reviewed material?",
                  "- Which positive reference, specificity control and blank will help interpret the chosen assay? Check for interactions with the tag, surface or capture reagent.",
                  "- Which samples represent distinct sequences or poses? Keep diverse representatives and record alternatives where predictor families disagree.",
                  "- What independent observation will distinguish soluble expression, aggregation and target binding? Record the material state separately from affinity and functional endpoints.",
                  "- Which direct binding measurement and orthogonal confirmation fit this molecular format? Specify the endpoint, units, uncertainty and controls before looking at results.",
                  "", "This report identifies follow-up evidence. A computational dossier cannot establish that a candidate binds.", ""])
    return "\n".join(lines)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel",type=Path,help="Directory produced by review_panel.py")
    parser.add_argument("--out",type=Path,required=True,help="New Markdown file")
    args = parser.parse_args()
    try:
        content = report(args.panel)
        with args.out.open("x",encoding="utf-8") as stream:
            stream.write(content)
    except (ValueError, OSError, KeyError) as exc:
        parser.exit(2,f"Cannot summarize panel: {exc}\n")
