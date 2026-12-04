"""Build a linked 1RSU review from the resources in this installation."""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile

from prepare_pocket import CORE, ROOT, prepare


def run(script, *arguments):
    subprocess.run([sys.executable, "-B", str(script), *map(str, arguments)], check=True)


def review(out, geometry):
    if out.exists() or out.is_symlink():
        raise ValueError("Choose a new analysis directory.")
    out.parent.mkdir(parents=True, exist_ok=True)
    scoring = ROOT / "skills" / "de-novo-binder-scoring"
    gauntlet = ROOT / "skills" / "binder-gauntlet"
    hotspot_scripts = ROOT / "skills" / "binder-hotspot-selection" / "scripts"
    with tempfile.TemporaryDirectory(dir=out.parent) as td:
        stage = Path(td) / "review"
        stage.mkdir()
        inputs = stage / "inputs"
        prepare(inputs)
        run(CORE / "scripts/sequence_profile.py", inputs / "pair.fasta", "--out", stage / "profiles.csv")
        scores = stage / "synthetic-confidence.csv"
        run(scoring / "scripts/score.py", "confidence", scoring / "examples/1rsu-confidence.json",
            "--receptor", "B", "--partner", "P", "--case-id", "1RSU", "--sample-id", "demo",
            "--evidence", "synthetic", "--protein-ipsae-cutoff", "10", "--out", scores)
        panel_args = ["--scores", scores, "--score-protocol", "matrix-review"]
        if geometry:
            run(CORE / "scripts/review_complex.py", CORE / "examples/1rsu.pdb", "--model", "1",
                "--left-chain", "B", "--right-chain", "P", "--cutoff", "5", "--out", stage / "geometry")
            run(hotspot_scripts / "pocket_evidence.py", stage / "geometry",
                "--out", stage / "hotspot-evidence.md")
            run(hotspot_scripts / "compare_pocket_states.py", "--out", stage / "pocket-overlap.json")
            panel_args += ["--contacts", stage / "geometry/interface/contacts.json"]
        run(gauntlet / "scripts/review_panel.py", gauntlet / "examples/1rsu/panel.json",
            *panel_args, "--out", stage / "panel")
        run(ROOT / "scripts/validation_gaps.py", stage / "panel", "--out", stage / "validation.md")
        links = [
            "# 1RSU pocket review", "",
            "| Evidence | Result |", "| --- | --- |",
            "| Deposited sequences and coordinate coverage | [Author chain map](inputs/chains.json) and [sequence profiles](profiles.csv) |",
            "| Receptor and backend inputs | [Chain B coordinates](inputs/receptor-B.pdb) and [preparation manifest](inputs/manifest.json) |",
            "| Synthetic confidence example | [DigBioLab-derived metrics](synthetic-confidence.csv) |",
            "| Panel observations, controls and missing measurements | [Binder Gauntlet dossier](panel/dossier.md) |",
            "| Candidate-specific follow-up questions before experimental testing | [Validation gaps](validation.md) |"]
        if geometry:
            links.append("| Recognition-site evidence and the closest geometric contact | [Pocket evidence](hotspot-evidence.md) and [contact review](geometry/review.md) |")
            links.append("| Strep-tag II and biotin in separate crystal structures, fitted on streptavidin | [Fit and cross-pose distances](pocket-overlap.json). Overlap supports shared occupancy of one pocket across the two structures. |")
        links.extend(["", "The confidence matrix and panel scores are teaching fixtures. The chain identities and sequences come from PDB 1RSU. The dossier identifies the evidence type for each observation.", ""])
        (stage / "index.md").write_text("\n".join(links), encoding="utf-8")
        stage.rename(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--geometry", action="store_true", help="Include the 1RSU contact map and comparison with biotin-bound 1STP (Biopython and NumPy).")
    args = parser.parse_args()
    try:
        review(args.out.resolve(), args.geometry)
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        parser.exit(2, f"Pocket review failed: {exc}\n")
    print(args.out / "index.md")
