---
name: binder-gauntlet
description: Review existing protein binder predictions and controls, identify evidence reused in selection, inspect sequence developability and assemble an auditable dossier. Use for held-out model results, conflicting poses or panel review.
---

# Binder Gauntlet

Use this skill when someone hands you an existing binder panel and asks what the results establish. Return a dossier that preserves sample identities, selection history, missing comparisons and the basis of each conclusion.

1. Identify the construct and the sequence used for each record. Keep the original sample IDs and describe the experimental provenance of each positive or negative control. Record whether a negative control was measured or merely presumed in its source description.
2. List each protocol, its method family, settings and selection stage. A method already used to choose a panel belongs under `selection`. Mark missing history `unknown`. Multiple seeds and shared model families can produce correlated evidence.
3. Compare a reviewed pose in a common receptor frame before interpreting interface confidence. In the wider collection, the structure-review tools can calculate RMSD and deposited contact distances. Capture metric definition, units and atom selection in the source record. Keep cross-reactivity, function and actual affinity evidence under their own review topics.
4. Use `scripts/review_panel.py` on the completed panel. It groups repeats, checks declared method independence, compares available control coverage, calculates sequence descriptors and records conflicts. The included example uses the deposited 1RSU peptide and clearly marked synthetic model observations.
5. Open `dossier.md`, inspect disagreements in `observations.csv`, then review `checks.csv` for missing controls. Complete the disposition and open questions before sharing. Use the [review rubric](references/review-rubric.md) and the [upstream dossier template](references/upstream/dossier-template.md) when writing a fuller report.

## Run the example

From this skill's directory, with Python 3.9 or newer:

```sh
python scripts/review_panel.py examples/1rsu/panel.json --out gauntlet-review
python scripts/sequence_profile.py examples/1rsu/tag.fasta --json
```

The two fictional pose measurements disagree. The supplied panel also contains two records with identical sequences, a shared predictor family and no actual held-out prediction. A reviewer can inspect each of these facts in the generated dossier. 1RSU is the 1.70 Å crystallographic Strep-tag II–streptavidin complex. [RCSB PDB](https://www.rcsb.org/structure/1RSU) · [Schmidt et al.](https://doi.org/10.1006/jmbi.1996.0061)

## Inputs and handoffs

The [panel format and interoperability guide](references/panel-format.md) documents every input and output, including optional imports from the collection's contact-analysis and scoring tools. The standalone skill uses only the Python standard library. Offline use requires its entire directory, including sibling scripts and notices.

Anthropic's Binder Gauntlet provides the sequence calculations, review conventions and two report references included here. The [source map](references/source-map.json) identifies the sources for the included material. See [third-party notices](THIRD-PARTY-NOTICES.md) and the archived [upstream interpretation notes](references/upstream/honest-limits.md).
