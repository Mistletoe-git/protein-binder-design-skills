---
name: de-novo-binder-scoring
description: Measure interchain prediction confidence and reference-pose agreement for an existing protein complex, then join matched score tables by case and sample. Use for retrospective ipSAE, LIS, iPAE, AF3 confidence or receptor-aligned partner RMSD.
---

# De novo binder scoring

Use this skill to analyze saved prediction artifacts, compare two coordinate files, or bring these measurements into a Binder Gauntlet review. Keep the prediction sample, chain identities, reference type and source files with each observation. The command examples below run from this installed skill directory. Python 3.10 or newer runs the confidence and merge commands. Pose comparison also needs NumPy, installable with `python -m pip install numpy`.

## Measure an existing confidence matrix

Identify the two chains in `token_chain_ids`. If using a summary, pair it with the full confidence file from the same prediction sample. Use `--evidence prediction` for actual predictor outputs. The supplied demonstration uses invented values and 1RSU author chain labels.

```console
python scripts/score.py confidence examples/1rsu-confidence.json --receptor B --partner P --case-id 1RSU --sample-id demo --evidence synthetic --summary examples/1rsu-summary.json --chain-order B P X --protein-ipsae-cutoff 10 --out scores.csv
```

This writes both directed mean PAEs (4.5 and 9 Å), their symmetric mean (6.75 Å), directional and mean LIS (0.625, 0.25 and 0.4375), and an optional protein ipSAE (0.313074). The sample contains four cross-chain token pairs per direction. The reported summary ipTM of 0.62 is an invented input value. No prediction or binding experiment produced this fixture.

Use `--protein-ipsae-cutoff` only when each selected chain has one token per canonical protein residue. Supply the cutoff of the protocol under review, in ångströms. The example uses 10 Å to reproduce the comparison recorded in [Metric definitions](references/metrics.md).

## Measure agreement with a reference pose

```console
python scripts/score.py pose examples/1rsu.pdb examples/1rsu.pdb --align B B --measure P P --reference-altloc B --mobile-altloc B --reference-kind experimental --mobile-kind experimental --case-id 1RSU --sample-id self --out pose.csv
```

The command aligns chain B using 123 observed Cα atoms and measures eight observed peptide Cα atoms in chain P after the same fit. The deposited file appears on both sides, so both RMSDs are zero within floating-point precision. This checks the mapping of the deposited coordinates. Use the actual paired structures and sample identifier for a comparison of independent structures. The [structure record](https://www.rcsb.org/structure/1RSU) and [experimental paper](https://doi.org/10.1006/jmbi.1996.0061) describe Strep-tag II bound in the streptavidin pocket.

## Join or hand off measurements

```console
python scripts/score.py merge scores.csv examples/1rsu-sample-metadata.csv --out annotated.csv
```

Each table needs a unique `case_id,sample_id` and exactly the same key set. The output follows the first file's row order. Mismatched keys, duplicate observations and overlapping measurement columns produce a diagnostic. `demo` and `self` are separate examples and have different sample IDs.

For Binder Gauntlet, pass `scores.csv` to its panel report via `--scores scores.csv --score-protocol matrix-review` with a panel that maps sample `demo` to its review member and case `1RSU`. Keep the mapping supplied by the study when combining real records. The score table preserves filenames, SHA-256 hashes, chain IDs, evidence type and cutoff. Read [metric definitions](references/metrics.md) for units and supported inputs and [source map](references/integration.json) for code origins.
