---
name: mosaic
description: Read a completed Mosaic objective trace alongside independent evidence.
---

# Mosaic

Read a completed Mosaic objective trace alongside independent evidence.

Record the objective's terms, signs, weights and model checkpoint with its native trace. Compute any independent confidence statistic from the corresponding predictor output and name the directed pair. An objective evaluated during generation and a fresh prediction belong to separate run IDs.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python skills/protein-binder-design/scripts/review_records.py skills/protein-binder-design/examples/review-fixture.json --out ../objective-review
```

Use the dossier to track the original and independent measurements. The fixture contains illustrative records.

[Related guide](../binder-gauntlet/SKILL.md) · [Source and license record](../../README.md#sources-and-licensing)
