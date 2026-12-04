---
name: solublempnn
description: Review sequence output produced with a soluble-protein checkpoint.
---

# SolubleMPNN

Review sequence output produced with a soluble-protein checkpoint.

Use the sample FASTA to retain checkpoint identity, sample count and sequence. A propensity inferred from the training population cannot establish expressed soluble yield. If a measured yield exists, record the construct, expression system, fraction and units in the evidence dossier.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python skills/protein-binder-design/scripts/sequence_profile.py skills/protein-binder-design/examples/sequence-profile.fasta --out ../soluble-profiles.csv
```

The table contains sequence-derived descriptors. Keep soluble-fraction measurements in the assay table.

[Related guide](../cell-free-expression/SKILL.md) · [Source and license record](../../README.md#sources-and-licensing)
