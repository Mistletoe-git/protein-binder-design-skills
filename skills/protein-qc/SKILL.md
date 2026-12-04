---
name: protein-qc
description: Inspect sequence properties, interface confidence and structural agreement as separate quantities.
---

# Protein quality checks

Inspect sequence properties, interface confidence and structural agreement as separate quantities.

Profile the supplied sequences and retain source IDs. Compare a model to a reference using receptor-aligned partner RMSD and state matched residue coverage. Preserve both directional PAE values and any missing assay evidence. Compare numerical thresholds only within the conditions in which they were established.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python skills/protein-binder-design/scripts/sequence_profile.py skills/protein-binder-design/examples/sequence-profile.fasta --out ../qc.csv
```

Read the sequence descriptors with the Gauntlet observations and available experimental endpoints.

[Related guide](../binder-gauntlet/SKILL.md) · [Source and license record](../../README.md#sources-and-licensing)
