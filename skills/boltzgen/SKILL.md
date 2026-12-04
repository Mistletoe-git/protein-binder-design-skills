---
name: boltzgen
description: Review the coordinate, sequence and confidence artifacts belonging to a BoltzGen output sample.
---

# BoltzGen

Review the coordinate, sequence and confidence artifacts belonging to a BoltzGen output sample.

Treat the generative stage and a later independent prediction as different observations. Match the sampled chain using its native identity or sequence and retain the associated specification. The local inventory accepts an existing mmCIF or PDB. The example demonstrates it on experimental coordinates.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python skills/protein-binder-design/scripts/structure_review.py skills/protein-binder-design/examples/1rsu.pdb --out ../boltzgen-inventory
```

Use the inventory to map the native coordinate file before adding an independent confidence report.

[Related guide](../binder-gauntlet/SKILL.md) · [Source and license record](../../README.md#sources-and-licensing)
