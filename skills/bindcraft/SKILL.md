---
name: bindcraft
description: Review a first-generation BindCraft complex and identify its design and prediction stages.
---

# BindCraft

Review a first-generation BindCraft complex and identify its design and prediction stages.

Keep the original trajectory name and prediction settings when matching a solution sequence to a structure. Stage-specific metrics and scales can differ between BindCraft releases. The complex review below measures an existing chain pair. BindCraft2 stage CSVs and campaign configurations use their dedicated card.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python skills/protein-binder-design/scripts/review_complex.py skills/protein-binder-design/examples/1rsu.pdb --left-chain B --right-chain P --out ../bindcraft-geometry
```

The example yields a contact map on experimental coordinates. For a saved BindCraft complex, provide its own chain assignments.

[Related guide](../bindcraft2/SKILL.md) · [Source and license record](../../README.md#sources-and-licensing)
