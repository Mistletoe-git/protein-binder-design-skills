---
name: rfdiffusion
description: Review first-generation RFdiffusion backbone outputs and their mapping to a supplied reference.
---

# RFdiffusion

Review first-generation RFdiffusion backbone outputs and their mapping to a supplied reference.

Keep the input structure, output PDB and native run metadata together. Partial or polyalanine output can describe a backbone without a final designed sequence. Use the deposited pair below to learn the coordinate inventory before reviewing an actual native coordinate file. RFdiffusion3 has a separate Foundry input contract.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python skills/protein-binder-design/scripts/structure_review.py skills/protein-binder-design/examples/1rsu.pdb --out ../backbone-inventory
```

Open mapping.json and inspect model, chain, residue and alternate-location identity before comparing coordinates.

[Related guide](../rfdiffusion3/SKILL.md) · [Source and license record](../../README.md#sources-and-licensing)
