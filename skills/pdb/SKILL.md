---
name: pdb
description: Extract chain B from the deposited 1RSU asymmetric unit and retain an explicit sequence/coordinate map.
---

# PDB structure preparation

Extract chain B from the deposited 1RSU asymmetric unit and retain an explicit sequence/coordinate map.

Read chains.json to distinguish the deposited sequence from the resolved residues. The exported receptor keeps polymer atoms, alternate conformations and author numbering. The original complex remains available for measuring the B/P interface. A biological assembly may include symmetry partners missing from this chain view.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python scripts/prepare_pocket.py --out ../prepared-pocket
```

Use receptor-B.pdb for the receptor view and chains.json for identity checks.

[Related guide](../protein-binder-design/references/pocket-example.md) · [Source and license record](../../README.md#sources-and-licensing)
