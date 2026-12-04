---
name: germinal
description: Review the chain assignments and residue numbering of antibody-format Germinal outputs.
---

# Germinal

Review the chain assignments and residue numbering of antibody-format Germinal outputs.

Record heavy chain, light chain and antigen roles explicitly. A single-chain construct needs its own chain map. For loop-level comparisons supply the numbering convention and alignment and preserve insertions. The small 1RSU chain inventory below demonstrates author numbering only. The example has no antibody CDRs.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python skills/protein-binder-design/scripts/structure_review.py skills/protein-binder-design/examples/1rsu.pdb --out ../numbering-map
```

Use mapping.json to locate chain segments before annotating an existing antibody result.

[Related guide](../protein-binder-design/references/structure-review.md) · [Source and license record](../../README.md#sources-and-licensing)
