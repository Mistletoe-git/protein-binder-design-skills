---
name: chai
description: Prepare typed FASTA entities for Chai and map prediction chains back to the crystallographic pair.
---

# Chai-1

Prepare typed FASTA entities for Chai and map prediction chains back to the crystallographic pair.

The FASTA headers carry protein entity type and stable names. Use the two full SEQRES sequences. When an existing Chai prediction is available, match each output entity by sequence and preserve the original model index before comparing peptide position after receptor alignment.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python scripts/prepare_pocket.py --out ../chai-input
```

Use chai.fasta with a provisioned Chai runtime and the chain map in chains.json for interpretation.

[Related guide](../protein-binder-design/references/pose-comparison.md) · [Source and license record](../../README.md#sources-and-licensing)
