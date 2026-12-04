---
name: ligandmpnn
description: Relate a saved LigandMPNN sequence file to the chemical context of its source coordinates.
---

# LigandMPNN

Relate a saved LigandMPNN sequence file to the chemical context of its source coordinates.

Use the FASTA record and segment index to identify the sequence. Preserve ligand component ID, chain, residue number and modeled occupancy separately from the sequence table. Verify the chemical context in the source coordinates before comparing two protocols. The 1RSU example exercises the sequence reader on two proteins.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python skills/proteinmpnn/scripts/read_samples.py skills/protein-binder-design/examples/sequence-profile.fasta
```

Combine the sample table with the original coordinate and ligand identity. LigandMPNN model execution requires its own installation.

[Related guide](../protein-binder-design/references/structure-review.md) · [Source and license record](../../README.md#sources-and-licensing)
