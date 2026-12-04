---
name: proteinmpnn
description: Inspect sequence samples from a local ProteinMPNN FASTA, preserving full headers and multichain segments.
---

# ProteinMPNN

Inspect sequence samples from a local ProteinMPNN FASTA, preserving full headers and multichain segments.

The reader extracts the source sample ID, score and global_score when present. It assigns a record index and hashes each slash-separated segment. Native/reference records frequently lack a sample ID. Empty score cells preserve that distinction.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python skills/proteinmpnn/scripts/read_samples.py skills/protein-binder-design/examples/sequence-profile.fasta
```

This deposited FASTA gives two chain records. For native sampled output use the identical command with its .fa file. Retain the generator checkpoint and chain order alongside the table.

[Related guide](../protein-qc/SKILL.md) · [Source and license record](../../README.md#sources-and-licensing)
