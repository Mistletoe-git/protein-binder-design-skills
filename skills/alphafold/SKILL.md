---
name: alphafold
description: Prepare the paired 1RSU sequences for native AF3 and inspect existing prediction confidence.
---

# AlphaFold

Prepare the paired 1RSU sequences for native AF3 and inspect existing prediction confidence.

The AF3 JSON specifies both protein IDs, the seed, empty paired and unpaired MSAs, and empty templates. This prepares a single-sequence comparison. AF2-Multimer uses its own input and confidence formats. Preserve method and chain IDs when importing any result.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python scripts/prepare_pocket.py --out ../af3-input
```

Use alphafold3.json for AF3. For output, retain both the full token-level JSON and the summary.

[Related guide](../de-novo-binder-scoring/SKILL.md) · [Source and license record](../../README.md#sources-and-licensing)
