---
name: esm
description: Interpret embeddings, sequence likelihoods and existing ESM structure predictions.
---

# ESM sequence and structure evidence

Interpret embeddings, sequence likelihoods and existing ESM structure predictions.

Keep model name, checkpoint, layer and pooling convention with an embedding. For pseudo-log-likelihood record mask convention, denominator and sign. For ESM-generated coordinates, use the chain map and geometry route. A sequence profile supplies an identity and length check across runs.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python skills/protein-binder-design/scripts/sequence_profile.py skills/protein-binder-design/examples/sequence-profile.fasta --out ../esm-sequences.csv
```

Use sequence hashes to match precomputed ESM values. The profile itself contains composition-derived quantities.

[Related guide](../protein-binder-design/references/sequence-profile.md) · [Source and license record](../../README.md#sources-and-licensing)

For prediction on a provisioned ESMFold2 server, follow the [dedicated ESMFold2 card](../esmfold2/SKILL.md).
