---
name: ipsae
description: Interpret inter-chain confidence for an explicitly ordered receptor and partner.
---

# ipSAE and directional confidence

Interpret inter-chain confidence for an explicitly ordered receptor and partner.

Read the two directional PAE averages. The scoring module also implements its pinned ipSAE calculation for compatible input and documents its residue selection and normalization. Keep the raw predictor fields, residue coordinates and chain order with each result. A mean PAE, ipSAE and ipTM answer different questions.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python skills/de-novo-binder-scoring/scripts/score.py confidence skills/de-novo-binder-scoring/examples/1rsu-confidence.json --receptor B --partner P --case-id 1RSU --sample-id demo --evidence synthetic --protein-ipsae-cutoff 10 --out ../confidence.csv
```

The worked values are synthetic. See the scoring card for which inputs support each metric.

[Related guide](../de-novo-binder-scoring/SKILL.md) · [Source and license record](../../README.md#sources-and-licensing)
