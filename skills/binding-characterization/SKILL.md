---
name: binding-characterization
description: Review SPR and BLI observations against the construct and model of binding.
---

# Binding characterization

Review SPR and BLI observations against the construct and model of binding.

Record platform, immobilized component, analyte, concentration units, replicate, fitting model and whether a reference-subtracted trace is available. Inspect baseline, residual pattern and analyte concentration dependence before reading fitted values. For a one-to-one model, koff / kon has molar units if rates are in s^-1 and M^-1 s^-1.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python skills/protein-binder-design/scripts/review_records.py skills/protein-binder-design/examples/review-fixture.json --out ../assay-review
```

A measurement with status not_run remains empty in measurements.tsv. Keep equilibrium and kinetic estimates in separate fields.

[Related guide](../protein-binder-design/references/evidence-review.md) · [Source and license record](../../README.md#sources-and-licensing)

The [bundled Adaptyv reference](references/upstream-assay-guide.md) preserves the upstream text at the revision in the source record. Use the local command above for this distribution.
