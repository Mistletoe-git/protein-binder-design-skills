---
name: campaign-manager
description: Keep candidate, model run, assay and decision records joined through explicit identifiers.
---

# Campaign records

Keep candidate, model run, assay and decision records joined through explicit identifiers.

Start from the bundled JSON example and read the schema. Keep repeated predictions as distinct run observations. Missing assays carry a status and reason. The output manifest records row counts and file digests and the dossier links the evidence supporting each decision.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python skills/protein-binder-design/scripts/review_records.py skills/protein-binder-design/examples/review-fixture.json --out ../campaign
```

Read dossier.md alongside measurements.tsv. The sample uses hand-authored 1RSU records.

[Related guide](../protein-binder-design/references/record-format.md) · [Source and license record](../../README.md#sources-and-licensing)
