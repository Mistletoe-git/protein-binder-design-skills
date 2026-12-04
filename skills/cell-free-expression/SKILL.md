---
name: cell-free-expression
description: Interpret an existing expression observation and relate it to the construct that was measured.
---

# Cell-free expression records

Interpret an existing expression observation and relate it to the construct that was measured.

Record extract or reconstituted system, tags and tags removed, molecular format, fraction measured, yield units and control. A band in total material, a soluble-fraction signal and a binding readout are distinct measurements. Preserve the original detection method and limitations for each.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python skills/protein-binder-design/scripts/review_records.py skills/protein-binder-design/examples/review-fixture.json --out ../expression-review
```

Use separate metric IDs for expression and binding. The example records an unperformed assay.

[Related guide](../binding-characterization/SKILL.md) · [Source and license record](../../README.md#sources-and-licensing)
