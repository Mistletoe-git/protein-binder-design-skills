---
name: boltz
description: Write the native two-entity Boltz YAML for the deposited streptavidin/tag pair.
---

# Boltz

Write the native two-entity Boltz YAML for the deposited streptavidin/tag pair.

Both protein entities carry their deposited sequences and author chain labels. The example specifies msa: empty for a self-contained sequence-only input. A local installation with cached weights can accept the file via boltz predict. Record the MSA setting with any scores.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python scripts/prepare_pocket.py --out ../boltz-input
```

Use boltz.yaml. Preserve native filenames and the model sample index when reviewing confidence and coordinates.

[Related guide](../protein-binder-design/references/complex-review.md) · [Source and license record](../../README.md#sources-and-licensing)
