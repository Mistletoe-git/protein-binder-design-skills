---
name: protenix
description: Export an ordered two-protein native JSON input for the streptavidin/tag reference pair.
---

# Protenix

Export an ordered two-protein native JSON input for the streptavidin/tag reference pair.

Entity 1 is receptor B and entity 2 is peptide P. Both have count one. The format uses an entity list, so an output writer can assign different chain identifiers. Map the native output back to sequence before calculating inter-chain metrics.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python scripts/prepare_pocket.py --out ../protenix-input
```

Use protenix.json. The manifest documents entity order. A trained local Protenix installation is needed for inference.

[Related guide](../pdb/SKILL.md) · [Source and license record](../../README.md#sources-and-licensing)
