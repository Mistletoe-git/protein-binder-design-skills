---
name: protein-design-workflow
description: Review a pocket through target preparation, sequence inspection, model-confidence evaluation and results reporting.
---

# Protein design workflow

For the user's own target, begin with its identity, construct and intended effect. Follow the [own-target decision path](../../SKILL.md#start-with-the-users-target) to explain site selection, then choose the analysis that could resolve the remaining question. The coordinate toolkit can inspect a supplied structure, and the panel reviewer can compare supplied candidates.

The example writes a receptor, two chain sequences, model-input files, sequence profiles, a directed confidence table and a Gauntlet dossier. Each result identifies its source. The --geometry option also measures contacts between the deposited structures. Select a native method card when a backend-specific input or result is needed.

For a generation or screening script adapted to installed server tools, follow the [server workflow](../../README.md#turn-a-design-rationale-into-scripts). Use the [experimental handoff](../../README.md#before-wet-lab-work) when the downstream decision concerns wet-lab testing.

## Run the 1RSU demonstration

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python scripts/review_pocket.py --out ../1rsu-review
```

Open the generated index.md. Each link leads to a result under that run directory.

[Related guide](../binder-gauntlet/SKILL.md) · [Source and license record](../../README.md#sources-and-licensing)
