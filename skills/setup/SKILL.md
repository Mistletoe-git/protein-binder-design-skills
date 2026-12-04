---
name: setup
description: Choose an interpreter and inspect the local scientific tools available to this skill.
---

# Local setup

Choose an interpreter and inspect the local scientific tools available to this skill.

The installer copies data with standard Python. Record the actual interpreter when switching between a scientific environment and a separate PyMOL installation. Use a backend's own runtime only for a native model job. The environment report lists the executable and import status for the current process.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python skills/protein-binder-design/binder-hotspot-selection/scripts/doctor.py
```

Read the active interpreter, package versions and local PyMOL availability from the report.

[Related guide](../protein-binder-design/references/tools.md) · [Source and license record](../../README.md#sources-and-licensing)
