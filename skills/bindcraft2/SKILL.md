---
name: bindcraft2
description: Use a native BindCraft2 peptide campaign for the known streptavidin pocket, prepare its deposited receptor and review campaign stages, target states, accepted designs and software provenance from local CSV files.
---

# BindCraft2

Use this module to set up a local peptide-modeling example for the streptavidin pocket or to read a finished or partial BindCraft2 campaign. The lab cites a software release for BindCraft2. Its first-generation BindCraft paper describes the earlier method. [Software record](https://doi.org/10.5281/zenodo.24438235) · [Authors' publication status](https://pacesalab.com/bindcraft)

## Inspect the campaign and receptor

The native [campaign.json](examples/1rsu/campaign.json) specifies the peptide modality, one trajectory, one requested final design and a fixed length of 12. It reads [receptor.pdb](examples/1rsu/receptor.pdb), the observed streptavidin monomer (author chain B). Peptide P and waters have been removed. The pocket marker is Arg B84, whose closest heavy atom is approximately 2.95 Å from the deposited peptide in this conformer. That distance identifies an observed contact. An energetic hotspot would require separate evidence.

The 12-residue example falls in the native peptide preset's 12–25 residue range. This setting requests a new peptide for the same pocket. The experimental reference has an eight-residue modeled tag core and a ten-residue deposited peptide construct. This input also omits the tetramer's other protomers. Interpret its geometry in that context. [Pinned peptide preset](https://github.com/PacesaLab/BindCraft2/blob/b972681f4910fd4e343f06b70d6b86cde0b22896/settings/modality/peptide.json) · [1RSU](https://www.rcsb.org/structure/1RSU)

The target is ready to use. To regenerate it, this Python standard-library command reads the original 1RSU PDB, checks its digest and writes the prepared receptor to a new file. Run from this skill folder in a full installation, or supply the path to the same deposited PDB:

```sh
python scripts/prepare_1rsu_target.py ../protein-binder-design/examples/1rsu.pdb reproduced-receptor.pdb
```

## Run the native example

Use a Linux GPU installation of BindCraft2 with Python 3.12+ and its required model weights. On the configured host, start in this installed skill's folder with the native environment active. Use a fresh working copy for a new independent campaign.

```sh
bindcraft design examples/1rsu/campaign.json
```

The target path resolves relative to the campaign JSON. The project folder `runs/streptavidin-pocket` receives the campaign outputs under the working directory. One attempted trajectory can yield zero accepted designs. Report the number attempted, any refolds present and the number accepted. [Pinned setup instructions](https://github.com/PacesaLab/BindCraft2/blob/b972681f4910fd4e343f06b70d6b86cde0b22896/docs/source/installation.md) · [Custom target inputs](https://github.com/PacesaLab/BindCraft2/blob/b972681f4910fd4e343f06b70d6b86cde0b22896/docs/source/design-guide/02-setting-up-a-design.md)

## Read and hand off the output

The reader needs Python 3.9+ and its standard library. Run it from this skill directory on the project folder:

```sh
python scripts/review_bindcraft2.py runs/streptavidin-pocket --out ../bc2-pocket-review
```

To try the reader offline before any model run, use the included **synthetic** 1RSU campaign. Its scores and outcomes are invented:

```sh
python scripts/review_bindcraft2.py examples/synthetic-1rsu --out ../bc2-synthetic-review
```

Use `dossier.md` to summarize the numbered stages. `records.jsonl` retains source columns, `metrics.tsv` contains selected measurements and `manifest.json` records file and software provenance. Preserve the stage, original design name and individual target-state measurements when citing an entry. A retained sequence or a prediction passing the filters requires further evidence before any binding claim. [Native outputs](references/native-outputs.md)

The stage reader accepts existing or synthetic CSVs. Running a real campaign requires a separate BindCraft2 installation and model weights. [Sources and rights](references/sources.md)
