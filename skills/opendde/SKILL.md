---
name: opendde
description: Write a server-side OpenDDE cofolding script for a selected target protein and a known partner sequence, inspect native inputs and identify matching prediction and confidence outputs.
---

# OpenDDE

Use OpenDDE to predict a complex from two known protein sequences. With your structure, select the author chain and supply a single partner FASTA to the server job writer. The `--tool opendde` route prepares `inputs/input.json` for OpenDDE and `inputs/pair.json` for the source-to-prediction numbering map. Native outputs for that job use the name `user_pair`. [Own-target commands](../../README.md#use-your-own-structure)

In the 1RSU demonstration, receptor B has 127 deposited residues. Peptide P has ten deposited residues and eight observed residues in the crystal structure. This example uses the general cofolding checkpoint, one copy of each protein and seed 101. Keep the crystal coordinates for later comparison.

## Prepare the 1RSU demonstration job

Run these commands from the installed skill root. Preparation uses standard Python 3.10+ and the bundled experimental structure. The native example is also available as [input.json](examples/1rsu/input.json).

```sh
python skills/opendde/scripts/prepare_1rsu.py --out ./opendde-input
python skills/opendde/scripts/prepare_1rsu.py --check-input ./opendde-input/input.json
```

`input.json` contains a list with one job. Each `proteinChain` supplies the full sequence, a count of one and a one-element chain-ID list. `chains.json` traces the sequences to deposited author chains B and P. `manifest.json` records the reference and input hashes. The input check compares the entire job with this fixed experimental example.

## Write the server command

Resolve the deployed executable and `OPENDDE_ROOT_DIR` from the server inventory. Use a fresh output directory visible to the same environment as the input JSON. OpenDDE 2.0.0 reads the general checkpoint from `checkpoint/opendde_v2.pt` under that data root. For an offline job, the deployment also needs the upstream `common/` runtime files. Upstream can download missing common assets on first use. This sequence-only example disables external protein MSA, template and RNA MSA searches.

```sh
opendde pred -i ./opendde-input/input.json -o ./opendde-results \
  -n opendde_v2 --use_msa false --use_template false --use_rna_msa false \
  --sample 1 --step 25 --cycle 10
```

The recipe assumes the selected environment exposes `opendde` on PATH. A site using a source checkout can substitute its Python interpreter and `runner/batch_inference.py` for the executable. With a container, resolve paths inside the container. Capture the command, checkpoint identity, software revision and input hash in the job record. The default precision of this CLI is bf16.

| Server deployment | Model selection |
| --- | --- |
| OpenDDE 2.0.0 CLI with general v2 weights | Use the command above. Upstream supports Python 3.12–3.14 for the model environment and supplies a Linux NVIDIA image. |
| OpenDDE 2.0.0 CLI with general v1 weights | Use `-n opendde_v1` with `checkpoint/opendde.pt`. Keep this run under its own model identity. |
| Older v1-only source checkout | Inspect that installation's `pred --help` and revision. Use its supported v1 selector, input and seed handling. |

## Collect a prediction

Look under `native/user_pair/seed_101/predictions/` for a user-pair job. The example command above writes to `opendde-results/1rsu_bp/seed_101/predictions/`. For a job named `NAME`, pair `NAME_sample_0.cif` with `NAME_summary_confidence_sample_0.json`. If the server exports detailed confidences, `NAME_full_data_sample_0.json` shares that suffix. Preserve the native files together. For multi-sample jobs a suffix can represent rank, depending on the writer settings. Verify output sequence and author/label chain IDs before mapping predicted coordinates onto the experimental target. [Coordinate inspection guide](../pdb/SKILL.md)

[Source revisions, licenses and scientific references](references/sources.md)
