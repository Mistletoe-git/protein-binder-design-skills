---
name: esmfold2
description: Prepare a selected target chain and a known partner sequence for a deployed Biohub ESMFold2 environment, write a server folding job and export predicted coordinates and confidence.
---

# ESMFold2

Use this card for two known protein sequences. ESMFold2 can contribute a fold from a second model family during review. Record whether that family, checkpoint or its outputs helped select the candidate before calling a run an independent check.

For a user-supplied structure, use the server job writer with `--tool esmfold2`, the actual author chain and the partner FASTA. It prepares `inputs/pair.json` and passes the fixed sequences to the folding script. The map records the target's original residue IDs and the predicted sequence positions. You can inspect the ESMFold2 input locally with `python skills/esmfold2/scripts/fold_pocket.py prepare --pair-json path/to/job/inputs/pair.json --out ../esm-input`. The same `--pair-json` option selects the pair for `predict`. [Own-target commands](../../README.md#use-your-own-structure)

## Prepare the 1RSU demonstration input locally

Run from the root of the installed skill. The bundled script reads the deposited SEQRES values and checks the source structure's SHA-256. It writes a job record containing 127 residues of chain B and ten residues of chain P. Only eight of the peptide residues have observed coordinates in the crystal.

```sh
python skills/esmfold2/scripts/fold_pocket.py prepare --demo-1rsu --out ../esmfold2-input
```

`input.json` records the two entity IDs and sequences passed to Biohub's `ProteinInput` constructor. The input comes entirely from sequence. The experimental coordinates can be kept for a later comparison. [Deposited 1RSU structure](https://doi.org/10.2210/pdb1RSU/pdb)

## Write a server job

Use the deployment inventory to identify the Python executable that imports `esm.models.esmfold2`, the local model snapshot, the local CCD pickle and the device assigned to the job. The snapshot must contain the model configuration and weights. Older snapshots with a separate ESMC backbone also need that checkpoint in the server's local cache. Biohub publishes the standard and Fast checkpoints. The standard checkpoint supports optional MSA conditioning and the Fast variant takes single-sequence input. This example runs both chains without MSAs. [Model card](https://huggingface.co/biohub/ESMFold2) · [Fast checkpoint](https://huggingface.co/biohub/ESMFold2-Fast)

In the following job, replace the interpreter and checkpoint paths with entries from that inventory. Choose a fresh output directory on the server. An installation with the CCD file elsewhere can add `--ccd /absolute/path/to/ccd.pkl`.

```sh
/srv/envs/esm/bin/python skills/esmfold2/scripts/fold_pocket.py predict --demo-1rsu \
  --model-dir /srv/models/ESMFold2 --device cuda:0 \
  --seed 0 --loops 20 --steps 100 --out ../1rsu-esmfold2
```

`predict --help` lists the supported parameters. The runner uses the local Biohub Python API and a single diffusion sample. It sets Hugging Face offline mode before loading the SDK. All model assets must already be accessible to the server process.

## Read the outputs

| File | Interpretation |
| --- | --- |
| `complex.cif` | Predicted two-chain structure. Align equivalent receptor residues before examining the peptide's placement. Compare observed peptide positions using a sequence alignment to the deposition. |
| `confidence.json` | One chain ID per token, native per-token pLDDT, pTM, ipTM and a directed PAE matrix when available. Missing model fields are JSON null. |
| `run.json` | Actual SDK and PyTorch versions, checkpoint directory and configuration digest, device, sampling settings, input and result digests. For replication, include the deployment's immutable weight revision with this file. |
| `input.json` | Exact fixed sequences and the deposited structure digest used in the job. |

For a non-null PAE matrix, pass the actual output chain IDs, sample ID and evidence class `prediction` to the scoring module. The demonstration input uses B and P. The user-pair writer assigns A and B. Verify the returned chain identities against the saved input. [Scoring module](../de-novo-binder-scoring/SKILL.md) · [Panel dossier](../binder-gauntlet/SKILL.md)

## Scientific and software sources

The adapter targets the input builder, checkpoint loader and mmCIF writer in Biohub/esm revision `43b4548b86762edfa747b07d5f440aad3c33acee`. Input preparation runs on a CPU. Inference requires a compatible installation and weights. [Release](https://github.com/Biohub/esm/releases/tag/v3.4.1.post1) · [Native loader](https://github.com/Biohub/esm/blob/43b4548b86762edfa747b07d5f440aad3c33acee/esm/models/esmfold2/model.py) · [Input builder and decoder](https://github.com/Biohub/esm/blob/43b4548b86762edfa747b07d5f440aad3c33acee/esm/models/esmfold2/processor.py) · [CCD lookup](https://github.com/Biohub/esm/blob/43b4548b86762edfa747b07d5f440aad3c33acee/esm/models/esmfold2/conformers.py)

Candido and colleagues describe ESMFold2 in the preprint *Language Modeling Materializes a World Model of Protein Biology*. Biohub identifies the model and SDK as MIT-licensed and provides third-party notices. This repository distributes its own adapter, with weights and backend supplied by the server installation. [Method preprint](https://doi.org/10.64898/2026.06.03.729735) · [Upstream license](https://github.com/Biohub/esm/blob/main/LICENSE.md) · [Third-party notices](https://github.com/Biohub/esm/blob/main/THIRD_PARTY_NOTICE.md)
