---
name: rfdiffusion3
description: Use the native Foundry RFdiffusion3 input for the 1RSU Strep-tag II pose example, inspect its constraints, and archive native coordinate/metadata pairs with residue mappings and seed provenance.
---

# RFdiffusion3

Use this module to try Foundry's all-atom structure generation on the streptavidin/Strep-tag II reference or to inspect an existing Foundry run. The worked example asks where an eight-residue peptide of known sequence could sit relative to the supplied receptor. It provides a deposited pose for comparison after inference. [Primary paper](https://doi.org/10.1126/science.aeh2982)

## Inspect the input

Open [design.json](examples/1rsu/design.json) beside [complex.pdb](examples/1rsu/complex.pdb). The two contig segments are separate chains. Receptor B1–123 has fixed coordinates. Both chains retain their sequences. Peptide P1–8 (`WSHPQFEK`) has free coordinates. Both chains in this prepared PDB start at 1. For comparison with the deposition, add 12 to receptor indices and 1 to peptide indices. The observed eight residues form part of the ten-residue deposited peptide construct. Input provenance and the parsing rules are documented in [sources](references/sources.md).

## Run the native example

The local model environment needs Foundry with its `rfd3` extra, the RFD3 checkpoint and a supported PyTorch runtime. Use a compatible NVIDIA GPU for inference. The authors document `pip install "rc-foundry[rfd3]"` and `foundry install rfd3` for setting up the software and weights separately. [Pinned installation guide](https://github.com/RosettaCommons/foundry/blob/1acc43ad5dc5124988a15b0aaa5a4bc5e9082bcb/models/rfd3/docs/tutorials/RFdiffusion3_installation_tutorial.md)

From the installed skill folder, with that environment active, run:

```sh
python scripts/inspect_1rsu_conditioning.py
rfd3 design inputs=examples/1rsu/design.json out_dir=runs/1rsu n_batches=1 diffusion_batch_size=1 prevalidate_inputs=true
```

The first command runs Foundry's own input parser and prints atom-condition counts. It reads the bundled files without sampling. The second requests one sample. Retain the JSON sidecar with each output CIF and record the checkpoint and software revision from the run. Keep results from separate runs in separate directories. [Pinned native input reference](https://github.com/RosettaCommons/foundry/blob/1acc43ad5dc5124988a15b0aaa5a4bc5e9082bcb/models/rfd3/docs/input.md)

## Read and hand off the output

The archive reader needs Python 3.10+ and Biopython. Use the directory directly containing the final CIF/JSON pairs and a fresh archive directory. The example below assumes Foundry wrote the pairs directly into its output directory.

```sh
python -m pip install biopython
python scripts/archive_outputs.py runs/1rsu --reference examples/1rsu/complex.pdb --out archived-1rsu
```

Read `samples.tsv` for seeds and complete pairs, `mappings.tsv` for source and output IDs, and `metrics.tsv` for values actually present in the sidecars. Investigate absent or ambiguous IDs before comparing poses. Superpose the receptor and evaluate the peptide in the resulting frame. A native-coordinate comparison can quantify pose agreement. Binding affinity requires experimental evidence.

The package's CPU-only demonstration of the archive format uses invented output coordinates:

```sh
python scripts/archive_outputs.py examples/mock-output --reference examples/reference/1rsu-excerpt.pdb --out archived-mock
```

The included output illustrates the file format using synthetic coordinates. See the [native output reference](references/output-contract.md) when reviewing results from Foundry.
