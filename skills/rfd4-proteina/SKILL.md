---
name: rfd4-proteina
description: Use a native RFD4-Proteina condition specification to reconstruct a known Strep-tag II pose on streptavidin, inspect its annotated CIF and import a finished generated mmCIF with chain and sequence provenance.
---

# RFD4-Proteina

RFD4-Proteina can generate molecular sequences and coordinates together. Here, both polymer sequences and the receptor coordinates are given, leaving the peptide pose to the model. Use this module to examine how native conditions encode that problem or to recover a chain sequence from a finished result. [Authors' preprint](https://doi.org/10.64898/2026.11.12.766037)

## Prepare the condition specification

[conditions.json](examples/1rsu/conditions.json) refers to the adjacent [complex.cif](examples/1rsu/complex.cif). Its contig selects B1–123 and P1–8 in **label** numbering. `C_SEQ` supplies the identities on both chains. `C_CRD` supplies the receptor coordinates with observed positions. There is no coordinate condition on the peptide. Preserve the original reference for superposition after sampling. The archive numbers these residues B13–135 and P2–9 in the author namespace. [Pinned condition syntax](https://github.com/RosettaCommons/RFD4-Proteina/blob/bc004fe61811225b83ef5a815963dfed47dd3639/docs/reference/yaml-json.md)

## Run the native example

Use the official checkout and its configured environment. The pinned quickstart uses Python 3.12, a supported NVIDIA GPU with CUDA 12 or 13, and cached flow and autoencoder model weights. Set `RFD4_REPO` to that checkout. The following commands start in this skill's folder. The first materializes the condition annotations using the upstream validation pipeline. The second requests one local sample. [Pinned setup guide](https://github.com/RosettaCommons/RFD4-Proteina/blob/bc004fe61811225b83ef5a815963dfed47dd3639/docs/quickstart.rst)

```sh
python "$RFD4_REPO/scripts/write_condition_spec_cifs.py" examples/1rsu/conditions.json --out-dir runs/1rsu-conditions
rfd4-generate inputs=examples/1rsu/conditions.json num_replicates=1 out_dir=runs/1rsu '~metrics' compile_lengths=null
```

The compiled condition CIF is an **input** to inspect. The generated structure is under `runs/1rsu/inference_samples/` and has a `*_generated.cif` name. This sample skips optional refolding metrics. Keep the job configuration, seed and checkpoint metadata with the generated structure. [Pinned input compiler](https://github.com/RosettaCommons/RFD4-Proteina/blob/bc004fe61811225b83ef5a815963dfed47dd3639/scripts/write_condition_spec_cifs.py)

## Read and hand off the output

Use the finished CIF's actual label chain ID. For a peptide with the known sequence, check that the observed FASTA is `WSHPQFEK`. Compare coordinates in a receptor-aligned frame before claiming recovery of the deposited pose. Neither an input condition nor a model confidence value measures affinity.

From the skill directory, the following offline example exercises the importer with a synthetic output-format fixture derived from the deposited peptide. To inspect a native run, substitute its finished `*_generated.cif` and the chosen label ID.

```sh
python -m pip install -r requirements.txt
python scripts/import_result.py examples/strep_tag_generated.cif --chain P --out ../strep-tag-result
```

Read `provenance.json` with `observed.fasta` and `result.cif`. The sequence covers coordinate-observed residues. Unsupported monomers and discontinuities require inspection of the coordinate source. [Output contract](references/using-results.md)

The importer accepts native output from a separate RFD4-Proteina installation. The bundled coordinate example illustrates the file format. [Format and sources](references/formats-and-sources.md)
