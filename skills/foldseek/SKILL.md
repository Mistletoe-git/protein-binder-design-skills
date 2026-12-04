---
name: foldseek
description: Search for structural neighbors of the prepared receptor with a local Foldseek database.
---

# Foldseek

Search for structural neighbors of the prepared receptor with a local Foldseek database.

Prepare the receptor with the PDB module. Point the native binary at your installed structure database. Keep query coverage, target coverage and alignment length when interpreting significant matches. A close domain match can cover only a fraction of the receptor.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
foldseek easy-search ../prepared-pocket/receptor-B.pdb /path/to/local/structure-db ../hits.tsv ../foldseek-tmp --format-output query,target,alnlen,qcov,tcov,evalue,bits
```

The tab-separated output follows the selected field order. Record the database release and search command. The database and Foldseek binary are external runtime dependencies.

[Related guide](../pdb/SKILL.md) · [Source and license record](../../README.md#sources-and-licensing)

The [bundled Adaptyv reference](references/upstream-structure-search.md) preserves the upstream text at the revision in the source record. Use the local command above for this distribution.
