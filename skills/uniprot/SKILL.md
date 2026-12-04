---
name: uniprot
description: Resolve the database accession associated with a deposited construct using local PDB DBREF records or a saved UniProtKB JSON response.
---

# UniProt and coordinate cross-references

Resolve the database accession associated with a deposited construct using local PDB DBREF records or a saved UniProtKB JSON response.

In 1RSU, B refers to UniProt P22629 and P refers back to the PDB entry. A database alignment interval may contain insertions or unresolved residues. Retain the interval and coordinate numbering when annotating a site.

## Local use

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python skills/uniprot/scripts/read_crossrefs.py skills/protein-binder-design/examples/1rsu.pdb
```

The JSON records preserve author chain, accession and both numbering intervals. For a saved UniProt record, PDB properties are read by their field names.

[Related guide](../pdb/SKILL.md) · [Source and license record](../../README.md#sources-and-licensing)
