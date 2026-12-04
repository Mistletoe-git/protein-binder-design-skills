# Review an existing complex in one command

Start with a local complex that already contains both protein chains. Identify the assembly and source model, then supply the two author chain IDs. From the installed skill folder, use a Python environment containing Biopython 1.84+ and NumPy.

```sh
python scripts/review_complex.py examples/1rsu.pdb --left-chain B --right-chain P --model 1 --cutoff 5 --out "complex review"
```

Open **`complex review/review.md`**. For this bundled file, the 5.0 Å cutoff yields **38 residue pairs and 391 heavy-atom pairs**. The shortest distance is **2.608 Å** between OG of SER B 27 and CB of LYS P 9. The report records the atom exclusions and links to the underlying rows.

| Relative output | Use |
| --- | --- |
| `review.md` | Read the counts, nearest contact, per-chain exclusions and source digest. This file appears after the data files are published. |
| `structure/mapping.json` | Trace each residue identity to source rows, author/label identifiers and alternate locations. |
| `structure/model.pdb` or `structure/model.cif` | Inspect the selected source model outside the report. |
| `structure/view.pml` | Optionally run the static view in PyMOL from the `structure/` directory. |
| `interface/contacts.csv` | Load one row per contacting residue pair into a spreadsheet. |
| `interface/contacts.json` | Inspect atom identities, full-precision minimum distances, per-pair counts, parser messages and the selected conformers. |

Provide an unused directory to `--out`. The command stages both results and verifies that the two input hashes agree before publishing. An incorrect chain ID returns an error and leaves the requested output absent. A valid chain pair without any qualifying contacts produces a successful report with zero counts. The command runs locally and works without a renderer.

PDB and standard single-block PDBx/mmCIF files are supported. Use `@blank` for a blank author chain in PDB and the deposited model number with `--model`. The coordinate map inventories the whole model. The contact measurement uses recognized amino-acid ATOM residues from the specified pair, selects a single conformer per residue and excludes zero-occupancy atoms. Read the two method descriptions for details and scope. [Coordinate identity review](structure-review.md) · [Interface contact measurement](interface-contacts.md)

