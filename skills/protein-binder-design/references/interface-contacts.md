# Measure contacts in an existing coordinate model

Use `scripts/interface_contacts.py` when an existing PDB or PDBx/mmCIF file already contains both chains. Supply the two **author** chain IDs and the **deposited model number**. The result describes the coordinates in that file. Biological assembly assignment, conformational state and whether the source is experimental or predicted belong in the evidence record.

From the installed skill directory, with Biopython 1.84+ and NumPy available:

```sh
python scripts/interface_contacts.py examples/1rsu.pdb --left-chain B --right-chain P --model 1 --cutoff 5 --out contacts-review
```

For the bundled 1RSU asymmetric unit, the 5.0 Å calculation yields **38 contacting residue pairs and 391 contacting heavy-atom pairs** between author chains B (streptavidin) and P (Strep-tag II). The closest pair is SER B 27 OG and LYS P 9 CB at **2.608 Å**. The published pocket interpretation concerns ARG B 84 and the peptide GLU P 8, whose closest atoms are 2.950 Å apart. Read these values as descriptions of the given pair and coordinate model. [1RSU deposition](https://www.rcsb.org/structure/1RSU) · [Pocket annotation](hotspot-selection.md)

Use `--left-chain @blank` or `--right-chain @blank` for an empty PDB author chain, and a new output directory on every run. An empty result can be valid. The program rejects an absent chain, identical left/right IDs, an absent model or a chain without qualifying atoms. In an unnumbered, single-model PDB use `--model 1`.

## Method and outputs

The program selects ATOM residues recognized as amino acids by the installed Biopython version. HETATM groups (including HETATM-encoded modified residues), waters, hydrogen and deuterium are excluded. Each chain's omitted component counts are recorded. The inherited conformer policy selects one nonblank altloc per residue by highest mean heavy-atom occupancy, breaks ties lexically and retains shared blank atoms. It never fills a missing atom from another conformer. Zero-occupancy atoms are excluded after conformer selection. The program rejects unresolved alternative residue identities and ambiguous author-to-source mappings. [Binder Hotspot Selection coordinate implementation](../binder-hotspot-selection/scripts/inspect_structure.py)

A KD tree finds right-chain atoms within the inclusive cutoff of a left-chain atom. Each observed residue pair appears once. Its count includes every cross-chain heavy-atom pair within the cutoff, and the minimum distance is in angstroms. If two atom pairs have identical minima, the pair of atom names breaks the tie lexically. Rows follow residue identifiers. [Biopython NeighborSearch](https://biopython.org/docs/1.84/api/Bio.PDB.NeighborSearch.html)

| Output | Contents |
| --- | --- |
| `contacts.csv` | One row per residue pair with author/label identities where present, PDB segments, insertion codes, closest atom names, minimum distance, and atom-pair count. A zero-contact result has headers only. |
| `contacts.json` | The same rows plus source SHA-256, filename, model, chain order, cutoff, Biopython version, per-chain counts, selected conformer details, parser warnings and totals. This file is written after the CSV completes. |

The coordinate precision comes from the source format and parser. For a measured interface, evaluate the method, resolution and model completeness before interpreting small distance differences. Neighboring atoms can be consistent with multiple interaction types. Classifying a hydrogen bond, a salt bridge or a binding-energy contribution requires additional evidence. Models, crystal packing contacts and coordinate proximity alone provide no binding measurement.

