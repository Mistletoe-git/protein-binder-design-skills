# Does Strep-tag II occupy the biotin pocket?

Two crystals capture the same streptavidin site with different partners. Fitting the protein in one structure onto the protein in the other puts both partners in the same reference frame. The resulting distances describe how much space their deposited poses share at one site of the streptavidin tetramer. Competitive elution by biotin or its derivatives is reported independently for the Strep-tag system. [Korndörfer and Skerra](https://pmc.ncbi.nlm.nih.gov/articles/PMC2373521/)

| Structure | Fitted protein | Bound partner held out of the fit |
| --- | --- | --- |
| 1RSU, 1.70 Å X-ray | Streptavidin, author chain B (mmCIF label A) | Strep-tag II, author P (label B). Coordinates cover Trp2 through Lys9. [Schmidt et al.](https://doi.org/10.1006/jmbi.1996.0061) · [PDB entry](https://www.rcsb.org/structure/1RSU) |
| 1STP, 2.60 Å X-ray | Streptavidin, author A (label A) | Biotin, residue BTN A300 (label B), with 16 modeled heavy atoms. [Weber et al.](https://doi.org/10.1126/science.2911722) · [PDB entry](https://www.rcsb.org/structure/1STP) |

## Reproduce the comparison

Run this command from the installed bundle's root using Python with NumPy. Add `--out pocket-states.json` to save the printed result to a new file. Both coordinates are included in the bundle.

```sh
python skills/binder-hotspot-selection/scripts/compare_pocket_states.py
```

1. The deposits map the shared sequence to UniProt P22629 with the same author-to-UniProt numbering offset (+24). Within the common mapped interval of author residues 14–139, match modeled Cα atoms by author residue number, insertion code and residue name. Omit the mobile binding-site lid (45–52) from the matched set. The paper classifies this lid as open in 1RSU and closed in 1STP. For alternate locations, keep the highest-occupancy instance of each atom, breaking ties by alternate-location identifier, blank first. [Loop states in Table 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC2373521/)
2. Fit the 1RSU receptor onto the 1STP receptor by unweighted least squares with a proper rotation. All matched Cα atoms enter the fit once, with no outlier removal. Apply that same transformation to the tag. Leave the biotin coordinates in their deposited frame.
3. Measure all pairwise distances between modeled tag and biotin heavy atoms. Count pairs strictly closer than 2.0 Å as a descriptive measure of overlap for this example. Report the closest pair and distance separately. Atom labels in the report use author chain and residue identifiers.

The fit uses **112 receptor Cα atoms** with **0.345 Å RMSD**. Of 76 × 16 possible tag–biotin heavy-atom pairs, **34** are closer than 2.0 Å. The closest pair is the tag's Gln P6 CD and biotin's BTN A300 S1 at **0.386 Å**. Those atoms come from separate crystals. Their proximity after alignment explains how the two partners can occupy the same space in their respective bound states. The count depends on the alignment, coordinate quality and chosen cutoff. Measurements of displacement, affinity or kinetics require their own experimental evidence.

## Coordinate provenance

The script checks the two input files against their SHA-256 fingerprints. Coordinates and distances use ångströms.

| File | Contents | SHA-256 |
| --- | --- | --- |
| [1RSU](../../protein-binder-design/examples/1rsu.pdb) | Complete deposited legacy PDB file, shared with the main worked case | `929e5249829134d8ef8488b1a8cb2efa0b8a5210ef19b4e558ce61557d7a0e5e` |
| [1STP source](https://files.rcsb.org/download/1STP.pdb) | Deposited legacy PDB file used to create the extract | `6fbb3d5c324e717fe7284703426e74ea58191431720daab1b2faa0bbb6430f30` |
| [1STP extract](1stp-pocket-reference.pdb) | 121 receptor Cα records and all 16 BTN A300 atom records, in original order | `af28bb9c523ab6da358bba93f7be8292e9bb8157990ff82049c98740358869ae` |

To reconstruct the extract from the 1STP source, retain all `ATOM` records for atom `CA` on author chain A and all `HETATM` records for residue `BTN` on author chain A at number 300 with blank insertion code. Strip trailing whitespace only, prepend the exact first `REMARK` line from the bundled extract and append `END`. Use ASCII, LF line endings and a final newline. The deposited coordinates, including this extract, carry the wwPDB CC0 dedication. [wwPDB data usage policy](https://www.wwpdb.org/about/usage-policies)
