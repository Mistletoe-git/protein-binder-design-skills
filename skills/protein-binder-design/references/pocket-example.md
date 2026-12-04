# An affinity tag in a streptavidin pocket

1RSU is the 1.70 Å X-ray structure of recombinant core streptavidin with Strep-tag II. The deposited asymmetric unit contains author chain B (streptavidin) and P (peptide). The authors found that the tag occupies the streptavidin pocket used by biotin. The sample here is one deposited pair. The deposited biological assembly includes symmetry-related copies. [PDB 1RSU](https://www.rcsb.org/structure/1RSU) · [Schmidt et al., Journal of Molecular Biology](https://doi.org/10.1006/jmbi.1996.0061)

## Read the deposited and observed sequences

From the installed skill directory:

```sh
python scripts/export_chain_sequences.py examples/1rsu.pdb --chain P --chain B --out ../tag-sequences
python scripts/sequence_profile.py ../tag-sequences/chains.fasta --out ../tag-profiles.csv
```

The full deposited sequence for P is **SNWSHPQFEK**. The observed residues P2–P9 are **WSHPQFEK**. The first serine and asparagine have no coordinates in the file. A FASTA reconstructed from ATOM records alone would silently shorten the construct. The script exports SEQRES to FASTA and records observed author positions separately. The 10-residue entry and the familiar eight-residue affinity tag are distinct sequence descriptions.

## Inspect the pocket and check the geometry

```sh
python scripts/review_complex.py examples/1rsu.pdb --left-chain B --right-chain P --cutoff 5 --model 1 --out ../pocket-review
```

The 5 Å calculation on the bundled file gives 38 residue pairs and 391 heavy-atom pairs under the stated atom/conformer policy. Arg84 of B lies near Glu8 of P. The distances describe this crystal model. To assess the pocket's role in recognition, read the primary paper and the [hotspot selection guide](hotspot-selection.md). A claim about binding free energy needs separate evidence. [Primary paper](https://doi.org/10.1006/jmbi.1996.0061)

The coordinate file is the unmodified, uncompressed legacy PDB asymmetric unit. SHA-256: `929e5249829134d8ef8488b1a8cb2efa0b8a5210ef19b4e558ce61557d7a0e5e`. [Source file](https://files.rcsb.org/download/1RSU.pdb) · [wwPDB data terms](https://www.wwpdb.org/about/usage-policies)
