# Comparing two existing complex poses

Fit the mobile complex to the reference using the observed Cα atoms of one explicitly paired chain. Apply that single rotation and translation to a second paired chain and measure its Cα RMSD in ångströms. This measures the displacement of the second chain relative to the first, including any change in the shape of the second chain. Declare whether the reference is experimental, a design model, another prediction or a synthetic fixture. Agreement to a design model describes consistency with that model.

Run from the installed skill directory using an interpreter with NumPy. This self-comparison of the 1RSU asymmetric unit fits streptavidin in author chain B, then measures the Strep-tag II peptide in author chain P. Each chain pair is given in **reference, mobile** order. The RCSB sequence viewer uses label IDs A and B respectively; this PDB command uses author IDs. Supply a different mobile PDB and its chain IDs to compare two structures. [1RSU record](https://www.rcsb.org/structure/1RSU)

```console
python scripts/compare_poses.py examples/1rsu.pdb examples/1rsu.pdb --align B B --measure P P --reference-kind experimental --reference-altloc B --mobile-altloc B
```

The 1RSU self-comparison fits 123 observed Cα atoms of streptavidin and measures eight Cα atoms of the tag (P2–P9). Val55 in protein chain B has two Cα locations, A (occupancy 0.30) and B (0.70). The command chooses conformer B in both files. Ser0 and Asn1 in peptide chain P occur in the deposited sequence and are listed as missing from the coordinates in REMARK 465. The only HETATM component in this file is water.

For reproducibility the JSON records input digests, file names, model serials, the full author-number/insertion-code mapping, alternate Cα selections, excluded HETATM residue counts, the fit and evaluation RMSDs and the rigid transform. `--out FILE` creates a new JSON file. The default writes to the terminal. Select source model serials with `--reference-model` and `--mobile-model`. Use `{blank}` for a blank PDB chain ID.

**Selection and coverage.** Version 1 accepts uncompressed PDB files. Each selected chain must have the same set of observed standard ATOM residue identifiers, residue names and insertion codes as its paired chain. Both sets require a single unambiguous carbon alpha atom for every observed ATOM residue. A mutation, mismatched numbering, duplicate residue, repeated chain segment, unresolved alternate Cα location or missing Cα stops the comparison. An explicit alternate ID applies wherever Cα has labeled alternatives in that input. Shared blank-location Cα atoms are retained. Whole residues missing from *both* coordinate files cannot be identified without a sequence reference. HETATM records are counted outside the Cα comparison.

**Interpretation.** A self-comparison tests file interpretation and registration. A change confined to the second chain contributes to its RMSD even when the fit of the first chain is exact. The fit requires three or more noncollinear points. DockQ, interface-only RMSD, sequence alignment and target accessibility require different methods. An RMSD value provides no measurement of binding or affinity.

The motivation for recording the reference type and both selections comes from DigBioLab's comparison of model agreement. This implementation uses an independently written right-handed Kabsch/SVD fit and the bundled coordinate parser. [DigBioLab source](https://github.com/DigBioLab/de_novo_binder_scoring/tree/3d4fc2710ae23e578190503164777240f99ce976)
