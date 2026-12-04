# Binder Hotspot Selection

For epitope choice, biological accessibility, surface chemistry and interpretation of model conditioning, start with the [hotspot decision guide](../../binder-hotspot-selection/SKILL.md). The procedure below reproduces its two annotations on the deposited complex.

Use this module to select a **residue annotation for a specific question** about the deposited streptavidin–Strep-tag II complex. Start with the binding region reported in the primary study. Then map the named residues into the exact coordinate file and decide which parts of the interpretation have structural or experimental support. The result is an annotated binding pocket, with unmeasured energetic effects explicitly identified.

## Worked decision for the Strep-tag II pocket

**Question.** Which streptavidin site illustrates the published recognition mechanism, and which close contact is supported here only by coordinates?

1. **Select the region from the study.** Schmidt and colleagues placed Strep-tag II in the biotin-binding pocket of core streptavidin, and described a peptide glutamate side chain participating in a salt bridge. They also studied a first-generation tag with a different terminal group. Keep the binding-mode and affinity claims attached to the matching peptide. [Original study](https://doi.org/10.1006/jmbi.1996.0061) · [PubMed abstract](https://pubmed.ncbi.nlm.nih.gov/8636976/)
2. **Map the identities before selecting a site.** The bundled 1RSU file is the X-ray asymmetric unit at 1.70 Å resolution. Author chain B is streptavidin and P is Strep-tag II. RCSB uses label chains A and B for these entities. In the coordinate file the eight modeled tag residues run from TRP P 2 through LYS P 9. The glutamate is GLU P 8, the seventh position in that observed eight-residue sequence. The deposited biological assembly includes symmetry-related copies beyond this input. [1RSU deposition](https://www.rcsb.org/structure/1RSU)
3. **Select ARG B 84 as the literature-supported pocket annotation.** In the supplied coordinates its NH1 and GLU P 8 OE1 are 2.950 Å apart. This puts the two charged groups identified in the published interpretation within contact distance. As a comparator, include SER B 27. Its OG and LYS P 9 CB are 2.608 Å apart under the bundled conformer and atom policy. The latter pair includes a carbon atom; distance alone does not establish a hydrogen bond. [Contact selection and cutoff](interface-contacts.md)
4. **Name the evidence for each conclusion.** The crystallographic pose and reported peptide binding measurements supply experiment-based context for the pocket. Neither the distance nor a whole-complex affinity yields the individual binding free-energy contribution of ARG B 84 or SER B 27. An energetic hotspot assignment would require site-specific quantitative evidence for matched constructs and experimental controls. [Original study](https://pubmed.ncbi.nlm.nih.gov/8636976/)

| Evidence category | What to record for this example |
| --- | --- |
| Geometric contact | Source model, atom pair, chain IDs, insertion codes, distance and coordinate-selection policy. Both selected residues meet the 5 Å neighborhood convention. |
| Experiment-supported interpretation | The paper interprets the tag II glutamate interaction in the streptavidin pocket. The separate SER B 27 annotation demonstrates coordinate proximity. |
| Energetic hotspot | Unassigned for both residues in this review. A site-resolved perturbation and a calibrated energy measurement would be needed to quantify such a claim. |
| Model-conditioning input | No generator ran. The two IDs passed below are annotations for inspection and display. An external model's conditioning choices and numbering would need separate provenance. |

## Reproduce the annotations and view

From the installed skill root, change into `skills/protein-binder-design` before running the commands below with Biopython and NumPy. The [packaged annotations](../examples/1rsu-pocket-sites.json) specify two author chain B residues, their expected amino-acid names, and empty insertion codes. The inspector verifies each requested identity and keeps the peptide in the context.

```sh
python binder-hotspot-selection/scripts/inspect_structure.py examples/1rsu.pdb --target-chains B --model-index 0 --hotspots examples/1rsu-pocket-sites.json --radius 5 --sasa --outdir pocket-sites
python binder-hotspot-selection/scripts/make_pymol_view.py --report pocket-sites/structure_report.json --out pocket-sites/annotations.pml
```

Use a fresh directory for each analysis. The inspector selects the source model by **zero-based index**. Index 0 in this example corresponds to deposited model 1. Its residue-level conformer rule uses the highest mean heavy-atom occupancy and retains shared blank atoms. The analysis copy excludes water and H/D atoms. The 5 Å radius defines the displayed coordinate neighborhood for this exercise. For all cross-chain closest atom pairs, run the [combined review](complex-review.md) with source model number 1.

| Output | What to inspect |
| --- | --- |
| `structure_report.json` | Input and output hashes, selected author IDs, conformer choices, source warnings and `selected_hotspots`. This field records the supplied annotations. |
| `residue_mapping.csv` | Author identity and insertion code, source mmCIF label identifiers when available, missing backbone atoms and optional surface areas. |
| `hotspot_neighborhood.csv` | One row for each nearby residue around each annotation. Filter to partner chain P to examine interchain neighbors. |
| `selected_model.cif` | Coordinates actually used for distances and visualization. |
| `annotations.pml` | Digest-checked PyMOL commands for the two annotated residues and their neighbors. Open in a fresh session. |

With `--sasa`, the inspector also reports solvent-accessible surface areas for chain B in isolation and in the supplied context. Chain P and other components can occlude streptavidin. Record the area convention and retained components before interpreting these values. The deposited B factors describe the crystallographic model. For an inventory of all deposited alternate locations, use the [coordinate identity review](structure-review.md).

To render and verify image and session files, run the following command with the path to a Python interpreter that can start PyMOL. The outer interpreter runs the exporter. PyMOL can use a separate environment.

```sh
python scripts/render_view.py pocket-sites/structure_report.json --pymol-python "/path/to/pymol/python" --out pocket-site-view
```

Open `complex.png` and `complex.pse` in the new directory. The `render.json` receipt records dimensions and hashes. If rendering is unavailable, the PML and coordinate report remain usable. [PyMOL command reference](https://pymol.org/pymol-command-reference/)
