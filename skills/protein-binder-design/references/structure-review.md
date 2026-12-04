# Coordinate identity review

Use this route to answer questions such as “Which residue does author position 7A describe in the selected model, and which input rows support that mapping?” It reads local coordinates and produces a complete map for the chosen model. The two bundled examples are synthetic parser fixtures with invented coordinates and identifiers.

Run these commands from the installed skill folder. Give each run a new output directory. The model argument selects the **source model number**. An ordinary PDB without MODEL records uses model 1.

```sh
python scripts/structure_review.py examples/numbering.pdb --model 1 --out structure-review
```

The example gives four residue identities. In the blank chain, SER at author position 7 with insertion A has three atom records, one shared and one each with altloc A and B. GLY 7 in chain Q is a different residue. The HETATM water remains in the map. The selected coordinate lines are traceable to the exact source lines by SHA-256 and row number.

For standard single-block PDBx/mmCIF use a Python interpreter with Biopython installed. The fixture uses deposited model number 7 and a multi-character author chain ID.

```sh
python scripts/structure_review.py examples/numbering.cif --model 7 --out cif-review
```

SER has author identity `ALPHA / 45 / A` and label identity `L / 2`. A water record also uses author number 45. The map retains its distinct label chain, insertion field, residue identity and source row. When Biopython is unavailable, the CLI explains the missing dependency and writes no result. [Biopython mmCIF reader](https://biopython.org/docs/latest/api/Bio.PDB.MMCIF2Dict.html)

## Outputs

| File | Meaning |
| --- | --- |
| `mapping.json` | Input basename and hash, selected and available model numbers, snapshot hash and a residue list. Each row includes record type, author/label IDs, insertion code, component, alternate-location counts and one-based input row numbers. PDB row numbers refer to lines of the original file. mmCIF row numbers refer to entries in the original atom-site table. |
| `model.pdb` or `model.cif` | Single-model coordinate snapshot. PDB retains its ATOM, HETATM and TER lines. mmCIF retains the selected atom-site rows with view-model number 1. The snapshot omits assembly and bond metadata. |
| `view.pml` | A PyMOL script that verifies the snapshot hash and draws the whole observed model with chain colors and ball-and-stick representations. |

View the result from the new output directory using an empty PyMOL session. The current directory supplies the model path. A successful command creates a unique `render-*` directory with `view.png`, `view.pse` and `render.json`. Check the receipt and open the files. A directory without a receipt indicates the rendering did not finish. [PyMOL command reference](https://pymol.org/pymol-command-reference/)

```sh
cd structure-review
pymol -cq view.pml
```

## Interpretation limits

The map retains all observed atom records, including alternate locations and nonprotein components. Inspect `alternate_locations` before using atom counts. A chain break marked by TER in PDB starts a new segment for that chain. In PDB, an empty string represents a blank fixed-format field. In mmCIF, a JSON null represents an absent input column; the literal strings `.` and `?` retain the input's unspecified and unknown tokens. All identifier fields keep their textual form. A missing label sequence number is frequent for water. The parser rejects a coordinate with no usable author or label residue number.

Compressed files, PDB hybrid-36 residue numbers, assembly expansion, chemical connectivity reconstruction, UniProt numbering alignment and coordinate repair are outside this utility. Header and annotation records require consulting the original input. The parser does not resolve microheterogeneity or infer missing residues. Its snapshot is a visualization aid. Bond representations drawn by a viewer depend on its own parsing. For a residue-level heavy-atom conformer and optional exposure calculations use the [Binder Hotspot Selection inspector](../binder-hotspot-selection/scripts/inspect_structure.py) and preserve its separate definitions. [PDB coordinate records](https://www.wwpdb.org/documentation/file-format-content/format33/sect9.html) · [mmCIF atom-site fields](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Categories/atom_site.html)

