# Local tool requirements

The commands run on the CPU and read local files. Use a Python 3.10+ interpreter. Supply separate interpreters for structure analysis and graphics when their dependencies differ.

| Task | Runtime | What successful execution establishes |
| --- | --- | --- |
| FASTA descriptors, deposited chain sequence export, PDB inventory, PAE from an existing JSON, evidence dossier | Standard Python | File-specific tables and descriptors under the definition recorded in the output or guide |
| mmCIF inventory | Biopython | Parsing and explicit author/label mappings for the selected model |
| Conformer selection, surface area, observed protein contacts | Biopython + NumPy | Geometry for the supplied coordinates and selections |
| Chain-aligned pose RMSD | NumPy | Agreement with the specified coordinate reference and matched atoms |
| PML exporter | Biopython | The generated script can be inspected and moved with its documented dependencies |
| Headless renderer | Analysis Python plus a Python interpreter containing PyMOL | PNG dimensions, session file and artifact hashes from the render |
| Predictors, GPU generators, schedulers, remote MSA services | External projects | No runtime integration in this release |

```sh
python binder-hotspot-selection/scripts/doctor.py
python binder-hotspot-selection/scripts/doctor.py --pymol-executable "/path/to/pymol"
```

Doctor reports module and executable discovery for the interpreter that launched it. Its JSON includes paths local to your machine. Use the report in your analysis directory. To validate PyMOL end to end, render a known structure and open its PSE. The renderer accepts an explicit `--pymol-python` interpreter and starts a separate process with a timeout. The analysis scripts accept paths with spaces.

For a new environment, install the optional analysis dependencies into that environment with `python -m pip install biopython numpy`. PyMOL is supplied under the terms of your chosen distribution. [PyMOL](https://pymol.org/)
