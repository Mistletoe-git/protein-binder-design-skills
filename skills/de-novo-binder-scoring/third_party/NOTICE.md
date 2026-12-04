# Attribution

**DigBioLab.** The interchain metrics in `scripts/digbiolab_metrics.py` and their pair reductions in `scripts/score.py` are a standard-library adaptation of parts of DigBioLab's `scripts/ipsae_w_ipae.py`. Copyright (c) 2025 Digital Biotechnology Lab. The original MIT terms appear in [DigBioLab-LICENSE.txt](DigBioLab-LICENSE.txt). [Pinned source file](https://github.com/DigBioLab/de_novo_binder_scoring/blob/3d4fc2710ae23e578190503164777240f99ce976/scripts/ipsae_w_ipae.py)

That file carries the following additional ipSAE header information, reproduced here under its own stated terms.

> Roland Dunbrack  
> Fox Chase Cancer Center  
> version 3  
> April 6, 2025  
> MIT license: script can be modified and redistributed for non-commercial and commercial use, as long as this information is reproduced.

ipSAE originates with Roland Dunbrack. LIS originates with Kim, Hu, Comjean, Rodiger, Mohr and Perrimon. The local implementation uses Python lists, explicit chain labels and per-sample CSV output. See the [source map](../references/integration.json) for implementation origins and the [metric definitions](../references/metrics.md) for citations.

**Coordinates.** `examples/1rsu.pdb` is a copy of the wwPDB 1RSU asymmetric unit deposited by J. Koepke, T. Schmidt and A. Skerra. The archive provides coordinate data under CC0. The two confidence JSON fixtures are synthetic teaching data created for this package. [Coordinate record](https://doi.org/10.2210/pdb1RSU/pdb) · [Original article](https://doi.org/10.1006/jmbi.1996.0061) · [wwPDB policy](https://www.wwpdb.org/about/usage-policies)

**Local tools.** The MIT-licensed umbrella provides the PDB parser and Cα comparison code. The directly consumed dependency for numerical pose comparison is NumPy, available separately under its own license. [NumPy license](https://numpy.org/doc/stable/license.html)
