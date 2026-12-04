# Sequence descriptors

Use this offline tool to annotate existing protein sequences. Give it a FASTA file with one or more records. For each record the first header token is the source identifier. The script accepts the 20 standard amino acids, folds lower case to upper case, removes whitespace and discards trailing stop markers before calculating the sequence digest. It also accepts a single plain sequence without a header, using `seq1` as its identifier.

Run these commands from the installed skill directory. Choose an output file in the directory where you keep the review. With no `--out` the script prints to the terminal.

```console
python scripts/sequence_profile.py examples/sequence-profile.fasta --json
python scripts/sequence_profile.py --self-test
```

The example contains the two complete deposited sequences of 1RSU. Chain P has 10 residues, including one tryptophan, and its estimated reduced-chain extinction coefficient is 5,500 M⁻¹ cm⁻¹ at 280 nm. Chain B has 127 residues. Recreate the same FASTA from the bundled PDB using the [pocket example](pocket-example.md).

## Reading an output row

- `source_id` preserves the FASTA identifier. `name` is the legacy normalized display name. `sequence_sha256` hashes the normalized amino acid string in ASCII. Join by record and source dataset when multiple constructs share a sequence. Duplicate identifiers and normalized-name collisions reject the entire input before any output is published. An identifier that could be interpreted as a spreadsheet formula can be kept verbatim in JSON.
- `mw_da`, `pI`, `net_charge_pH7_4`, `gravy` and the position-specific windows are estimates for the supplied sequence. The pI and charge estimates use Bjellqvist pK values. Mass and the reduced-chain extinction coefficient use the script's documented assumptions. Added modifications, glycosylation, fusion partners or assay conditions can affect experimental values.
- Motif positions are **1-based** in the normalized amino acid string. They require an explicit mapping to any structure numbering. The counts for candidate cleavage sites and chemical liabilities describe sequence patterns. Structural accessibility, measured proteolysis, glycan occupancy, solubility and expression require separate evidence.
- Windows longer than the input sequence have null extrema in JSON and empty cells in CSV. CSV stores position lists as semicolon-separated integers. JSON preserves native lists.
- `--out` accepts only a new filename outside the installed skill. Existing files, including aliases of the input, remain protected. On POSIX, output-file publication uses a hard link in the destination directory. On a filesystem without hard links, use the terminal output or a destination that supports them.

The sequence calculations and built-in regression checks are adapted from Anthropic's Apache-2.0 Binder Gauntlet profiler. This release adds source IDs, normalized sequence hashes, duplicate and collision checks, and exclusive publication for output files. [Original script](https://github.com/anthropics/life-sciences/blob/b39023a486b5b8ae97a5aa4cc2913dd6d5a3951c/binder-gauntlet/scripts/sequence_profile.py) · [Bundled license](../third_party/binder-gauntlet-LICENSE.txt)
