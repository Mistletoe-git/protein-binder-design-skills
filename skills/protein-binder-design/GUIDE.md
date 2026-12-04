# Structural evidence toolkit

Start with the user's question and the files they actually have. Use the relevant installed script. Paths below are relative to this file. Run commands with absolute input paths and keep outputs in the user's analysis directory. Use an existing Python environment where possible.

For method-specific inputs and results, open the local [RFD4-Proteina](../rfd4-proteina/SKILL.md), [BindCraft2](../bindcraft2/SKILL.md) or [RFdiffusion3](../rfdiffusion3/SKILL.md) card. The [catalog](../../CATALOG.md) lists the remaining tools.

| Starting material or question | Action and deliverable |
| --- | --- |
| Literature, assay records, or a proposed interpretation | Read [evidence review](references/evidence-review.md). Identify the construct, state, endpoint and primary source. Deliver an evidence table with unresolved claims. For an event-specific question, read [historical competition records](references/competition-history.md). |
| Inspect the streptavidin pocket and export the deposited chain sequences | Follow the [worked pocket example](references/pocket-example.md). Run `scripts/export_chain_sequences.py` to inspect the source sequences and coordinate numbering. |
| One or more protein sequences | Run `scripts/sequence_profile.py` using the [FASTA guide](references/sequence-profile.md). Return the per-record descriptors, assumptions and source IDs. |
| Which reported pocket residue merits a recognition-site annotation? | Follow [Binder Hotspot Selection](references/hotspot-selection.md). Select the region from the primary literature, map the two example annotations, and report which claims come from geometry or experimental evidence and which energetic effects remain unmeasured. |
| Coordinate identity, alternate locations or missing numbering | Use the [coordinate inventory](references/structure-review.md). For a single-conformer structure, mapped annotations, solvent-accessible areas or a PyMOL session, use the [annotation and rendering commands](references/hotspot-selection.md). |
| One existing complex, with two known author chains | Run the [one-command complex review](references/complex-review.md) to get a linked report, residue map and contact table. |
| Which two observed chains contact each other? | Run `scripts/interface_contacts.py` with the user's chain IDs and model. Report the atom policy, cutoff and closest-atom table. [Contact analysis](references/interface-contacts.md) |
| Is the pose in an existing model consistent with a reference complex? | Run `scripts/compare_poses.py` with both chain assignments and the reference type. Report the chain used for alignment, the independently evaluated chain, matched counts and both RMSDs. [Pose comparison](references/pose-comparison.md) |
| An existing AlphaFold 3 confidence file | Run `scripts/summarize_pae.py`. Keep both token directions with the source hash. [PAE input and interpretation](references/pae.md) |
| Candidate records and observed outcomes | Validate the records and run `scripts/review_records.py` to produce a dossier, joinable TSVs and hashes. [Record format](references/record-format.md) |
| Which local prerequisites are available? | Run `binder-hotspot-selection/scripts/doctor.py` in the intended interpreter. Consult [local tools](references/tools.md) when choosing an interpreter or interpreting discovery results. |

Confirm the assembly, chain roles, source model numbering and input identity before a geometric comparison. If the input lacks those assignments, inspect it and ask only for the choice the data cannot resolve. Preserve the difference between a physical measurement, a model output and an illustrative value. State exclusions and missing evidence in the deliverable. The packaged structural example covers streptavidin with Strep-tag II. For a native model job, use its local card and provisioned backend.
