# Panel format and interoperability

`examples/1rsu/panel.json` is a complete input document. The main command accepts UTF-8 JSON. Give each study, member, protocol, sample, claim and metric a stable identifier starting with a letter or digit and containing only letters, digits, dots, underscores and hyphens.

| Key | Contents |
| --- | --- |
| `case_id`, `title` | Stable study ID and report title. |
| `members[]` | Distinct `id`, one of `candidate`, `positive_control`, `negative_control` or `reference` as `role`, full `sequence` and a `source` specifying the construct and provenance. The profiler accepts the 20 standard amino acids. Two IDs may share a sequence, and the report flags that pairing. |
| `protocols[]` | Distinct `id`, `stage` (`selection`, `held_out`, `reference`, `unknown`), model `family` or `unknown`, and `settings`. Use distinct protocols for different constructs, revisions, input alignments or settings. Include the selection history even when its original numeric outputs are unavailable. |
| `observations[]` | One numerical `value` with `member`, `protocol`, `sample`, `metric`, `unit`, `evidence` and `source`. Evidence is `prediction`, `synthetic`, `measurement` or `deposited`. Optional `source_sha256` identifies exact bytes. Include per-sample values and independent identifiers for separately measured replicates. The list may be empty. |
| `claim`, `interpretation`, `reason` | Optional observation fields supplied together. Use the same claim ID to compare like hypotheses. Interpretations are `supports`, `conflicts`, `unresolved`. Supply a reason, including calibration or comparison rule when relevant. Opposing interpretations of the same claim and evidence class trigger a disagreement entry. |
| `review_notes` | A mapping from review topic to a one-line evidence summary, decision or reason the evidence is missing. Suggested topics include function, specificity, robustness, native context, interface, developability and disposition. |
| `coordinate_reference` | For contact and pose imports, the experimental structure's SHA-256, model number, ordered author chains, member, protocol and contact cutoff. |
| `pose_samples` | For each pose import sample, its panel member, protocol, evidence class, mobile structure digest, model number and ordered receptor/partner author chains. |
| `score_samples`, `score_token_chains` | For score imports, map the score table's sample IDs to panel members and list the receptor/partner **token** chain IDs in order. Coordinate-file author IDs and confidence-matrix token IDs can use different namespaces. |

Each observation has a unique member/protocol/sample/metric key. Missing observations stay absent. The report aggregates only matching units and evidence classes. A spread across samples summarizes the supplied values. A positive or negative control is considered covered only when it has actual prediction evidence for the same protocol, metric and unit as a candidate's declared held-out prediction. The input's protocol definition controls construct matching. A sequence reused as a positive reference is flagged. Assess control outcomes from the reported values and the experimental provenance of each control.

## Connect to the collection

Run these commands from the collection root. For structural imports use the structure skill's environment with NumPy and Biopython installed. The receiving panel script has no external Python dependency.

```sh
python skills/protein-binder-design/scripts/interface_contacts.py skills/protein-binder-design/examples/1rsu.pdb --left-chain B --right-chain P --out contacts
python skills/protein-binder-design/scripts/compare_poses.py skills/protein-binder-design/examples/1rsu.pdb skills/protein-binder-design/examples/1rsu.pdb --align B B --measure P P --reference-kind experimental --reference-altloc A --mobile-altloc A --out identity.json
python skills/de-novo-binder-scoring/scripts/score.py confidence skills/de-novo-binder-scoring/examples/1rsu-confidence.json --receptor B --partner P --case-id 1RSU --sample-id demo --evidence synthetic --out scores.csv
python skills/binder-gauntlet/scripts/review_panel.py skills/binder-gauntlet/examples/1rsu/panel.json --contacts contacts/contacts.json --pose identity identity.json --scores scores.csv --score-protocol matrix-review --out combined-review
```

The 1RSU identity comparison aligns receptor chain B and measures partner chain P. Comparing the deposit to itself yields zero RMSD to numerical precision. It checks the mapping only. For a real incoming refold, register its digest, model, chains, sample ID and provenance in `pose_samples` before importing its receptor-frame comparison. The recorded reference and mobile digests, models, chains and mapped-atom counts must agree. For the example contact cutoff of 5 Å the deposited coordinate file yields 38 residue pairs and 391 heavy-atom pairs. Score imports preserve source digests, model-metric units, direction and the original synthetic/prediction label.

## Outputs

| File | Contents |
| --- | --- |
| `dossier.md` | Panel membership, protocol history, counts and per-group spread, source-aware checks, sequence summary and the reviewer’s scope and decisions. |
| `observations.csv` | One row per input or imported value, its evidence class, provenance and optional claim interpretation. The source hash for a pose row identifies the mobile coordinates. The manifest identifies the full comparison artifact. |
| `checks.csv` | Declared independence, repeated sequences, missing held-out predictions or controls, and claim agreement or conflict. |
| `developability.csv` | Sequence-level calculations and position lists. The exact input ID and normalized-sequence SHA-256 support joins to other tables. |
| `manifest.json` | Input names and hashes, panel size, observation count and hashes of the four report files. |

The command requires a new destination directory. It calculates the hashes of the panel and imported report files. Source-coordinate and model-output hashes reported inside those files are carried forward and checked against the panel where a mapping is provided. Preserve the original artifacts with the dossier so another reviewer can resolve hashes, read the structural mapping and verify the measurements.
