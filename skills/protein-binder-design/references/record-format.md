# Reviewing existing candidate records

Use this route to compile previously recorded evidence for a benign research target. Start with the [example record](../examples/review-fixture.json) and the [versioned JSON Schema](../schemas/review-v1.schema.json). A review covers one target construct in one state. Use separate bundles for different constructs or states.

From the installed skill directory, run the following command.

```sh
python scripts/review_records.py examples/review-fixture.json --out ../tag-pocket-review
```

For an installed skill, run `scripts/review_records.py` from the skill directory, use the path to your input bundle, and choose an output directory in your project. This command uses the Python standard library and reads only the bundle and its packaged schema. Evidence locators are stored as text. Verifying their contents remains a separate review step.

## Creating a bundle

Use UTF-8 JSON. Keep each top-level array, including arrays with zero entries. The schema sets allowed fields and vocabularies. All identifiers use lowercase ASCII letters, digits, periods, hyphens and underscores, starting with a letter or digit. Identifiers are keys within a bundle. Original names may include spaces or non-ASCII characters. Keep stable identifiers when revising the same records.

| Record | What to capture |
| --- | --- |
| `task` | The review question, target label, target construct and target state. |
| `candidates` | A distinct candidate ID, original name and binder construct. Optional fields record a source sequence SHA-256 digest or scaffold family. Candidates that share a sequence can have distinct IDs. The reviewer preserves the supplied digest; verifying the sequence requires its source. |
| `runs` | A distinct ID for each run or prediction sample. Preserve software/protocol, version, mode and settings, including reference, selection history and sampling details when available. Describe an unknown version explicitly. Use `held_out` only for a protocol independent of the decisions under review. |
| `evidence` | Source, locator, assertion, evidence type and limitations. Separate what a source measured from a proposed interpretation. Record conflicting claims separately. Publication and observation dates may be omitted when unknown. Record creation date is required. |
| `metric_definitions` | Name and ID, category, unit, scale, direction, implementation/version, scope, selection, ordered pair, reference and aggregation. A change in definition or normalization requires a distinct metric ID. |
| `measurements` | A unique candidate/run/metric tuple. Each `reported` value is a finite number with at least one evidence ID. `missing`, `unsupported`, `not_run` and `failed` each require a null value and a reason. Absence of a row means the bundle makes no statement about that check. |
| `decisions` | An existing decision, candidate, outcome, rationale, evidence links and date. Record multiple decisions with individual IDs to preserve history. |
| `experience` | A scoped observation and outcome, method, evidence links, observation date, record date and limitations. Include candidate ID and publication date if applicable. |

For empirical binding measurements, keep the assay type, construct, units, fit conditions and source locator with the metric and run. A reported experimental metric outside a fixture requires an experimental assay run and a link to a publication or experimental record describing a direct observation or experimental interpretation. A forecast or a confidence score belongs in its own category.

For comparison to a structure, identify the reference by accession/model or artifact hash and distinguish experimental references from design models. For an ordered chain-pair metric, record the order in `pair_order` and use separate metric IDs for opposite directions. Use separate IDs for per-side and total buried area, for raw versus recomputed scores, and for differently scaled confidence values. Array-to-token mapping and coordinate calculations belong to the source analysis. The review tool neither calculates these quantities nor establishes their comparability.

The synthetic fixture uses the core streptavidin (author B) and Strep-tag II (author P) example from PDB 1RSU. The recorded confidence value, two candidate records and deferred decision were invented for testing. The binding assay is marked unperformed and the second record has no metrics. No numeric value comes from the paper, the coordinates or an actual prediction. Use `synthetic_fixture` and `synthetic_example` together. All sources supporting a fixture measurement must be synthetic and its run role must be `fixture`.

## Reading the outputs

Open `dossier.md` for a candidate-by-candidate review with provenance, definitions, limitations and recorded decisions. `review-input.json` is a byte-for-byte copy of your original bundle. One UTF-8 TSV file per array supports joins using the identifiers above. The TSV uses CSV-style quoting for embedded tabs or newlines and JSON arrays for lists of evidence IDs. In `measurements.tsv`, an empty value cell and its status carry the JSON null forward. Treat arbitrary text columns as text when importing TSV files into spreadsheet software.

`manifest.json` records the report version, schema digest, per-table row counts and SHA-256 digests for all other output files. Missing measurements leave the candidate row intact. The reporter writes one record per supplied row and preserves input order. Repeating an identical run against identical output returns `already current`. Edits to any output, or a changed input, require a new destination. No candidates are ranked and no empirical outcomes are inferred.
