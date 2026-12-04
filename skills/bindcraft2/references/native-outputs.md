# Native BindCraft2 files and evidence

Point the reader at a stable local copy of one campaign. BindCraft2 writes a separate CSV for each stage and may update the files as it runs. A copy taken across multiple writes may contain stages observed at different times.

| File below the project folder | Granularity and interpretation |
| --- | --- |
| `1_Trajectories/!_Trajectories.csv` | One recorded attempt per row. A blank `terminated` field indicates the trajectory reached completion. A nonblank field names where it stopped. |
| `2_Refolded/!_Refolded.csv` | One scored candidate per row. `outcome` records `passed` or `rejected`. Preserve `failed_filters` exactly as written. Passing a filter does not guarantee inclusion in the retained set. |
| `3_Ranked/!_Ranked.csv` | Native retained sequence records, including their saved `rank`. Preserve the order of the file supplied to this review. |
| `campaign_metadata.json` and additional `campaign_metadata_*.json` | The reader records the SHA-256 of each snapshot and its available version, revision and settings digest. Inspect the original file locally for the complete settings and checkpoint list. |

The same recipe hash can be shared by a trajectory, several candidates, and a retained record with a different name. Each record in `records.jsonl` therefore carries its own stage, full native row and one-based data-record number (excluding the header). Original CSV columns, including optional or previously unseen fields and missing cells, remain available as strings. A missing table and a present header-only table have separate states.

`metrics.tsv` expands the following readings if their columns are present.

| Native field | How to interpret the recorded value |
| --- | --- |
| `i_pTM`, `i_pDAE` | Distinct interface-confidence measurements on a 0–1 scale. `i_pDAE` uses a distance mask. |
| `pLDDT`, `Unbound_Binder_pLDDT`, `Target_pLDDT` | Bound binder, unbound binder or target confidence on the native table's 0–1 scale. Coordinate B-factors in predicted structures use a different scale. |
| `i_pAE` | Native mean interface predicted aligned error normalized by 31 Å. The reader preserves this native value. |
| `Interface_BuriedArea` | Binder-side buried solvent-accessible area in Å². Reporting buried area for both partners uses another convention. |

Native multi-target rows use semicolon-separated names and readings. The reader preserves an empty slot in its original position. A scalar with multiple target names remains unassigned because the CSV also allows fields shared across targets. The original `targets` and `target_weights` cells remain visible in JSONL. The reader checks slot counts for vector-valued readings, preserves zeros and never combines target states into a score.

The selected interface is the numbered stage layout. Legacy flat tables, sweep directories and raw coordinate files require their own readers. Review one modern campaign or sweep arm at a time. The native rankings describe computational decisions. A quantitative affinity claim requires a traceable measurement for the matching construct and assay.

## Reproducing the example

Run the command in [the entry point](../SKILL.md) from the installed skill folder. The synthetic CSVs use native column names and file paths. They contain two trajectories, two refolds (one passing), and one retained record. The first candidate carries the deposited 1RSU peptide sequence. In 1RSU the protein's author chain is B and the peptide's author chain is P. [Deposited structure](https://www.rcsb.org/structure/1RSU) · [Entity sequences](https://www.rcsb.org/fasta/entry/1RSU/display)
