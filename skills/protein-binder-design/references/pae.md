# Directed token-pair PAE from an existing AlphaFold 3 result

Use this utility when you already have an AlphaFold 3 full confidence JSON and want to compare the two orientations of an interchain PAE block. Select one sample and supply two exact chain IDs. The matching top-level `*_confidences.json` or the full confidence file in a seed/sample directory carries the required arrays. Summary confidence files contain chain-level summaries. [AlphaFold 3 output specification](https://github.com/google-deepmind/alphafold3/blob/main/docs/output.md)

From the installed skill directory, run:

```sh
python scripts/summarize_pae.py examples/pae-fixture.json --chain-a B --chain-b P
```

The command prints JSON. Append `--out review-B-P.json` to save a new file in an existing directory. Existing files, including the input and its aliases, are protected. Python loads the entire confidence JSON in memory. Storing the full matrix requires memory proportional to the square of the token count. Sorting each selected block for its median also uses temporary memory proportional to the number of selected token pairs.

## How to read the output

AlphaFold 3 stores one chain label per token in `token_chain_ids`. It stores PAE in a square `pae` matrix in the same order. In element `pae[i][j]`, token `i` defines the alignment frame and token `j` is the token whose positional error is estimated. The tool gathers the actual indices carrying each label, including noncontiguous indices. It checks the dimensions and numeric entries of the complete matrix. [AlphaFold 3 output specification](https://github.com/google-deepmind/alphafold3/blob/main/docs/output.md)

The report gives the token count for every chain. For each of the two ordered blocks, it returns the count, minimum, median, arithmetic mean and maximum of all selected token pairs in ångströms. Both orientations retain their own values. All token pairs receive equal weight. If a residue or component has several tokens, each token participates separately. Each mean reflects the entire rectangular block, including tokens distant from the contact surface.

The synthetic fixture borrows the **author chain IDs** from 1RSU. B represents core streptavidin at token indices 0 and 3, and P represents Strep-tag II at indices 1 and 4. X is an extra label at index 2 used only to test exclusion. The five token positions and all matrix values are invented for the parser test. The experimental structure supplies the example labels only. When using a real AF3 file, use that file’s own token chain IDs. [1RSU entity and author chain assignments](https://www.rcsb.org/structure/1RSU)

| Alignment frame | Evaluated tokens | Pair count | Minimum (Å) | Median (Å) | Mean (Å) | Maximum (Å) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| B | P | 4 | 1 | 4 | 4.5 | 9 |
| P | B | 4 | 6 | 9 | 9 | 12 |

The minimum is the smallest raw matrix entry in that direction. PAE describes model confidence in relative position. Any claim about physical binding, functional effects, or affinity requires appropriate experimental evidence. Preserve the input file and the sample identity together with the report. Its input SHA-256 digest identifies the exact file, including formatting.

## Input errors

- Chain IDs are case-sensitive JSON strings. Choose distinct IDs present in `token_chain_ids`. The available labels appear in the error for an absent ID.
- Summary-only JSON, rectangular arrays and empty or missing token labels cannot establish token correspondence. Supply the full confidence file for the same sample.
- Each PAE entry must be finite, numeric and nonnegative. Values such as `null` and boolean flags cause an error, including entries outside the selected chains.
- Different biological chains sharing an unresolvable label cannot be separated from these fields alone. Establish distinguishable chain identities in the originating records before summarizing that pair.
