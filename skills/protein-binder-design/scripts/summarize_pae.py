"""Summarize both directed PAE blocks in one existing AlphaFold 3 confidence JSON."""

import argparse
import hashlib
import json
import math
from pathlib import Path
from statistics import mean

from review_records import read_json


def describe(matrix, row_indices, col_indices, row_chain, col_chain):
    values = sorted(matrix[i][j] for i in row_indices for j in col_indices)
    size = len(values)
    lower = values[(size - 1) // 2]
    upper = values[size // 2]
    return {
        "alignment_frame_chain": row_chain,
        "evaluated_token_chain": col_chain,
        "token_pair_count": size,
        "min": values[0],
        "median": lower + (upper - lower) / 2,
        "mean": mean(values),
        "max": values[-1],
    }


def summarize(raw, chain_a, chain_b):
    if chain_a == chain_b:
        raise ValueError("select two distinct chain IDs")
    content = read_json(raw)
    if not isinstance(content, dict) or "token_chain_ids" not in content or "pae" not in content:
        raise ValueError("full confidence JSON must contain token_chain_ids and pae")
    labels = content["token_chain_ids"]
    if not isinstance(labels, list) or not labels or any(type(s) is not str or not s.strip() for s in labels):
        raise ValueError("token_chain_ids must be a nonempty array of nonblank chain strings")
    indices = {}
    for index, label in enumerate(labels):
        indices.setdefault(label, []).append(index)
    for selected in (chain_a, chain_b):
        if selected not in indices:
            raise ValueError(f"unknown chain {selected!r}; available IDs: {list(indices)!r}")
    matrix = content["pae"]
    count = len(labels)
    if not isinstance(matrix, list) or len(matrix) != count:
        raise ValueError(f"pae must contain {count} rows for {count} tokens")
    for i, row in enumerate(matrix):
        if not isinstance(row, list) or len(row) != count:
            raise ValueError(f"pae[{i}] must contain {count} columns")
        for j, value in enumerate(row):
            if type(value) not in (int, float) or value < 0:
                raise ValueError(f"pae[{i}][{j}] must be a finite nonnegative number")
            try:
                finite = math.isfinite(value)
            except OverflowError:
                finite = False
            if not finite:
                raise ValueError(f"pae[{i}][{j}] must be a finite nonnegative number")
    return {
        "format_version": "1.0",
        "input_sha256": hashlib.sha256(raw).hexdigest(),
        "measure": "AlphaFold 3 predicted aligned error",
        "unit": "angstrom",
        "selection": "all cross-chain token pairs, equally weighted",
        "token_count": count,
        "chain_token_counts": {label: len(items) for label, items in indices.items()},
        "directions": [describe(matrix, indices[a], indices[b], a, b)
                       for a, b in [(chain_a, chain_b), (chain_b, chain_a)]],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("confidence_json", type=Path, help="full AlphaFold 3 confidences JSON for one sample")
    parser.add_argument("--chain-a", required=True, help="first token chain ID (case-sensitive)")
    parser.add_argument("--chain-b", required=True, help="second token chain ID (case-sensitive)")
    parser.add_argument("--out", type=Path, help="write JSON to a new file in an existing directory")
    args = parser.parse_args()
    try:
        result = summarize(args.confidence_json.read_bytes(), args.chain_a, args.chain_b)
        output = json.dumps(result, indent=2, allow_nan=False) + "\n"
        if args.out is None:
            print(output, end="")
        else:
            with args.out.open("x", encoding="utf-8", newline="\n") as handle:
                handle.write(output)
    except FileExistsError:
        parser.exit(2, f"PAE error: output already exists: {args.out}\n")
    except (OSError, ValueError) as error:
        parser.exit(2, f"PAE error: {error}\n")


if __name__ == "__main__":
    main()
