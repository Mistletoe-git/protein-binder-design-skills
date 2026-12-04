"""Tabulate source headers, sample attributes and chain segments from MPNN FASTA files."""
import argparse
import csv
import hashlib
from pathlib import Path
import re
import sys


def records(lines):
    name, parts = None, []
    for text in lines:
        text = text.strip()
        if not text:
            continue
        if text.startswith(">"):
            if name is not None:
                yield name, "".join(parts)
            name, parts = text[1:], []
        elif name is None:
            raise ValueError("Missing FASTA header.")
        else:
            parts.append(text)
    if name is not None:
        yield name, "".join(parts)


def read(path):
    rows = []
    for index, (header, seq) in enumerate(records(path.read_text(encoding="utf-8-sig").splitlines()), 1):
        if not header or not re.fullmatch(r"[A-Z]+(?:/[A-Z]+)*", seq):
            raise ValueError(f"Invalid protein FASTA record {index}.")
        params = dict(re.findall(r"(?:^|,\s*)([\w]+)=([^,]+)", header))
        for segment, chain in enumerate(seq.split("/"), 1):
            rows.append([index, segment, len(chain), hashlib.sha256(chain.encode()).hexdigest(),
                         params.get("sample", ""), params.get("score", ""), params.get("global_score", ""), header])
    if not rows:
        raise ValueError("Empty FASTA.")
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fasta", type=Path)
    args = parser.parse_args()
    try:
        rows = read(args.fasta)
        out = csv.writer(sys.stdout, lineterminator="\n")
        out.writerow(["record", "segment", "length", "sequence_sha256", "sample", "score", "global_score", "source_header"])
        out.writerows(rows)
    except (OSError, ValueError) as exc:
        parser.exit(2, f"FASTA error: {exc}\n")
