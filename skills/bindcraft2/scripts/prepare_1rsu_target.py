"""Extract the observed receptor for the supplied 1RSU BindCraft2 example."""
import argparse
import hashlib
from pathlib import Path


SOURCE_SHA256 = "929e5249829134d8ef8488b1a8cb2efa0b8a5210ef19b4e558ce61557d7a0e5e"


def receptor_pdb(source):
    raw = source.read_bytes().replace(b"\r\n", b"\n")
    if hashlib.sha256(raw).hexdigest() != SOURCE_SHA256:
        raise ValueError("Expected the deposited 1RSU PDB file identified in references/sources.md.")
    lines = ["REMARK   1 1RSU OBSERVED RECEPTOR, AUTHOR CHAIN B; CC0 PDB DATA"]
    for row in raw.decode("ascii").splitlines():
        if row.startswith("ATOM  ") and row[21] == "B" and row[16] in " A":
            if row[76:78].strip() not in {"H", "D"}:
                lines.append((row[:16] + " " + row[17:]).rstrip())
    lines.extend(["TER", "END"])
    return ("\n".join(lines) + "\n").encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("deposited_pdb", type=Path)
    parser.add_argument("output_pdb", type=Path, help="New PDB path in an existing directory")
    args = parser.parse_args()
    try:
        content = receptor_pdb(args.deposited_pdb)
        with args.output_pdb.open("xb") as output:
            output.write(content)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
