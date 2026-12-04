"""Write an evidence table for two specified contacts in the deposited 1RSU complex."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path


SOURCE_SHA256 = "929e5249829134d8ef8488b1a8cb2efa0b8a5210ef19b4e558ce61557d7a0e5e"


def fixed_pair(rows, target_side, partner_side, target, partner, atoms):
    def identity(row, side):
        return (row[f"{side}_auth_asym_id"], row[f"{side}_auth_comp_id"],
                row[f"{side}_auth_seq_id"], row[f"{side}_insertion_code"])

    matches = [row for row in rows
               if identity(row, target_side) == ("B", *target, "")
               and identity(row, partner_side) == ("P", *partner, "")]
    if len(matches) != 1:
        raise ValueError(f"Expected one row for {target[0]} B{target[1]} and {partner[0]} P{partner[1]}.")
    row = matches[0]
    atom_pair = (row[f"{target_side}_atom"], row[f"{partner_side}_atom"])
    distance = row["minimum_distance_A"]
    if atom_pair != atoms or not math.isfinite(distance) or distance <= 0:
        raise ValueError("The reported atoms or distance do not support this fixed-pair interpretation.")
    return f"{target[0]} B{target[1]} {atoms[0]} / {partner[0]} P{partner[1]} {atoms[1]}", distance


def summarize(review):
    raw = (review / "interface" / "contacts.json").read_bytes()
    report = json.loads(raw)
    if report["source_sha256"] != SOURCE_SHA256 or report["source_model"] != 1:
        raise ValueError("Use a contact review of the bundled 1RSU PDB file, deposited model 1.")
    chains = report["chain_pair"]
    if chains not in (["B", "P"], ["P", "B"]):
        raise ValueError("The contact review must contain author chains B and P.")
    target_side, partner_side = ("left", "right") if chains[0] == "B" else ("right", "left")

    rows = report["contacts"]
    arg, arg_distance = fixed_pair(rows, target_side, partner_side, ("ARG", "84"), ("GLU", "8"),
                                   ("NH1", "OE1"))
    ser, ser_distance = fixed_pair(rows, target_side, partner_side, ("SER", "27"), ("LYS", "9"),
                                   ("OG", "CB"))
    cutoff = report["cutoff_A_inclusive"]
    if not math.isfinite(cutoff) or cutoff < max(ser_distance, arg_distance):
        raise ValueError("Reported cutoff is inconsistent with the selected pairs.")

    return "\n".join([
        "# Evidence for two contacts in the 1RSU pocket", "",
        "Streptavidin is author chain B and Strep-tag II is author chain P. "
        f"The contact report uses deposited model 1 of the asymmetric unit and an inclusive {cutoff:g} Å cutoff.", "",
        "| Closest atoms in the specified residue pair | Distance | Evidence for this interpretation | Limit |",
        "| --- | ---: | --- | --- |",
        f"| {arg} | {arg_distance:.3f} Å | The study describes the peptide glutamate in pocket recognition. "
        "The coordinates place its carboxylate next to the arginine guanidinium. | The energetic contribution of ARG B84 is unmeasured here. |",
        f"| {ser} | {ser_distance:.3f} Å | A serine oxygen lies close to a lysine side-chain carbon. "
        "| The atom pair cannot establish a conventional hydrogen bond. A later crystal-structure comparison reports weak density for tag Lys9. |", "",
        "Both distances describe the closest retained heavy atoms for the stated residue pair. "
        "A quantitative energetic assignment requires a site-specific perturbation with matched binding measurements and controls.", "",
        f"Deposited PDB file SHA-256: `{SOURCE_SHA256}`  ",
        f"Input contact report SHA-256: `{sha256(raw).hexdigest()}`", "",
        "[Experimental structure](https://www.rcsb.org/structure/1RSU) · "
        "[Schmidt et al., original study](https://doi.org/10.1006/jmbi.1996.0061) · "
        "[Korndörfer and Skerra, Fig. 3 legend](https://pmc.ncbi.nlm.nih.gov/articles/PMC2373521/)", "",
    ])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("review", type=Path, help="review_complex.py output directory containing interface/contacts.json")
    parser.add_argument("--out", required=True, type=Path, help="new Markdown file")
    args = parser.parse_args()
    try:
        text = summarize(args.review)
        with args.out.open("x", encoding="utf-8") as output:
            output.write(text)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.exit(2, f"Cannot write pocket evidence: {exc}\n")
    print(args.out)


if __name__ == "__main__":
    main()
