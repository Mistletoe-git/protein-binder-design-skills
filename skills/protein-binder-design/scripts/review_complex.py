"""Create a coordinate map, pairwise contact table and readable review of one existing complex."""
from __future__ import annotations

import argparse
import html
import os
from pathlib import Path
import re
import tempfile

import interface_contacts
import structure_review


def md_text(value):
    text = html.escape(" ".join(str(value).splitlines()))
    return re.sub(r"([\\`*_\[\]()!|])", r"\\\1", text)


def describe_atom(row, side):
    chain = row[f"{side}_auth_asym_id"] or "(blank)"
    insertion = row[f"{side}_insertion_code"]
    if insertion in {None, ".", "?"}:
        insertion = ""
    return md_text(f"{chain} {row[f'{side}_auth_comp_id']} {row[f'{side}_auth_seq_id']}{insertion} {row[f'{side}_atom']}")


def make_markdown(mapping, contacts):
    left, right = (md_text(value or "(blank)") for value in contacts["chain_pair"])
    atom_count = sum(len(residue["source_rows"]) for residue in mapping["residues"])
    rows = [
        "# Complex coordinate review", "",
        f"{md_text(mapping['source_file'])}, source model **{mapping['source_model']}**, author chains **{left}** and **{right}**.", "",
        f"**{contacts['residue_pair_count']} residue pairs** and **{contacts['atom_pair_count']} heavy-atom pairs** meet the inclusive {contacts['cutoff_A_inclusive']:g} Å distance cutoff.", "",
    ]
    if contacts["contacts"]:
        closest = min(contacts["contacts"], key=lambda entry: entry["minimum_distance_A"])
        rows.append(f"The closest recorded contact links {describe_atom(closest, 'left')} and {describe_atom(closest, 'right')} at **{closest['minimum_distance_A']:.3f} Å**.")
    else:
        rows.append("The selected chains have no qualifying heavy-atom pairs at this cutoff.")
    rows.extend(["", "## Coordinate coverage", "",
                 f"The full model contains {len(mapping['residues'])} residue identities and {atom_count} atom records. The contact calculation uses positive-occupancy heavy atoms in recognized amino-acid ATOM records from the two specified chains.", "",
                 "| Author chain | Included heavy atoms | Excluded zero-occupancy atoms | Excluded residues by component |",
                 "| --- | ---: | ---: | --- |"])
    for chain, counts in contacts["chain_inventory"].items():
        excluded = ", ".join(f"{md_text(name)} ({count})" for name, count in counts["residues_excluded_by_component"].items())
        rows.append(f"| {md_text(chain or '(blank)')} | {counts['included_heavy_atoms']} | {counts['zero_occupancy_atoms_excluded']} | {excluded or 'None'} |")
    rows.extend(["", f"Alternate locations resolved for {len(contacts['altloc_resolutions'])} residues. {len(contacts['warnings'])} parser or conformer messages are recorded in the contact metadata.", "",
                 "A contact describes proximity in these coordinates. Assembly assignment, source provenance and experimental binding evidence require separate review.", "",
                 "## Files", "",
                 "- [Coordinate and residue map](structure/mapping.json)",
                 f"- [Selected model](structure/{mapping['snapshot_file']})",
                 "- [PyMOL view script](structure/view.pml)",
                 "- [Residue contact table](interface/contacts.csv)",
                 "- [Contact metadata and full-precision distances](interface/contacts.json)", "",
                 f"Source SHA-256 is `{mapping['source_sha256']}`.", ""])
    return "\n".join(rows)


def review(source, chain_ids, model_number, cutoff, out):
    if os.path.lexists(out):
        raise FileExistsError(f"Choose a new output directory: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".complex-review-", dir=out.parent) as temporary:
        stage = Path(temporary)
        contacts = interface_contacts.analyze(source, chain_ids, model_number, cutoff)
        mapping = structure_review.inspect(source, stage / "structure", model_number)
        if contacts["source_sha256"] != mapping["source_sha256"]:
            raise ValueError("Source coordinates changed during review; run again with a stable input")
        interface_contacts.export_report(contacts, stage / "interface")
        (stage / "review.md").write_text(make_markdown(mapping, contacts), encoding="utf-8")
        # Claim the new directory exclusively. Publish the Markdown completion
        # record last, after both local link targets are in place.
        out.mkdir(exist_ok=False)
        published = []
        try:
            for name in ("structure", "interface", "review.md"):
                (stage / name).rename(out / name)
                published.append(name)
        except OSError:
            for name in reversed(published):
                (out / name).rename(stage / name)
            out.rmdir()
            raise
    return out / "review.md"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--left-chain", required=True, help="author chain ID; @blank selects a blank PDB chain")
    parser.add_argument("--right-chain", required=True, help="author chain ID; @blank selects a blank PDB chain")
    parser.add_argument("--model", type=int, default=1, help="source model number (default: 1)")
    parser.add_argument("--cutoff", type=float, default=5.0, help="inclusive heavy-atom distance in angstroms")
    parser.add_argument("--out", type=Path, required=True, help="new review directory")
    args = parser.parse_args(argv)
    is_pdb = args.source.suffix.lower() in {".pdb", ".ent"}
    chain_ids = ["" if is_pdb and chain == "@blank" else chain for chain in (args.left_chain, args.right_chain)]
    try:
        result = review(args.source, chain_ids, args.model, args.cutoff, args.out)
    except (OSError, ValueError, KeyError, IndexError) as exc:
        parser.exit(2, f"Complex review failed: {exc}\n")
    print(result)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

