"""Summarize the bundled known-sequence 1RSU example with Foundry's native parser."""
import json
from pathlib import Path


def main():
    from rfd3.inference.input_parsing import DesignInputSpecification

    directory = Path(__file__).resolve().parents[1] / "examples" / "1rsu"
    case = "streptag_pose"
    settings = json.loads((directory / "design.json").read_text(encoding="utf-8"))[case]
    settings["input"] = str((directory / settings["input"]).resolve())
    native = DesignInputSpecification.safe_init(**settings)
    atoms = native.to_pipeline_input(example_id=case)["atom_array"]
    result = {}
    for chain in sorted(set(map(str, atoms.chain_id))):
        section = atoms[atoms.chain_id == chain]
        result[chain] = {
            "atom_rows": len(section),
            "coordinate_fixed_rows": int(section.is_motif_atom_with_fixed_coord.sum()),
            "sequence_fixed_rows": int(section.is_motif_atom_with_fixed_seq.sum()),
        }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
