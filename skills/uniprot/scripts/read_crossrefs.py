"""Read declared cross-references from a local legacy PDB record or UniProtKB JSON."""
import argparse
import json
from pathlib import Path


def crossrefs(path):
    text = path.read_text(encoding="utf-8-sig")
    if text.lstrip().startswith("{"):
        entry = json.loads(text)
        acc = entry["primaryAccession"]
        return [{"accession": acc, "pdb_id": row["id"],
                 "properties": {item["key"]: item["value"] for item in row.get("properties", [])}}
                for row in entry.get("uniProtKBCrossReferences", []) if row["database"] == "PDB"]
    rows = []
    for line in text.splitlines():
        if line.startswith(("DBREF1", "DBREF2")):
            raise ValueError("Split DBREF1/DBREF2 records require a paired-record parser.")
        if line.startswith("DBREF "):
            rows.append({"pdb_id": line[7:11].strip(), "author_chain": line[12:13].strip(),
                         "pdb_begin": line[14:19].strip(), "pdb_end": line[20:25].strip(),
                         "database": line[26:32].strip(), "accession": line[33:41].strip(),
                         "db_begin": line[55:61].strip(), "db_end": line[62:68].strip()})
    if not rows:
        raise ValueError("No legacy DBREF mappings found.")
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    args = parser.parse_args()
    try:
        print(json.dumps(crossrefs(args.file), indent=2))
    except (KeyError, ValueError, OSError) as exc:
        parser.exit(2, f"Cross-reference error: {exc}\n")
