"""Resolve nominated residue groups against author identifiers in one coordinate model."""
from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "skills/protein-binder-design/scripts"))
from structure_review import inspect


def validate_request(request):
    def text_field(obj, key, location):
        value = obj.get(key)
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"{location}.{key} must be a nonempty string")
        return value

    if not isinstance(request, dict):
        raise ValueError("Expected a JSON object with purpose and hypotheses")
    text_field(request, "purpose", "request")
    groups = request.get("hypotheses")
    if not isinstance(groups, list) or not groups:
        raise ValueError("hypotheses must contain at least one named group")
    names = set()
    for index, group in enumerate(groups):
        location = f"hypotheses[{index}]"
        if not isinstance(group, dict):
            raise ValueError(f"{location} must be an object")
        name = text_field(group, "name", location)
        if name in names:
            raise ValueError(f"Repeated hypothesis name: {name}")
        names.add(name)
        text_field(group, "rationale", location)
        if not isinstance(group.get("sites"), list):
            raise ValueError(f"{location}.sites must be a list (use [] for an empty group)")
        for i, site in enumerate(group["sites"]):
            pos = f"{location}.sites[{i}]"
            if not isinstance(site, dict) or set(site) - {"chain", "number", "insertion", "resname"}:
                raise ValueError(f"{pos} expects chain, number and optional insertion, resname")
            chain = site.get("chain")
            if not isinstance(chain, str) or chain != chain.strip() or chain in {".", "?"}:
                raise ValueError(f'{pos}.chain must be an author chain ID (use "" for a blank PDB chain)')
            number = site.get("number")
            if type(number) not in (str, int) or str(number).strip() != str(number) or str(number) in {"", ".", "?"}:
                raise ValueError(f"{pos}.number must be an author sequence identifier")
            if "insertion" in site:
                ins = site["insertion"]
                if not isinstance(ins, str) or len(ins) > 1 or ins.isspace() or ins in {".", "?"}:
                    raise ValueError(f'{pos}.insertion must be a single code or "" for a blank code')
            if "resname" in site:
                text_field(site, "resname", pos)


def check_site(site, index):
    candidates = index.get((site["chain"], str(site["number"])), [])
    if "insertion" in site:
        def insertion(row):
            code = row["insertion_code"]
            return "" if code in {None, ".", "?"} else code

        candidates = [row for row in candidates if insertion(row) == site["insertion"]]
    if not candidates:
        status = "missing"
    elif len(candidates) > 1:
        status = "ambiguous"
    else:
        row = candidates[0]
        name = row["auth_comp_id"]
        if name in {None, ".", "?"}:
            name = row["label_comp_id"]
        status = "resname_mismatch" if "resname" in site and site["resname"] != name else "matched"
    return {"requested": site, "status": status, "observed": candidates}


def review(source, hypotheses, out, model):
    if out.exists() or out.is_symlink():
        raise FileExistsError(f"Output directory already exists: {out}")
    raw = hypotheses.read_bytes()
    request = json.loads(raw.decode("utf-8-sig"))
    validate_request(request)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as temporary:
        stage = Path(temporary) / "review"
        coordinates = inspect(source, stage / "coordinates", model)
        index = defaultdict(list)
        for row in coordinates["residues"]:
            if row["record"] == "ATOM":
                index[(row["auth_asym_id"], row["auth_seq_id"])].append(row)
        report = {k: coordinates[k] for k in ("source_file", "source_sha256", "source_format", "source_model")}
        report.update({
            "coordinate_map": "coordinates/mapping.json",
            "hypotheses_sha256": hashlib.sha256(raw).hexdigest(),
            "scope": "Observed ATOM positions in the selected model, matched by author chain and residue identifiers.",
            "purpose": request["purpose"],
            "hypotheses": [
                {"name": group["name"], "rationale": group["rationale"],
                 "sites": [check_site(site, index) for site in group["sites"]]}
                for group in request["hypotheses"]
            ],
        })
        (stage / "site-review.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        if out.exists() or out.is_symlink():
            raise FileExistsError(f"Output directory already exists: {out}")
        stage.rename(out)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--hypotheses", required=True, type=Path, help="JSON with purpose and named groups of sites")
    parser.add_argument("--out", required=True, type=Path, help="new output directory")
    parser.add_argument("--model", type=int, default=1, help="source model number (default 1)")
    args = parser.parse_args(argv)
    try:
        review(args.source, args.hypotheses, args.out, args.model)
    except (OSError, ValueError, KeyError, IndexError) as exc:
        parser.exit(2, f"Site review failed: {exc}\n")
    print(args.out / "site-review.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
