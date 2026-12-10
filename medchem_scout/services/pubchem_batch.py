from __future__ import annotations

import argparse
import json
import re
from pathlib import Path
from typing import Any

from medchem_scout.clients.pubchem_client import PubChemClient

# Strip only ambiguous stereochemical prefixes OPSIN cannot parse: (Z/E), (E/Z), (R/S), (S/R), (RS), (SR).
_AMBIG_STEREOCHEM_RE = re.compile(
    r'^\s*\((?:Z/E|E/Z|R/S|S/R|RS|SR)\)[- ]*',
    re.IGNORECASE,
)


def normalize_iupac_for_opsin(iupac_name: str) -> str:
    """Strip ambiguous stereochemical prefixes unsupported by OPSIN, preserving the remainder."""
    return _AMBIG_STEREOCHEM_RE.sub('', iupac_name.strip()).strip()


def query_pubchem_info(compound_name: str, timeout: int = 20) -> dict[str, Any] | None:
    client = PubChemClient(timeout=timeout)
    props = client.iupac_to_properties(compound_name)
    if not props:
        return None

    # Query CID separately for traceability.
    cid = ""
    try:
        import requests

        base = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
        url = f"{base}/compound/name/{requests.utils.quote(compound_name)}/cids/TXT"
        resp = requests.get(url, timeout=timeout)
        if resp.status_code == 200:
            lines = [x.strip() for x in (resp.text or "").splitlines() if x.strip()]
            if lines:
                cid = lines[0]
    except Exception:
        cid = ""

    smiles = str(props.get("smiles", "") or "")
    return {
        "SMILES": smiles,
        "Formula": str(props.get("molecular_formula", "") or ""),
        "ExactMass": props.get("exact_mass"),
        "MonoisotopicMass": props.get("monoisotopic_mass"),
        "CID": cid,
        "SMILES_Source": "isomeric_or_canonical",
    }


def process_iupac_json(input_json: Path, output_dir: Path, timeout: int = 20) -> dict[str, Any]:
    payload = json.loads(input_json.read_text(encoding="utf-8"))
    records = payload.get("records", []) if isinstance(payload, dict) else []

    hits: list[dict[str, Any]] = []
    unresolved: list[dict[str, Any]] = []
    opsin_input_lines: list[str] = []

    for rec in records:
        if not isinstance(rec, dict):
            continue

        iupac_name = str(rec.get("iupac_name", "") or "").strip()
        ctx = {
            "compound_id": rec.get("compound_id", ""),
            "compound_name": rec.get("compound_name", ""),
            "page_index": rec.get("page_index"),
            "iupac_name": iupac_name,
        }
        ctx["record_key"] = "|".join(
            [
                str(ctx.get("compound_id", "") or ""),
                str(ctx.get("compound_name", "") or ""),
                str(ctx.get("page_index", "") or ""),
                str(ctx.get("iupac_name", "") or ""),
            ]
        )

        if not iupac_name:
            unresolved.append(
                {
                    **ctx,
                    "reason": "missing_iupac_name",
                    "opsin_error": "iupac_name is empty",
                }
            )
            continue

        info = query_pubchem_info(iupac_name, timeout=timeout)
        if info and info.get("SMILES"):
            hits.append({**ctx, **info, "query_status": "hit"})
        else:
            unresolved.append(
                {
                    **ctx,
                    "reason": "pubchem_not_found_or_no_smiles",
                    "opsin_error": "PubChem unresolved; pending OPSIN parse",
                }
            )
            opsin_input_lines.append(normalize_iupac_for_opsin(iupac_name))

    output_dir.mkdir(parents=True, exist_ok=True)
    hit_path = output_dir / "pubchem_hit.json"
    miss_path = output_dir / "unresolved_reasons.json"
    input_txt = output_dir / "input.txt"

    hit_path.write_text(json.dumps({"records": hits}, ensure_ascii=False, indent=2), encoding="utf-8")
    miss_path.write_text(json.dumps({"records": unresolved}, ensure_ascii=False, indent=2), encoding="utf-8")
    input_txt.write_text("\n".join(opsin_input_lines), encoding="utf-8")

    return {
        "total": len(records),
        "pubchem_hits": len(hits),
        "pubchem_misses": len(unresolved),
        "pubchem_hit_path": str(hit_path),
        "unresolved_path": str(miss_path),
        "opsin_input_path": str(input_txt),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="PubChem batch query for iupac_extraction_output.json")
    parser.add_argument(
        "--input-json",
        default="runs/95610c78bc46/steps/iupac_extraction_output.json",
        help="Path to iupac_extraction_output.json",
    )
    parser.add_argument(
        "--output-dir",
        default="runs/95610c78bc46/steps",
        help="Directory for pubchem_hit.json/input.txt outputs",
    )
    parser.add_argument("--timeout", type=int, default=20, help="HTTP timeout seconds")
    args = parser.parse_args()

    input_json = Path(args.input_json)
    output_dir = Path(args.output_dir)
    stats = process_iupac_json(input_json=input_json, output_dir=output_dir, timeout=args.timeout)
    print(json.dumps(stats, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
