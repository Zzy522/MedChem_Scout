from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[2]

from medchem_scout.clients.decimer_client import DecimerClient
from medchem_scout.clients.opsin_client import OpsinClient
from medchem_scout.clients.pubchem_client import PubChemClient
from medchem_scout.config.settings import Settings
from medchem_scout.core.structure_validation import (
    canonical_smiles_or_empty,
    mz_pass,
    neutral_mass_from_record,
    neutralize_formula_from_adduct,
    sanitize_formula,
    smiles_properties,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Resolve IUPAC records to validated SMILES with OPSIN/PubChem/OCR/LLM fallback",
    )
    parser.add_argument(
        "--input",
        type=str,
        default="runs/95610c78bc46/steps/iupac_extraction_output.json",
        help="Path to iupac_extraction_output.json",
    )
    parser.add_argument(
        "--parse-layout",
        type=str,
        default="runs/95610c78bc46/steps/02_parse_layout_output.json",
        help="Path to parse layout json (for compound-image mapping)",
    )
    parser.add_argument(
        "--output",
        type=str,
        default="runs/95610c78bc46/steps/structure_resolution_output.json",
        help="Output json file path",
    )
    parser.add_argument(
        "--ocr-confidence-threshold",
        type=float,
        default=0.75,
        help="Minimum OCR confidence to auto-accept OCR SMILES",
    )
    parser.add_argument(
        "--disable-llm",
        action="store_true",
        help="Disable LLM arbitration/fallback",
    )
    parser.add_argument(
        "--disable-ocr",
        action="store_true",
        help="Disable OCR route for fast text-only testing",
    )
    return parser.parse_args()


def load_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as f:
        data = json.load(f)
    if not isinstance(data, dict):
        raise ValueError(f"JSON root must be object: {path}")
    return data


def build_image_index(parse_layout: dict[str, Any]) -> dict[tuple[int, str, str], str]:
    """
    Build mapping: (page_index, compound_id, compound_name) -> relative image path.
    Extracts from markdown table rows containing id/name/image.
    """
    out: dict[tuple[int, str, str], str] = {}
    artifact = parse_layout.get("parse_artifact", {}) if isinstance(parse_layout, dict) else {}
    blocks = artifact.get("layout_blocks", []) if isinstance(artifact, dict) else []
    if not blocks:
        parsed = parse_layout.get("parsed_document", {})
        blocks = parsed.get("blocks", [])
    if not isinstance(blocks, list):
        return out

    row_pat = re.compile(
        r"<tr><td[^>]*>\s*(\([^<]+\))\s*</td>"
        r"\s*<td[^>]*>\s*([^<]+?)\s*</td>"
        r"\s*<td[^>]*>.*?<img\s+src=\"([^\"]+)\"",
        re.IGNORECASE | re.DOTALL,
    )

    heading_pat = re.compile(
        r"##\s+[^\n]*?\((\d+)\)\s+(\d{4,})[^\n]*?"
        r"(?:.|\n){0,1500}?<img\s+src=\"([^\"]+)\"",
        re.IGNORECASE,
    )

    for block in blocks:
        if not isinstance(block, dict):
            continue
        page_index = int(block.get("page_index", 0) or 0)
        text = str(block.get("text", ""))
        if not text:
            continue

        for m in row_pat.finditer(text):
            cid = m.group(1).strip()
            cname = m.group(2).strip()
            img = m.group(3).strip()
            out[(page_index, cid, cname)] = img

        for m in heading_pat.finditer(text):
            cid = f"({m.group(1).strip()})"
            cname = m.group(2).strip()
            img = m.group(3).strip()
            out[(page_index, cid, cname)] = img
    return out


def normalize_rel_image_to_abs(run_root: Path, rel_path: str) -> Path:
    rel = rel_path.replace("\\", "/").strip()
    if rel.startswith("imgs/"):
        return run_root / "paddle_assets" / rel
    return run_root / rel


def record_key(record: dict[str, Any]) -> str:
    return f"{record.get('compound_id', '')}|{record.get('compound_name', '')}|p{record.get('page_index', '')}"


def find_record_image(
    image_index: dict[tuple[int, str, str], str],
    page_index: int,
    compound_id: str,
    compound_name: str,
) -> tuple[str, str]:
    key_page = (page_index, compound_id, compound_name)
    if key_page in image_index:
        return image_index[key_page], "same_page"

    for (p, cid, cname), img in image_index.items():
        if cid == compound_id and cname == compound_name:
            return img, f"cross_page:p{p}"
    return "", "not_found"


def validate_smiles_against_record(smiles: str, record: dict[str, Any]) -> dict[str, Any]:
    report: dict[str, Any] = {
        "smiles_input": smiles,
        "canonical_smiles": "",
        "formula_from_smiles": "",
        "exact_mass_from_smiles": None,
        "formula_text_raw": "",
        "formula_text_neutral": "",
        "formula_text_candidates": [],
        "formula_match": None,
        "mz_name": "",
        "neutral_mass_text": None,
        "mz_abs_error": None,
        "mz_rel_pct": None,
        "mz_abs_limit": None,
        "mz_pass": None,
        "overall_pass": False,
        "error": "",
    }

    try:
        props = smiles_properties(smiles)
        report["canonical_smiles"] = props.canonical_smiles
        report["formula_from_smiles"] = props.formula
        report["exact_mass_from_smiles"] = props.exact_mass
    except Exception as exc:
        report["error"] = f"smiles_invalid: {exc}"
        return report

    mz_neutral, mz_name = neutral_mass_from_record(record)
    report["mz_name"] = mz_name
    report["neutral_mass_text"] = mz_neutral

    text_formula_raw = str(record.get("formula", "") or "")
    text_formula_sanitized = sanitize_formula(text_formula_raw)
    report["formula_text_raw"] = text_formula_sanitized

    candidates: list[str] = []
    if text_formula_sanitized:
        candidates.append(text_formula_sanitized)

    if text_formula_sanitized and mz_name:
        neutralized = neutralize_formula_from_adduct(text_formula_sanitized, mz_name)
        report["formula_text_neutral"] = neutralized
        if neutralized and neutralized not in candidates:
            candidates.append(neutralized)

    report["formula_text_candidates"] = candidates
    if candidates:
        report["formula_match"] = props.formula in candidates

    if mz_neutral is not None:
        ok, abs_err, rel_pct, lim = mz_pass(props.exact_mass, float(mz_neutral))
        report["mz_pass"] = ok
        report["mz_abs_error"] = abs_err
        report["mz_rel_pct"] = rel_pct
        report["mz_abs_limit"] = lim

    formula_ok = True if report["formula_match"] is None else bool(report["formula_match"])
    mz_ok = True if report["mz_pass"] is None else bool(report["mz_pass"])
    report["overall_pass"] = formula_ok and mz_ok
    return report


def validate_pubchem_properties(props: dict[str, Any], record: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {
        "source": "PubChem",
        "isomeric_smiles": str(props.get("isomeric_smiles", "") or ""),
        "molecular_formula": str(props.get("molecular_formula", "") or ""),
        "exact_mass": props.get("exact_mass"),
        "formula_match": None,
        "mz_pass": None,
        "mz_abs_error": None,
        "mz_rel_pct": None,
        "mz_abs_limit": None,
        "overall_pass": False,
    }

    # Formula compare against extracted formula (supports raw and neutralized variants).
    text_formula = sanitize_formula(str(record.get("formula", "") or ""))
    mz_neutral, mz_name = neutral_mass_from_record(record)
    formula_candidates: list[str] = []
    if text_formula:
        formula_candidates.append(text_formula)
    if text_formula and mz_name:
        neutralized = neutralize_formula_from_adduct(text_formula, mz_name)
        if neutralized and neutralized not in formula_candidates:
            formula_candidates.append(neutralized)

    pubchem_formula = sanitize_formula(out["molecular_formula"])
    if formula_candidates and pubchem_formula:
        out["formula_match"] = pubchem_formula in formula_candidates

    # Mass compare against neutral mass from extracted mz/adduct.
    exact_mass = props.get("exact_mass")
    if mz_neutral is not None and isinstance(exact_mass, (int, float)):
        ok, abs_err, rel_pct, lim = mz_pass(float(exact_mass), float(mz_neutral))
        out["mz_pass"] = ok
        out["mz_abs_error"] = abs_err
        out["mz_rel_pct"] = rel_pct
        out["mz_abs_limit"] = lim

    formula_ok = True if out["formula_match"] is None else bool(out["formula_match"])
    mz_ok = True if out["mz_pass"] is None else bool(out["mz_pass"])
    out["overall_pass"] = formula_ok and mz_ok
    return out


def llm_arbitrate_smiles(
    llm_client: Any,
    record: dict[str, Any],
    candidate_a: dict[str, Any] | None,
    candidate_b: dict[str, Any] | None,
) -> dict[str, Any]:
    prompt = {
        "task": "Select best SMILES candidate for compound, or return empty if both unreliable.",
        "rules": [
            "Prefer candidate with better formula/mz consistency.",
            "If both fail hard, return empty selection and explain.",
            "Do not invent a new SMILES unless one candidate is close and fixable by obvious valence/aromatic correction.",
        ],
        "record": record,
        "candidate_text_route": candidate_a,
        "candidate_ocr_route": candidate_b,
        "output_format": {
            "selected_route": "text|ocr|none",
            "selected_smiles": "string",
            "reason": "short string",
            "reliability": "high|medium|low",
        },
    }
    try:
        resp = llm_client.ask_json(
            prompt=json.dumps(prompt, ensure_ascii=False),
            system_prompt="You are a medicinal chemistry data QA assistant. Output strict JSON object only.",
        )
        if not isinstance(resp, dict):
            return {
                "selected_route": "none",
                "selected_smiles": "",
                "reason": "llm_non_json",
                "reliability": "low",
            }
        return {
            "selected_route": str(resp.get("selected_route", "none")),
            "selected_smiles": str(resp.get("selected_smiles", "")),
            "reason": str(resp.get("reason", "")),
            "reliability": str(resp.get("reliability", "low")),
        }
    except Exception as exc:
        return {
            "selected_route": "none",
            "selected_smiles": "",
            "reason": f"llm_error:{exc}",
            "reliability": "low",
        }


def main() -> int:
    args = parse_args()

    input_path = (PROJECT_ROOT / args.input).resolve() if not Path(args.input).is_absolute() else Path(args.input)
    parse_layout_path = (
        (PROJECT_ROOT / args.parse_layout).resolve()
        if not Path(args.parse_layout).is_absolute()
        else Path(args.parse_layout)
    )
    output_path = (PROJECT_ROOT / args.output).resolve() if not Path(args.output).is_absolute() else Path(args.output)

    iupac_data = load_json(input_path)
    parse_layout = load_json(parse_layout_path)
    records = iupac_data.get("records", [])
    if not isinstance(records, list):
        raise ValueError("input records must be list")

    image_index = build_image_index(parse_layout)

    settings = Settings()
    opsin = OpsinClient(jar_path=settings.opsin_jar_path)
    pubchem = PubChemClient()
    decimer = DecimerClient()
    llm_client = None
    if not args.disable_llm:
        try:
            from medchem_scout.clients.llm_client import QwenLLMClient

            llm_client = QwenLLMClient(settings)
        except Exception:
            llm_client = None

    run_root = parse_layout_path.parent.parent

    outputs: list[dict[str, Any]] = []
    warnings: list[str] = []

    for rec in records:
        if not isinstance(rec, dict):
            continue

        rec_out: dict[str, Any] = {
            "compound_id": rec.get("compound_id", ""),
            "compound_name": rec.get("compound_name", ""),
            "page_index": rec.get("page_index"),
            "iupac_name": rec.get("iupac_name", ""),
            "formula": rec.get("formula", ""),
            "mz_name": rec.get("mz_name", ""),
            "mz": rec.get("mz"),
            "adduct": rec.get("adduct", ""),
            "candidates": {},
            "final": {},
            "status": "unresolved",
            "needs_manual_review": True,
            "notes": [],
        }

        # Step A/B: text route OPSIN -> PubChem
        iupac_name = str(rec.get("iupac_name", "") or "").strip()
        text_smiles = ""
        text_source = ""
        pubchem_props: dict[str, Any] = {}
        if iupac_name:
            text_smiles = opsin.iupac_to_smiles(iupac_name)
            if text_smiles:
                text_source = "OPSIN"
            else:
                pubchem_props = pubchem.iupac_to_properties(iupac_name)
                text_smiles = str(pubchem_props.get("smiles", "") or "")
                if text_smiles:
                    text_source = "PubChem"
        else:
            rec_out["notes"].append("missing_iupac_name")

        text_eval = None
        if text_smiles:
            text_eval = validate_smiles_against_record(text_smiles, rec)
            text_eval["source"] = text_source
            if text_source == "PubChem" and pubchem_props:
                text_eval["pubchem_properties"] = validate_pubchem_properties(pubchem_props, rec)
            rec_out["candidates"]["text_route"] = text_eval
        else:
            rec_out["candidates"]["text_route"] = {
                "source": "none",
                "error": "text_resolution_failed",
                "diagnostics": {
                    "opsin": "empty_or_timeout_or_unavailable",
                    "pubchem": pubchem_props or {},
                    "opsin_jar_path": settings.opsin_jar_path,
                },
            }

        # Step C: OCR route from parse-layout image mapping
        if args.disable_ocr:
            rec_out["candidates"]["ocr_route"] = {
                "source": "DECIMER",
                "error": "ocr_disabled",
            }
            ocr_eval = None
        else:
            page_index = int(rec.get("page_index", 0) or 0)
            compound_id = str(rec.get("compound_id", "")).strip()
            compound_name = str(rec.get("compound_name", "")).strip()
            rel_img, image_match_mode = find_record_image(image_index, page_index, compound_id, compound_name)
            ocr_eval = None

            if rel_img:
                img_path = normalize_rel_image_to_abs(run_root, rel_img)
                if img_path.exists():
                    ocr_smi, ocr_conf, ocr_src = decimer.predict_smiles(img_path)
                    if ocr_smi:
                        ocr_eval = validate_smiles_against_record(ocr_smi, rec)
                        ocr_eval["source"] = ocr_src
                        ocr_eval["ocr_confidence"] = ocr_conf
                        ocr_eval["image_path"] = str(img_path)
                        ocr_eval["image_match_mode"] = image_match_mode
                        rec_out["candidates"]["ocr_route"] = ocr_eval
                    else:
                        rec_out["candidates"]["ocr_route"] = {
                            "source": "DECIMER",
                            "error": "ocr_failed",
                            "detail": ocr_src,
                            "image_path": str(img_path),
                            "image_match_mode": image_match_mode,
                        }
                else:
                    rec_out["candidates"]["ocr_route"] = {
                        "source": "DECIMER",
                        "error": "image_not_found",
                        "image_path": str(img_path),
                        "image_match_mode": image_match_mode,
                    }
            else:
                rec_out["candidates"]["ocr_route"] = {
                    "source": "DECIMER",
                    "error": "image_mapping_not_found",
                    "image_match_mode": image_match_mode,
                }

        # Selection logic
        chosen_smiles = ""
        chosen_route = "none"
        reliability = "low"

        text_ok = bool(text_eval and text_eval.get("overall_pass"))
        ocr_ok = bool(ocr_eval and ocr_eval.get("overall_pass"))

        if text_ok and not ocr_ok:
            chosen_smiles = str(text_eval.get("canonical_smiles", ""))
            chosen_route = "text"
            reliability = "high"
        elif ocr_ok and not text_ok:
            ocr_conf = float(ocr_eval.get("ocr_confidence", 0.0)) if ocr_eval else 0.0
            if ocr_conf >= args.ocr_confidence_threshold:
                chosen_smiles = str(ocr_eval.get("canonical_smiles", ""))
                chosen_route = "ocr"
                reliability = "high"
            else:
                rec_out["notes"].append("ocr_confidence_below_threshold")
        elif text_ok and ocr_ok:
            text_c = str(text_eval.get("canonical_smiles", ""))
            ocr_c = str(ocr_eval.get("canonical_smiles", ""))
            if text_c and ocr_c and text_c == ocr_c:
                chosen_smiles = text_c
                chosen_route = "text"
                reliability = "high"
            else:
                rec_out["notes"].append("text_ocr_conflict")

        # If unresolved, ask LLM arbitration/fallback.
        if not chosen_smiles and llm_client is not None:
            arb = llm_arbitrate_smiles(llm_client, rec, text_eval, ocr_eval)
            selected = canonical_smiles_or_empty(arb.get("selected_smiles", ""))
            if selected:
                chosen_smiles = selected
                chosen_route = f"llm_{arb.get('selected_route', 'none')}"
                reliability = str(arb.get("reliability", "low"))
            rec_out["candidates"]["llm_arbitration"] = arb

        if chosen_smiles:
            final_eval = validate_smiles_against_record(chosen_smiles, rec)
            rec_out["final"] = {
                "selected_smiles": chosen_smiles,
                "selected_route": chosen_route,
                "reliability": reliability,
                "validation": final_eval,
            }
            # Require at least medium reliability + not fully failed validation for auto-accept.
            acceptable = reliability in {"high", "medium"} and not final_eval.get("error")
            rec_out["status"] = "resolved" if acceptable else "tentative"
            rec_out["needs_manual_review"] = not acceptable
        else:
            rec_out["final"] = {
                "selected_smiles": "",
                "selected_route": "none",
                "reliability": "low",
                "validation": {},
            }
            rec_out["status"] = "unresolved"
            rec_out["needs_manual_review"] = True
            warnings.append(f"Unresolved: {record_key(rec)}")

        outputs.append(rec_out)

    summary = {
        "total": len(outputs),
        "resolved": sum(1 for r in outputs if r.get("status") == "resolved"),
        "tentative": sum(1 for r in outputs if r.get("status") == "tentative"),
        "unresolved": sum(1 for r in outputs if r.get("status") == "unresolved"),
        "manual_review": sum(1 for r in outputs if r.get("needs_manual_review")),
    }

    result = {
        "summary": summary,
        "warnings": warnings,
        "records": outputs,
    }

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8") as f:
        json.dump(result, f, ensure_ascii=False, indent=2)

    print(json.dumps(summary, ensure_ascii=False))
    print(f"output_path={output_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
