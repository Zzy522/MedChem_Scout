from __future__ import annotations

import argparse
import json
import random
import re
import sys
import time
import traceback
from datetime import datetime
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[2]

from medchem_scout.agents.iupac_repair_agent import IUPACRepairAgent
from medchem_scout.clients.decimer_client import DecimerClient
from medchem_scout.clients.llm_client import QwenLLMClient
from medchem_scout.clients.opsin_client import OpsinClient
from medchem_scout.config.settings import Settings
from medchem_scout.core.prompt_loader import PromptLoader
from medchem_scout.core.mass_utils import ADDUCT_TABLE
from medchem_scout.core.structure_validation import (
    canonical_smiles_or_empty,
    mz_pass,
    neutral_mass_from_record,
    normalize_mz_name as normalize_mz_name_for_validation,
    neutralize_formula_from_adduct,
    sanitize_formula,
    smiles_properties,
)
from medchem_scout.services.opsin_batch import JAR_NAME, build_opsin_resolution_map, ensure_opsin_jar
from medchem_scout.services.pubchem_batch import process_iupac_json, normalize_iupac_for_opsin


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Staged structure resolution: PubChem -> OPSIN -> RDKit -> DECIMER -> LLM",
    )
    parser.add_argument("--input-json", default="runs/95610c78bc46/steps/iupac_extraction_output.json")
    parser.add_argument("--parse-layout", default="runs/95610c78bc46/steps/02_parse_layout_output.json")
    parser.add_argument("--output-dir", default="")
    parser.add_argument("--pubchem-timeout", type=int, default=20)
    parser.add_argument("--opsin-jar-path", default="opsin-cli-2.9.0-jar-with-dependencies.jar")
    parser.add_argument("--java-path", default="", help="Optional java executable path")
    parser.add_argument("--opsin-auto-download", action="store_true")
    parser.add_argument("--disable-ocr", action="store_true")
    parser.add_argument("--disable-llm", action="store_true")
    parser.add_argument("--skip-pubchem", action="store_true", help="Skip PubChem HTTP queries, go directly to OPSIN batch")
    parser.add_argument("--enable-opsin-llm-repair", default=1, help="Try one LLM-based IUPAC repair for OPSIN empty lines")
    parser.add_argument(
        "--opsin-repair-retries",
        type=int,
        default=2,
        help="Max retries per failed IUPAC when invoking IUPAC repair agent",
    )
    parser.add_argument(
        "--opsin-repair-prompt-file",
        default="medchem_scout/prompts/extraction_prompts.yaml",
        help="Prompt file containing OPSIN_REPAIR_PROMPT and OPSIN_REPAIR_FEW_SHOT_EXAMPLES",
    )
    parser.add_argument("--opsin-repair-max", type=int, default=200, help="Max OPSIN empty entries to attempt one-shot LLM repair")
    parser.add_argument("--quiet-progress", action="store_true", help="Disable staged per-record progress logs")
    parser.add_argument("--progress-every", type=int, default=1, help="Print progress every N records")
    parser.add_argument("--llm-log", default="", help="LLM log JSONL file path (for subprocess log unification)")
    parser.add_argument("--final-output", default="")
    parser.add_argument("--review-output", default="")
    parser.add_argument(
        "--run-root",
        default="",
        help="Optional run root used to resolve relative OCR image paths",
    )
    parser.add_argument(
        "--ablation-mode",
        action="store_true",
        help="Enable ablation checkpoint export (CP-A and CP-B) for OPSIN contribution analysis",
    )
    return parser.parse_args()


def generate_run_id() -> str:
    ts = datetime.now().strftime("%Y%m%d_%H%M%S")
    suffix = random.randint(0, 999)
    return f"{ts}_{suffix:03d}"


def load_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as f:
        data = json.load(f)
    if not isinstance(data, dict):
        raise ValueError(f"JSON root must be object: {path}")
    return data


# Export ablation checkpoints.

def _export_ablation_checkpoint(
    compounds: list[dict[str, Any]],
    checkpoint_name: str,
    output_dir: Path,
) -> Path:
    """Export an ablation checkpoint as JSON."""
    cp_dir = output_dir / "ablation_checkpoints"
    cp_dir.mkdir(parents=True, exist_ok=True)

    compounds_out: list[dict[str, Any]] = []
    for c in compounds:
        entry: dict[str, Any] = {
            "compound_id": str(c.get("compound_id", "") or ""),
            "compound_name": str(c.get("compound_name", "") or ""),
            "iupac_name": str(c.get("iupac_name", "") or ""),
            "smiles": str(c.get("smiles", "") or ""),
        }
        src = str(c.get("smiles_source", "") or c.get("source", "") or "")
        if src:
            entry["smiles_source"] = src
        compounds_out.append(entry)

    with_smiles = sum(1 for c in compounds_out if c["smiles"])
    total = len(compounds_out)
    payload: dict[str, Any] = {
        "checkpoint": checkpoint_name,
        "timestamp": datetime.utcnow().isoformat() + "Z",
        "summary": {
            "total_compounds": total,
            "with_smiles": with_smiles,
            "smiles_rate": round(with_smiles / max(total, 1), 4),
        },
        "compounds": compounds_out,
    }
    out_path = cp_dir / f"{checkpoint_name}.json"
    out_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    return out_path


def _snapshot_cp_a_opsin_only(
    input_txt: Path,
    output_txt: Path,
    unresolved_records: list[dict[str, Any]],
    pubchem_hit_path: Path,
    output_dir: Path,
) -> None:
    """CP-A: raw batch OPSIN results before chirality correction and LLM repair.
OPSIN failure can still leave partial results; do not silently skip merely because output_txt is absent."""
    input_lines: list[str] = []
    output_lines: list[str] = []
    if input_txt.exists():
        input_lines = [l.strip() for l in input_txt.read_text(encoding="utf-8").splitlines()]
    if output_txt.exists():
        output_lines = [l.strip() for l in output_txt.read_text(encoding="utf-8").splitlines()]

    # Include only records actually dispatched to OPSIN with nonempty iupac_name, matching input.txt rows one-to-one.
    # unresolved_records may include empty iupac_name entries, such as D32, that never entered input.txt;
    # using global row indices would therefore misalign compound_id.
    dispatched_records: list[dict[str, Any]] = []
    for rec in unresolved_records:
        if isinstance(rec, dict) and str(rec.get("iupac_name", "") or "").strip():
            dispatched_records.append(rec)

    compounds: list[dict[str, Any]] = []
    for i in range(max(len(input_lines), len(output_lines))):
        iname = input_lines[i] if i < len(input_lines) else ""
        oline = output_lines[i] if i < len(output_lines) else ""
        smiles = oline if oline and oline.upper() != "FAILED" and len(oline) >= 2 else ""
        rec = dispatched_records[i] if i < len(dispatched_records) else {}
        compounds.append({
            "compound_id": str(rec.get("compound_id", "") or str(i + 1)),
            "compound_name": str(rec.get("compound_name", "") or ""),
            "iupac_name": iname,
            "smiles": smiles,
            "smiles_source": "OPSIN_LOCAL" if smiles else "",
        })

    if pubchem_hit_path.exists():
        try:
            pubchem = load_json(pubchem_hit_path)
            for rec in pubchem.get("records", []):
                if not isinstance(rec, dict):
                    continue
                compounds.append({
                    "compound_id": str(rec.get("compound_id", "") or ""),
                    "compound_name": str(rec.get("compound_name", "") or ""),
                    "iupac_name": str(rec.get("iupac_name", "") or ""),
                    "smiles": str(rec.get("smiles", "") or ""),
                    "smiles_source": "PUBCHEM",
                })
        except Exception:
            pass

    _export_ablation_checkpoint(compounds, "CP-A_opsin_only", output_dir)


def _snapshot_cp_b_opsin_plus_repair(
    opsin_map_json: Path,
    pubchem_hit_path: Path,
    output_dir: Path,
) -> None:
    """CP-B: results after OPSIN, chirality-case correction and LLM repair."""
    compounds: list[dict[str, Any]] = []
    if opsin_map_json.exists():
        try:
            data = load_json(opsin_map_json)
            for rec in data.get("records", []):
                if not isinstance(rec, dict):
                    continue
                compounds.append({
                    "compound_id": str(rec.get("compound_id", "") or ""),
                    "compound_name": str(rec.get("compound_name", "") or ""),
                    "iupac_name": str(rec.get("iupac_name", "") or ""),
                    "smiles": str(rec.get("smiles", "") or ""),
                    "smiles_source": str(rec.get("smiles_source", "") or ""),
                })
        except Exception:
            pass

    if pubchem_hit_path.exists():
        try:
            pubchem = load_json(pubchem_hit_path)
            for rec in pubchem.get("records", []):
                if not isinstance(rec, dict):
                    continue
                compounds.append({
                    "compound_id": str(rec.get("compound_id", "") or ""),
                    "compound_name": str(rec.get("compound_name", "") or ""),
                    "iupac_name": str(rec.get("iupac_name", "") or ""),
                    "smiles": str(rec.get("smiles", "") or ""),
                    "smiles_source": "PUBCHEM",
                })
        except Exception:
            pass

    _export_ablation_checkpoint(compounds, "CP-B_opsin_plus_repair", output_dir)


def load_lines_strip(path: Path) -> list[str]:
    return [x.strip() for x in path.read_text(encoding="utf-8", errors="ignore").splitlines()]


def write_lines_preserve_count(path: Path, lines: list[str]) -> None:
    if not lines:
        path.write_text("", encoding="utf-8")
        return
    # Keep trailing empty rows so line index mapping remains stable for OPSIN batch I/O.
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _extract_first_cell_from_columns_rows(response: dict[str, Any], field: str) -> str:
    columns = response.get("columns", [])
    rows = response.get("rows", [])
    if not isinstance(columns, list) or not isinstance(rows, list):
        return ""

    names = [str(c).strip() for c in columns]
    if field not in names:
        return ""
    col_idx = names.index(field)
    if not rows:
        return ""

    row0 = rows[0]
    if isinstance(row0, dict):
        return str(row0.get(field, "") or "").strip()
    if isinstance(row0, (list, tuple)) and col_idx < len(row0):
        return str(row0[col_idx] or "").strip()
    return ""


def extract_repaired_iupac_name(response: Any) -> str:
    if not isinstance(response, dict):
        return ""
    direct = str(response.get("repaired_iupac_name", "") or "").strip()
    if direct:
        return direct

    records = response.get("records", [])
    if isinstance(records, list) and records:
        first = records[0]
        if isinstance(first, dict):
            val = str(first.get("repaired_iupac_name", "") or "").strip()
            if val:
                return val

    return _extract_first_cell_from_columns_rows(response=response, field="repaired_iupac_name")


def record_key(record: dict[str, Any]) -> str:
    return "|".join(
        [
            str(record.get("compound_id", "") or ""),
            str(record.get("compound_name", "") or ""),
            str(record.get("page_index", "") or ""),
            str(record.get("iupac_name", "") or ""),
        ]
    )


def soft_key(record: dict[str, Any]) -> str:
    return "|".join(
        [
            str(record.get("compound_id", "") or ""),
            str(record.get("compound_name", "") or ""),
            str(record.get("iupac_name", "") or ""),
        ]
    )


# ── Chirality case regex: fix deprecated lowercase (1r,4r) → (1R,4R), 3r- → 3R- ──
# Match explicit chemical chirality contexts only, preserving normal text such as 2-chloro, 3-methyl and compound-2a.
_CHIRAL_IN_PARENS_RE = re.compile(r'(?<=[(,])\s*(\d+)([rs])(?=\s*[,\)])')
_CHIRAL_PREFIX_RE = re.compile(r'(\b|\-)(\d+)([rs])(?=\-)')


def fix_deprecated_chirality_case(iupac_name: str) -> tuple[str, bool]:
    """Convert deprecated lowercase chirality descriptors such as (1r,4r) -> (1R,4R) and 3r- -> 3R-.
Restrict changes to digit+[rs] patterns inside parentheses or before a hyphen. Return (corrected_name, changed)."""
    if not iupac_name or not isinstance(iupac_name, str):
        return iupac_name or "", False
    fixed = _CHIRAL_IN_PARENS_RE.sub(lambda m: f"{m.group(1)}{m.group(2).upper()}", iupac_name)
    # group1=\b|-, group2=\d+, group3=[rs] (captured after removing lookbehind to avoid variable-width error)
    fixed = _CHIRAL_PREFIX_RE.sub(lambda m: f"{m.group(1)}{m.group(2)}{m.group(3).upper()}", fixed)
    return fixed, fixed != iupac_name


def attempt_opsin_chirality_fix_batch(
    input_txt: Path,
    output_txt: Path,
    output_dir: Path,
    opsin_client: OpsinClient,
    java_path: str,
    max_items: int = 200,
) -> dict[str, Any]:
    """Retry failed OPSIN rows after regex-based chirality-case correction.
Find blank output.txt rows, apply fix_deprecated_chirality_case to their original IUPAC names, submit only changed rows in a new batch, and merge successful outputs back.
Return fixed/resolved counts, attempts_path and attempts."""
    in_lines = load_lines_strip(input_txt)
    out_lines = load_lines_strip(output_txt)
    # Strip trailing empty lines from OPSIN output
    while out_lines and not out_lines[-1].strip():
        out_lines.pop()
    while len(out_lines) < len(in_lines):
        out_lines.append("")

    failed_idx = [i for i, smi in enumerate(out_lines) if not smi.strip()]
    if not failed_idx:
        return {"fixed": 0, "resolved": 0, "attempts": []}

    attempt_idx = failed_idx[: max(0, max_items)]
    fixed_input_path = output_dir / "input_chirality_fix.txt"
    fixed_output_path = output_dir / "output_chirality_fix.txt"
    attempts_path = output_dir / "chirality_fix_attempts.json"

    fixed_names: list[str] = []
    attempts: list[dict[str, Any]] = []

    for i in attempt_idx:
        original = in_lines[i] if i < len(in_lines) else ""
        repaired, changed = fix_deprecated_chirality_case(original)
        fixed_names.append(repaired if changed else "")
        attempts.append({
            "line_no": i + 1,
            "original_iupac_name": original,
            "fixed_iupac_name": repaired if changed else "",
            "chirality_fixed": changed,
        })

    # Retry OPSIN in bulk only for rows that actually changed.
    non_empty = [n for n in fixed_names if n]
    if not non_empty:
        attempts_path.write_text(
            json.dumps({"records": attempts}, ensure_ascii=False, indent=2),
            encoding="utf-8",
        )
        return {"fixed": 0, "resolved": 0, "attempts_path": str(attempts_path), "attempts": attempts}

    write_lines_preserve_count(fixed_input_path, fixed_names)
    code, stderr = opsin_client.run_batch_local(
        input_txt=fixed_input_path,
        output_txt=fixed_output_path,
        java_cmd=java_path,
    )

    resolved = 0
    if code == 0:
        fixed_smiles = load_lines_strip(fixed_output_path)
        for aidx, att in enumerate(attempts):
            smi = fixed_smiles[aidx] if aidx < len(fixed_smiles) else ""
            att["fixed_smiles"] = smi
            if smi.strip() and att["chirality_fixed"]:
                line_idx = int(att.get("line_no", 1)) - 1
                if 0 <= line_idx < len(out_lines):
                    out_lines[line_idx] = smi
                    resolved += 1
        write_lines_preserve_count(output_txt, out_lines)

    attempts_path.write_text(
        json.dumps({"records": attempts}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    return {
        "fixed": len(non_empty),
        "resolved": resolved,
        "attempts_path": str(attempts_path),
        "fixed_input": str(fixed_input_path),
        "attempts": attempts,
    }


def normalize_mz_name(mz_name: str, adduct: str) -> str:
    # Keep staged pipeline and structure_validation normalization behavior aligned.
    normalized = normalize_mz_name_for_validation(mz_name=mz_name, adduct=adduct)
    if normalized in ADDUCT_TABLE:
        return normalized
    return ""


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
    # Treat NA/N/A placeholders as missing so sanitize_formula does not parse them as chemical formulas.
    _FORMULA_PLACEHOLDERS = frozenset({"NA", "N/A", "NONE", "NULL", "TBD", "PENDING"})
    if text_formula_raw.strip().upper() in _FORMULA_PLACEHOLDERS:
        text_formula_raw = ""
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


def build_image_index(parse_layout: dict[str, Any]) -> dict[tuple[int, str, str], str]:
    out: dict[tuple[int, str, str], str] = {}
    artifact = parse_layout.get("parse_artifact", {}) if isinstance(parse_layout, dict) else {}
    blocks = artifact.get("layout_blocks", []) if isinstance(artifact, dict) else []
    if not blocks:
        blocks = parse_layout.get("layout_blocks", []) if isinstance(parse_layout, dict) else []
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


def normalize_rel_image_to_abs(run_root: Path, rel_path: str) -> Path:
    rel = rel_path.replace("\\", "/").strip()
    if rel.startswith("imgs/"):
        return run_root / "paddle_assets" / rel
    return run_root / rel


def to_percent(conf: float) -> float:
    if conf <= 1.0:
        return conf * 100.0
    return conf


def llm_arbitrate_smiles(
    llm_client: Any,
    record: dict[str, Any],
    text_candidate: dict[str, Any] | None,
    ocr_candidate: dict[str, Any] | None,
) -> dict[str, Any]:
    prompt = {
        "task": "Select best SMILES candidate for compound, or return empty if both unreliable.",
        "rules": [
            "Prefer candidate with better formula/mz consistency.",
            "If both fail hard, return empty selection and explain.",
            "Do not invent a new SMILES unless one candidate is close and fixable by obvious correction.",
        ],
        "record": record,
        "candidate_text_route": text_candidate,
        "candidate_ocr_route": ocr_candidate,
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


def _candidate_conflict(a: dict[str, Any], b: dict[str, Any]) -> bool:
    a_smiles = str(a.get("validation", {}).get("canonical_smiles", "") or "").strip()
    b_smiles = str(b.get("validation", {}).get("canonical_smiles", "") or "").strip()
    if a_smiles and b_smiles:
        return a_smiles != b_smiles

    a_input = str(a.get("input_smiles", "") or "").strip()
    b_input = str(b.get("input_smiles", "") or "").strip()
    if a_input and b_input:
        return a_input != b_input

    return False


def _load_unresolved_opsin_queue(unresolved_records: list[dict[str, Any]]) -> list[dict[str, Any]]:
    queue: list[dict[str, Any]] = []
    # Valid marker for records sent to OPSIN, matching input.txt row origins.
    _opsin_dispatch_reasons = frozenset({"pubchem_not_found_or_no_smiles", "pubchem_skipped_by_flag"})
    for row in unresolved_records:
        if not isinstance(row, dict):
            continue
        reason = str(row.get("reason", "") or "")
        if reason not in _opsin_dispatch_reasons:
            continue
        queue.append(row)
    return queue


def attempt_opsin_llm_repair_once(
    input_txt: Path,
    output_txt: Path,
    output_dir: Path,
    opsin_error: str,
    unresolved_records: list[dict[str, Any]],
    repair_agent: IUPACRepairAgent,
    opsin_client: OpsinClient,
    java_path: str,
    max_items: int,
    max_retries: int,
) -> tuple[dict[str, Any], list[str]]:
    warnings: list[str] = []
    in_lines = load_lines_strip(input_txt)
    out_lines = load_lines_strip(output_txt)

    # Strip trailing empty lines from OPSIN output (jar often appends one blank line)
    while out_lines and not out_lines[-1].strip():
        out_lines.pop()

    # Pad out_lines to match in_lines length
    while len(out_lines) < len(in_lines):
        out_lines.append("")

    failed_idx = [i for i, smi in enumerate(out_lines) if not smi.strip()]
    attempt_idx = failed_idx[: max(0, max_items)]
    if not attempt_idx:
        return {"attempted": 0, "resolved_after_repair": 0, "anomaly_count": len(failed_idx)}, warnings

    repaired_input_path = output_dir / "input_repair.txt"
    repaired_output_path = output_dir / "output_repair.txt"
    attempts_path = output_dir / "opsin_repair_attempts.json"
    anomaly_path = output_dir / "opsin_iupac_anomaly_queue.json"

    unresolved_queue = _load_unresolved_opsin_queue(unresolved_records=unresolved_records)
    attempt_rows: list[dict[str, Any]] = []
    repaired_names: list[str] = []

    for i in attempt_idx:
        original = in_lines[i] if i < len(in_lines) else ""
        unresolved_meta = unresolved_queue[i] if i < len(unresolved_queue) else {}
        context = {
            "compound_id": str(unresolved_meta.get("compound_id", "") or ""),
            "compound_name": str(unresolved_meta.get("compound_name", "") or ""),
            "page_index": int(unresolved_meta.get("page_index", 0) or 0),
        }
        current_key = record_key(
            {
                "compound_id": context["compound_id"],
                "compound_name": context["compound_name"],
                "page_index": context["page_index"],
                "iupac_name": original,
            }
        )
        detail_error = str(unresolved_meta.get("reason", "") or "")
        repair_error = detail_error if not opsin_error else f"{detail_error}; {opsin_error}".strip("; ")

        repair_outcome: dict[str, Any]
        try:
            repair_outcome = repair_agent.repair_one(
                original_iupac_name=original,
                opsin_error=repair_error,
                record_key=current_key,
                minimal_context=context,
                max_retries=max_retries,
            )
        except Exception as exc:
            repair_outcome = {
                "status": "error",
                "repaired_iupac_name": "",
                "reason": f"repair_agent_error:{exc}",
                "attempts": 0,
                "traceback": traceback.format_exc(),
            }

        repaired = str(repair_outcome.get("repaired_iupac_name", "") or "").strip()
        if not repaired:
            repaired_names.append("")
        else:
            repaired_names.append(repaired)

        attempt_rows.append(
            {
                "line_no": i + 1,
                "record_key": current_key,
                "compound_id": context["compound_id"],
                "compound_name": context["compound_name"],
                "page_index": context["page_index"],
                "original_iupac_name": original,
                "repaired_iupac_name": repaired,
                "opsin_error": repair_error,
                "repair_status": str(repair_outcome.get("status", "") or ""),
                "reason": str(repair_outcome.get("reason", "") or ""),
                "llm_attempts": int(repair_outcome.get("attempts", 0) or 0),
                "traceback": str(repair_outcome.get("traceback", "") or ""),
            }
        )

    repaired_lines_in_order = [str(x.get("repaired_iupac_name", "") or "") for x in attempt_rows]
    write_lines_preserve_count(repaired_input_path, repaired_lines_in_order)
    code, stderr = opsin_client.run_batch_local(
        input_txt=repaired_input_path,
        output_txt=repaired_output_path,
        java_cmd=java_path,
    )

    anomalies: list[dict[str, Any]] = []
    if code != 0:
        warnings.append(f"opsin_repair_java_failed:{stderr}")
        attempts_path.write_text(json.dumps({"records": attempt_rows}, ensure_ascii=False, indent=2), encoding="utf-8")
        for i in failed_idx:
            unresolved_meta = unresolved_queue[i] if i < len(unresolved_queue) else {}
            anomalies.append(
                {
                    "line_no": i + 1,
                    "iupac_name": in_lines[i] if i < len(in_lines) else "",
                    "compound_id": str(unresolved_meta.get("compound_id", "") or ""),
                    "compound_name": str(unresolved_meta.get("compound_name", "") or ""),
                    "record_key": record_key(
                        {
                            "compound_id": unresolved_meta.get("compound_id", ""),
                            "compound_name": unresolved_meta.get("compound_name", ""),
                            "page_index": unresolved_meta.get("page_index", 0),
                            "iupac_name": in_lines[i] if i < len(in_lines) else "",
                        }
                    ),
                    "status": "opsin_repair_java_failed",
                }
            )
        anomaly_path.write_text(json.dumps({"records": anomalies}, ensure_ascii=False, indent=2), encoding="utf-8")
        return {
            "attempted": len(attempt_idx),
            "resolved_after_repair": 0,
            "anomaly_count": len(anomalies),
            "attempts_json": str(attempts_path),
            "anomaly_json": str(anomaly_path),
            "repaired_input": str(repaired_input_path),
            "repaired_output": str(repaired_output_path),
        }, warnings

    repaired_smiles = load_lines_strip(repaired_output_path)
    resolved_after_repair = 0

    for idx, row in enumerate(attempt_rows):
        rs = repaired_smiles[idx] if idx < len(repaired_smiles) else ""
        row["repaired_smiles"] = rs
        line_no = int(row.get("line_no", 0))
        line_idx = max(line_no - 1, 0)
        if line_idx < len(out_lines) and rs:
            out_lines[line_idx] = rs
            resolved_after_repair += 1

    write_lines_preserve_count(output_txt, out_lines)

    attempted_set = set(attempt_idx)
    for i in failed_idx:
        repaired_success = i in attempted_set and bool(out_lines[i].strip())
        if repaired_success:
            continue
        row = next((x for x in attempt_rows if int(x.get("line_no", 0)) == i + 1), None)
        unresolved_meta = unresolved_queue[i] if i < len(unresolved_queue) else {}
        anomalies.append(
            {
                "line_no": i + 1,
                "iupac_name": in_lines[i] if i < len(in_lines) else "",
                "repaired_iupac_name": "" if row is None else str(row.get("repaired_iupac_name", "") or ""),
                "opsin_error": str(unresolved_meta.get("reason", "") or opsin_error),
                "compound_id": str(unresolved_meta.get("compound_id", "") or ""),
                "compound_name": str(unresolved_meta.get("compound_name", "") or ""),
                "record_key": record_key(
                    {
                        "compound_id": unresolved_meta.get("compound_id", ""),
                        "compound_name": unresolved_meta.get("compound_name", ""),
                        "page_index": unresolved_meta.get("page_index", 0),
                        "iupac_name": in_lines[i] if i < len(in_lines) else "",
                    }
                ),
                "repair_status": "" if row is None else str(row.get("repair_status", "") or ""),
                "repair_reason": "" if row is None else str(row.get("reason", "") or ""),
                "repair_traceback": "" if row is None else str(row.get("traceback", "") or ""),
                "status": "iupac_abnormal_manual_review",
            }
        )

    attempts_path.write_text(json.dumps({"records": attempt_rows}, ensure_ascii=False, indent=2), encoding="utf-8")
    anomaly_path.write_text(json.dumps({"records": anomalies}, ensure_ascii=False, indent=2), encoding="utf-8")

    return {
        "attempted": len(attempt_idx),
        "resolved_after_repair": resolved_after_repair,
        "anomaly_count": len(anomalies),
        "attempts_json": str(attempts_path),
        "anomaly_json": str(anomaly_path),
        "repaired_input": str(repaired_input_path),
        "repaired_output": str(repaired_output_path),
    }, warnings


def main() -> int:
    args = parse_args()
    settings = Settings()
    t_all_start = time.perf_counter()

    input_json = (PROJECT_ROOT / args.input_json).resolve() if not Path(args.input_json).is_absolute() else Path(args.input_json)
    parse_layout_path = (
        (PROJECT_ROOT / args.parse_layout).resolve()
        if not Path(args.parse_layout).is_absolute()
        else Path(args.parse_layout)
    )
    if args.output_dir:
        output_dir = (PROJECT_ROOT / args.output_dir).resolve() if not Path(args.output_dir).is_absolute() else Path(args.output_dir)
    else:
        output_dir = (PROJECT_ROOT / "runs" / generate_run_id() / "steps").resolve()

    if args.final_output:
        final_output = (
            (PROJECT_ROOT / args.final_output).resolve()
            if not Path(args.final_output).is_absolute()
            else Path(args.final_output)
        )
    else:
        final_output = output_dir / "final_structure_resolution.json"

    if args.review_output:
        review_output = (
            (PROJECT_ROOT / args.review_output).resolve()
            if not Path(args.review_output).is_absolute()
            else Path(args.review_output)
        )
    else:
        review_output = output_dir / "human_review_queue.json"

    output_dir.mkdir(parents=True, exist_ok=True)

    stage_summary: dict[str, Any] = {}
    warnings: list[str] = []

    def log_progress(payload: dict[str, Any]) -> None:
        if args.quiet_progress:
            return
        print(json.dumps(payload, ensure_ascii=False))

    # Stage 1: PubChem, optionally skipped.
    t_stage = time.perf_counter()
    if args.skip_pubchem:
        source_records = load_json(input_json).get("records", [])
        if not isinstance(source_records, list):
            source_records = []

        opsin_input_lines: list[str] = []
        unresolved: list[dict[str, Any]] = []
        for rec in source_records:
            if not isinstance(rec, dict):
                continue
            iupac_name = str(rec.get("iupac_name", "") or "").strip()
            ctx = {
                "compound_id": rec.get("compound_id", ""),
                "compound_name": rec.get("compound_name", ""),
                "page_index": rec.get("page_index"),
                "iupac_name": iupac_name,
            }
            if iupac_name:
                unresolved.append({**ctx, "reason": "pubchem_skipped_by_flag", "opsin_error": "PubChem skipped; pending OPSIN parse"})
                opsin_input_lines.append(normalize_iupac_for_opsin(iupac_name))
            else:
                unresolved.append({**ctx, "reason": "missing_iupac_name", "opsin_error": "iupac_name is empty"})

        miss_path = output_dir / "unresolved_reasons.json"
        hit_path = output_dir / "pubchem_hit.json"
        input_txt = output_dir / "input.txt"
        hit_path.write_text(json.dumps({"records": []}, ensure_ascii=False, indent=2), encoding="utf-8")
        miss_path.write_text(json.dumps({"records": unresolved}, ensure_ascii=False, indent=2), encoding="utf-8")
        input_txt.write_text("\n".join(opsin_input_lines), encoding="utf-8")

        pubchem_stats = {
            "total": len(source_records),
            "pubchem_hits": 0,
            "pubchem_misses": len(unresolved),
            "pubchem_hit_path": str(hit_path),
            "unresolved_path": str(miss_path),
            "opsin_input_path": str(input_txt),
            "skip_pubchem": True,
        }
    else:
        pubchem_stats = process_iupac_json(input_json=input_json, output_dir=output_dir, timeout=args.pubchem_timeout)

    stage_summary["pubchem"] = pubchem_stats
    stage_summary.setdefault("timing", {})["pubchem_s"] = round(time.perf_counter() - t_stage, 3)
    log_progress(
        {
            "stage": "staged_pubchem_done",
            "elapsed_s": stage_summary["timing"]["pubchem_s"],
            "total": int(pubchem_stats.get("total", 0) or 0),
            "hits": int(pubchem_stats.get("pubchem_hits", 0) or 0),
            "misses": int(pubchem_stats.get("pubchem_misses", 0) or 0),
            "skip_pubchem": bool(args.skip_pubchem),
        }
    )

    pubchem_hit_path = output_dir / "pubchem_hit.json"
    unresolved_path = output_dir / "unresolved_reasons.json"
    input_txt = output_dir / "input.txt"
    output_txt = output_dir / "output.txt"
    opsin_map_json = output_dir / "opsin_resolution_map.json"
    unresolved_records = load_json(unresolved_path).get("records", []) if unresolved_path.exists() else []
    if not isinstance(unresolved_records, list):
        unresolved_records = []

    # Stage 2: OPSIN local batch
    opsin_payload: dict[str, Any] = {"total_candidates": 0, "resolved": 0, "records": []}
    jar_path = Path("")
    t_stage = time.perf_counter()
    if input_txt.exists() and input_txt.read_text(encoding="utf-8").strip():
        requested_jar = args.opsin_jar_path or settings.opsin_jar_path or JAR_NAME
        jar_path = ensure_opsin_jar(Path(requested_jar), auto_download=bool(args.opsin_auto_download))
        opsin_client = OpsinClient(timeout=max(args.pubchem_timeout, 20), jar_path=str(jar_path))
        code, stderr = opsin_client.run_batch_local(
            input_txt=input_txt,
            output_txt=output_txt,
            java_cmd=args.java_path,
        )
        if code != 0:
            warnings.append(f"opsin_java_failed: {stderr}")
            opsin_map_json.write_text(json.dumps(opsin_payload, ensure_ascii=False, indent=2), encoding="utf-8")
            # Ablation CP-A: still export a snapshot after OPSIN failure, possibly containing partial OPSIN results and PubChem hits.
            if args.ablation_mode:
                _snapshot_cp_a_opsin_only(
                    input_txt=input_txt,
                    output_txt=output_txt,
                    unresolved_records=unresolved_records,
                    pubchem_hit_path=pubchem_hit_path,
                    output_dir=output_dir,
                )
            # Ablation CP-B: still export a PubChem-only snapshot after OPSIN failure.
            if args.ablation_mode:
                _snapshot_cp_b_opsin_plus_repair(
                    opsin_map_json=opsin_map_json,
                    pubchem_hit_path=pubchem_hit_path,
                    output_dir=output_dir,
                )
        else:
            # Ablation CP-A: raw OPSIN results before chirality correction and LLM repair.
            if args.ablation_mode:
                _snapshot_cp_a_opsin_only(
                    input_txt=input_txt,
                    output_txt=output_txt,
                    unresolved_records=unresolved_records,
                    pubchem_hit_path=pubchem_hit_path,
                    output_dir=output_dir,
                )

            # Rule-based chirality-case correction and batch retry before LLM repair.
            t_chiral_fix = time.perf_counter()
            chiral_fix_result = attempt_opsin_chirality_fix_batch(
                input_txt=input_txt,
                output_txt=output_txt,
                output_dir=output_dir,
                opsin_client=opsin_client,
                java_path=args.java_path,
                max_items=args.opsin_repair_max,
            )
            stage_summary["chirality_fix"] = chiral_fix_result
            stage_summary.setdefault("timing", {})["chirality_fix_s"] = round(time.perf_counter() - t_chiral_fix, 3)

            if args.enable_opsin_llm_repair:
                t_repair = time.perf_counter()
                if args.disable_llm or not settings.dashscope_api_key:
                    warnings.append("opsin_repair_skipped: llm unavailable")
                else:
                    try:
                        prompt_file = (PROJECT_ROOT / args.opsin_repair_prompt_file).resolve() if not Path(args.opsin_repair_prompt_file).is_absolute() else Path(args.opsin_repair_prompt_file)
                        prompt_loader = PromptLoader(prompt_file)
                        repair_llm = QwenLLMClient(settings)
                        if args.llm_log:
                            repair_llm.set_log_file(args.llm_log)
                        repair_agent = IUPACRepairAgent(llm_client=repair_llm, prompt_loader=prompt_loader)
                        repair_summary, repair_warnings = attempt_opsin_llm_repair_once(
                            input_txt=input_txt,
                            output_txt=output_txt,
                            output_dir=output_dir,
                            opsin_error=stderr,
                            unresolved_records=unresolved_records,
                            repair_agent=repair_agent,
                            opsin_client=opsin_client,
                            java_path=args.java_path,
                            max_items=args.opsin_repair_max,
                            max_retries=args.opsin_repair_retries,
                        )
                        warnings.extend(repair_warnings)
                        stage_summary["opsin_repair"] = repair_summary
                        stage_summary.setdefault("timing", {})["opsin_repair_s"] = round(time.perf_counter() - t_repair, 3)
                    except Exception as exc:
                        warnings.append(f"opsin_repair_failed:{exc}")
                        stage_summary["opsin_repair_error"] = {
                            "error": str(exc),
                            "traceback": traceback.format_exc(),
                        }

            opsin_payload = build_opsin_resolution_map(
                unresolved_json=unresolved_path,
                output_txt=output_txt,
                output_json=opsin_map_json,
            )

            # Ablation CP-B: after OPSIN, chirality correction and LLM repair.
            if args.ablation_mode:
                _snapshot_cp_b_opsin_plus_repair(
                    opsin_map_json=opsin_map_json,
                    pubchem_hit_path=pubchem_hit_path,
                    output_dir=output_dir,
                )

        stage_summary["opsin"] = {
            "return_code": code,
            "jar_path": str(jar_path),
            "java_path": args.java_path,
            "stderr": stderr,
            "opsin_map_path": str(opsin_map_json),
            "resolved": int(opsin_payload.get("resolved", 0)),
        }
        stage_summary.setdefault("timing", {})["opsin_s"] = round(time.perf_counter() - t_stage, 3)
    else:
        opsin_map_json.write_text(json.dumps(opsin_payload, ensure_ascii=False, indent=2), encoding="utf-8")
        stage_summary["opsin"] = {
            "return_code": 0,
            "jar_path": "",
            "java_path": args.java_path,
            "stderr": "",
            "opsin_map_path": str(opsin_map_json),
            "resolved": 0,
            "note": "no opsin input",
        }
        stage_summary.setdefault("timing", {})["opsin_s"] = round(time.perf_counter() - t_stage, 3)

    log_progress(
        {
            "stage": "staged_opsin_done",
            "elapsed_s": stage_summary["timing"]["opsin_s"],
            "resolved": int(stage_summary.get("opsin", {}).get("resolved", 0) or 0),
            "return_code": int(stage_summary.get("opsin", {}).get("return_code", 0) or 0),
        }
    )

    source_records = load_json(input_json).get("records", [])
    pubchem_hits = load_json(pubchem_hit_path).get("records", []) if pubchem_hit_path.exists() else []
    opsin_hits = load_json(opsin_map_json).get("records", []) if opsin_map_json.exists() else []

    if not isinstance(source_records, list):
        raise ValueError("input records must be list")
    if not isinstance(pubchem_hits, list):
        pubchem_hits = []
    if not isinstance(opsin_hits, list):
        opsin_hits = []

    pubchem_full: dict[str, dict[str, Any]] = {}
    pubchem_soft: dict[str, dict[str, Any]] = {}
    for item in pubchem_hits:
        if not isinstance(item, dict):
            continue
        pubchem_full[record_key(item)] = item
        pubchem_soft[soft_key(item)] = item

    opsin_soft: dict[str, dict[str, Any]] = {}
    for item in opsin_hits:
        if not isinstance(item, dict):
            continue
        opsin_soft[soft_key(item)] = item

    decimer: DecimerClient | None = None
    llm_client = None
    if not args.disable_llm:
        try:
            llm_client = QwenLLMClient(settings)
            if args.llm_log:
                llm_client.set_log_file(args.llm_log)
        except Exception as exc:
            warnings.append(f"llm_unavailable:{exc}")

    parse_layout: dict[str, Any] = {}
    image_index: dict[tuple[int, str, str], str] | None = None

    def ensure_ocr_resources() -> dict[tuple[int, str, str], str]:
        nonlocal parse_layout, image_index
        if image_index is not None:
            return image_index

        t0 = time.perf_counter()
        if parse_layout_path.exists():
            parse_layout = load_json(parse_layout_path)
            image_index = build_image_index(parse_layout)
        else:
            parse_layout = {}
            image_index = {}

        elapsed = round(time.perf_counter() - t0, 3)
        stage_summary.setdefault("timing", {})["ocr_resource_load_s"] = elapsed
        log_progress(
            {
                "stage": "ocr_resources_ready",
                "elapsed_s": elapsed,
                "image_mappings": len(image_index),
            }
        )
        return image_index

    if args.run_root:
        run_root = (PROJECT_ROOT / args.run_root).resolve() if not Path(args.run_root).is_absolute() else Path(args.run_root)
    else:
        run_root = parse_layout_path.parent.parent if parse_layout_path.exists() else output_dir.parent

    final_records: list[dict[str, Any]] = []
    review_queue: list[dict[str, Any]] = []

    total_records = len(source_records)
    t_records = time.perf_counter()
    log_progress({"stage": "staged_records_start", "total_records": total_records})

    for idx, rec in enumerate(source_records, start=1):
        if not isinstance(rec, dict):
            continue
        rec_start = time.perf_counter()
        rec_timing: dict[str, float] = {}
        rec_key = record_key(rec)
        log_progress({"stage": "record_start", "index": idx, "total": total_records, "record_key": rec_key})

        t_text = time.perf_counter()

        full = pubchem_full.get(record_key(rec), {})
        soft = pubchem_soft.get(soft_key(rec), {})
        pub_hit = full if full else soft
        opsin_hit = opsin_soft.get(soft_key(rec), {})

        candidates: list[dict[str, Any]] = []

        pub_smiles = str(pub_hit.get("SMILES", "") or "")
        if pub_smiles:
            v = validate_smiles_against_record(pub_smiles, rec)
            candidates.append(
                {
                    "source": "PUBCHEM",
                    "input_smiles": pub_smiles,
                    "cid": pub_hit.get("CID", ""),
                    "pubchem_formula": pub_hit.get("Formula", ""),
                    "pubchem_exact_mass": pub_hit.get("ExactMass"),
                    "validation": v,
                }
            )

        opsin_smiles = str(opsin_hit.get("smiles", "") or "")
        if opsin_smiles:
            v = validate_smiles_against_record(opsin_smiles, rec)
            candidates.append(
                {
                    "source": "OPSIN_LOCAL",
                    "input_smiles": opsin_smiles,
                    "validation": v,
                }
            )

        passed = [c for c in candidates if bool(c.get("validation", {}).get("overall_pass"))]
        selected: dict[str, Any] | None = None
        conflict = False

        if passed:
            if len(passed) == 1:
                selected = passed[0]
            else:
                # Prefer PubChem over OPSIN when both pass; only escalate to LLM if their canonical SMILES conflict.
                passed_sorted = sorted(passed, key=lambda x: 0 if x.get("source") == "PUBCHEM" else 1)
                selected = passed_sorted[0]
                conflict = any(_candidate_conflict(passed_sorted[0], other) for other in passed_sorted[1:])
        elif len(candidates) == 1:
            selected = candidates[0]

        rec_timing["text_route_s"] = round(time.perf_counter() - t_text, 4)

        ocr_candidate: dict[str, Any] | None = None
        ocr_gate_pass = False

        need_ocr = (selected is None) or (not bool(selected.get("validation", {}).get("overall_pass")))
        if (not args.disable_ocr) and need_ocr:
            t_ocr = time.perf_counter()
            current_image_index = ensure_ocr_resources()
            page_index = int(rec.get("page_index", 0) or 0)
            cid = str(rec.get("compound_id", "") or "").strip()
            cname = str(rec.get("compound_name", "") or "").strip()
            rel_img, match_mode = find_record_image(current_image_index, page_index, cid, cname)
            if rel_img:
                img_path = normalize_rel_image_to_abs(run_root, rel_img)
                if img_path.exists():
                    if decimer is None:
                        t_decimer = time.perf_counter()
                        decimer = DecimerClient()
                        rec_timing["decimer_init_s"] = round(time.perf_counter() - t_decimer, 4)
                        log_progress({"stage": "decimer_initialized", "index": idx, "record_key": rec_key})

                    t_pred = time.perf_counter()
                    details = decimer.predict_smiles_with_details(img_path)
                    rec_timing["ocr_predict_s"] = round(time.perf_counter() - t_pred, 4)
                    ocr_smiles = str(details.get("smiles", "") or "")
                    avg_pct = to_percent(float(details.get("avg_confidence", 0.0) or 0.0))
                    min_pct = to_percent(float(details.get("min_confidence", 0.0) or 0.0))
                    ocr_gate_pass = avg_pct >= 80.0 and min_pct >= 50.0

                    if ocr_smiles:
                        v = validate_smiles_against_record(ocr_smiles, rec)
                        ocr_candidate = {
                            "source": "SMILES_OCR",
                            "input_smiles": ocr_smiles,
                            "ocr_avg_confidence_pct": avg_pct,
                            "ocr_min_confidence_pct": min_pct,
                            "ocr_gate_pass": ocr_gate_pass,
                            "image_path": str(img_path),
                            "image_match_mode": match_mode,
                            "validation": v,
                        }
                        candidates.append(ocr_candidate)
                        if selected is None and ocr_gate_pass:
                            selected = ocr_candidate
                        elif selected is not None:
                            old = str(selected.get("validation", {}).get("canonical_smiles", "") or "")
                            new = str(v.get("canonical_smiles", "") or "")
                            if old and new and old != new and ocr_gate_pass and bool(v.get("overall_pass")):
                                conflict = True
                    else:
                        warnings.append(f"ocr_empty:{record_key(rec)}")
                else:
                    warnings.append(f"ocr_image_not_found:{img_path}")
            else:
                warnings.append(f"ocr_mapping_not_found:{record_key(rec)}")
            rec_timing["ocr_total_s"] = round(time.perf_counter() - t_ocr, 4)
        elif args.disable_ocr:
            rec_timing["ocr_total_s"] = 0.0

        llm_used = False
        llm_result: dict[str, Any] = {}
        should_llm_arbitrate = llm_client is not None and conflict and len(candidates) >= 2
        if should_llm_arbitrate:
            t_llm = time.perf_counter()
            text_candidate = selected if selected and selected.get("source") != "SMILES_OCR" else None
            llm_result = llm_arbitrate_smiles(llm_client, rec, text_candidate, ocr_candidate)
            llm_smiles = canonical_smiles_or_empty(str(llm_result.get("selected_smiles", "") or ""))
            if llm_smiles:
                llm_used = True
                selected = {
                    "source": "LLM",
                    "input_smiles": llm_smiles,
                    "validation": validate_smiles_against_record(llm_smiles, rec),
                }
            rec_timing["llm_s"] = round(time.perf_counter() - t_llm, 4)
        elif selected is None:
            rec_timing["llm_s"] = 0.0

        selected_smiles = ""
        selected_source = "none"
        selected_validation: dict[str, Any] = {}
        reliability = "low"
        status = "unresolved"
        review_required = True
        unreliable = True
        review_reason = "no_candidate"

        if selected is not None:
            selected_source = str(selected.get("source", "none") or "none")
            selected_validation = dict(selected.get("validation", {}) or {})
            selected_smiles = str(selected_validation.get("canonical_smiles", "") or "")
            pass_flag = bool(selected_validation.get("overall_pass"))

            if selected_source == "PUBCHEM" and pass_flag:
                reliability = "high"
                status = "resolved"
                review_required = False
                unreliable = False
                review_reason = ""
            elif selected_source == "OPSIN_LOCAL" and pass_flag:
                reliability = "medium"
                status = "resolved"
                review_required = False
                unreliable = False
                review_reason = ""
            elif selected_source == "SMILES_OCR":
                if ocr_gate_pass and pass_flag:
                    reliability = "medium"
                    status = "resolved"
                    review_required = False
                    unreliable = False
                    review_reason = ""
                else:
                    reliability = "low"
                    status = "tentative"
                    review_required = True
                    unreliable = True
                    review_reason = "ocr_low_conf_or_validation_fail"
            elif selected_source == "LLM":
                reliability = str(llm_result.get("reliability", "low") or "low")
                status = "tentative" if selected_smiles else "unresolved"
                review_required = True
                unreliable = True
                review_reason = "llm_arbitrated_requires_review"
            else:
                reliability = "low"
                status = "tentative" if selected_smiles else "unresolved"
                review_required = True
                unreliable = True
                review_reason = "validation_fail_or_unknown_source"

        out = {
            "compound_id": rec.get("compound_id", ""),
            "compound_name": rec.get("compound_name", ""),
            "page_index": rec.get("page_index"),
            "iupac_name": rec.get("iupac_name", ""),
            "iupac_source": str(rec.get("iupac_source", "") or ""),
            "formula": rec.get("formula", ""),
            "mz_name": normalize_mz_name(str(rec.get("mz_name", "")), str(rec.get("adduct", ""))),
            "mz": rec.get("mz"),
            "adduct": rec.get("adduct", ""),
            "activity_merge_key": {
                "compound_id": rec.get("compound_id", ""),
                "compound_name": rec.get("compound_name", ""),
            },
            "candidates": candidates,
            "final": {
                "selected_smiles": selected_smiles,
                "smiles_source": selected_source,
                "reliability": reliability,
                "validation": selected_validation,
                "llm_arbitration": llm_result if llm_result else {},
            },
            "status": status,
            "review_required": review_required,
            "unreliable": unreliable,
            "review_reason": review_reason,
            "llm_used": llm_used,
            "timing": rec_timing,
        }

        final_records.append(out)
        if review_required:
            review_queue.append(
                {
                    "compound_id": out["compound_id"],
                    "compound_name": out["compound_name"],
                    "page_index": out["page_index"],
                    "iupac_name": out["iupac_name"],
                    "review_reason": review_reason,
                    "status": status,
                    "selected_smiles": selected_smiles,
                    "smiles_source": selected_source,
                }
            )

        rec_timing["total_s"] = round(time.perf_counter() - rec_start, 4)
        if args.progress_every <= 1 or idx % max(args.progress_every, 1) == 0 or idx == total_records:
            log_progress(
                {
                    "stage": "record_done",
                    "index": idx,
                    "total": total_records,
                    "record_key": rec_key,
                    "status": status,
                    "selected_source": selected_source,
                    "review_required": review_required,
                    "timing": rec_timing,
                }
            )

    summary = {
        "total": len(final_records),
        "resolved": sum(1 for r in final_records if r.get("status") == "resolved"),
        "tentative": sum(1 for r in final_records if r.get("status") == "tentative"),
        "unresolved": sum(1 for r in final_records if r.get("status") == "unresolved"),
        "review_required": sum(1 for r in final_records if r.get("review_required")),
    }

    stage_summary.setdefault("timing", {})["records_s"] = round(time.perf_counter() - t_records, 3)
    stage_summary.setdefault("timing", {})["total_s"] = round(time.perf_counter() - t_all_start, 3)

    final_payload = {
        "summary": summary,
        "stages": stage_summary,
        "warnings": warnings,
        "records": final_records,
    }

    final_output.parent.mkdir(parents=True, exist_ok=True)
    review_output.parent.mkdir(parents=True, exist_ok=True)
    final_output.write_text(json.dumps(final_payload, ensure_ascii=False, indent=2), encoding="utf-8")
    review_output.write_text(json.dumps({"records": review_queue}, ensure_ascii=False, indent=2), encoding="utf-8")

    timing_summary = {
        "generated_at": datetime.utcnow().isoformat() + "Z",
        "summary": summary,
        "stage_order": ["pubchem", "opsin", "opsin_repair", "records"],
        "timing": stage_summary.get("timing", {}),
        "stage_results": {
            "pubchem": {
                "total": int(pubchem_stats.get("total", 0) or 0),
                "hits": int(pubchem_stats.get("pubchem_hits", 0) or 0),
                "misses": int(pubchem_stats.get("pubchem_misses", 0) or 0),
                "skip_pubchem": bool(args.skip_pubchem),
            },
            "opsin": {
                "resolved": int(stage_summary.get("opsin", {}).get("resolved", 0) or 0),
                "return_code": int(stage_summary.get("opsin", {}).get("return_code", 0) or 0),
            },
            "opsin_repair": stage_summary.get("opsin_repair", {}),
        },
    }
    timing_output = output_dir / "structure_timing_summary.json"
    timing_output.write_text(json.dumps(timing_summary, ensure_ascii=False, indent=2), encoding="utf-8")

    log_progress(
        {
            "stage": "staged_done",
            "elapsed_s": stage_summary["timing"]["total_s"],
            "summary": summary,
        }
    )

    print(json.dumps({"summary": summary, "final_output": str(final_output), "review_output": str(review_output), "timing_output": str(timing_output)}, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
