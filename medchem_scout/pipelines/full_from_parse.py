from __future__ import annotations

import argparse
import json
import random
import re
import signal
import subprocess
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[2]

import csv
import io

from rdkit import Chem

from medchem_scout.agents.activity_extractor_agent import ActivityExtractorAgent
from medchem_scout.agents.iupac_extractor_agent import IUPACExtractorAgent
from medchem_scout.agents.literature_classifier_agent import LiteratureClassifierAgent
from medchem_scout.agents.page_scope_agent import PageScopeAgent
from medchem_scout.agents.smiles_backfill_agent import SmilesBackfillAgent
from medchem_scout.agents.verification_agent import VerificationAgent
from medchem_scout.clients.llm_client import QwenLLMClient
from medchem_scout.clients.pymupdf_client import extract_pdf_text_blocks
from medchem_scout.config.settings import Settings
from medchem_scout.core.prompt_loader import PromptLoader
from medchem_scout.core.schemas import ActivityRecord, CompoundRecord, DocumentBlock, PipelineResult
from medchem_scout.core.shared_utils import _dedupe, sync_parse_assets
from medchem_scout.core.checkpoints import atomic_json





JMC_IUPAC_START_HEADINGS = {
    "EXPERIMENTAL SECTION",
    "EXPERIMENTAL",
}
JMC_IUPAC_STOP_HEADINGS = {
    "ASSOCIATED CONTENT",
    "AUTHOR INFORMATION",
    "AUTHOR CONTRIBUTIONS",
    "NOTES",
    "REFERENCES",
    "SUPPORTING INFORMATION",
}

# Global noise-section filtering for all journals
# References / Data Availability are treated as sections without compound structure or activity data
# and are removed before sending text to any LLM.
UNIVERSAL_NOISE_HEADINGS: set[str] = {
    "REFERENCES",
    "REFERENCE LIST",
    "REFERENCE",
    "BIBLIOGRAPHY",
    "LITERATURE CITED",
    "CITATIONS",
    "DATA AVAILABILITY",
    "DATA AVAILABILITY STATEMENT",
    "SUPPLEMENTARY REFERENCES",
}

# NCB (Nature Chemical Biology) section filtering rules
# Remove only the matching section without affecting subsequent content.
# For example, retain Additional Information / Extended Data Fig after removing References.
NCB_NOISE_HEADINGS: set[str] = {
    "METHODS",
    "REFERENCES",
    "DATA AVAILABILITY",
    "ACKNOWLEDGEMENTS",
    "ACKNOWLEDGMENTS",
    "AUTHOR CONTRIBUTIONS",
    "FUNDING",
    "COMPETING INTERESTS",
}
# Hard truncation excludes the matching heading and all subsequent content from the LLM.
# Experience suggests nature portfolio / Reporting Summary are followed only by metadata, not compound/activity data.
NCB_HARD_STOP_HEADINGS: set[str] = {
    "NATURE PORTFOLIO",
    "REPORTING SUMMARY",
}

IUPAC_SIGNAL_RE = re.compile(
    r"\b(IUPAC|1H\s*NMR|13C\s*NMR|HRMS|LCMS|m/z|calcd|calculated|compound\s+\d+|"
    r"synthes(?:is|ized)|characteri[sz]ation)\b",
    re.IGNORECASE,
)
ACTIVITY_SIGNAL_RE = re.compile(
    r"IC\s*50|EC\s*50|DC\s*50|Ki|Kd|Dmax|GI\s*50|inhibit|agonist|activity|poten(?:cy|t)|selectivity",
    re.IGNORECASE,
)
LONG_IUPAC_TOKEN_RE = re.compile(r"[A-Za-z0-9\[\]\(\)\-]{20,}")


# Resume checkpoint loading and signature helpers

def _parse_signature(parse_path: Path) -> str:
    """Detect input/configuration changes using parse_json content and the task signature."""
    try:
        stat = parse_path.stat()
        import hashlib, os
        return hashlib.sha256(parse_path.read_bytes() + os.environ.get("SCOUT_RUN_SIGNATURE", "").encode()).hexdigest()
    except OSError:
        return ""


def _load_checkpoint(
    path: Path,
    required_keys: list[str],
    parse_signature: str = "",
) -> dict[str, Any] | None:
    """Load a checkpoint and validate required keys and the parse signature.
Return None for missing, invalid, incomplete or signature-mismatched files."""
    if not path.exists() or not path.is_file():
        return None
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, UnicodeDecodeError, OSError):
        return None
    if not isinstance(payload, dict):
        return None
    if not all(key in payload for key in required_keys):
        return None
    if parse_signature:
        cached_sig = str(payload.get("_parse_signature", "") or "")
        if cached_sig != parse_signature:
            return None
    return payload


def _save_checkpoint(path: Path, payload: dict[str, Any], parse_signature: str) -> None:
    """Save a checkpoint with _parse_signature."""
    payload = dict(payload)
    payload["_parse_signature"] = parse_signature
    atomic_json(path, payload)


# Graceful interruption
_shutdown_requested = False


def _signal_handler(signum: int, frame: Any) -> None:
    """SIGINT/SIGTERM handler: shut down gracefully on the first interruption and force exit on the second."""
    global _shutdown_requested
    if _shutdown_requested:
        print("\n[ABORT] 第二次中断信号，强制退出。", file=sys.stderr)
        sys.exit(1)
    _shutdown_requested = True
    print(
        "\n[SIGNAL] 收到中断信号，将在当前阶段完成后优雅退出并保存已完成的中间结果..."
        "\n         再次按 Ctrl+C 可强制退出（不保存）。",
        file=sys.stderr,
    )


def _save_partial_and_exit(
    out_path: Path,
    final_payload: dict[str, Any],
    interrupted_at: str,
) -> None:
    """Save partial results as interruption JSON and exit."""
    partial = dict(final_payload)
    partial["interrupted"] = True
    partial["interrupted_at"] = interrupted_at
    partial["warnings"] = list(partial.get("warnings", [])) + [
        f"pipeline_interrupted_at_{interrupted_at}"
    ]
    exit_path = out_path.parent / f"{out_path.stem}_INTERRUPTED.json"
    try:
        exit_path.write_text(
            json.dumps(partial, ensure_ascii=False, indent=2), encoding="utf-8"
        )
        print(f"\n[INFO] 部分结果已保存到: {exit_path}", file=sys.stderr)
    except Exception as exc:
        print(f"\n[ERROR] 保存部分结果失败: {exc}", file=sys.stderr)
    sys.exit(0)


_stage_pool: "ThreadPoolExecutor | None" = None


def _get_stage_pool() -> "ThreadPoolExecutor":
    """Lazily acquire a shared structure/activity thread pool, one per subprocess in batch mode."""
    global _stage_pool
    if _stage_pool is None:
        _stage_pool = ThreadPoolExecutor(max_workers=2, thread_name_prefix="stage")
    return _stage_pool


def _run_activity_extraction(
    llm_client: Any,
    activity_agent: Any,
    activity_blocks: list[Any],
    classify_payload: dict[str, Any],
    run_dir: Path,
    parse_path: Path,
) -> tuple[dict[str, Any], list[dict[str, Any]], float]:
    """Extract activities in a separate thread alongside structure resolution."""
    try:
        extract_start = time.perf_counter()
        if llm_client is not None:
            llm_client.set_log_context(
                {
                    "script": "run_full_from_parse",
                    "stage": "extract_activity",
                    "parse_input": str(parse_path),
                }
            )
        activity_payload = activity_agent.run(
            blocks=activity_blocks,
            article_type=str(classify_payload.get("article_type", "unknown") or "unknown"),
            journal_family=str(classify_payload.get("journal_family", "generic") or "generic"),
            route_decision=classify_payload.get("route_decision", {}),
            run_dir=run_dir,
        )
        elapsed_ms = round((time.perf_counter() - extract_start) * 1000.0, 3)
        activities_raw = [a.model_dump(mode="json") for a in activity_payload.get("activities", [])]
        return activity_payload, activities_raw, elapsed_ms
    except Exception as exc:
        return (
            {
                "activities": [],
                "warnings": [f"activity_extraction_failed: {exc}"],
                "diagnostics": {"error": str(exc)},
            },
            [],
            0.0,
        )


def generate_run_id() -> str:
    ts = datetime.now().strftime("%Y%m%d_%H%M%S")
    suffix = random.randint(0, 999)
    return f"{ts}_{suffix:03d}"


# Export ablation checkpoints.

def _export_ablation_checkpoint_full(
    compounds: list[Any],
    checkpoint_name: str,
    output_dir: Path,
    *,
    extra_fields: list[str] | None = None,
) -> Path:
    """Export ablation snapshots from CompoundRecord or dictionary lists."""
    cp_dir = output_dir / "ablation_checkpoints"
    cp_dir.mkdir(parents=True, exist_ok=True)

    compounds_out: list[dict[str, Any]] = []
    for c in compounds:
        cdict = c.model_dump(mode="json") if hasattr(c, "model_dump") else (c if isinstance(c, dict) else {})
        entry: dict[str, Any] = {
            "compound_id": str(cdict.get("compound_id", "") or ""),
            "compound_name": str(cdict.get("compound_name", "") or ""),
            "smiles": str(cdict.get("smiles", "") or ""),
        }
        for ef in (extra_fields or []):
            val = cdict.get(ef)
            if val is not None and val != "":
                entry[ef] = val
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


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run full pipeline from parse artifact JSON (no preprocess step)")
    parser.add_argument("parse_json", help="Path to 02_parse_layout_output.json")
    parser.add_argument("--output", default="", help="Output path for final result JSON")
    parser.add_argument("--csv-file", action="append", default=None, help="Explicit structure CSV files; repeat for normalized spreadsheet sheets")
    parser.add_argument(
        "--backend",
        default="",
        choices=["", "paddleocr_vl", "mineru"],
        help="Override parser backend if parse artifact does not contain one",
    )
    parser.add_argument(
        "--run-dir",
        default="",
        help="Optional run dir for OCR image lookup (defaults to parse_json parent.parent)",
    )
    parser.add_argument(
        "--structure-mode",
        default="staged_then_verify",
        choices=["staged_then_verify", "verify_only"],
        help="Structure route mode. staged_then_verify runs IUPAC->staged and falls back to verify; verify_only keeps legacy verify route",
    )
    parser.add_argument(
        "--structure-max-sections",
        type=int,
        default=24,
        help="Max sections sent to IUPAC LLM extractor",
    )
    parser.add_argument(
        "--structure-max-chars",
        type=int,
        default=5000,
        help="Max chars per IUPAC section",
    )
    parser.add_argument(
        "--structure-llm-concurrency",
        type=int,
        default=5,
        help="Concurrent LLM calls for IUPAC section extraction",
    )
    parser.add_argument(
        "--opsin-jar-path",
        default="opsin-cli-2.9.0-jar-with-dependencies.jar",
        help="Path to OPSIN jar used by staged structure resolution",
    )
    parser.add_argument("--java-path", default="", help="Optional java executable path for OPSIN")
    parser.add_argument(
        "--disable-structure-ocr",
        action="store_true",
        help="Disable OCR fallback in staged structure resolution",
    )
    parser.add_argument(
        "--disable-structure-llm",
        action="store_true",
        help="Disable final LLM arbitration in staged structure resolution",
    )
    parser.add_argument(
        "--si-blocks",
        default="",
        help="Path to SI pymupdf text blocks JSON (unified SI+main IUPAC extraction)",
    )
    parser.add_argument(
        "--si-iupac-json",
        action="append",
        default=[],
        help="Path to SI IUPAC records JSON (already extracted), merged into main before unified OPSIN (scheme A)",
    )
    parser.add_argument(
        "--si-wait-timeout",
        type=float,
        default=0.0,
        help="Timeout (seconds) to wait for SI IUPAC json files at merge point before OPSIN (0=skip wait, avoids deadlock with max_workers=1)",
    )
    parser.add_argument(
        "--skip-activity-context",
        action="store_true",
        help="Skip evidence sentence (context/original_sentence) to save token and reduce latency",
    )
    parser.add_argument(
        "--skip-pubchem",
        action="store_true",
        help="Skip PubChem HTTP queries; use OPSIN directly for IUPAC->SMILES conversion",
    )
    parser.add_argument(
        "--ablation-mode",
        action="store_true",
        help="Enable ablation checkpoint export (CP-A through CP-E) for module contribution analysis",
    )
    parser.add_argument(
        "--table-boost",
        dest="table_boost",
        action="store_true",
        default=True,
        help="启用表格强化：在活性提取 prompt 末尾追加所有表格的结构化摘要，提高表格数据提取完整性（默认开启）",
    )
    parser.add_argument(
        "--no-table-boost",
        dest="table_boost",
        action="store_false",
        help="禁用表格强化",
    )
    return parser.parse_args()


def load_json(path: Path) -> dict[str, Any]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError(f"JSON root must be object: {path}")
    return payload


def build_page_index(blocks: list[DocumentBlock], max_excerpt_chars: int) -> dict[str, Any]:
    pages: dict[int, dict[str, Any]] = {}
    max_excerpt_chars = max(int(max_excerpt_chars or 0), 200)

    for block in blocks:
        page = int(block.page_index or 0)
        if page <= 0:
            continue
        entry = pages.setdefault(
            page,
            {
                "page": page,
                "block_count": 0,
                "table_blocks": 0,
                "heading_samples": [],
                "signals": {"activity": False, "iupac": False, "mz": False, "table": False},
                "text_parts": [],
            },
        )

        entry["block_count"] += 1
        block_type = str(block.block_type or "").strip().lower()
        text = str(block.text or "").strip()
        if block_type == "table" or "<table" in text.lower():
            entry["table_blocks"] += 1
            entry["signals"]["table"] = True

        if block_type in {"title", "heading", "section_header"} and text:
            if len(entry["heading_samples"]) < 5:
                entry["heading_samples"].append(text[:160])

        if text:
            if IUPAC_SIGNAL_RE.search(text) or LONG_IUPAC_TOKEN_RE.search(text):
                entry["signals"]["iupac"] = True
            if ACTIVITY_SIGNAL_RE.search(text):
                entry["signals"]["activity"] = True
            if "m/z" in text.lower() or "calcd" in text.lower():
                entry["signals"]["mz"] = True
            if len("".join(entry["text_parts"])) < max_excerpt_chars:
                entry["text_parts"].append(text[: max_excerpt_chars // 4])

    pages_out: list[dict[str, Any]] = []
    for page in sorted(pages.keys()):
        entry = pages[page]
        excerpt = "\n".join(entry.get("text_parts", []))
        pages_out.append(
            {
                "page": page,
                "block_count": entry.get("block_count", 0),
                "table_blocks": entry.get("table_blocks", 0),
                "heading_samples": entry.get("heading_samples", []),
                "signals": entry.get("signals", {}),
                "text_excerpt": excerpt[:max_excerpt_chars],
            }
        )

    total_pages = max(pages.keys()) if pages else 0
    return {
        "total_pages": total_pages,
        "page_count": len(pages_out),
        "pages": pages_out,
    }


def filter_blocks_by_pages(blocks: list[DocumentBlock], pages: set[int]) -> list[DocumentBlock]:
    if not pages:
        return list(blocks)
    return [block for block in blocks if int(block.page_index or 0) in pages]


def build_block_sample(blocks: list[DocumentBlock], max_text_chars: int = 400) -> list[dict[str, Any]]:
    samples: list[dict[str, Any]] = []
    for block in blocks:
        samples.append(
            {
                "block_id": block.block_id,
                "page_index": int(block.page_index or 0),
                "block_type": str(block.block_type or ""),
                "text_excerpt": str(block.text or "")[:max_text_chars],
            }
        )
    return samples


def dedupe_blocks(blocks: list[DocumentBlock]) -> list[DocumentBlock]:
    seen: set[str] = set()
    out: list[DocumentBlock] = []
    for block in blocks:
        key = block.block_id or f"{block.page_index}:{block.block_type}:{hash(block.text)}"
        if key in seen:
            continue
        seen.add(key)
        out.append(block)
    return out


def load_blocks(payload: dict[str, Any]) -> list[DocumentBlock]:
    blocks = payload.get("layout_blocks")
    if not isinstance(blocks, list) or not blocks:
        artifact = payload.get("parse_artifact")
        if isinstance(artifact, dict):
            blocks = artifact.get("layout_blocks")

    if not isinstance(blocks, list) or not blocks:
        parsed_doc = payload.get("parsed_document", {})
        if isinstance(parsed_doc, dict):
            blocks = parsed_doc.get("blocks")

    if not isinstance(blocks, list) or not blocks:
        raise ValueError(
            "A non-empty block list is required in one of: "
            "layout_blocks, parse_artifact.layout_blocks, parsed_document.blocks"
        )

    return [DocumentBlock.model_validate(item) for item in blocks if isinstance(item, dict)]


def infer_backend(payload: dict[str, Any], backend_arg: str) -> str:
    if backend_arg:
        return backend_arg

    artifact = payload.get("parse_artifact", {})
    if isinstance(artifact, dict):
        backend = str(artifact.get("backend", "") or "").strip()
        if backend:
            return backend

    parsed_doc = payload.get("parsed_document", {})
    if isinstance(parsed_doc, dict):
        backend = str(parsed_doc.get("parser_backend", "") or "").strip()
        if backend:
            return backend

    return "unknown"


def extract_name_id_bindings(
    iupac_records: list[dict[str, Any]],
) -> dict[str, str]:
    """Build compound_name -> compound_id from IUPAC records.
Require both values to be valid; prefer more complete IUPAC/formula/mz records; and retain the highest-scoring name when a compound ID has multiple names."""
    if not iupac_records:
        return {}

    def _valid(v: Any) -> bool:
        s = str(v or "").strip().upper()
        return s not in {"", "NA", "N/A", "NONE", "NULL", "UNASSIGNED"}

    _NAME_NOISE_RE = re.compile(
        r"\b(?:yl|one|ane|ene|ine|acid|amide|ester|ether|amino|hydroxy|chloro|bromo|fluoro|iodo|"
        r"methyl|ethyl|propyl|butyl|phenyl|benzyl|pyrid|imidazol|pyrrol|piperazin|"
        r"dioxo|oxo|thiazol|indol|quinol|isoquinol)\b",
        re.IGNORECASE,
    )

    def _is_likely_iupac(name: str) -> bool:
        """Check whether a name resembles an IUPAC fragment rather than a code name."""
        return bool(_NAME_NOISE_RE.search(name)) and len(name) > 20

    # Collect candidate binding pairs.
    candidates: list[dict[str, Any]] = []
    for rec in iupac_records:
        cid = str(rec.get("compound_id", "") or "").strip()
        cname = str(rec.get("compound_name", "") or "").strip()
        if not _valid(cid) or not _valid(cname):
            continue
        if _is_likely_iupac(cname):
            continue

        score = 0
        if _valid(rec.get("iupac_name")):
            score += 2
        # if _valid(rec.get("formula")):
        #     score += 1
        # # if rec.get("mz") is not None and str(rec.get("mz", "")).strip():
        # #     score += 1
        # # if _valid(rec.get("mz_name")):
        # #     score += 1
        # # if _valid(rec.get("adduct")):
        # #     score += 1

        candidates.append({
            "compound_id": cid,
            "compound_name": cname,
            "score": score,
        })

    if not candidates:
        return {}

    # Pass 1: name -> (cid, score); retain the higher score on conflict.
    # Preserve key case: chemical labels 12a and 12A identify different compounds;
    # uppercasing would merge distinct compounds incorrectly.
    name_map: dict[str, tuple[str, int]] = {}
    for cand in candidates:
        key = cand["compound_name"]
        if key not in name_map or cand["score"] > name_map[key][1]:
            name_map[key] = (cand["compound_id"], cand["score"])

    # Pass 2: collect cid -> [name_keys].
    id_to_names: dict[str, list[str]] = {}
    for name_key, (cid, score) in name_map.items():
        id_to_names.setdefault(cid, []).append(name_key)

    # Pass 3: when a cid has multiple names, keep the highest-scoring name.
    binding_map: dict[str, str] = {}
    for cid, name_keys in id_to_names.items():
        best_name = max(name_keys, key=lambda n: name_map[n][1])
        binding_map[best_name] = cid

    return binding_map


def merge_records(
    compounds_raw: list[dict[str, Any]],
    activities_raw: list[dict[str, Any]],
    name_bindings: dict[str, str] | None = None,
) -> list[CompoundRecord]:
    compound_index: dict[str, CompoundRecord] = {}
    name_bindings = name_bindings or {}

    for item in compounds_raw:
        c = CompoundRecord.model_validate(item)
        compound_index[c.compound_id] = c

    for item in activities_raw:
        act = ActivityRecord.model_validate(item)
        cid = act.compound_id.strip() if act.compound_id else ""
        if not cid and act.compound_name:
            # 1. Prefer compound_name <-> compound_id bindings from IUPAC extraction.
            # Keep case-sensitive lookup: 12a and 12A are distinct compounds; do not uppercase.
            bound_cid = name_bindings.get(act.compound_name.strip())
            if bound_cid:
                cid = bound_cid
            else:
                # 2. Fall back to compound_name as compound_id.
                cid = act.compound_name.strip()
        if not cid:
            cid = "UNASSIGNED"
        if cid not in compound_index:
            compound_index[cid] = CompoundRecord(compound_id=cid)
        compound_index[cid].activities.append(act)

    return list(compound_index.values())


def _llm_smart_rematch(
    merged: list[CompoundRecord],
    llm_client: QwenLLMClient,
) -> tuple[list[CompoundRecord], dict[str, Any]]:
    """Use an LLM to rebind activities that failed matching because of PDF font encoding.
Find orphan compounds with activity but no SMILES and unclaimed compounds with SMILES but no activity. Ask the LLM to identify confident encoding-artifact corrections between their IDs and apply those mappings. Do not force uncertain matches.
Return (rematched_merged, diagnostics)."""
    # Step 1: collect IDs from both sides.
    orphan_map: dict[str, CompoundRecord] = {}  # compound_id -> records with activity but no SMILES
    unclaimed_map: dict[str, CompoundRecord] = {}  # compound_id -> records with SMILES but no activity

    for comp in merged:
        has_smiles = bool((comp.smiles or "").strip())
        has_activity = bool(comp.activities)

        if has_activity and not has_smiles:
            orphan_map[comp.compound_id] = comp
        elif has_smiles and not has_activity:
            unclaimed_map[comp.compound_id] = comp

    if not orphan_map or not unclaimed_map:
        return merged, {
            "stage": "llm_smart_rematch",
            "orphan_count": len(orphan_map),
            "unclaimed_count": len(unclaimed_map),
            "rematched": 0,
            "action": "skipped_no_candidates",
        }

    # Step 2: build the LLM prompt.
    orphan_ids = sorted(orphan_map.keys())
    unclaimed_ids = sorted(unclaimed_map.keys())

    # Include orphan compound_name values to support LLM reasoning.
    orphan_hints: list[dict[str, str]] = []
    for cid in orphan_ids:
        comp = orphan_map[cid]
        names = list({a.compound_name.strip() for a in comp.activities if a.compound_name.strip()})
        orphan_hints.append({
            "orphan_id": cid,
            "activity_compound_names": names[:5],  # At most five aliases
        })

    prompt = f"""You are a medicinal chemistry data alignment assistant.

Below are two lists of compound identifiers extracted from the SAME paper:
- ACTIVITY list: compounds with biological activity data but NO chemical structure (SMILES)
- STRUCTURE list: compounds with chemical structures (SMILES) but NO matched activity data

These lists SHOULD overlap, but PDF font encoding artifacts may have corrupted some IDs.
Common artifacts: hyphen "-" encoded as "e" (e.g., "(4-15)" became "(4e15)").

ACTIVITY compound IDs (need structure/SMILES match):
{json.dumps(orphan_ids, indent=2)}

Additional context for ACTIVITY entries (compound_name hints from activity text):
{json.dumps(orphan_hints, indent=2)}

STRUCTURE compound IDs (have SMILES available, unmatched):
{json.dumps(unclaimed_ids, indent=2)}

CRITICAL RULES:
1. ONLY match pairs where you are CONFIDENT the IDs refer to the same compound.
2. Look for patterns: if ACTIVITY has "4-15, 4-14, 4-13" and STRUCTURE has "4e15, 4e14, 4-13", 
   then "4e15"→"4-15" and "4e14"→"4-14" are encoding artifacts (hyphen misrecognized as "e").
3. If you are uncertain about any pair, do NOT match it. Leave it unmatched.
4. It is NORMAL for STRUCTURE to have more entries than ACTIVITY (some compounds have structure but no activity data in the paper).
5. It is NORMAL for ACTIVITY to have entries that don't match any structure (e.g., reference compounds).
6. Only match when the correction pattern is clearly an encoding artifact (hyphen→e, etc.).
   Do NOT match just because IDs "look similar" by chance.

Return strict JSON only:
{{
  "matches": [
    {{"structure_id": "4e15", "activity_id": "4-15", "reason": "encoding artifact: hyphen → e"}},
    {{"structure_id": "4e14", "activity_id": "4-14", "reason": "encoding artifact: hyphen → e"}}
  ],
  "unmatched_activity": ["7", "ref-A"],
  "unmatched_structure": ["4e16"],
  "notes": "Brief explanation of matching strategy"
}}"""

    # Step 3: call the LLM.
    try:
        response = llm_client.ask_json(
            prompt=prompt,
            model=llm_client.settings.llm_model_strong,
            temperature=0,
            log_context={"stage": "llm_smart_rematch"},
        )
    except Exception as exc:
        return merged, {
            "stage": "llm_smart_rematch",
            "orphan_count": len(orphan_map),
            "unclaimed_count": len(unclaimed_map),
            "rematched": 0,
            "error": str(exc),
        }

    if not isinstance(response, dict):
        return merged, {
            "stage": "llm_smart_rematch",
            "orphan_count": len(orphan_map),
            "unclaimed_count": len(unclaimed_map),
            "rematched": 0,
            "action": "llm_response_invalid",
        }

    matches = response.get("matches", [])
    if not isinstance(matches, list) or not matches:
        return merged, {
            "stage": "llm_smart_rematch",
            "orphan_count": len(orphan_map),
            "unclaimed_count": len(unclaimed_map),
            "rematched": 0,
            "action": "no_matches_found",
            "notes": response.get("notes", ""),
        }

    # Step 4: apply rebinding.
    rematched_count = 0
    orphan_ids_to_clear: set[str] = set()

    for match in matches:
        if not isinstance(match, dict):
            continue
        struct_id = str(match.get("structure_id", "") or "").strip()
        act_id = str(match.get("activity_id", "") or "").strip()
        if not struct_id or not act_id:
            continue
        if act_id not in orphan_map or struct_id not in unclaimed_map:
            continue

        # Transfer activity from the orphan to the target structure.
        orphan_comp = orphan_map[act_id]
        target_comp = unclaimed_map[struct_id]

        target_comp.activities.extend(list(orphan_comp.activities))
        orphan_ids_to_clear.add(act_id)
        rematched_count += 1

    # Clear the transferred orphan activity.
    for comp in merged:
        if comp.compound_id in orphan_ids_to_clear:
            comp.activities = []

    diagnostics: dict[str, Any] = {
        "stage": "llm_smart_rematch",
        "orphan_count": len(orphan_map),
        "unclaimed_count": len(unclaimed_map),
        "rematched": rematched_count,
        "unmatched_activity": list(response.get("unmatched_activity", [])),
        "unmatched_structure": list(response.get("unmatched_structure", [])),
        "notes": str(response.get("notes", "") or ""),
    }

    return merged, diagnostics


def quality_warnings(compounds: list[dict[str, Any]], skip_evidence: bool = False) -> list[str]:
    warnings: list[str] = []
    if not compounds:
        warnings.append("No compounds in final payload")

    for c in compounds:
        smiles = str(c.get("smiles", "") or "").strip()
        activities = c.get("activities", []) if isinstance(c.get("activities", []), list) else []
        if not smiles:
            warnings.append(f"Missing SMILES for compound: {c.get('compound_id', 'unknown')}")
        if smiles and not activities:
            warnings.append(f"No activities for compound: {c.get('compound_id', 'unknown')}")
        if not skip_evidence:
            for a in activities:
                if not a.get("original_sentence") and not a.get("context"):
                    warnings.append(f"Missing evidence sentence for activity in compound {c.get('compound_id', 'unknown')}")

    return _dedupe(warnings)


def should_skip_extraction(
    scope: dict[str, Any],
    threshold: float = 0.3,
) -> bool:
    """Decide whether to skip extraction from page_scope confidence.
For an iupac_scope/activity_scope dictionary, explicit expanded_pages enable extraction. Without pages, a valid confidence below threshold skips extraction. Missing, unparsable or None confidence also skips conservatively rather than sending every page when no IUPAC scope is known."""
    has_pages = bool(scope.get("expanded_pages") or scope.get("page_count"))
    if has_pages:
        return False

    # Handle None, missing and unparsable values explicitly to avoid the ambiguity of 0 or -1.
    confidence_raw = scope.get("confidence")
    if confidence_raw is None:
        # A missing confidence means the LLM made no judgment; conservatively skip.
        return True
    try:
        confidence = float(confidence_raw)
    except (TypeError, ValueError):
        # Conservatively skip values that cannot be parsed as numbers.
        return True
    return confidence < threshold


def _to_float_or_none(value: Any) -> float | None:
    try:
        if value is None:
            return None
        return float(value)
    except Exception:
        return None


def _is_missing_text(value: Any) -> bool:
    text = str(value or "").strip().upper()
    return text in {"", "NA", "N/A", "NONE", "NULL"}


def _is_missing_mz(value: Any) -> bool:
    mz_val = _to_float_or_none(value)
    return mz_val is None or mz_val <= 0.0


def _field_missing(record: dict[str, Any], field: str) -> bool:
    if field == "mz":
        return _is_missing_mz(record.get("mz"))
    return _is_missing_text(record.get(field))


def _iupac_present(record: dict[str, Any]) -> bool:
    return not _is_missing_text(record.get("iupac_name"))


def _completeness_score(record: dict[str, Any]) -> int:
    fields = ("formula", "mz_name", "mz", "adduct")
    return sum(0 if _field_missing(record, f) else 1 for f in fields)


def _rank_record(record: dict[str, Any], prefer_iupac: bool) -> tuple[int, int, int, int]:
    return (
        1 if (prefer_iupac and _iupac_present(record)) else 0,
        _completeness_score(record),
        0 if _is_missing_text(record.get("compound_id")) else 1,
        0 if _is_missing_text(record.get("compound_name")) else 1,
    )


def _pick_best_record(records: list[dict[str, Any]], prefer_iupac: bool) -> dict[str, Any]:
    best = records[0]
    best_rank = _rank_record(best, prefer_iupac=prefer_iupac)
    for rec in records[1:]:
        rank = _rank_record(rec, prefer_iupac=prefer_iupac)
        if rank > best_rank:
            best = rec
            best_rank = rank
    return dict(best)


def _merge_missing_fields(master: dict[str, Any], donors: list[dict[str, Any]]) -> tuple[dict[str, Any], int]:
    filled = 0
    fields = ("compound_id", "compound_name", "iupac_name", "formula", "mz_name", "mz", "adduct")

    for donor in donors:
        for field in fields:
            if _field_missing(master, field) and not _field_missing(donor, field):
                master[field] = donor.get(field)
                filled += 1

        master_page = _to_float_or_none(master.get("page_index"))
        donor_page = _to_float_or_none(donor.get("page_index"))
        if master_page is None and donor_page is not None:
            master["page_index"] = int(donor_page)

    return master, filled


def consolidate_iupac_records(iupac_result: dict[str, Any]) -> tuple[dict[str, Any], dict[str, int]]:
    records = iupac_result.get("records", [])
    if not isinstance(records, list):
        records = []

    grouped: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    unique_counter = 0
    for rec in records:
        if not isinstance(rec, dict):
            continue

        compound_name = str(rec.get("compound_name", "") or "").strip()
        iupac_name = str(rec.get("iupac_name", "") or "").strip()

        if compound_name and not _is_missing_text(compound_name):
            key = ("compound_name", compound_name.upper())
        elif iupac_name and not _is_missing_text(iupac_name):
            key = ("iupac_name", iupac_name.lower())
        else:
            key = ("unique", f"row_{unique_counter}")
            unique_counter += 1

        grouped[key].append(dict(rec))

    merged_records: list[dict[str, Any]] = []
    groups_merged = 0
    fields_filled = 0

    for key, group in grouped.items():
        if not group:
            continue

        prefer_iupac = key[0] == "compound_name"
        master = _pick_best_record(group, prefer_iupac=prefer_iupac)
        master, filled = _merge_missing_fields(master, group)
        fields_filled += filled

        # Aggregate iupac_source: both when a group contains main and si, otherwise the unique source.
        sources = {str(r.get("iupac_source", "") or "").strip() for r in group if str(r.get("iupac_source", "") or "").strip()}
        if "main" in sources and "si" in sources:
            master["iupac_source"] = "both"
        elif sources:
            master["iupac_source"] = sorted(sources)[0]

        if len(group) > 1:
            groups_merged += 1
        merged_records.append(master)

    out = dict(iupac_result)
    out["records"] = merged_records
    stats = {
        "before_records": len(records),
        "after_records": len(merged_records),
        "groups_merged": groups_merged,
        "fields_filled": fields_filled,
    }
    return out, stats


def run_iupac_extraction_from_parse(
    *,
    pdf_path: Path | None,
    pymupdf_output_dir: Path | None,
    blocks: list[DocumentBlock],
    llm_client: QwenLLMClient,
    prompt_loader: PromptLoader,
    output_path: Path,
    max_sections: int,
    max_chars: int,
    llm_concurrency: int,
    page_filter: set[int] | None = None,
    settings: Settings | None = None,
) -> dict[str, Any]:
    agent = IUPACExtractorAgent(llm_client=llm_client, prompt_loader=prompt_loader)
    settings = settings or Settings()

    iupac_blocks = list(blocks)
    pdf_diag: dict[str, Any] = {"source": "parse_blocks", "page_count": 0, "extracted_pages": 0, "empty_pages": 0}
    if pdf_path is not None and pdf_path.exists():
        try:
            pymupdf_blocks, pdf_diag = extract_pdf_text_blocks(pdf_path, output_dir=pymupdf_output_dir, settings=settings)
            pymupdf_pages = {int(block.page_index or 0) for block in pymupdf_blocks if int(block.page_index or 0) > 0}
            fallback_blocks = [block for block in blocks if int(block.page_index or 0) not in pymupdf_pages]
            iupac_blocks = pymupdf_blocks + fallback_blocks
            pdf_diag["fallback_source"] = "ocr_parse_blocks"
            pdf_diag["fallback_block_count"] = len(fallback_blocks)
        except Exception as exc:
            pdf_diag = {"source": "parse_blocks_fallback", "error": str(exc)}
            iupac_blocks = blocks

    if page_filter:
        before = len(iupac_blocks)
        iupac_blocks = [b for b in iupac_blocks if int(b.page_index or 0) in page_filter]
        pdf_diag["page_filter_applied"] = True
        pdf_diag["blocks_before_filter"] = before
        pdf_diag["blocks_after_filter"] = len(iupac_blocks)

    result = agent.run(
        blocks=iupac_blocks,
        max_sections=max(max_sections, 1),
        max_section_chars=max(max_chars, 8000),
        llm_concurrency=max(int(llm_concurrency or 1), 1),
    )
    result["pdf_text_diagnostics"] = pdf_diag
    output_path.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    return result


def _resolve_source_pdf_path(source_pdf: str, parse_path: Path, source_run_dir: Path) -> Path | None:
    candidate_text = str(source_pdf or "").strip()
    if not candidate_text:
        return None

    candidate = Path(candidate_text)
    if candidate.is_absolute():
        return candidate

    for base_dir in (parse_path.parent, source_run_dir, Path.cwd()):
        resolved = (base_dir / candidate).resolve()
        if resolved.exists():
            return resolved

    return (parse_path.parent / candidate).resolve()


def run_staged_structure_resolution(
    *,
    input_json: Path,
    parse_layout_json: Path,
    output_dir: Path,
    run_root: Path,
    opsin_jar_path: str,
    java_path: str,
    disable_ocr: bool,
    disable_llm: bool,
    quiet_progress: bool = False,
    skip_pubchem: bool = False,
    llm_log_path: str = "",
    ablation_mode: bool = False,
) -> tuple[dict[str, Any], Path, Path]:
    final_output = output_dir / "final_structure_resolution_from_parse.json"
    review_output = output_dir / "human_review_queue_from_parse.json"

    cmd = [
        sys.executable, "-m", "medchem_scout.pipelines.staged_structure",
        "--input-json",
        str(input_json),
        "--parse-layout",
        str(parse_layout_json),
        "--output-dir",
        str(output_dir),
        "--run-root",
        str(run_root),
        "--opsin-jar-path",
        opsin_jar_path,
        "--final-output",
        str(final_output),
        "--review-output",
        str(review_output),
    ]
    if java_path:
        cmd.extend(["--java-path", java_path])
    if disable_ocr:
        cmd.append("--disable-ocr")
    if disable_llm:
        cmd.append("--disable-llm")
    if quiet_progress:
        cmd.append("--quiet-progress")
    if skip_pubchem:
        cmd.append("--skip-pubchem")
    if llm_log_path:
        cmd.extend(["--llm-log", llm_log_path])
    if ablation_mode:
        cmd.append("--ablation-mode")

    from medchem_scout.config.settings import settings as _settings

    try:
        proc = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            cwd=str(PROJECT_ROOT),
            timeout=_settings.subprocess_timeout_seconds,
        )
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(
            f"staged structure resolution timed out after "
            f"{_settings.subprocess_timeout_seconds}s\n"
            f"CMD: {' '.join(cmd)}\n"
            f"Partial stdout:\n{(exc.stdout or '')[-2000:]}\n"
            f"Partial stderr:\n{(exc.stderr or '')[-2000:]}"
        ) from exc
    if proc.returncode != 0:
        raise RuntimeError(
            f"staged structure resolution failed (exit {proc.returncode})\n"
            f"STDERR:\n{proc.stderr.strip()}\n"
            f"STDOUT:\n{proc.stdout.strip()[-2000:]}"
        )
    if not final_output.exists():
        raise RuntimeError(f"staged output not found: {final_output}")

    staged_payload = load_json(final_output)
    return staged_payload, final_output, review_output


def _normalize_heading_text(text: str) -> str:
    line = (text or "").splitlines()[0].strip()
    if not line:
        return ""

    line = re.sub(r"^\s*text\s+", "", line, flags=re.IGNORECASE)
    line = re.sub(r"\s+", " ", line).strip()
    line = re.sub(r"\s+\d+\s*$", "", line).strip()
    return line.upper()


def _is_heading_block(block: DocumentBlock) -> bool:
    block_type = (block.block_type or "").strip().lower()
    if block_type in {"title", "heading", "section_header"}:
        return True
    # Text fallback: short ALL CAPS text under 120 characters, without punctuation, journal DOI or similar metadata.
    text = (block.text or "").strip()
    if len(text) < 120 and text.isupper() and not re.search(r"[，。；：“”‘’（）\.\d]{3,}", text):
        return True
    return False


def route_iupac_blocks(
    *,
    blocks: list[DocumentBlock],
    journal_family: str,
) -> tuple[list[DocumentBlock], dict[str, Any], list[str]]:
    # NCB route: filter noise sections such as Methods/References/Funding, then truncate after nature portfolio.
    if journal_family == "ncb":
        filtered = filter_ncb_sections(blocks)
        return filtered, {
            "route": "ncb_section_filter",
            "journal_family": "ncb",
            "input_block_count": len(blocks),
            "output_block_count": len(filtered),
        }, []
    if journal_family != "jmc":
        return blocks, {
            "route": "default",
            "journal_family": journal_family,
            "input_block_count": len(blocks),
            "output_block_count": len(blocks),
            "experimental_start_found": False,
            "stop_heading_found": "",
            "start_page": 0,
            "stop_page": 0,
        }, []

    # Keep parse output order to preserve within-page reading sequence.
    ordered = list(blocks)
    warnings: list[str] = []
    start_idx: int | None = None
    start_page = 0
    stop_heading = ""
    stop_page = 0

    for idx, block in enumerate(ordered):
        if not _is_heading_block(block):
            continue
        heading = _normalize_heading_text(block.text or "")
        if heading in JMC_IUPAC_START_HEADINGS:
            start_idx = idx
            start_page = int(block.page_index or 0)
            break

    if start_idx is None:
        warnings.append("jmc_iupac_route_fallback: experimental_section_not_found")
        return ordered, {
            "route": "jmc_experimental_then_tail",
            "journal_family": journal_family,
            "input_block_count": len(ordered),
            "output_block_count": len(ordered),
            "experimental_start_found": False,
            "stop_heading_found": "",
            "start_page": 0,
            "stop_page": 0,
        }, warnings

    routed: list[DocumentBlock] = []
    for block in ordered[start_idx:]:
        if _is_heading_block(block):
            heading = _normalize_heading_text(block.text or "")
            if heading in JMC_IUPAC_STOP_HEADINGS:
                stop_heading = heading
                stop_page = int(block.page_index or 0)
                break
        routed.append(block)

    if not routed:
        warnings.append("jmc_iupac_route_fallback: routed_blocks_empty")
        routed = ordered

    return routed, {
        "route": "jmc_experimental_then_tail",
        "journal_family": journal_family,
        "input_block_count": len(ordered),
        "output_block_count": len(routed),
        "experimental_start_found": True,
        "stop_heading_found": stop_heading,
        "start_page": start_page,
        "stop_page": stop_page,
    }, warnings


def _group_blocks_by_headings(
    blocks: list[DocumentBlock],
) -> list[dict[str, Any]]:
    """Group blocks into ordered sections at heading boundaries.
Return objects containing heading, blocks, is_noise and is_hard_stop. The first object contains pre-heading blocks with an empty heading; subsequent objects start at their heading block."""
    sections: list[dict[str, Any]] = []
    current_heading = ""
    current_blocks: list[DocumentBlock] = []

    for block in blocks:
        if _is_heading_block(block):
            h = _normalize_heading_text(block.text or "")
            if h:
                # Save the previous section when a new heading is found.
                if current_blocks:
                    sections.append({"heading": current_heading, "blocks": current_blocks})
                current_heading = h
                current_blocks = [block]
                continue
        current_blocks.append(block)

    if current_blocks:
        sections.append({"heading": current_heading, "blocks": current_blocks})

    return sections


def filter_ncb_sections(
    blocks: list[DocumentBlock],
) -> list[DocumentBlock]:
    """NCB section filtering and hard truncation.
Remove sections whose headings match NCB_NOISE_HEADINGS while preserving later sections, including Additional Information / Extended Data Fig. Drop the matching section and everything after NCB_HARD_STOP_HEADINGS; nature portfolio / Reporting Summary are treated as metadata-only boundaries. Preserve all other sections unchanged."""
    if not blocks:
        return blocks

    sections = _group_blocks_by_headings(blocks)
    filtered: list[DocumentBlock] = []
    hard_stop_hit = False

    for sec in sections:
        if hard_stop_hit:
            break
        h = sec["heading"]

        # Hard-stop check: skip this section and everything after it.
        if h in NCB_HARD_STOP_HEADINGS:
            hard_stop_hit = True
            continue

        # Noise-section check: skip this section only.
        if h in NCB_NOISE_HEADINGS:
            continue

        filtered.extend(sec["blocks"])

    return filtered


def crop_ncb_blocks(
    blocks: list[DocumentBlock],
) -> list[DocumentBlock]:
    """Thin NCB-specific wrapper around filter_ncb_sections for classification, page-scope and activity stages."""
    return filter_ncb_sections(blocks)


def filter_universal_noise(
    blocks: list[DocumentBlock],
) -> list[DocumentBlock]:
    """Remove References / Data Availability sections for all journals, treating them as non-data sections without affecting subsequent content."""
    if not blocks:
        return blocks
    sections = _group_blocks_by_headings(blocks)
    filtered: list[DocumentBlock] = []
    for sec in sections:
        if sec["heading"] in UNIVERSAL_NOISE_HEADINGS:
            continue
        filtered.extend(sec["blocks"])
    return filtered


def _make_compound_id(compound_id: str, compound_name: str) -> str:
    cid = compound_id.strip()
    if cid and cid.upper() != "NA":
        return cid
    cname = compound_name.strip()
    if cname:
        return cname
    return "UNASSIGNED"


def _build_compound_page_map(
    raw_iupac_records: list[dict[str, Any]],
) -> dict[str, list[int]]:
    """Build compound_id -> source pages from raw pre-consolidation IUPAC records.
This lets SmilesBackfillAgent revisit precise source pages rather than searching blindly."""
    page_map: dict[str, set[int]] = {}
    for rec in raw_iupac_records:
        if not isinstance(rec, dict):
            continue
        compound_id = str(rec.get("compound_id", "") or "")
        compound_name = str(rec.get("compound_name", "") or "")
        cid = _make_compound_id(compound_id=compound_id, compound_name=compound_name)
        if cid == "UNASSIGNED":
            continue
        page = rec.get("page_index")
        if page is not None:
            try:
                p = int(page)
            except (ValueError, TypeError):
                continue
            page_map.setdefault(cid, set()).add(p)
    return {cid: sorted(pages) for cid, pages in page_map.items()}


def compounds_from_staged_payload(
    staged_payload: dict[str, Any],
    compound_page_map: dict[str, list[int]] | None = None,
) -> tuple[list[dict[str, Any]], list[str]]:
    warnings: list[str] = []
    records = staged_payload.get("records", [])
    if not isinstance(records, list):
        return [], ["staged records is not list"]

    compound_map: dict[str, dict[str, Any]] = {}
    for rec in records:
        if not isinstance(rec, dict):
            continue

        compound_id = str(rec.get("compound_id", "") or "")
        compound_name = str(rec.get("compound_name", "") or "")
        cid = _make_compound_id(compound_id=compound_id, compound_name=compound_name)

        final = rec.get("final", {}) if isinstance(rec.get("final", {}), dict) else {}
        selected_smiles = str(final.get("selected_smiles", "") or "").strip()
        smiles_source = str(final.get("smiles_source", "") or "").strip()
        reliability = str(final.get("reliability", "") or "").strip()
        staged_status = str(rec.get("status", "") or "").strip()
        review_required = bool(rec.get("review_required", False))

        if staged_status == "resolved":
            # resolved + high => strongest trust; resolved + medium/other => usable but lower trust.
            verification_status = "High-Confidence" if reliability == "high" else "Medium-Confidence"
        elif staged_status == "tentative":
            # tentative means a provisional structure exists but still requires manual review.
            verification_status = "Tentative"
        else:
            # unresolved or unknown means no reliable structure has been fixed yet.
            verification_status = "Pending"

        iupac_pages = compound_page_map.get(cid, []) if compound_page_map else []
        iupac_source = str(rec.get("iupac_source", "") or "").strip()
        candidate = {
            "compound_id": cid,
            "compound_name": compound_name or "",
            "smiles": selected_smiles,
            "verification": {
                "status": verification_status,
                "method": f"staged_structure:{smiles_source or 'none'}",
                "mass_check": None,
            },
            "remarks": (
                f"staged_status={staged_status or 'unknown'}; "
                f"source={smiles_source or 'none'}; reliability={reliability or 'unknown'}; "
                f"review_required={review_required}"
            ),
            "iupac_sourced": True,
            "iupac_pages": iupac_pages,
            "iupac_source": iupac_source,
        }

        prev = compound_map.get(cid)
        if prev is None:
            compound_map[cid] = candidate
            continue

        prev_smiles = str(prev.get("smiles", "") or "").strip()
        if not prev_smiles and selected_smiles:
            prev["smiles"] = selected_smiles
            prev["verification"] = candidate["verification"]
            prev["remarks"] = candidate["remarks"]
        # Merge IUPAC source pages because a compound can appear on multiple pages.
        prev_pages = set(prev.get("iupac_pages", []))
        prev_pages.update(iupac_pages)
        prev["iupac_pages"] = sorted(prev_pages)

    compounds = list(compound_map.values())
    if not compounds:
        warnings.append("No compounds produced from staged structure payload")
    return compounds, warnings


_ACTIVITY_COMPACT_KEEP = frozenset({
    "header", "target", "unit", "page_index",
    "metric_name", "extracted_value", "notes", "compound_name",
    "recruiting_protein", "cell_type", "context", "original_sentence",
})


def _compact_final_output(compounds: list) -> list:
    """Compact compound activity fields while retaining source context and original sentences.
Omit compound_id/compound_name already present on the parent and empty values such as an empty unit."""
    for c in compounds:
        if not isinstance(c, dict):
            continue
        acts = c.get("activities")
        if not isinstance(acts, list):
            continue
        compact_acts: list[dict] = []
        for a in acts:
            if not isinstance(a, dict):
                compact_acts.append(a)
                continue
            compact: dict[str, Any] = {}
            for k, v in a.items():
                if k not in _ACTIVITY_COMPACT_KEEP:
                    continue
                if k == "unit" and not v:
                    continue
                compact[k] = v
            compact_acts.append(compact)
        c["activities"] = compact_acts
    return compounds


# ── CSV SMILES authoritative binding ──
# Some papers, including JMC articles, provide CSV Compound-to-SMILES mappings alongside the document.
# Cross-check these mappings against staged results, retaining disagreements for review before backfill.

_CSV_SMILES_NAME_NORMALIZE_RE = re.compile(r"[\s\-_]+")


def _normalize_csv_key(name: str) -> str:
    """Normalize a key by removing spaces, hyphens and underscores while preserving case.
Compound-label case can have chemical meaning: for example, 1a may be a methyl ester precursor and 1A a carboxylic-acid product. Case folding would merge distinct compounds."""
    return _CSV_SMILES_NAME_NORMALIZE_RE.sub("", name.strip())


def _is_valid_smiles(smiles: str) -> bool:
    """Validate SMILES with RDKit and exclude common false positives."""
    s = (smiles or "").strip()
    if not s or len(s) < 2:
        return False
    # Exclude apparent numbers, page numbers and CAS identifiers.
    if re.fullmatch(r"[\d\-\.]+", s):
        return False
    try:
        mol = Chem.MolFromSmiles(s)
        return mol is not None
    except Exception:
        return False


def _detect_csv_header_v2(row: list[str]) -> tuple[int, int] | None:
    """Detect compound-name and SMILES column indices in a CSV header.
Tokenize names such as Compound code and intersect with keywords; detect smiles by substring. Return (name_col_idx, smiles_col_idx) or None."""
    if len(row) < 2:
        return None

    name_keywords = {"compound", "name", "id", "code", "label", "molecule", "identifier"}

    name_idx: int | None = None
    smiles_idx: int | None = None

    for i, cell in enumerate(row):
        clean_lower = (cell or "").strip().lower()
        if not clean_lower:
            continue
        clean_full = re.sub(r"[^\w]", "", clean_lower)
        clean_words = set(re.findall(r"\w+", clean_lower))

        if name_idx is None:
            if clean_full in name_keywords or bool(clean_words & name_keywords):
                name_idx = i
        if smiles_idx is None:
            if "smiles" in clean_lower:
                smiles_idx = i

    if name_idx is not None and smiles_idx is not None:
        return (name_idx, smiles_idx)
    return None


MAX_HEADER_SCAN_ROWS = 8


def _llm_detect_csv_columns(csv_text: str, llm_client) -> dict | None:
    """Ask the LLM to identify compound-name and SMILES columns and the header row from only the first five CSV rows.
Perform subsequent extraction and validation in code to avoid unnecessary tokens."""
    lines = csv_text.split("\n")[:5]
    sample = "\n".join(lines)

    prompt = (
        "Identify TWO columns in this CSV from a chemistry paper:\n"
        "- name_col: column with compound identifiers (names, codes, IDs)\n"
        "- smiles_col: column with SMILES strings\n"
        "- header_row: 0-based row index of the header (-1 if no header)\n\n"
        f"CSV (first 5 lines):\n{sample}\n\n"
        'Return JSON only:\n{"name_col": 0, "smiles_col": 1, "header_row": 0, "data_start": 1}\n'
    )

    try:
        result = llm_client.ask_json(prompt, temperature=0, model=llm_client.settings.llm_model_strong)
        if isinstance(result, dict) and "name_col" in result and "smiles_col" in result:
            header_row = int(result.get("header_row", -1))
            return {
                "name_col": int(result["name_col"]),
                "smiles_col": int(result["smiles_col"]),
                "data_start": int(result.get("data_start", header_row + 1)),
            }
    except Exception:
        pass
    return None


def _extract_csv_bindings_from_text(text: str, llm_client=None) -> dict[str, str]:
    """Extract compound_name -> SMILES from comma- or tab-separated CSV text.
Detect headers by scanning the first eight rows with token matching; use the LLM only if rules fail."""
    if not text or not text.strip():
        return {}

    # Detect the delimiter, preferring tabs.
    sample = text[:2048]
    tab_count = sample.count("\t")
    comma_count = sample.count(",")
    delimiter = "\t" if tab_count >= comma_count else ","

    try:
        reader = csv.reader(io.StringIO(text), delimiter=delimiter)
        rows = list(reader)
    except Exception:
        return {}

    if len(rows) < 2:
        return {}

    # Step 1: scan the first MAX_HEADER_SCAN_ROWS rows for a header.
    name_idx: int | None = None
    smiles_idx: int | None = None
    header_row: int = -1

    for scan_row in range(min(MAX_HEADER_SCAN_ROWS, len(rows))):
        row = rows[scan_row]
        # Skip entirely empty rows.
        if not row or all(not (cell or "").strip() for cell in row):
            continue
        info = _detect_csv_header_v2(row)
        if info:
            name_idx, smiles_idx = info
            header_row = scan_row
            break

    # Step 2: use the LLM fallback only if all rules fail.
    if (name_idx is None or smiles_idx is None) and llm_client is not None:
        llm_result = _llm_detect_csv_columns(text, llm_client)
        if llm_result:
            name_idx = llm_result.get("name_col")
            smiles_idx = llm_result.get("smiles_col")
            header_row = llm_result.get("header_row", -1)

    if name_idx is None or smiles_idx is None:
        return {}

    # Step 3: extract data programmatically from header_row+1 onward.
    data_start = header_row + 1
    bindings: dict[str, str] = {}

    for row in rows[data_start:]:
        # Skip entirely empty rows.
        if not row or all(not (cell or "").strip() for cell in row):
            continue
        if len(row) <= max(name_idx, smiles_idx):
            continue
        name = (row[name_idx] or "").strip()
        smiles = (row[smiles_idx] or "").strip()
        if not name or not smiles:
            continue
        # Exclude rows that resemble repeated headers.
        # Header names have no chemical identity and can safely be compared case-insensitively.
        if _normalize_csv_key(name).lower() in {"compound", "name", "id", "code"}:
            continue
        if not _is_valid_smiles(smiles):
            continue

        # Store canonical SMILES for consistency.
        try:
            mol = Chem.MolFromSmiles(smiles)
            canonical = Chem.MolToSmiles(mol, canonical=True) if mol else smiles
        except Exception:
            canonical = smiles

        key = name.strip()
        key_norm = _normalize_csv_key(name)  # Remove only whitespace and separators; preserve case.
        # Index both the original and normalized keys.
        # Add key_norm only when it differs from key to avoid unnecessary replacement.
        bindings[key] = canonical
        if key_norm != key:
            bindings[key_norm] = canonical

    return bindings


def find_and_load_csv_smiles(sample_dir, llm_client=None, debug_output=None):
    from medchem_scout.scout.provenance import load_csv
    return load_csv(sample_dir, llm_client, debug_output)


def apply_csv_smiles_overrides(compounds, csv_smiles):
    # Historical public function name retained for callers; never blindly overrides.
    from medchem_scout.scout.provenance import apply_csv
    return apply_csv(compounds, csv_smiles)


def main() -> int:
    args = parse_args()
    import threading
    from medchem_scout.scout.slots import stopped
    def watch_pause():
        global _shutdown_requested
        while not stopped():
            threading.Event().wait(0.25)
        _shutdown_requested = True
    threading.Thread(target=watch_pause, daemon=True).start()

    # Register graceful-interruption handlers.
    signal.signal(signal.SIGINT, _signal_handler)
    signal.signal(signal.SIGTERM, _signal_handler)

    parse_path = Path(args.parse_json).resolve()
    if not parse_path.exists():
        raise FileNotFoundError(f"parse json not found: {parse_path}")

    total_start = time.perf_counter()
    timings_ms: dict[str, float] = {}

    load_start = time.perf_counter()
    payload = load_json(parse_path)
    blocks = load_blocks(payload=payload)
    backend = infer_backend(payload=payload, backend_arg=args.backend)
    timings_ms["load_json_and_blocks"] = round((time.perf_counter() - load_start) * 1000.0, 3)

    parse_artifact = payload.get("parse_artifact", {}) if isinstance(payload, dict) else {}
    source_pdf = ""
    if isinstance(parse_artifact, dict):
        source_pdf = str(parse_artifact.get("source_pdf", "") or "").strip()
    if not source_pdf:
        parsed_doc = payload.get("parsed_document", {}) if isinstance(payload, dict) else {}
        if isinstance(parsed_doc, dict):
            raw_payload = parsed_doc.get("raw_payload", {})
            if isinstance(raw_payload, dict):
                source_pdf = str(raw_payload.get("source", "") or "").strip()
                if not source_pdf:
                    source_pdf = str(raw_payload.get("source_pdf", "") or "").strip()

    source_run_dir = parse_path.parent.parent.resolve()
    run_dir = Path(args.run_dir).resolve() if args.run_dir else source_run_dir
    steps_dir = (run_dir / "steps").resolve()
    steps_dir.mkdir(parents=True, exist_ok=True)
    out_path = Path(args.output).resolve() if args.output else steps_dir / "final_output_from_parse.json"
    asset_sync_diag = sync_parse_assets(source_run_dir=source_run_dir, target_run_dir=run_dir)

    settings = Settings()
    if args.skip_activity_context:
        settings.skip_activity_context = True
    if not args.table_boost:
        settings.activity_table_boost = False
    prompt_file = Path(__file__).resolve().parents[2] / "medchem_scout" / "prompts" / "extraction_prompts.yaml"
    prompt_loader = PromptLoader(prompt_file)
    llm_client: QwenLLMClient | None = QwenLLMClient(settings) if settings.dashscope_api_key else None
    llm_log_path = ""
    if llm_client is not None:
        llm_log = steps_dir / "full_llm_logs.jsonl"
        llm_client.set_log_file(llm_log)
        llm_log_path = llm_client.get_log_file()
        llm_client.set_log_context(
            {
                "script": "run_full_from_parse",
                "parse_input": str(parse_path),
            }
        )

    # Resume using parse content and task signatures; reject stale caches after input or configuration changes.
    _parse_sig = _parse_signature(parse_path)

    # CP-1: page_index; skip on a cache hit.
    page_index_path = steps_dir / "page_index.json"
    _cached_page_index = _load_checkpoint(page_index_path, ["pages", "total_pages"], _parse_sig)
    if _cached_page_index is not None:
        page_index_payload = _cached_page_index
        timings_ms["page_index"] = 0.0
        timings_ms["page_index_cached"] = True
    else:
        page_index_start = time.perf_counter()
        page_index_payload = build_page_index(
            blocks=blocks,
            max_excerpt_chars=int(settings.page_scope_max_excerpt_chars or 800),
        )
        timings_ms["page_index"] = round((time.perf_counter() - page_index_start) * 1000.0, 3)
        _save_checkpoint(page_index_path, page_index_payload, _parse_sig)

    # CP-2: page_scope; skip LLM calls on a cache hit.
    page_scope_path = steps_dir / "page_scope.json"
    # Always create page_scope_agent; SI fusion also needs it.
    page_scope_agent = PageScopeAgent(
        llm_client=llm_client if settings.page_scope_enabled else None,
        prompt_loader=prompt_loader,
        settings=settings,
    )
    _cached_page_scope = _load_checkpoint(page_scope_path, ["iupac_scope", "activity_scope"], _parse_sig)
    if _cached_page_scope is not None:
        page_scope_payload = _cached_page_scope
        timings_ms["page_scope"] = 0.0
        timings_ms["page_scope_cached"] = True
    else:
        page_scope_start = time.perf_counter()
        page_scope_payload = page_scope_agent.run(
            pages=page_index_payload.get("pages", []),
            total_pages=int(page_index_payload.get("total_pages", 0) or 0),
        )
        timings_ms["page_scope"] = round((time.perf_counter() - page_scope_start) * 1000.0, 3)
        if not settings.page_scope_enabled:
            page_scope_payload.setdefault("warnings", []).append("page_scope_disabled")
        _save_checkpoint(page_scope_path, page_scope_payload, _parse_sig)

    total_pages = int(page_index_payload.get("total_pages", 0) or 0)
    all_pages = set(range(1, total_pages + 1)) if total_pages > 0 else set()
    activity_pages = set(page_scope_payload.get("activity_scope", {}).get("expanded_pages", []) or [])
    iupac_pages = set(page_scope_payload.get("iupac_scope", {}).get("expanded_pages", []) or [])
    if not activity_pages:
        activity_pages = set(all_pages)

    iupac_skip = False
    if not iupac_pages:
        iupac_skip = should_skip_extraction(
            page_scope_payload.get("iupac_scope", {}),
            threshold=settings.page_scope_confidence_threshold,
        )
        if iupac_skip:
            iupac_pages = set()
        else:
            iupac_pages = set(all_pages)

    activity_blocks = filter_blocks_by_pages(blocks, activity_pages)
    iupac_blocks = filter_blocks_by_pages(blocks, iupac_pages)

    activity_blocks_path = steps_dir / "activity_blocks_filtered.json"
    activity_blocks_path.write_text(
        json.dumps(build_block_sample(activity_blocks), ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    iupac_blocks_path = steps_dir / "iupac_blocks_filtered.json"
    iupac_blocks_path.write_text(
        json.dumps(build_block_sample(iupac_blocks), ensure_ascii=False, indent=2),
        encoding="utf-8",
    )

    page_scope_diag = {
        "page_index_path": str(page_index_path),
        "page_scope_path": str(page_scope_path),
        "activity_pages": sorted(activity_pages),
        "iupac_pages": sorted(iupac_pages),
        "iupac_skip": iupac_skip,
        "activity_block_count": len(activity_blocks),
        "iupac_block_count": len(iupac_blocks),
        "activity_blocks_path": str(activity_blocks_path),
        "iupac_blocks_path": str(iupac_blocks_path),
        "raw_response": page_scope_payload.get("raw_response", {}),
        "activity_confidence": page_scope_payload.get("activity_scope", {}).get("confidence"),
        "iupac_confidence": page_scope_payload.get("iupac_scope", {}).get("confidence"),
        "warnings": page_scope_payload.get("warnings", []),
    }

    # Interruption checkpoint 1: after page_scope completes.
    if _shutdown_requested:
        _save_partial_and_exit(
            out_path=out_path,
            final_payload={
                "mode": "full_from_parse_interrupted",
                "parse_input": str(parse_path),
                "source_pdf": source_pdf,
                "page_scope_diagnostics": page_scope_diag,
            },
            interrupted_at="after_page_scope",
        )

    classifier = LiteratureClassifierAgent(llm_client=llm_client, prompt_loader=prompt_loader, settings=settings)
    activity_agent = ActivityExtractorAgent(llm_client=llm_client, prompt_loader=prompt_loader, settings=settings)
    verification_agent = VerificationAgent(settings=settings)

    verification_payload: dict[str, Any] = {"compounds": [], "warnings": []}
    structure_payload: dict[str, Any] = {}
    structure_warnings: list[str] = list(asset_sync_diag.get("warnings", []))
    compounds_raw: list[dict[str, Any]] = []
    si_iupac_pages_list: list[int] = []
    raw_iupac_records_for_binding: list[dict[str, Any]] = []

    classify_start = time.perf_counter()
    # CP-3: classification; skip LLM calls on a cache hit, with a separately persisted checkpoint.
    classify_path = steps_dir / "classify.json"
    _cached_classify = _load_checkpoint(classify_path, ["journal_family", "article_type"], _parse_sig)
    if _cached_classify is not None:
        classify_payload = _cached_classify
        timings_ms["classify"] = 0.0
        timings_ms["classify_cached"] = True
    else:
        if llm_client is not None:
            llm_client.set_log_context(
                {
                    "script": "run_full_from_parse",
                    "stage": "classify",
                    "parse_input": str(parse_path),
                }
            )
        classify_payload = classifier.run(blocks=blocks)
        timings_ms["classify"] = round((time.perf_counter() - classify_start) * 1000.0, 3)
        _save_checkpoint(classify_path, classify_payload, _parse_sig)
    journal_family = str(classify_payload.get("journal_family", "generic") or "generic")

    # Stage-level pipeline: run activity extraction and structure resolution in parallel.
    # Activity extraction depends only on classification and activity_blocks, so it can start immediately in a background thread;
    # the main thread runs IUPAC extraction and staged structure resolution concurrently to reduce wall time.
    # CP-4: activity extraction; skip the background thread on a cache hit, with a separate checkpoint.
    activity_path = steps_dir / "activity_extraction.json"
    _cached_activity = _load_checkpoint(activity_path, ["activities"], _parse_sig)
    activity_future = None
    if _cached_activity is not None:
        timings_ms["extract_activity"] = 0.0
        timings_ms["extract_activity_cached"] = True
    elif activity_agent is not None and activity_blocks:
        activity_future = _get_stage_pool().submit(
            _run_activity_extraction,
            llm_client=llm_client,
            activity_agent=activity_agent,
            activity_blocks=activity_blocks,
            classify_payload=classify_payload,
            run_dir=run_dir,
            parse_path=parse_path,
        )

    if args.structure_mode == "verify_only":
        verify_start = time.perf_counter()
        verification_payload = verification_agent.run(
            blocks=blocks,
            run_dir=run_dir,
            parser_backend=backend,
        )
        timings_ms["verify_bind_fallback"] = round((time.perf_counter() - verify_start) * 1000.0, 3)
        compounds_raw = [c.model_dump(mode="json") for c in verification_payload.get("compounds", [])]
        structure_warnings.append("structure_route_skipped_by_mode_verify_only")
    else:
        timings_ms["structure_iupac"] = 0.0
        timings_ms["structure_staged"] = 0.0
        timings_ms["verify_bind_fallback"] = 0.0

        # Initialize structure-output paths early; SI fusion still needs them when the main text has no IUPAC pages.
        iupac_output_path = steps_dir / "iupac_extraction_from_parse.json"
        final_structure_path = steps_dir / "final_structure_resolution_from_parse.json"
        review_output_path = steps_dir / "human_review_queue_from_parse.json"
        iupac_result: dict[str, Any] = {"records": [], "warnings": []}
        iupac_route_diag: dict[str, Any] = {}
        consolidate_stats: dict[str, Any] = {}

        # Skipping main IUPAC extraction does not discard SI records.
        main_iupac_skipped = False
        if llm_client is None:
            structure_warnings.append("structure_route_skipped: llm unavailable (missing DASHSCOPE_API_KEY)")
            main_iupac_skipped = True
        elif iupac_skip or not iupac_pages:
            structure_warnings.append(
                "iupac_extraction_skipped: no IUPAC pages "
                f"(confidence={page_scope_payload.get('iupac_scope', {}).get('confidence', 'N/A')} "
                f"< threshold={settings.page_scope_confidence_threshold})"
            )
            main_iupac_skipped = True

        if llm_client is not None:
            try:
                # CP-5: skip main IUPAC extraction on a cache hit, but still perform SI fusion.
                # Use a separate checkpoint because SI fusion overwrites iupac_output_path.
                iupac_main_checkpoint = steps_dir / "iupac_main_checkpoint.json"
                _cached_iupac_main = _load_checkpoint(iupac_main_checkpoint, ["raw_records", "iupac_result"], _parse_sig)
                if _cached_iupac_main is not None and not main_iupac_skipped:
                    raw_iupac_records_for_binding = list(_cached_iupac_main.get("raw_records", []))
                    iupac_result = _cached_iupac_main.get("iupac_result", {"records": [], "warnings": []})
                    consolidate_stats = _cached_iupac_main.get("consolidate_stats", {})
                    iupac_route_diag = _cached_iupac_main.get("iupac_route_diag", {})
                    timings_ms["structure_iupac"] = 0.0
                    timings_ms["structure_iupac_cached"] = True
                    # Restore the main-only iupac_output_path before appending SI records.
                    iupac_output_path.write_text(json.dumps(iupac_result, ensure_ascii=False, indent=2), encoding="utf-8")
                    main_iupac_skipped = True  # Skip main extraction without affecting SI fusion.
                elif not main_iupac_skipped:
                    iupac_start = time.perf_counter()
                    llm_client.set_log_context(
                        {
                            "script": "run_full_from_parse",
                            "stage": "structure_iupac",
                            "parse_input": str(parse_path),
                        }
                    )

                    iupac_blocks, iupac_route_diag, iupac_route_warnings = route_iupac_blocks(
                        blocks=iupac_blocks,
                        journal_family=journal_family,
                    )
                    structure_warnings.extend(iupac_route_warnings)

                    iupac_result = run_iupac_extraction_from_parse(
                        pdf_path=_resolve_source_pdf_path(source_pdf, parse_path=parse_path, source_run_dir=source_run_dir),
                        pymupdf_output_dir=steps_dir / "pymupdf_pages",
                        blocks=iupac_blocks,
                        llm_client=llm_client,
                        prompt_loader=prompt_loader,
                        output_path=iupac_output_path,
                        max_sections=args.structure_max_sections,
                        max_chars=args.structure_max_chars,
                        llm_concurrency=args.structure_llm_concurrency,
                        page_filter=iupac_pages,
                    )
                    # Tag main IUPAC provenance as main / si / both under Plan A.
                    for _rec in iupac_result.get("records", []):
                        if isinstance(_rec, dict) and not str(_rec.get("iupac_source", "") or "").strip():
                            _rec["iupac_source"] = "main"
                    # Retain raw records for subsequent compound_name <-> ID binding.
                    raw_iupac_records_for_binding = list(iupac_result.get("records", []))
                    iupac_result, consolidate_stats = consolidate_iupac_records(iupac_result)
                    iupac_output_path.write_text(json.dumps(iupac_result, ensure_ascii=False, indent=2), encoding="utf-8")
                    timings_ms["structure_iupac"] = round((time.perf_counter() - iupac_start) * 1000.0, 3)
                    # Save raw and consolidated main IUPAC checkpoints for resuming.
                    _save_checkpoint(
                        iupac_main_checkpoint,
                        {
                            "raw_records": raw_iupac_records_for_binding,
                            "iupac_result": iupac_result,
                            "consolidate_stats": consolidate_stats,
                            "iupac_route_diag": iupac_route_diag,
                        },
                        _parse_sig,
                    )

                # Unified SI IUPAC routing, independent of main IUPAC skipping.
                si_blocks_path = args.si_blocks
                si_iupac_json_paths = [p for p in (args.si_iupac_json or []) if p]
                if si_blocks_path:
                    try:
                        si_raw = json.loads(Path(si_blocks_path).read_text(encoding="utf-8"))
                        si_blocks_cfg = si_raw if isinstance(si_raw, list) else si_raw.get("blocks", [])
                        si_doc_blocks = [DocumentBlock.model_validate(b) for b in si_blocks_cfg]

                        # 1. Identify SI IUPAC pages using page_scope.
                        si_page_idx = build_page_index(si_doc_blocks, max_excerpt_chars=800)
                        si_scope_result = page_scope_agent.run(
                            pages=si_page_idx.get("pages", []),
                            total_pages=int(si_page_idx.get("total_pages", 0) or 0),
                        )

                        # Persist SI page_scope results for auditing.
                        si_steps_dir = steps_dir / "si_steps"
                        si_steps_dir.mkdir(parents=True, exist_ok=True)
                        (si_steps_dir / "si_page_index.json").write_text(
                            json.dumps(si_page_idx, ensure_ascii=False, indent=2), encoding="utf-8"
                        )
                        (si_steps_dir / "si_page_scope.json").write_text(
                            json.dumps(si_scope_result, ensure_ascii=False, indent=2), encoding="utf-8"
                        )

                        si_iupac_pgs = set(si_scope_result.get("iupac_scope", {}).get("expanded_pages", []) or [])
                        if not si_iupac_pgs:
                            si_iupac_skip = should_skip_extraction(
                                si_scope_result.get("iupac_scope", {}),
                                threshold=settings.page_scope_confidence_threshold,
                            )
                            if si_iupac_skip:
                                si_iupac_pgs = set()
                            else:
                                si_total_pages = int(si_page_idx.get("total_pages", 0) or 0)
                                si_iupac_pgs = set(range(1, si_total_pages + 1)) if si_total_pages > 0 else set()

                        si_iupac_pages_list = sorted(si_iupac_pgs)

                        # 2. Filter SI blocks and extract IUPAC names.
                        si_iupac_blocks = [b for b in si_doc_blocks if (b.page_index or 0) in si_iupac_pgs]
                        if si_iupac_blocks:
                            llm_client.set_log_context({"script": "run_full_from_parse", "stage": "si_iupac"})
                            si_agent = IUPACExtractorAgent(llm_client=llm_client, prompt_loader=prompt_loader)
                            si_result = si_agent.run(
                                blocks=si_iupac_blocks,
                                max_sections=args.structure_max_sections,
                                max_section_chars=args.structure_max_chars,
                                llm_concurrency=args.structure_llm_concurrency,
                            )
                            si_records = si_result.get("records", []) if isinstance(si_result, dict) else []
                            # Tag SI IUPAC provenance under Plan A.
                            for _rec in si_records:
                                if isinstance(_rec, dict) and not str(_rec.get("iupac_source", "") or "").strip():
                                    _rec["iupac_source"] = "si"
                            # Retain raw SI records for subsequent name <-> ID binding.
                            raw_iupac_records_for_binding.extend(si_records)
                            # 3. Merge SI into the main results.
                            iupac_result["records"] = iupac_result.get("records", []) + si_records
                            iupac_result.setdefault("warnings", []).append(
                                f"si_iupac: {len(si_records)} records from SI pages {sorted(si_iupac_pgs)}"
                            )
                            iupac_result, consolidate_stats = consolidate_iupac_records(iupac_result)
                            iupac_output_path.write_text(
                                json.dumps(iupac_result, ensure_ascii=False, indent=2), encoding="utf-8"
                            )
                    except Exception as exc:
                        structure_warnings.append(f"SI IUPAC extraction failed: {exc}")

                # Plan A: directly merge IUPAC records already extracted by batch SI jobs, skipping block extraction.
                if not si_blocks_path and si_iupac_json_paths:
                    # Wait for SI IUPAC JSON files written by SI jobs running alongside main page_scope/classification/activity/IUPAC.
                    # Place the barrier before OPSIN; wait only after main IUPAC extraction to maximize concurrency.
                    _si_wait_to = float(getattr(args, "si_wait_timeout", 0.0) or 0.0)
                    if _si_wait_to > 0:
                        _si_wait_deadline = time.monotonic() + _si_wait_to
                        for _si_json in si_iupac_json_paths:
                            _spath = Path(_si_json)
                            if _spath.exists():
                                continue
                            _wstart = time.monotonic()
                            while not _spath.exists() and time.monotonic() < _si_wait_deadline:
                                time.sleep(5)
                            if _spath.exists():
                                _waited_s = round(time.monotonic() - _wstart, 1)
                                if _waited_s > 1:
                                    print(f"[SI-wait] {_spath.name} ready (waited {_waited_s}s)", file=sys.stderr)
                            else:
                                print(f"[WARN] SI IUPAC wait timeout: {_spath.name}, skipped", file=sys.stderr)
                    try:
                        si_records_all: list[dict[str, Any]] = []
                        for _si_json in si_iupac_json_paths:
                            _spath = Path(_si_json)
                            if not _spath.exists():
                                continue
                            _si_payload = json.loads(_spath.read_text(encoding="utf-8"))
                            _recs = _si_payload.get("records", []) if isinstance(_si_payload, dict) else []
                            if isinstance(_recs, list):
                                for _r in _recs:
                                    if isinstance(_r, dict):
                                        if not str(_r.get("iupac_source", "") or "").strip():
                                            _r["iupac_source"] = "si"
                                        si_records_all.append(_r)
                        if si_records_all:
                            raw_iupac_records_for_binding.extend(si_records_all)
                            iupac_result["records"] = iupac_result.get("records", []) + si_records_all
                            iupac_result.setdefault("warnings", []).append(
                                f"si_iupac_records: {len(si_records_all)} records from {len(si_iupac_json_paths)} SI json(s)"
                            )
                            si_iupac_pages_list = sorted({
                                int(_r.get("page_index")) for _r in si_records_all
                                if isinstance(_r.get("page_index"), (int, float)) and int(_r.get("page_index")) > 0
                            })
                            iupac_result, consolidate_stats = consolidate_iupac_records(iupac_result)
                            iupac_output_path.write_text(
                                json.dumps(iupac_result, ensure_ascii=False, indent=2), encoding="utf-8"
                            )
                    except Exception as exc:
                        structure_warnings.append(f"SI IUPAC records merge failed: {exc}")

                # Run staged resolution when main extraction is enabled, or when main is skipped but SI has records.
                if iupac_result.get("records") or not main_iupac_skipped:
                    # CP-6: staged resolution; skip the subprocess on a cache hit.
                    # Validate staged output existence, the parse signature and freshness relative to iupac_output_path.
                    staged_output_path = steps_dir / "final_structure_resolution_from_parse.json"
                    _cached_staged = _load_checkpoint(staged_output_path, ["records"], _parse_sig)
                    _staged_valid = False
                    if _cached_staged is not None and staged_output_path.exists() and iupac_output_path.exists():
                        # Ensure staged output was created after the last modification of iupac_output_path.
                        try:
                            _iupac_mtime = iupac_output_path.stat().st_mtime
                            _staged_mtime = staged_output_path.stat().st_mtime
                            if _staged_mtime >= _iupac_mtime:
                                _staged_valid = True
                        except OSError:
                            pass

                    if _staged_valid:
                        # Load staged results from cache.
                        staged_payload = _cached_staged
                        final_structure_path = staged_output_path
                        review_output_path = steps_dir / "human_review_queue_from_parse.json"
                        timings_ms["structure_staged"] = 0.0
                        timings_ms["structure_staged_cached"] = True
                    else:
                        staged_start = time.perf_counter()
                        llm_client.set_log_context(
                            {
                                "script": "run_full_from_parse",
                                "stage": "structure_staged",
                                "parse_input": str(parse_path),
                            }
                        )
                        staged_payload, staged_final_path, staged_review_path = run_staged_structure_resolution(
                            input_json=iupac_output_path,
                            parse_layout_json=parse_path,
                            output_dir=steps_dir,
                            run_root=run_dir,
                            opsin_jar_path=args.opsin_jar_path,
                            java_path=args.java_path,
                            disable_ocr=bool(args.disable_structure_ocr),
                            disable_llm=bool(args.disable_structure_llm),
                            skip_pubchem=args.skip_pubchem,
                            llm_log_path=llm_log_path,
                            ablation_mode=bool(args.ablation_mode),
                        )
                        timings_ms["structure_staged"] = round((time.perf_counter() - staged_start) * 1000.0, 3)
                        final_structure_path = staged_final_path
                        review_output_path = staged_review_path
                        # Attach the parse signature to staged output for CP-6 validation.
                        try:
                            _staged_data = json.loads(final_structure_path.read_text(encoding="utf-8"))
                            _staged_data["_parse_signature"] = _parse_sig
                            final_structure_path.write_text(
                                json.dumps(_staged_data, ensure_ascii=False, indent=2), encoding="utf-8"
                            )
                        except Exception:
                            pass

                    compound_page_map = _build_compound_page_map(raw_iupac_records_for_binding)
                    compounds_raw, staged_convert_warnings = compounds_from_staged_payload(
                        staged_payload, compound_page_map=compound_page_map
                    )
                    structure_warnings.extend(list(iupac_result.get("warnings", [])))
                    structure_warnings.extend(list(staged_payload.get("warnings", [])))
                    structure_warnings.extend(staged_convert_warnings)
                    structure_payload = {
                        "mode": "staged_then_verify",
                        "source_pdf": source_pdf,
                        "iupac_output_path": str(iupac_output_path),
                        "iupac_route": iupac_route_diag,
                        "staged_output_path": str(final_structure_path),
                        "review_output_path": str(review_output_path),
                        "asset_sync": asset_sync_diag,
                        "staged_summary": staged_payload.get("summary", {}),
                        "staged_timing": staged_payload.get("stages", {}).get("timing", {}),
                        "consolidate_stats": consolidate_stats,
                        "record_count": len(staged_payload.get("records", [])) if isinstance(staged_payload.get("records", []), list) else 0,
                    }
                else:
                    structure_warnings.append(
                        "staged_structure_skipped: no IUPAC records from main or SI"
                    )
            except Exception as exc:
                structure_warnings.append(f"structure_route_failed: {exc}")
                structure_payload = {
                    "mode": "staged_then_verify",
                    "error": str(exc),
                    "record_count": 0,
                }

                # Crash recovery: reconstruct SMILES directly from opsin_resolution_map.json if the subprocess fails.
                opsin_map_path = steps_dir / "opsin_resolution_map.json"
                if opsin_map_path.exists() and iupac_output_path.exists():
                    try:
                        opsin_map = json.loads(opsin_map_path.read_text(encoding="utf-8"))
                        opsin_records = opsin_map.get("records", []) if isinstance(opsin_map, dict) else []
                        if isinstance(opsin_records, list) and opsin_records:
                            iupac_data = json.loads(iupac_output_path.read_text(encoding="utf-8"))
                            iupac_records = iupac_data.get("records", []) if isinstance(iupac_data, dict) else []
                            # Build the compound_id -> IUPAC-record index.
                            iupac_by_id: dict[str, dict[str, Any]] = {}
                            for ir in iupac_records:
                                if not isinstance(ir, dict):
                                    continue
                                cid = _make_compound_id(
                                    compound_id=str(ir.get("compound_id", "") or ""),
                                    compound_name=str(ir.get("compound_name", "") or ""),
                                )
                                if cid not in iupac_by_id:
                                    iupac_by_id[cid] = ir

                            fallback_compounds: list[dict[str, Any]] = []
                            seen_cids: set[str] = set()
                            for or_ in opsin_records:
                                if not isinstance(or_, dict):
                                    continue
                                opsin_smiles = str(or_.get("smiles", "") or "").strip()
                                if not opsin_smiles:
                                    continue
                                cid = str(or_.get("compound_id", "") or "").strip()
                                if not cid or cid in seen_cids:
                                    continue
                                seen_cids.add(cid)
                                iupac_info = iupac_by_id.get(cid, {})
                                iupac_pages = []
                                pg = iupac_info.get("page_index")
                                if pg is not None:
                                    iupac_pages = [int(pg)] if isinstance(pg, (int, float)) else []
                                smiles_source = str(or_.get("smiles_source", "OPSIN_LOCAL") or "OPSIN_LOCAL")
                                iupac_source = str(iupac_info.get("iupac_source", "") or "").strip()
                                fallback_compounds.append({
                                    "compound_id": cid,
                                    "smiles": opsin_smiles,
                                    "verification": {
                                        "status": "Medium-Confidence",
                                        "method": f"staged_structure:{smiles_source}_opsin_fallback",
                                        "mass_check": None,
                                    },
                                    "remarks": (
                                        f"staged_status=resolved; source={smiles_source}; "
                                        f"reliability=medium; review_required=True; "
                                        f"recovered_from_opsin_fallback"
                                    ),
                                    "iupac_sourced": True,
                                    "iupac_pages": iupac_pages,
                                    "iupac_source": iupac_source,
                                })
                            if fallback_compounds:
                                compounds_raw = fallback_compounds
                                compound_page_map = _build_compound_page_map(raw_iupac_records_for_binding)
                                structure_payload["record_count"] = len(fallback_compounds)
                                structure_payload["mode"] = "opsin_fallback"
                                structure_warnings.append(
                                    f"opsin_fallback_recovery: recovered {len(fallback_compounds)} "
                                    f"compound SMILES from opsin_resolution_map.json after staged crash"
                                )
                    except Exception as fallback_exc:
                        structure_warnings.append(f"opsin_fallback_failed: {fallback_exc}")

        if not compounds_raw:
            structure_warnings.append(
                "no_compound_fallback_disabled: staged_structure_resolution returned no compounds "
                "— COMPOUND_PATTERNS regex fallback disabled to prevent noise"
            )
            timings_ms["verify_bind_fallback"] = 0.0

    if "structure_iupac" not in timings_ms:
        timings_ms["structure_iupac"] = 0.0
    if "structure_staged" not in timings_ms:
        timings_ms["structure_staged"] = 0.0
    if "verify_bind_fallback" not in timings_ms:
        timings_ms["verify_bind_fallback"] = 0.0
    if "smiles_backfill" not in timings_ms:
        timings_ms["smiles_backfill"] = 0.0
    if "llm_smart_rematch" not in timings_ms:
        timings_ms["llm_smart_rematch"] = 0.0

    # Interruption checkpoint 2: after structure extraction.
    if _shutdown_requested:
        _save_partial_and_exit(
            out_path=out_path,
            final_payload={
                "mode": "full_from_parse_interrupted",
                "parse_input": str(parse_path),
                "source_pdf": source_pdf,
                "page_scope_diagnostics": page_scope_diag,
                "structure_diagnostics": structure_payload,
                "compound_count": len(compounds_raw),
            },
            interrupted_at="after_structure_extraction",
        )

    # Wait for activity extraction, which started alongside structure resolution after classification.
    # CP-4: persist the activity result immediately after the thread returns to support resuming.
    if activity_future is not None:
        activity_payload, activities_raw, activity_elapsed_ms = activity_future.result()
        timings_ms["extract_activity"] = round(activity_elapsed_ms, 3)
        _activity_cache = {
            "activities": activities_raw,
            "warnings": activity_payload.get("warnings", []),
            "diagnostics": activity_payload.get("diagnostics", {}),
        }
        _save_checkpoint(activity_path, _activity_cache, _parse_sig)
    elif _cached_activity is not None:
        activity_payload = {
            "activities": [],
            "warnings": _cached_activity.get("warnings", []),
            "diagnostics": _cached_activity.get("diagnostics", {}),
        }
        activities_raw = _cached_activity.get("activities", [])
    else:
        activity_payload = {"activities": [], "warnings": [], "diagnostics": {}}
        activities_raw = []
        timings_ms["extract_activity"] = 0.0

    name_bindings = extract_name_id_bindings(raw_iupac_records_for_binding)
    merged = merge_records(compounds_raw=compounds_raw, activities_raw=activities_raw, name_bindings=name_bindings)

    # LLM rematching repairs PDF font-encoding structure/activity mismatches.
    llm_rematch_diagnostics: dict[str, Any] = {}
    rematch_start = time.perf_counter()
    if llm_client is not None and settings.llm_smart_rematch_enabled:
        try:
            merged, llm_rematch_diagnostics = _llm_smart_rematch(
                merged=merged,
                llm_client=llm_client,
            )
        except Exception as exc:
            structure_warnings.append(f"llm_smart_rematch failed: {exc}")
            llm_rematch_diagnostics = {"error": str(exc)}
    timings_ms["llm_smart_rematch"] = round((time.perf_counter() - rematch_start) * 1000.0, 3)

    # Ablation CP-C: after merge_records and smart_rematch, including all staged resolution results.
    ablation_enabled = bool(args.ablation_mode or settings.ablation_mode_enabled)
    if ablation_enabled:
        _export_ablation_checkpoint_full(merged, "CP-C_merged", steps_dir)

    # Reconcile CSV Compound-to-SMILES bindings with the extracted structures.
    # Run before SMILES backfill to reduce backfill work.
    csv_smiles_diagnostics: dict[str, Any] = {}
    if source_pdf:
        sample_dir = Path(source_pdf).resolve().parent
        csv_debug_path = steps_dir / "csv_smiles_raw_bindings.json"
        csv_bindings = find_and_load_csv_smiles(args.csv_file or sample_dir, llm_client=llm_client, debug_output=csv_debug_path)
        if csv_bindings:
            merged_dicts_csv = [c.model_dump(mode="json") if hasattr(c, 'model_dump') else c for c in merged]
            merged_dicts_csv, csv_diag = apply_csv_smiles_overrides(merged_dicts_csv, csv_bindings)
            merged = [CompoundRecord.model_validate(c) if isinstance(c, dict) else c for c in merged_dicts_csv]
            csv_smiles_diagnostics = csv_diag
            if csv_diag.get("overridden", 0) > 0:
                print(f"  [CSV] {csv_diag['overridden']} compounds overridden by authoritative CSV SMILES "
                      f"(scanned {csv_diag.get('csv_entries', 0)} csv entries)")
        else:
            csv_smiles_diagnostics = {
                "stage": "csv_smiles_override",
                "note": "no CSV bindings found in sample directory",
                "sample_dir": str(sample_dir.resolve()),
            }

    # Ablation CP-D: after CSV structure reconciliation.
    if ablation_enabled:
        _export_ablation_checkpoint_full(merged, "CP-D_csv_after", steps_dir)

    # Backfill SMILES for compounds that have activity but no structure.
    backfill_diagnostics: dict[str, Any] = {}
    backfill_start = time.perf_counter()
    if llm_client is not None and prompt_loader is not None and settings.smiles_backfill_enabled:
        try:
            backfill_agent = SmilesBackfillAgent(llm_client=llm_client, prompt_loader=prompt_loader)
            layout_blocks_dicts = [b.model_dump(mode="json") for b in blocks]
            # SmilesBackfillAgent expects list[dict], but merged is list[CompoundRecord] from merge_records()
            merged_dicts = [c.model_dump(mode="json") if hasattr(c, 'model_dump') else c for c in merged]
            backfill_result = backfill_agent.run(
                final_compounds=merged_dicts,
                layout_blocks=layout_blocks_dicts,
                iupac_pages=iupac_pages,
                si_iupac_pages=si_iupac_pages_list,
                si_blocks_path=args.si_blocks or "",
            )
            # Convert back to CompoundRecord for PipelineResult compatibility
            merged_dicts = backfill_result.get("compounds", merged_dicts)
            merged = [CompoundRecord.model_validate(c) if isinstance(c, dict) else c for c in merged_dicts]
            backfill_diagnostics = backfill_result.get("backfill_diagnostics", {})
            if backfill_diagnostics.get("backfilled_iupac", 0) > 0 or backfill_diagnostics.get("backfilled_pubchem", 0) > 0:
                structure_warnings.append(
                    f"smiles_backfill: {backfill_diagnostics.get('backfilled_iupac', 0)} via IUPAC, "
                    f"{backfill_diagnostics.get('backfilled_pubchem', 0)} via PubChem, "
                    f"{backfill_diagnostics.get('still_missing', 0)} still missing"
                )
        except Exception as exc:
            backfill_diagnostics = {"error": str(exc)}
            structure_warnings.append(f"smiles_backfill failed: {exc}")
    timings_ms["smiles_backfill"] = round((time.perf_counter() - backfill_start) * 1000.0, 3)

    # Ablation CP-E: final snapshot after SmilesBackfill.
    if ablation_enabled:
        _export_ablation_checkpoint_full(merged, "CP-E_backfill_after", steps_dir)

    result = PipelineResult(
        run_id=generate_run_id(),
        backend=backend,
        compounds=merged,
        warnings=[],
        traces=[],
    )

    final_payload = result.model_dump(mode="json")
    from medchem_scout.scout.provenance import enrich_payload
    enrich_payload(final_payload, steps_dir)
    final_payload["mode"] = "full_from_parse"
    final_payload["parse_input"] = str(parse_path)
    final_payload["source_pdf"] = source_pdf
    final_payload["parse_artifact"] = payload.get("parse_artifact", {})
    final_payload["journal_family"] = journal_family
    final_payload["article_type"] = str(classify_payload.get("article_type", "unknown") or "unknown")
    final_payload["classification_confidence"] = float(classify_payload.get("classification_confidence", 0.0) or 0.0)
    final_payload["classification_evidence"] = classify_payload.get("classification_evidence", {})
    final_payload["route_decision"] = classify_payload.get("route_decision", {})
    final_payload["structure_diagnostics"] = structure_payload
    final_payload["asset_sync_diagnostics"] = asset_sync_diag
    final_payload["page_scope_diagnostics"] = page_scope_diag
    final_payload["csv_smiles_diagnostics"] = csv_smiles_diagnostics
    final_payload["backfill_diagnostics"] = backfill_diagnostics
    final_payload["llm_rematch_diagnostics"] = llm_rematch_diagnostics

    warnings = _dedupe(
        list(classify_payload.get("warnings", []))
        + structure_warnings
        + list(verification_payload.get("warnings", []))
        + list(activity_payload.get("warnings", []))
        + quality_warnings(
            final_payload.get("compounds", []),
            skip_evidence=args.skip_activity_context or settings.skip_activity_context,
        )
    )
    final_payload["warnings"] = warnings
    final_payload["llm_log_path"] = llm_log_path
    final_payload["activity_diagnostics"] = activity_payload.get("diagnostics", {})

    # Compact activity output fields.
    _compact_final_output(final_payload.get("compounds", []))

    final_payload["timings_ms"] = {
        "load_json_and_blocks": timings_ms.get("load_json_and_blocks", 0.0),
        "page_index": timings_ms.get("page_index", 0.0),
        "page_scope": timings_ms.get("page_scope", 0.0),
        "classify": timings_ms.get("classify", 0.0),
        "structure_iupac": timings_ms.get("structure_iupac", 0.0),
        "structure_staged": timings_ms.get("structure_staged", 0.0),
        "verify_bind_fallback": timings_ms.get("verify_bind_fallback", 0.0),
        "smiles_backfill": timings_ms.get("smiles_backfill", 0.0),
        "llm_smart_rematch": timings_ms.get("llm_smart_rematch", 0.0),
        "extract_activity": timings_ms.get("extract_activity", 0.0),
        "write_output": 0.0,
        "total": 0.0,
    }

    # Interruption checkpoint 3: after all extraction, before the final write.
    if _shutdown_requested:
        _save_partial_and_exit(
            out_path=out_path,
            final_payload=final_payload,
            interrupted_at="before_final_write",
        )

    write_start = time.perf_counter()
    out_path.write_text(json.dumps(final_payload, ensure_ascii=False, indent=2), encoding="utf-8")
    timings_ms["write_output"] = round((time.perf_counter() - write_start) * 1000.0, 3)
    timings_ms["total"] = round((time.perf_counter() - total_start) * 1000.0, 3)
    final_payload["timings_ms"] = {
        "load_json_and_blocks": timings_ms.get("load_json_and_blocks", 0.0),
        "page_index": timings_ms.get("page_index", 0.0),
        "page_scope": timings_ms.get("page_scope", 0.0),
        "classify": timings_ms.get("classify", 0.0),
        "structure_iupac": timings_ms.get("structure_iupac", 0.0),
        "structure_staged": timings_ms.get("structure_staged", 0.0),
        "verify_bind_fallback": timings_ms.get("verify_bind_fallback", 0.0),
        "smiles_backfill": timings_ms.get("smiles_backfill", 0.0),
        "llm_smart_rematch": timings_ms.get("llm_smart_rematch", 0.0),
        "extract_activity": timings_ms.get("extract_activity", 0.0),
        "write_output": timings_ms.get("write_output", 0.0),
        "total": timings_ms.get("total", 0.0),
    }
    out_path.write_text(json.dumps(final_payload, ensure_ascii=False, indent=2), encoding="utf-8")

    structure_timing_summary = {
        "generated_at": datetime.utcnow().isoformat() + "Z",
        "mode": args.structure_mode,
        "structure_route": str(structure_payload.get("mode", "") or ""),
        "timing_ms": {
            "load_json_and_blocks": timings_ms.get("load_json_and_blocks", 0.0),
            "page_index": timings_ms.get("page_index", 0.0),
            "page_scope": timings_ms.get("page_scope", 0.0),
            "classify": timings_ms.get("classify", 0.0),
            "structure_iupac": timings_ms.get("structure_iupac", 0.0),
            "structure_staged": timings_ms.get("structure_staged", 0.0),
            "verify_bind_fallback": timings_ms.get("verify_bind_fallback", 0.0),
            "smiles_backfill": timings_ms.get("smiles_backfill", 0.0),
            "llm_smart_rematch": timings_ms.get("llm_smart_rematch", 0.0),
            "extract_activity": timings_ms.get("extract_activity", 0.0),
            "write_output": timings_ms.get("write_output", 0.0),
            "total": timings_ms.get("total", 0.0),
        },
        "page_scope": {
            "activity_pages": len(activity_pages),
            "iupac_pages": len(iupac_pages),
        },
    }
    structure_timing_path = steps_dir / "structure_timing_summary.json"
    structure_timing_path.write_text(json.dumps(structure_timing_summary, ensure_ascii=False, indent=2), encoding="utf-8")
    final_payload["structure_timing_path"] = str(structure_timing_path)
    out_path.write_text(json.dumps(final_payload, ensure_ascii=False, indent=2), encoding="utf-8")

    print(
        json.dumps(
            {
                "run_id": final_payload.get("run_id", ""),
                "mode": final_payload.get("mode", ""),
                "backend": backend,
                "article_type": final_payload.get("article_type", "unknown"),
                "compound_count": len(final_payload.get("compounds", [])),
                "activity_count": sum(len(c.get("activities", [])) for c in final_payload.get("compounds", []) if isinstance(c, dict)),
                "warnings": len(final_payload.get("warnings", [])),
                "structure_mode": args.structure_mode,
                "structure_record_count": int(final_payload.get("structure_diagnostics", {}).get("record_count", 0) or 0),
                "structure_timing_path": str(structure_timing_path),
                "timings_ms": final_payload.get("timings_ms", {}),
                "llm_log_path": llm_log_path,
                "output_path": str(out_path),
            },
            ensure_ascii=False,
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
