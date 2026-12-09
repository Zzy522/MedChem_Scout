from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[2]

from medchem_scout.agents.iupac_extractor_agent import IUPACExtractorAgent
from medchem_scout.clients.llm_client import QwenLLMClient
from medchem_scout.clients.pymupdf_client import extract_pdf_text_blocks
from medchem_scout.config.settings import Settings
from medchem_scout.core.prompt_loader import PromptLoader
from medchem_scout.core.schemas import DocumentBlock
from medchem_scout.graph.workflow import run_pipeline


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "End-to-end structure pipeline from PDF: parse_only -> LLM IUPAC extraction -> "
            "PubChem/OPSIN/RDKit/OCR merge"
        ),
    )
    parser.add_argument("pdf", help="Input PDF path")
    parser.add_argument("--backend", default="paddleocr_vl", choices=["paddleocr_vl", "mineru"])
    parser.add_argument("--output-root", default="", help="Optional runs root; default from settings")
    parser.add_argument("--max-sections", type=int, default=24, help="Max sections sent to LLM")
    parser.add_argument("--max-chars", type=int, default=5000, help="Max chars per section for LLM")
    parser.add_argument("--iupac-llm-concurrency", type=int, default=5, help="Concurrent LLM requests for IUPAC section extraction")
    parser.add_argument("--page-index", default="", help="Optional page selector, e.g. 28 or 27-30")
    parser.add_argument("--page-window", type=int, default=1, help="Include +/- pages around selected pages")
    parser.add_argument(
        "--opsin-jar-path",
        default="opsin-cli-2.9.0-jar-with-dependencies.jar",
        help="Path to OPSIN jar",
    )
    parser.add_argument("--java-path", default="", help="Optional java executable path")
    parser.add_argument("--disable-ocr", action="store_true", help="Disable OCR fallback in staged step")
    parser.add_argument(
        "--disable-final-llm",
        default="True",
        help="Disable LLM arbitration in staged step (IUPAC extraction still uses LLM)",
    )
    parser.add_argument("--enable-opsin-llm-repair", action="store_true", help="Enable one-shot LLM repair for OPSIN empty entries")
    parser.add_argument(
        "--opsin-repair-prompt-file",
        default="medchem_scout/prompts/extraction_prompts.yaml",
        help="Prompt file containing OPSIN_REPAIR_PROMPT and OPSIN_REPAIR_FEW_SHOT_EXAMPLES",
    )
    parser.add_argument("--opsin-repair-max", type=int, default=200, help="Max OPSIN empty entries to repair")
    parser.add_argument("--staged-progress-every", type=int, default=1, help="Print staged progress every N records")
    parser.add_argument("--staged-quiet-progress", action="store_true", help="Disable staged per-record progress logs")
    parser.add_argument(
        "--stop-after",
        default="all",
        choices=["all", "parse", "iupac"],
        help="Run until selected stage and stop",
    )
    parser.add_argument(
        "--name-only-policy",
        default="off",
        choices=["off", "split_missing_profile"],
        help="Split records into name-only list when iupac/formula/mz are all missing",
    )
    parser.add_argument(
        "--verbose-llm-progress",
        action="store_true",
        help="Print per-section IUPAC LLM progress",
    )
    return parser.parse_args()


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def parse_page_selector(expr: str) -> set[int]:
    pages: set[int] = set()
    if not expr.strip():
        return pages

    for token in expr.split(","):
        token = token.strip()
        if not token:
            continue
        if "-" in token:
            start_str, end_str = token.split("-", 1)
            start, end = int(start_str), int(end_str)
            if start > end:
                start, end = end, start
            for p in range(start, end + 1):
                pages.add(p)
        else:
            pages.add(int(token))
    return pages


def load_blocks_from_parse_output(parse_output_path: Path) -> list[DocumentBlock]:
    payload = load_json(parse_output_path)
    artifact = payload.get("parse_artifact", {})
    blocks = artifact.get("layout_blocks", []) if isinstance(artifact, dict) else []
    if not blocks:
        blocks = payload.get("layout_blocks", [])
    if not blocks:
        blocks = payload.get("parsed_document", {}).get("blocks", [])
    return [DocumentBlock.model_validate(item) for item in blocks if isinstance(item, dict)]


def run_iupac_extraction(
    pdf_path: Path,
    parse_output_path: Path,
    output_path: Path,
    pymupdf_output_dir: Path | None,
    max_sections: int,
    max_chars: int,
    llm_concurrency: int,
    page_index_expr: str,
    page_window: int,
    verbose_llm_progress: bool,
) -> dict[str, Any]:
    settings = Settings()
    if not settings.dashscope_api_key:
        raise RuntimeError("DASHSCOPE_API_KEY is missing; cannot run IUPAC LLM extraction")

    prompt_file = PROJECT_ROOT / "medchem_scout" / "prompts" / "extraction_prompts.yaml"
    prompt_loader = PromptLoader(prompt_file)
    llm_client = QwenLLMClient(settings)
    agent = IUPACExtractorAgent(llm_client=llm_client, prompt_loader=prompt_loader)

    blocks, pdf_diag = extract_pdf_text_blocks(pdf_path, output_dir=pymupdf_output_dir, settings=settings)
    print(
        json.dumps(
            {
                "stage": "iupac_pdf_text_extracted",
                "source_pdf": str(pdf_path),
                "page_count": pdf_diag.get("page_count", 0),
                "extracted_pages": pdf_diag.get("extracted_pages", 0),
                "empty_pages": pdf_diag.get("empty_pages", 0),
            },
            ensure_ascii=False,
        )
    )
    before_filter = len(blocks)
    selected = parse_page_selector(page_index_expr)
    if selected:
        expanded: set[int] = set(selected)
        window = max(page_window, 0)
        if window > 0:
            for p in list(selected):
                for q in range(p - window, p + window + 1):
                    if q > 0:
                        expanded.add(q)
        blocks = [b for b in blocks if b.page_index in expanded]
        print(
            json.dumps(
                {
                    "stage": "iupac_page_filter",
                    "selected_pages": sorted(expanded),
                    "blocks_before": before_filter,
                    "blocks_after": len(blocks),
                },
                ensure_ascii=False,
            )
        )

    def progress(event: dict[str, Any]) -> None:
        if not verbose_llm_progress:
            return
        tag = event.get("event", "")
        if tag == "planning":
            print(
                json.dumps(
                    {
                        "stage": "iupac_planning",
                        "section_count": event.get("section_count", 0),
                        "used_sections": event.get("used_sections", 0),
                    },
                    ensure_ascii=False,
                )
            )
            return
        if tag == "before_section":
            print(
                json.dumps(
                    {
                        "stage": "iupac_section_start",
                        "index": event.get("index", 0),
                        "total": event.get("total", 0),
                        "page_index": event.get("page_index", 0),
                        "heading": event.get("heading", ""),
                    },
                    ensure_ascii=False,
                )
            )
            return
        if tag == "after_section":
            print(
                json.dumps(
                    {
                        "stage": "iupac_section_done",
                        "index": event.get("index", 0),
                        "total": event.get("total", 0),
                        "page_index": event.get("page_index", 0),
                        "status": event.get("status", ""),
                        "records": event.get("records", 0),
                    },
                    ensure_ascii=False,
                )
            )
            return
        if tag == "done":
            print(
                json.dumps(
                    {
                        "stage": "iupac_done",
                        "records": event.get("records", 0),
                        "warnings": event.get("warnings", 0),
                        "section_count": event.get("section_count", 0),
                        "used_sections": event.get("used_sections", 0),
                    },
                    ensure_ascii=False,
                )
            )

    result = agent.run(
        blocks=blocks,
        max_sections=max(max_sections, 1),
        max_section_chars=max(max_chars, 1200),
        llm_concurrency=max(int(llm_concurrency or 1), 1),
        progress_hook=progress,
    )
    output_path.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    return result


def run_staged_resolution(
    iupac_json: Path,
    parse_layout_json: Path,
    output_dir: Path,
    opsin_jar_path: str,
    java_path: str,
    disable_ocr: bool,
    disable_final_llm: bool,
    enable_opsin_llm_repair: bool,
    opsin_repair_prompt_file: str,
    opsin_repair_max: int,
    staged_progress_every: int,
    staged_quiet_progress: bool,
) -> None:
    cmd = [
        sys.executable, "-m", "medchem_scout.pipelines.staged_structure",
        "--input-json",
        str(iupac_json),
        "--parse-layout",
        str(parse_layout_json),
        "--output-dir",
        str(output_dir),
        "--opsin-jar-path",
        opsin_jar_path,
    ]

    if java_path:
        cmd.extend(["--java-path", java_path])
    if disable_ocr:
        cmd.append("--disable-ocr")
    if disable_final_llm:
        cmd.append("--disable-llm")
    if enable_opsin_llm_repair:
        cmd.append("--enable-opsin-llm-repair")
        cmd.extend(["--opsin-repair-prompt-file", opsin_repair_prompt_file])
        cmd.extend(["--opsin-repair-max", str(max(opsin_repair_max, 0))])
    if staged_quiet_progress:
        cmd.append("--quiet-progress")
    cmd.extend(["--progress-every", str(max(staged_progress_every, 1))])

    print(json.dumps({"stage": "staged_start", "cmd": cmd}, ensure_ascii=False))
    subprocess.run(cmd, check=True, cwd=str(PROJECT_ROOT))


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

        # Page index backfill only when master lacks a valid value.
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
    filled_fields = 0

    for key, group in grouped.items():
        if not group:
            continue

        prefer_iupac = key[0] == "compound_name"
        master = _pick_best_record(group, prefer_iupac=prefer_iupac)
        master, filled = _merge_missing_fields(master, group)
        filled_fields += filled

        if len(group) > 1:
            groups_merged += 1
        merged_records.append(master)

    out = dict(iupac_result)
    out["records"] = merged_records
    stats = {
        "before_records": len(records),
        "after_records": len(merged_records),
        "groups_merged": groups_merged,
        "fields_filled": filled_fields,
    }
    return out, stats


def should_route_to_name_only(record: dict[str, Any]) -> bool:
    # Name-only rule: only route out when all three profile fields are missing.
    iupac_missing = _is_missing_text(record.get("iupac_name"))
    formula_missing = _is_missing_text(record.get("formula"))
    mz_val = _to_float_or_none(record.get("mz"))
    mz_missing = mz_val is None or mz_val <= 0.0
    return iupac_missing and formula_missing and mz_missing


def split_name_only_records(iupac_result: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    records = iupac_result.get("records", [])
    if not isinstance(records, list):
        records = []

    core_records: list[dict[str, Any]] = []
    name_only_records: list[dict[str, Any]] = []
    for rec in records:
        if not isinstance(rec, dict):
            continue
        if should_route_to_name_only(rec):
            name_only_records.append(rec)
        else:
            core_records.append(rec)

    core_payload = {
        "records": core_records,
        "warnings": list(iupac_result.get("warnings", [])) if isinstance(iupac_result.get("warnings", []), list) else [],
        "section_count": iupac_result.get("section_count", 0),
        "used_sections": iupac_result.get("used_sections", 0),
    }
    name_only_payload = {
        "records": name_only_records,
        "warnings": [],
        "section_count": iupac_result.get("section_count", 0),
        "used_sections": iupac_result.get("used_sections", 0),
    }
    return core_payload, name_only_payload


def export_compound_table(final_json: Path, csv_path: Path, name_only_records: list[dict[str, Any]] | None = None) -> int:
    payload = load_json(final_json) if final_json.exists() else {"records": []}
    records = payload.get("records", [])
    if not isinstance(records, list):
        records = []

    headers = [
        "compound_id",
        "compound_name",
        "page_index",
        "iupac_name",
        "formula",
        "mz_name",
        "mz",
        "adduct",
        "selected_smiles",
        "smiles_source",
        "reliability",
        "status",
        "review_required",
        "unreliable",
        "formula_from_smiles",
        "exact_mass_from_smiles",
        "mz_rel_pct",
        "mz_abs_error",
    ]

    csv_path.parent.mkdir(parents=True, exist_ok=True)
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=headers)
        writer.writeheader()
        for rec in records:
            final = rec.get("final", {}) if isinstance(rec, dict) else {}
            validation = final.get("validation", {}) if isinstance(final, dict) else {}
            row = {
                "compound_id": rec.get("compound_id", ""),
                "compound_name": rec.get("compound_name", ""),
                "page_index": rec.get("page_index", ""),
                "iupac_name": rec.get("iupac_name", ""),
                "formula": rec.get("formula", ""),
                "mz_name": rec.get("mz_name", ""),
                "mz": rec.get("mz", ""),
                "adduct": rec.get("adduct", ""),
                "selected_smiles": final.get("selected_smiles", ""),
                "smiles_source": final.get("smiles_source", ""),
                "reliability": final.get("reliability", ""),
                "status": rec.get("status", ""),
                "review_required": rec.get("review_required", ""),
                "unreliable": rec.get("unreliable", ""),
                "formula_from_smiles": validation.get("formula_from_smiles", ""),
                "exact_mass_from_smiles": validation.get("exact_mass_from_smiles", ""),
                "mz_rel_pct": validation.get("mz_rel_pct", ""),
                "mz_abs_error": validation.get("mz_abs_error", ""),
            }
            writer.writerow(row)

        for rec in (name_only_records or []):
            if not isinstance(rec, dict):
                continue
            writer.writerow(
                {
                    "compound_id": rec.get("compound_id", ""),
                    "compound_name": rec.get("compound_name", ""),
                    "page_index": rec.get("page_index", ""),
                    "iupac_name": rec.get("iupac_name", ""),
                    "formula": rec.get("formula", ""),
                    "mz_name": rec.get("mz_name", ""),
                    "mz": rec.get("mz", ""),
                    "adduct": rec.get("adduct", ""),
                    "selected_smiles": "",
                    "smiles_source": "name_only",
                    "reliability": "name_only",
                    "status": "name_only",
                    "review_required": False,
                    "unreliable": False,
                    "formula_from_smiles": "",
                    "exact_mass_from_smiles": "",
                    "mz_rel_pct": "",
                    "mz_abs_error": "",
                }
            )

    return len(records) + len(name_only_records or [])


def main() -> int:
    args = parse_args()
    t0 = time.perf_counter()

    pipeline_result = run_pipeline(
        pdf_path=args.pdf,
        backend=args.backend,
        output_root=args.output_root or None,
        mode="parse_only",
    )

    run_dir = Path(pipeline_result["run_dir"])
    steps_dir = run_dir / "steps"
    parse_layout_json = steps_dir / "02_parse_layout_output.json"
    iupac_json = steps_dir / "iupac_extraction_output.json"

    if args.stop_after == "parse":
        print(
            json.dumps(
                {
                    "stage": "stopped_after_parse",
                    "run_id": pipeline_result.get("run_id", ""),
                    "run_dir": str(run_dir),
                    "parse_layout_json": str(parse_layout_json),
                    "elapsed_s": round(time.perf_counter() - t0, 3),
                },
                ensure_ascii=False,
                indent=2,
            )
        )
        return 0

    print(json.dumps({"stage": "iupac_start", "parse_layout_json": str(parse_layout_json)}, ensure_ascii=False))
    iupac_result = run_iupac_extraction(
        pdf_path=Path(args.pdf).resolve(),
        parse_output_path=parse_layout_json,
        output_path=iupac_json,
        pymupdf_output_dir=steps_dir / "pymupdf_pages",
        max_sections=args.max_sections,
        max_chars=args.max_chars,
        llm_concurrency=args.iupac_llm_concurrency,
        page_index_expr=args.page_index,
        page_window=args.page_window,
        verbose_llm_progress=bool(args.verbose_llm_progress),
    )

    iupac_result, consolidate_stats = consolidate_iupac_records(iupac_result)
    iupac_json.write_text(json.dumps(iupac_result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"stage": "iupac_consolidate", **consolidate_stats}, ensure_ascii=False))

    iupac_core_json = steps_dir / "iupac_extraction_core.json"
    iupac_name_only_json = steps_dir / "iupac_extraction_name_only.json"
    name_only_records: list[dict[str, Any]] = []
    staged_input_json = iupac_json

    if args.name_only_policy == "split_missing_profile":
        core_payload, name_only_payload = split_name_only_records(iupac_result)
        iupac_core_json.write_text(json.dumps(core_payload, ensure_ascii=False, indent=2), encoding="utf-8")
        iupac_name_only_json.write_text(json.dumps(name_only_payload, ensure_ascii=False, indent=2), encoding="utf-8")
        staged_input_json = iupac_core_json
        name_only_records = name_only_payload.get("records", []) if isinstance(name_only_payload.get("records", []), list) else []
        print(
            json.dumps(
                {
                    "stage": "name_only_split",
                    "core_records": len(core_payload.get("records", [])),
                    "name_only_records": len(name_only_records),
                    "core_json": str(iupac_core_json),
                    "name_only_json": str(iupac_name_only_json),
                },
                ensure_ascii=False,
            )
        )

    if args.stop_after == "iupac":
        print(
            json.dumps(
                {
                    "stage": "stopped_after_iupac",
                    "run_id": pipeline_result.get("run_id", ""),
                    "run_dir": str(run_dir),
                    "iupac_extraction_json": str(iupac_json),
                    "staged_input_json": str(staged_input_json),
                    "elapsed_s": round(time.perf_counter() - t0, 3),
                },
                ensure_ascii=False,
                indent=2,
            )
        )
        return 0

    final_json = steps_dir / "final_structure_resolution.json"
    review_json = steps_dir / "human_review_queue.json"

    staged_input_payload = load_json(staged_input_json)
    staged_records = staged_input_payload.get("records", [])
    staged_count = len(staged_records) if isinstance(staged_records, list) else 0

    if staged_count == 0:
        empty_payload = {
            "summary": {
                "total": 0,
                "resolved": 0,
                "tentative": 0,
                "unresolved": 0,
                "review_required": 0,
            },
            "stages": {},
            "warnings": ["no_core_records_for_staged_resolution"],
            "records": [],
        }
        final_json.write_text(json.dumps(empty_payload, ensure_ascii=False, indent=2), encoding="utf-8")
        review_json.write_text(json.dumps({"records": []}, ensure_ascii=False, indent=2), encoding="utf-8")
        print(json.dumps({"stage": "staged_skipped", "reason": "no_core_records"}, ensure_ascii=False))
    else:
        run_staged_resolution(
            iupac_json=staged_input_json,
            parse_layout_json=parse_layout_json,
            output_dir=steps_dir,
            opsin_jar_path=args.opsin_jar_path,
            java_path=args.java_path,
            disable_ocr=bool(args.disable_ocr),
            disable_final_llm=bool(args.disable_final_llm),
            enable_opsin_llm_repair=bool(args.enable_opsin_llm_repair),
            opsin_repair_prompt_file=args.opsin_repair_prompt_file,
            opsin_repair_max=int(args.opsin_repair_max),
            staged_progress_every=int(args.staged_progress_every),
            staged_quiet_progress=bool(args.staged_quiet_progress),
        )

    table_csv = steps_dir / "compound_info_table.csv"
    count = export_compound_table(final_json=final_json, csv_path=table_csv, name_only_records=name_only_records)

    summary = {
        "run_id": pipeline_result.get("run_id", ""),
        "run_dir": str(run_dir),
        "parse_layout_json": str(parse_layout_json),
        "iupac_extraction_json": str(iupac_json),
        "staged_input_json": str(staged_input_json),
        "name_only_json": str(iupac_name_only_json) if args.name_only_policy == "split_missing_profile" else "",
        "final_structure_resolution_json": str(final_json),
        "compound_info_table_csv": str(table_csv),
        "record_count": count,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "notes": [
            "This path does not use free-text regex SMILES extraction from main binding_only.",
            f"IUPAC records extracted: {len(iupac_result.get('records', []))}",
        ],
    }
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""
python scripts/run_structure_pipeline_from_pdf.py pdf1zwjmc.pdf --backend mineru --max-sections 10 --page-index 15-16 
python scripts/run_structure_pipeline_from_pdf.py 41467_2025_61176_MOESM1.pdf --backend paddleocr_vl
"""
