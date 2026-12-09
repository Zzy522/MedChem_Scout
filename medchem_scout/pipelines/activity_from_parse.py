from __future__ import annotations

import argparse
import json
import random
import sys
import time
from datetime import datetime
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[2]

from medchem_scout.agents.activity_extractor_agent import ActivityExtractorAgent
from medchem_scout.agents.literature_classifier_agent import LiteratureClassifierAgent
from medchem_scout.clients.llm_client import QwenLLMClient
from medchem_scout.config.settings import Settings
from medchem_scout.core.prompt_loader import PromptLoader
from medchem_scout.core.schemas import DocumentBlock


def generate_run_id() -> str:
    ts = datetime.now().strftime("%Y%m%d_%H%M%S")
    suffix = random.randint(0, 999)
    return f"{ts}_{suffix:03d}"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run activity-only extraction from parse artifact JSON")
    parser.add_argument("parse_json", help="Path to 02_parse_layout_output.json")
    parser.add_argument("--output", default="test_activity_output.json", help="Output path for activity result JSON")
    parser.add_argument(
        "--backend",
        default="",
        choices=["", "paddleocr_vl", "mineru"],
        help="Override parser backend if parse artifact does not contain one",
    )
    return parser.parse_args()


def load_json(path: Path) -> dict[str, Any]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError(f"JSON root must be object: {path}")
    return payload


def _dedupe(items: list[str]) -> list[str]:
    seen: set[str] = set()
    out: list[str] = []
    for item in items:
        if item in seen:
            continue
        seen.add(item)
        out.append(item)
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


def main() -> int:
    args = parse_args()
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

    settings = Settings()
    prompt_file = Path(__file__).resolve().parents[2] / "medchem_scout" / "prompts" / "extraction_prompts.yaml"
    prompt_loader = PromptLoader(prompt_file)
    llm_client: QwenLLMClient | None = QwenLLMClient(settings) if settings.dashscope_api_key else None
    llm_log_path = ""
    if llm_client is not None:
        llm_log = parse_path.parent / f"activity_llm_logs_{datetime.now().strftime('%Y%m%d_%H%M%S_%f')}.jsonl"
        llm_client.set_log_file(llm_log)
        llm_log_path = llm_client.get_log_file()
        llm_client.set_log_context(
            {
                "script": "run_activity_from_parse",
                "parse_input": str(parse_path),
            }
        )

    classifier = LiteratureClassifierAgent(llm_client=llm_client, prompt_loader=prompt_loader, settings=settings)
    activity_agent = ActivityExtractorAgent(llm_client=llm_client, prompt_loader=prompt_loader, settings=settings)

    classify_start = time.perf_counter()
    if llm_client is not None:
        llm_client.set_log_context(
            {
                "script": "run_activity_from_parse",
                "stage": "classify",
                "parse_input": str(parse_path),
            }
        )
    classify_payload = classifier.run(blocks=blocks)
    timings_ms["classify"] = round((time.perf_counter() - classify_start) * 1000.0, 3)

    extract_start = time.perf_counter()
    if llm_client is not None:
        llm_client.set_log_context(
            {
                "script": "run_activity_from_parse",
                "stage": "extract_activity",
                "parse_input": str(parse_path),
            }
        )
    activity_payload = activity_agent.run(
        blocks=blocks,
        article_type=str(classify_payload.get("article_type", "unknown") or "unknown"),
        journal_family=str(classify_payload.get("journal_family", "generic") or "generic"),
        route_decision=classify_payload.get("route_decision", {}),
    )
    timings_ms["extract_activity"] = round((time.perf_counter() - extract_start) * 1000.0, 3)

    diagnostics = activity_payload.get("diagnostics", {}) if isinstance(activity_payload, dict) else {}

    output_payload: dict[str, Any] = {
        "run_id": generate_run_id(),
        "mode": "activity_only_from_parse",
        "backend": backend,
        "parse_input": str(parse_path),
        "parse_artifact": payload.get("parse_artifact", {}),
        "journal_family": str(classify_payload.get("journal_family", "generic") or "generic"),
        "article_type": str(classify_payload.get("article_type", "unknown") or "unknown"),
        "classification_confidence": float(classify_payload.get("classification_confidence", 0.0) or 0.0),
        "classification_evidence": classify_payload.get("classification_evidence", {}),
        "route_decision": classify_payload.get("route_decision", {}),
        "activity_records": [a.model_dump(mode="json") for a in activity_payload.get("activities", [])],
        "activity_diagnostics": diagnostics,
        "candidate_stats": {
            "candidate_count": int(diagnostics.get("candidate_count", 0) or 0),
            "selected_count": int(diagnostics.get("selected_count", 0) or 0),
            "llm_calls": int(diagnostics.get("llm_calls", 0) or 0),
        },
        "llm_log_path": llm_log_path,
        "warnings": _dedupe(
            list(classify_payload.get("warnings", [])) +
            list(activity_payload.get("warnings", []))
        ),
    }

    out_path = Path(args.output).resolve() if args.output else parse_path.parent / "activity_from_parse_output.json"

    output_payload["timings_ms"] = {
        "load_json_and_blocks": timings_ms.get("load_json_and_blocks", 0.0),
        "classify": timings_ms.get("classify", 0.0),
        "extract_activity": timings_ms.get("extract_activity", 0.0),
        "write_output": 0.0,
        "total": 0.0,
    }

    write_start = time.perf_counter()
    out_path.write_text(json.dumps(output_payload, ensure_ascii=False, indent=2), encoding="utf-8")
    timings_ms["write_output"] = round((time.perf_counter() - write_start) * 1000.0, 3)
    timings_ms["total"] = round((time.perf_counter() - total_start) * 1000.0, 3)

    output_payload["timings_ms"] = {
        "load_json_and_blocks": timings_ms.get("load_json_and_blocks", 0.0),
        "classify": timings_ms.get("classify", 0.0),
        "extract_activity": timings_ms.get("extract_activity", 0.0),
        "write_output": timings_ms.get("write_output", 0.0),
        "total": timings_ms.get("total", 0.0),
    }
    out_path.write_text(json.dumps(output_payload, ensure_ascii=False, indent=2), encoding="utf-8")

    print(
        json.dumps(
            {
                "run_id": output_payload["run_id"],
                "mode": output_payload["mode"],
                "backend": backend,
                "article_type": output_payload["article_type"],
                "activity_count": len(output_payload.get("activity_records", [])),
                "candidate_count": int(output_payload.get("candidate_stats", {}).get("candidate_count", 0) or 0),
                "selected_count": int(output_payload.get("candidate_stats", {}).get("selected_count", 0) or 0),
                "llm_calls": int(output_payload.get("candidate_stats", {}).get("llm_calls", 0) or 0),
                "warnings": len(output_payload.get("warnings", [])),
                "timings_ms": output_payload.get("timings_ms", {}),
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
"""
python run_activity_from_parse.py path/to/02_parse_layout_output.json --output path/to/activity_from_parse_output.json --backend paddleocr_vl
python run_activity_from_parse.py runs/20260417_220554_506/steps/02_parse_layout_output.json --output testpath --backend mineru
"""
