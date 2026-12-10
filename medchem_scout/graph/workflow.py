from __future__ import annotations

import json
import logging
import random
import hashlib
from pathlib import Path
from typing import Any, Callable
from datetime import datetime

from langgraph.graph import END, StateGraph

from medchem_scout.agents.activity_extractor_agent import ActivityExtractorAgent
from medchem_scout.agents.layout_parser_agent import LayoutParserAgent
from medchem_scout.agents.literature_classifier_agent import LiteratureClassifierAgent
from medchem_scout.agents.verification_agent import VerificationAgent
from medchem_scout.clients.llm_client import QwenLLMClient
from medchem_scout.config.settings import Settings
from medchem_scout.core.prompt_loader import PromptLoader
from medchem_scout.core.schemas import ActivityRecord, CompoundRecord, DocumentBlock, PipelineResult
from medchem_scout.core.shared_utils import _dedupe, sync_parse_assets
from medchem_scout.core.tracing import PipelineTracer
from medchem_scout.graph.state import AgentState


def generate_run_id() -> str:
    # Format: YYYYMMDD_HHMMSS_3digitRandom
    ts = datetime.now().strftime("%Y%m%d_%H%M%S")
    suffix = random.randint(0, 999)
    return f"{ts}_{suffix:03d}"


logger = logging.getLogger(__name__)


def _normalize_mode(mode: str | None) -> str:
    normalized = (mode or "binding_only").strip().lower()
    if normalized not in {"parse_only", "binding_only", "full"}:
        return "binding_only"
    return normalized


def _stable_hash(payload: Any) -> str:
    encoded = json.dumps(payload, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(encoded.encode("utf-8")).hexdigest()


def _compute_doc_hash(pdf_path: str) -> str:
    path = Path(pdf_path)
    if path.exists() and path.is_file():
        hasher = hashlib.sha256()
        with path.open("rb") as f:
            while True:
                chunk = f.read(1024 * 1024)
                if not chunk:
                    break
                hasher.update(chunk)
        return hasher.hexdigest()
    return _stable_hash({"source": str(pdf_path)})


def _parser_config(settings: Settings, backend: str) -> tuple[str, dict[str, Any]]:
    backend_norm = (backend or "").strip().lower()
    if backend_norm == "mineru":
        return (
            settings.mineru_model_version,
            {
                "model_version": settings.mineru_model_version,
                "poll_interval_seconds": settings.mineru_poll_interval_seconds,
                "timeout_seconds": settings.mineru_timeout_seconds,
            },
        )
    if backend_norm == "paddleocr_vl":
        return (
            settings.paddle_model,
            {
                "model": settings.paddle_model,
                "poll_interval_seconds": settings.paddle_poll_interval_seconds,
                "timeout_seconds": settings.paddle_timeout_seconds,
            },
        )
    return ("unknown", {"backend": backend_norm})


def _normalize_layout_blocks(blocks: Any) -> list[dict[str, Any]]:
    if not isinstance(blocks, list):
        return []
    return [item for item in blocks if isinstance(item, dict)]


def _compact_parsed_document(parsed_document: Any, layout_blocks: list[dict[str, Any]], backend: str) -> dict[str, Any]:
    payload = parsed_document if isinstance(parsed_document, dict) else {}
    page_set = {int(b.get("page_index", 0) or 0) for b in layout_blocks if isinstance(b, dict)}

    pages_raw = payload.get("pages", 0)
    try:
        pages = int(pages_raw)
    except Exception:
        pages = 0
    if pages <= 0:
        pages = len(page_set)

    raw_payload = payload.get("raw_payload", {})
    if not isinstance(raw_payload, dict):
        raw_payload = {}

    warnings = payload.get("warnings", [])
    if not isinstance(warnings, list):
        warnings = []

    parser_backend = str(payload.get("parser_backend", "") or backend)
    return {
        "parser_backend": parser_backend,
        "pages": pages,
        "block_count": len(layout_blocks),
        "raw_payload": raw_payload,
        "warnings": warnings,
    }


def build_workflow(
    settings: Settings,
    tracer: PipelineTracer,
    layout_agent: LayoutParserAgent,
    classifier_agent: LiteratureClassifierAgent | None,
    activity_agent: ActivityExtractorAgent | None,
    verification_agent: VerificationAgent,
    llm_client: QwenLLMClient | None,
    prompt_loader: PromptLoader | None,
    mode: str,
):
    graph = StateGraph(AgentState)

    def ingest_node(state: AgentState) -> dict[str, Any]:
        return tracer.execute(
            "ingest",
            {
                "pdf_path": state["pdf_path"],
                "backend": state["backend"],
                "mode": state.get("mode", "binding_only"),
            },
            lambda: {"warnings": []},
        )

    def parse_layout_node(state: AgentState) -> dict[str, Any]:
        def _run() -> dict[str, Any]:
            backend = str(state["backend"])
            pdf_path = str(state["pdf_path"])

            doc_hash = _compute_doc_hash(pdf_path=pdf_path)
            model_version, parser_params = _parser_config(settings=settings, backend=backend)
            parser_params_hash = _stable_hash(parser_params)
            cache_key = _stable_hash(
                {
                    "doc_hash": doc_hash,
                    "backend": backend,
                    "parser_params_hash": parser_params_hash,
                    "model_version": model_version,
                }
            )

            run_dir = Path(state["run_dir"])
            cache_dir = run_dir.parent / "_parse_cache"
            cache_file = cache_dir / f"{cache_key}.json"
            if cache_file.exists():
                cached = json.loads(cache_file.read_text(encoding="utf-8"))
                cached_blocks = _normalize_layout_blocks(cached.get("layout_blocks", [])) if isinstance(cached, dict) else []
                if cached_blocks:
                    source_run_raw = str(cached.get("source_run_dir", "") or "").strip()
                    source_run_dir = Path(source_run_raw) if source_run_raw else run_dir
                    asset_sync = sync_parse_assets(source_run_dir=source_run_dir, target_run_dir=run_dir)
                    parsed_document = _compact_parsed_document(
                        parsed_document=cached.get("parsed_document", {}),
                        layout_blocks=cached_blocks,
                        backend=backend,
                    )
                    parse_artifact = {
                        "artifact_type": str(cached.get("artifact_type", "parse_layout") or "parse_layout"),
                        "artifact_version": str(cached.get("artifact_version", "1.0") or "1.0"),
                        "created_at": str(cached.get("created_at", datetime.utcnow().isoformat() + "Z") or datetime.utcnow().isoformat() + "Z"),
                        "backend": str(cached.get("backend", backend) or backend),
                        "model_version": cached.get("model_version", model_version),
                        "parser_params": cached.get("parser_params", parser_params) if isinstance(cached.get("parser_params", {}), dict) else parser_params,
                        "parser_params_hash": str(cached.get("parser_params_hash", parser_params_hash) or parser_params_hash),
                        "doc_hash": str(cached.get("doc_hash", doc_hash) or doc_hash),
                        "cache_key": str(cached.get("cache_key", cache_key) or cache_key),
                        "source_pdf": str(cached.get("source_pdf", pdf_path) or pdf_path),
                        "source_run_dir": str(source_run_dir),
                        "asset_sync": asset_sync,
                        "cache_hit": True,
                    }
                    warnings = list(parsed_document.get("warnings", [])) if isinstance(parsed_document.get("warnings", []), list) else []
                    warnings.append("parse_layout_cache_hit")
                    if str(asset_sync.get("status", "")) == "no_assets_found":
                        warnings.append("parse_layout_cache_hit_assets_missing")
                    return {
                        "parsed_document": parsed_document,
                        "parse_artifact": parse_artifact,
                        "layout_blocks": cached_blocks,
                        "warnings": warnings,
                    }

            parsed = layout_agent.run(
                pdf_path=Path(pdf_path),
                backend=backend,
                run_dir=run_dir,
            )

            layout_blocks = [b.model_dump(mode="json") for b in parsed.blocks]
            parsed_document_full = parsed.model_dump(mode="json")
            parsed_document = _compact_parsed_document(
                parsed_document=parsed_document_full,
                layout_blocks=layout_blocks,
                backend=backend,
            )
            parse_artifact = {
                "artifact_type": "parse_layout",
                "artifact_version": "1.0",
                "created_at": datetime.utcnow().isoformat() + "Z",
                "backend": backend,
                "model_version": model_version,
                "parser_params": parser_params,
                "parser_params_hash": parser_params_hash,
                "doc_hash": doc_hash,
                "cache_key": cache_key,
                "source_pdf": pdf_path,
                "source_run_dir": str(run_dir),
                "cache_hit": False,
            }

            cache_dir.mkdir(parents=True, exist_ok=True)
            cache_payload = dict(parse_artifact)
            cache_payload["layout_blocks"] = layout_blocks
            cache_payload["parsed_document"] = parsed_document
            cache_file.write_text(json.dumps(cache_payload, ensure_ascii=False, indent=2), encoding="utf-8")
            return {
                "parsed_document": parsed_document,
                "parse_artifact": parse_artifact,
                "layout_blocks": layout_blocks,
                "warnings": list(parsed_document.get("warnings", [])),
            }

        return tracer.execute(
            "parse_layout",
            {"pdf_path": state["pdf_path"], "backend": state["backend"]},
            _run,
        )

    def classify_literature_node(state: AgentState) -> dict[str, Any]:
        def _run() -> dict[str, Any]:
            blocks = state.get("layout_blocks", [])
            fallback = {
                "journal_family": "generic",
                "article_type": "unknown",
                "classification_confidence": 0.0,
                "classification_evidence": {},
                "route_decision": {
                    "journal_route": "generic",
                    "type_route": "unknown",
                    "route_version": "v1",
                    "structure_scope": ["synthesis", "experimental", "characterization", "supplementary"],
                    "activity_scope": ["results", "table", "figure", "supplementary", "bioactivity"],
                },
                "warnings": ["Classifier path disabled"],
            }

            if classifier_agent is None:
                return fallback

            payload = classifier_agent.run(
                blocks=[DocumentBlock.model_validate(b) for b in blocks],
            )
            return {
                "journal_family": str(payload.get("journal_family", "generic") or "generic"),
                "article_type": str(payload.get("article_type", "unknown") or "unknown"),
                "classification_confidence": float(payload.get("classification_confidence", 0.0) or 0.0),
                "classification_evidence": payload.get("classification_evidence", {}),
                "route_decision": payload.get(
                    "route_decision",
                    {
                        "journal_route": "generic",
                        "type_route": "unknown",
                        "route_version": "v1",
                        "structure_scope": ["synthesis", "experimental", "characterization", "supplementary"],
                        "activity_scope": ["results", "table", "figure", "supplementary", "bioactivity"],
                    },
                ),
                "warnings": payload.get("warnings", []),
            }

        return tracer.execute(
            "classify_literature",
            {"block_count": len(state.get("layout_blocks", []))},
            _run,
        )

    def page_scope_node(state: AgentState) -> dict[str, Any]:
        def _run() -> dict[str, Any]:
            from medchem_scout.agents.page_scope_agent import PageScopeAgent
            from medchem_scout.pipelines.full_from_parse import build_page_index, crop_ncb_blocks, filter_universal_noise

            blocks = state.get("layout_blocks", [])
            doc_blocks = [DocumentBlock.model_validate(b) for b in blocks]
            journal_family = state.get("journal_family", "generic")

            # Global noise filtering for References / Data Availability across all journals.
            doc_blocks = filter_universal_noise(doc_blocks)

            # NCB-specific section filtering and hard truncation.
            if journal_family == "ncb":
                doc_blocks = crop_ncb_blocks(doc_blocks)
                logger.info("ncb_page_scope_crop: %d→%d blocks", len(blocks), len(doc_blocks))
            run_dir = Path(state["run_dir"])
            steps_dir = run_dir / "steps"
            steps_dir.mkdir(parents=True, exist_ok=True)

            page_index_payload = build_page_index(
                blocks=doc_blocks,
                max_excerpt_chars=int(settings.page_scope_max_excerpt_chars or 800),
            )
            page_index_path = steps_dir / "page_index.json"
            page_index_path.write_text(json.dumps(page_index_payload, ensure_ascii=False, indent=2), encoding="utf-8")

            page_scope_agent = PageScopeAgent(
                llm_client=llm_client if settings.page_scope_enabled else None,
                prompt_loader=prompt_loader,
                settings=settings,
            )
            page_scope_payload = page_scope_agent.run(
                pages=page_index_payload.get("pages", []),
                total_pages=int(page_index_payload.get("total_pages", 0) or 0),
            )
            if not settings.page_scope_enabled:
                page_scope_payload.setdefault("warnings", []).append("page_scope_disabled")
            page_scope_path = steps_dir / "page_scope.json"
            page_scope_path.write_text(json.dumps(page_scope_payload, ensure_ascii=False, indent=2), encoding="utf-8")

            total_pages = int(page_index_payload.get("total_pages", 0) or 0)
            all_pages = set(range(1, total_pages + 1)) if total_pages > 0 else set()
            activity_pages = set(page_scope_payload.get("activity_scope", {}).get("expanded_pages", []) or [])
            iupac_pages = set(page_scope_payload.get("iupac_scope", {}).get("expanded_pages", []) or [])
            if not activity_pages:
                activity_pages = set(all_pages)

            iupac_skip = False
            if not iupac_pages:
                from medchem_scout.pipelines.full_from_parse import should_skip_extraction
                iupac_skip = should_skip_extraction(
                    page_scope_payload.get("iupac_scope", {}),
                    threshold=settings.page_scope_confidence_threshold,
                )
                if iupac_skip:
                    iupac_pages = set()
                else:
                    iupac_pages = set(all_pages)

            return {
                "activity_pages": sorted(activity_pages),
                "iupac_pages": sorted(iupac_pages),
                "iupac_skip": iupac_skip,
                "warnings": page_scope_payload.get("warnings", []),
            }

        return tracer.execute(
            "page_scope",
            {"block_count": len(state.get("layout_blocks", []))},
            _run,
        )

    def bind_compounds_node(state: AgentState) -> dict[str, Any]:
        from medchem_scout.pipelines.full_from_parse import (
            build_block_sample,
            consolidate_iupac_records,
            filter_blocks_by_pages,
            filter_universal_noise,
            route_iupac_blocks,
            run_iupac_extraction_from_parse,
            run_staged_structure_resolution,
        )

        def _prepare_bind_context():
            """Prepare bind-node context: load blocks, filter noise, build the index and route IUPAC blocks; formerly lines 372-410."""
            blocks = state.get("layout_blocks", [])
            doc_blocks = [DocumentBlock.model_validate(b) for b in blocks]
            journal_family = state.get("journal_family", "generic")

            # Global noise filtering for References / Data Availability across all journals.
            doc_blocks = filter_universal_noise(doc_blocks)
            run_dir = Path(state["run_dir"])
            steps_dir = run_dir / "steps"
            steps_dir.mkdir(parents=True, exist_ok=True)

            iupac_pages = set(state.get("iupac_pages", []) or [])
            iupac_skip = state.get("iupac_skip", False)

            iupac_blocks = filter_blocks_by_pages(doc_blocks, iupac_pages)

            iupac_blocks_path = steps_dir / "iupac_blocks_filtered.json"
            iupac_blocks_path.write_text(
                json.dumps(build_block_sample(iupac_blocks), ensure_ascii=False, indent=2),
                encoding="utf-8",
            )

            iupac_blocks, iupac_route_diag, iupac_route_warnings = route_iupac_blocks(
                blocks=iupac_blocks, journal_family=journal_family
            )
            iupac_output_path = steps_dir / "iupac_extraction_output.json"
            parse_path = steps_dir / "02_parse_layout_output.json"

            should_extract = (
                parse_path.exists()
                # Both public structure-producing modes must run the IUPAC route.
                # ``parse_then_structure`` is kept for compatibility with older
                # callers/checkpoints, while ``binding_only`` is the CLI default.
                and state.get("mode", "binding_only")
                in {"binding_only", "full", "parse_then_structure"}
                and not iupac_skip
                and bool(iupac_pages)
            )

            return {
                "doc_blocks": doc_blocks,
                "journal_family": journal_family,
                "run_dir": run_dir,
                "steps_dir": steps_dir,
                "iupac_pages": iupac_pages,
                "iupac_skip": iupac_skip,
                "iupac_blocks": iupac_blocks,
                "iupac_output_path": iupac_output_path,
                "parse_path": parse_path,
                "should_extract": should_extract,
                "warnings": list(iupac_route_warnings),
            }

        def _run_main_iupac_extraction(
            iupac_blocks, iupac_pages, iupac_output_path, steps_dir, run_dir
        ):
            """Extract main-document IUPAC names; formerly lines 412-438."""
            if llm_client is None or prompt_loader is None:
                raise RuntimeError("LLM client or prompt loader unavailable")
            llm_client.set_log_context(
                {
                    "script": "main",
                    "stage": "structure_iupac",
                    "run_id": state.get("run_id", ""),
                }
            )
            iupac_result = run_iupac_extraction_from_parse(
                pdf_path=Path(state.get("pdf_path")),
                pymupdf_output_dir=run_dir / "pymupdf_assets" if run_dir else None,
                blocks=iupac_blocks,
                llm_client=llm_client,
                prompt_loader=prompt_loader,
                output_path=iupac_output_path,
                max_sections=999,
                max_chars=5000,
                llm_concurrency=max(1, settings.iupac_llm_concurrency),
                page_filter=iupac_pages,
                settings=settings,
            )
            # Retain pre-consolidation records for building compound_page_map later.
            raw_main_records = list(iupac_result.get("records", []))
            iupac_result, consolidate_stats = consolidate_iupac_records(iupac_result)
            iupac_output_path.write_text(
                json.dumps(iupac_result, ensure_ascii=False, indent=2), encoding="utf-8"
            )
            return iupac_result, consolidate_stats, raw_main_records

        def _run_si_iupac_extraction(
            iupac_result, consolidate_stats, iupac_output_path, steps_dir, run_dir
        ):
            """Extract SI IUPAC names and merge them into main-document results; formerly lines 439-519."""
            si_iupac_pages_export: set[int] = set()
            warnings: list[str] = []
            raw_si_records: list[dict[str, Any]] = []

            si_blocks_path = state.get("si_blocks_path", "")
            if not si_blocks_path:
                return iupac_result, consolidate_stats, si_iupac_pages_export, warnings, raw_si_records

            try:
                from medchem_scout.pipelines.full_from_parse import build_page_index
                from medchem_scout.agents.page_scope_agent import PageScopeAgent

                si_blocks_raw = json.loads(Path(si_blocks_path).read_text(encoding="utf-8"))
                si_blocks_cfg = (
                    si_blocks_raw if isinstance(si_blocks_raw, list) else si_blocks_raw.get("blocks", [])
                )
                si_doc_blocks = [DocumentBlock.model_validate(b) for b in si_blocks_cfg]

                # 1. Run page_scope on SI to identify its IUPAC pages.
                si_page_index = build_page_index(si_doc_blocks, max_excerpt_chars=800)
                si_total = si_page_index.get("total_pages", 0)
                si_pages_list = si_page_index.get("pages", [])
                si_scope_agent = PageScopeAgent(
                    llm_client=llm_client if settings.page_scope_enabled else None,
                    prompt_loader=prompt_loader,
                    settings=settings,
                )
                si_scope_result = si_scope_agent.run(pages=si_pages_list, total_pages=si_total)

                # Persist SI page_scope results for auditing.
                si_steps_dir = run_dir / "si_steps"
                si_steps_dir.mkdir(parents=True, exist_ok=True)
                (si_steps_dir / "si_page_index.json").write_text(
                    json.dumps(si_page_index, ensure_ascii=False, indent=2), encoding="utf-8"
                )
                (si_steps_dir / "si_page_scope.json").write_text(
                    json.dumps(si_scope_result, ensure_ascii=False, indent=2), encoding="utf-8"
                )

                si_iupac_scope = si_scope_result.get("iupac_scope", {})
                si_iupac_pages_export = set(si_iupac_scope.get("expanded_pages", []) or [])
                if not si_iupac_pages_export:
                    from medchem_scout.pipelines.full_from_parse import should_skip_extraction

                    si_iupac_skip = should_skip_extraction(
                        si_iupac_scope,
                        threshold=settings.page_scope_confidence_threshold,
                    )
                    if si_iupac_skip:
                        si_iupac_pages_export = set()
                    else:
                        si_iupac_pages_export = set(range(1, si_total + 1)) if si_total > 0 else set()

                # 2. Filter SI blocks to the IUPAC pages and extract IUPAC names.
                si_iupac_blocks = [
                    b for b in si_doc_blocks if (b.page_index or 0) in si_iupac_pages_export
                ]
                if si_iupac_blocks:
                    from medchem_scout.agents.iupac_extractor_agent import IUPACExtractorAgent

                    si_agent = IUPACExtractorAgent(llm_client=llm_client, prompt_loader=prompt_loader)
                    llm_client.set_log_context(
                        {
                            "script": "main",
                            "stage": "si_iupac",
                            "run_id": state.get("run_id", ""),
                        }
                    )
                    si_iupac_result = si_agent.run(
                        blocks=si_iupac_blocks,
                        max_sections=999,
                        max_section_chars=5000,
                        llm_concurrency=max(1, settings.iupac_llm_concurrency),
                    )
                    si_records = (
                        si_iupac_result.get("records", [])
                        if isinstance(si_iupac_result, dict)
                        else []
                    )
                    # Retain original SI records for building compound_page_map later.
                    raw_si_records = list(si_records)
                    # 3. Merge SI IUPAC records into the main-article results.
                    existing_records = iupac_result.get("records", [])
                    new_records = existing_records + si_records
                    iupac_result["records"] = new_records
                    iupac_result["warnings"] = list(iupac_result.get("warnings", [])) + [
                        f"si_iupac: extracted {len(si_records)} records from SI pages {sorted(si_iupac_pages_export)}"
                    ]
                    # Consolidate again after merging SI records.
                    iupac_result, consolidate_stats = consolidate_iupac_records(iupac_result)
                    iupac_output_path.write_text(
                        json.dumps(iupac_result, ensure_ascii=False, indent=2), encoding="utf-8"
                    )
                    logger.info(
                        "si_iupac: %d SI records merged, total %d",
                        len(si_records),
                        len(new_records),
                    )
            except Exception as exc:
                warnings.append(f"SI IUPAC extraction failed: {exc}")
                logger.warning("si_iupac_failed: %s", exc)

            return iupac_result, consolidate_stats, si_iupac_pages_export, warnings, raw_si_records

        def _run_staged_resolution_and_convert(
            iupac_output_path, parse_path, steps_dir, run_dir, iupac_result, consolidate_stats,
            compound_page_map,
        ):
            """Run staged structure resolution and convert results to compounds; formerly lines 521-550."""
            llm_client.set_log_context(
                {
                    "script": "main",
                    "stage": "structure_staged",
                    "run_id": state.get("run_id", ""),
                }
            )
            staged_payload, staged_final_path, staged_review_path = run_staged_structure_resolution(
                input_json=iupac_output_path,
                parse_layout_json=parse_path,
                output_dir=steps_dir,
                run_root=run_dir,
                opsin_jar_path=settings.opsin_jar_path,
                java_path="",
                disable_ocr=not getattr(settings, "decimer_enabled", False),
                disable_llm=False,
                quiet_progress=True,
            )
            from medchem_scout.pipelines.full_from_parse import compounds_from_staged_payload

            compounds_raw, staged_convert_warnings = compounds_from_staged_payload(
                staged_payload, compound_page_map=compound_page_map
            )

            warnings: list[str] = []
            warnings.extend(list(iupac_result.get("warnings", [])))
            warnings.extend(list(staged_payload.get("warnings", [])))
            warnings.extend(staged_convert_warnings)

            structure_payload = {
                "mode": "staged_then_verify",
                "iupac_output_path": str(iupac_output_path),
                "staged_output_path": str(staged_final_path),
                "consolidate_stats": consolidate_stats,
            }
            return compounds_raw, structure_payload, warnings

        def _run() -> dict[str, Any]:
            ctx = _prepare_bind_context()
            warnings = ctx["warnings"]
            structure_payload: dict[str, Any] = {}
            compounds_raw: list[dict[str, Any]] = []
            si_iupac_pages_export: set[int] = set()

            if ctx["should_extract"]:
                try:
                    iupac_result, consolidate_stats, raw_main_records = _run_main_iupac_extraction(
                        ctx["iupac_blocks"],
                        ctx["iupac_pages"],
                        ctx["iupac_output_path"],
                        ctx["steps_dir"],
                        ctx["run_dir"],
                    )
                    (
                        iupac_result,
                        consolidate_stats,
                        si_iupac_pages_export,
                        si_warnings,
                        raw_si_records,
                    ) = _run_si_iupac_extraction(
                        iupac_result,
                        consolidate_stats,
                        ctx["iupac_output_path"],
                        ctx["steps_dir"],
                        ctx["run_dir"],
                    )
                    warnings.extend(si_warnings)

                    # Build the compound_id -> IUPAC source-page mapping.
                    from medchem_scout.pipelines.full_from_parse import _build_compound_page_map
                    compound_page_map = _build_compound_page_map(
                        raw_main_records + raw_si_records
                    )

                    compounds_raw, structure_payload, staged_warnings = (
                        _run_staged_resolution_and_convert(
                            ctx["iupac_output_path"],
                            ctx["parse_path"],
                            ctx["steps_dir"],
                            ctx["run_dir"],
                            iupac_result,
                            consolidate_stats,
                            compound_page_map,
                        )
                    )
                    warnings.extend(staged_warnings)
                except Exception as exc:
                    warnings.append(f"Staged resolution failed: {exc}")
                    compounds_raw = []
            elif ctx["iupac_skip"]:
                warnings.append(
                    "iupac_extraction_skipped: no IUPAC pages "
                    f"(confidence < threshold={settings.page_scope_confidence_threshold})"
                )
            else:
                compounds_raw = []

            if not compounds_raw:
                warnings.append(
                    "no_compound_fallback_disabled: staged_structure_resolution returned no compounds "
                    "— COMPOUND_PATTERNS regex fallback disabled to prevent noise"
                )

            return {
                "compounds": compounds_raw,
                "warnings": warnings,
                "structure_payload": structure_payload,
                "si_iupac_pages": sorted(si_iupac_pages_export),
            }

        return tracer.execute(
            "bind_compounds",
            {"block_count": len(state.get("layout_blocks", []))},
            _run,
        )

    def extract_activity_node(state: AgentState) -> dict[str, Any]:
        def _run() -> dict[str, Any]:
            if activity_agent is None:
                return {"activity_records": [], "warnings": ["Activity path disabled in current mode"]}

            from medchem_scout.pipelines.full_from_parse import (
                build_block_sample,
                crop_ncb_blocks,
                filter_blocks_by_pages,
                filter_universal_noise,
            )

            blocks = state.get("layout_blocks", [])
            journal_family = state.get("journal_family", "generic")
            doc_blocks = [DocumentBlock.model_validate(b) for b in blocks]

            # Global noise filtering for References / Data Availability across all journals.
            doc_blocks = filter_universal_noise(doc_blocks)

            # NCB-specific section filtering and hard truncation.
            if journal_family == "ncb":
                doc_blocks = crop_ncb_blocks(doc_blocks)
                logger.info("ncb_activity_crop: %d→%d blocks", len(blocks), len(doc_blocks))

            activity_pages = set(state.get("activity_pages", []) or [])
            if activity_pages:
                doc_blocks = filter_blocks_by_pages(doc_blocks, activity_pages)

            # Persist activity_blocks_filtered.json consistently with run_full_from_parse.py.
            run_dir = Path(state.get("run_dir", ""))
            steps_dir = run_dir / "steps"
            steps_dir.mkdir(parents=True, exist_ok=True)
            activity_blocks_path = steps_dir / "activity_blocks_filtered.json"
            activity_blocks_path.write_text(
                json.dumps(build_block_sample(doc_blocks), ensure_ascii=False, indent=2),
                encoding="utf-8",
            )

            activities_payload = activity_agent.run(
                blocks=doc_blocks,
                article_type=state.get("article_type", "unknown"),
                journal_family=state.get("journal_family", "generic"),
                route_decision=state.get("route_decision", {}),
                run_dir=state.get("run_dir", ""),
            )
            return {
                "activity_records": [a.model_dump(mode="json") for a in activities_payload.get("activities", [])],
                "warnings": activities_payload.get("warnings", []),
            }

        return tracer.execute(
            "extract_activity",
            {
                "block_count": len(state.get("layout_blocks", [])),
            },
            _run,
        )

    def merge_node(state: AgentState) -> dict[str, Any]:
        def _run() -> dict[str, Any]:
            compound_index: dict[str, CompoundRecord] = {}
            for item in state.get("compounds", []):
                c = CompoundRecord.model_validate(item)
                compound_index[c.compound_id] = c

            for item in state.get("activity_records", []):
                act = ActivityRecord.model_validate(item)
                cid = act.compound_id.strip() if act.compound_id else ""
                cname = act.compound_name.strip() if act.compound_name else ""
                if (not cid or cid.upper() == "NA") and cname:
                    cid = cname
                if not cid or cid.upper() == "NA":
                    cid = "UNASSIGNED"
                # Cross-match activity records whose compound_id matches no IUPAC compound:
                # try compound_name as an alternative key when the LLM inconsistently puts the trivial name
                # in compound_id and the index number in compound_name.
                if cid not in compound_index and cname and cname != cid and cname in compound_index:
                    cid = cname
                if cid not in compound_index:
                    compound_index[cid] = CompoundRecord(compound_id=cid)
                compound_index[cid].activities.append(act)

            result = PipelineResult(
                run_id=state["run_id"],
                backend=state["backend"],
                compounds=list(compound_index.values()),
                warnings=_dedupe(state.get("warnings", [])),
                traces=list(tracer.records),
            )
            payload = result.model_dump(mode="json")
            payload["journal_family"] = state.get("journal_family", "generic")
            payload["article_type"] = state.get("article_type", "unknown")
            payload["classification_confidence"] = state.get("classification_confidence", 0.0)
            payload["classification_evidence"] = state.get("classification_evidence", {})
            payload["route_decision"] = state.get(
                "route_decision",
                {
                    "journal_route": "generic",
                    "type_route": "unknown",
                    "route_version": "v1",
                    "structure_scope": ["synthesis", "experimental", "characterization", "supplementary"],
                    "activity_scope": ["results", "table", "figure", "supplementary", "bioactivity"],
                },
            )
            return {"final_payload": payload}

        return tracer.execute(
            "merge_records",
            {
                "compound_count": len(state.get("compounds", [])),
                "activity_count": len(state.get("activity_records", [])),
            },
            _run,
        )

    def smiles_backfill_node(state: AgentState) -> dict[str, Any]:
        def _run() -> dict[str, Any]:
            if not getattr(settings, "smiles_backfill_enabled", True):
                return {"warnings": ["smiles_backfill_disabled"]}

            if llm_client is None or prompt_loader is None:
                return {"warnings": ["smiles_backfill_skipped: missing LLM client or prompt loader"]}

            payload = dict(state.get("final_payload", {}))
            compounds = payload.get("compounds", [])
            if not compounds:
                return {}

            from medchem_scout.agents.smiles_backfill_agent import SmilesBackfillAgent

            agent = SmilesBackfillAgent(llm_client=llm_client, prompt_loader=prompt_loader)

            try:
                llm_client.set_log_context({
                    "script": "main", "stage": "smiles_backfill",
                    "run_id": state.get("run_id", ""),
                })
            except Exception:
                pass

            iupac_pages = state.get("iupac_pages", []) or []
            si_iupac_pages = state.get("si_iupac_pages", []) or []
            si_blocks_path = state.get("si_blocks_path", "") or ""

            result = agent.run(
                final_compounds=compounds,
                layout_blocks=state.get("layout_blocks", []),
                iupac_pages=iupac_pages,
                si_iupac_pages=si_iupac_pages,
                si_blocks_path=si_blocks_path,
            )

            payload["compounds"] = result["compounds"]
            diag = result.get("backfill_diagnostics", {})
            payload["backfill_diagnostics"] = diag

            # Persist diagnostics
            run_dir = Path(state["run_dir"])
            steps_dir = run_dir / "steps"
            steps_dir.mkdir(parents=True, exist_ok=True)
            (steps_dir / "backfill_diagnostics.json").write_text(
                json.dumps(diag, ensure_ascii=False, indent=2), encoding="utf-8"
            )

            backfill_warnings: list[str] = []
            total = diag.get("total_missing", 0)
            backfilled = diag.get("backfilled_iupac", 0) + diag.get("backfilled_pubchem", 0)
            if backfilled > 0:
                backfill_warnings.append(
                    f"smiles_backfill: resolved {backfilled}/{total} missing SMILES"
                )
            still = diag.get("still_missing", 0)
            if still > 0:
                backfill_warnings.append(
                    f"smiles_backfill: {still} compounds still missing SMILES after backfill"
                )

            return {
                "final_payload": payload,
                "warnings": backfill_warnings,
            }

        return tracer.execute(
            "smiles_backfill",
            {"compound_count": len(state.get("final_payload", {}).get("compounds", []))},
            _run,
        )

    def quality_gate_node(state: AgentState) -> dict[str, Any]:
        def _run() -> dict[str, Any]:
            payload = dict(state.get("final_payload", {}))
            quality_warnings: list[str] = []
            compounds = payload.get("compounds", [])

            active_mode = state.get("mode", "binding_only")
            if active_mode != "parse_only" and not compounds:
                quality_warnings.append("No compounds in final payload")

            for c in compounds:
                activities = c.get("activities", [])

                if active_mode in {"binding_only", "full"} and not c.get("smiles"):
                    quality_warnings.append(f"Missing SMILES for compound: {c.get('compound_id', 'unknown')}")

                if active_mode == "full":
                    if not activities:
                        quality_warnings.append(f"No activities for compound: {c.get('compound_id', 'unknown')}")
                    if not getattr(settings, "skip_activity_context", False):
                        for a in activities:
                            if not a.get("original_sentence") and not a.get("context"):
                                quality_warnings.append(
                                    f"Missing evidence sentence for activity in compound {c.get('compound_id', 'unknown')}"
                                )

            payload["warnings"] = _dedupe(payload.get("warnings", []) + quality_warnings)
            return {"final_payload": payload, "warnings": quality_warnings}

        return tracer.execute(
            "quality_gate",
            {"final_compounds": len(state.get("final_payload", {}).get("compounds", []))},
            _run,
        )

    def export_node(state: AgentState) -> dict[str, Any]:
        def _run() -> dict[str, Any]:
            payload = dict(state.get("final_payload", {}))
            if not payload:
                payload = {
                    "run_id": state.get("run_id", ""),
                    "backend": state.get("backend", ""),
                    "mode": state.get("mode", "binding_only"),
                    "parsed_document": state.get("parsed_document", {}),
                    "parse_artifact": state.get("parse_artifact", {}),
                    "journal_family": state.get("journal_family", "generic"),
                    "article_type": state.get("article_type", "unknown"),
                    "classification_confidence": state.get("classification_confidence", 0.0),
                    "classification_evidence": state.get("classification_evidence", {}),
                    "route_decision": state.get(
                        "route_decision",
                        {
                            "journal_route": "generic",
                            "type_route": "unknown",
                            "route_version": "v1",
                            "structure_scope": ["synthesis", "experimental", "characterization", "supplementary"],
                            "activity_scope": ["results", "table", "figure", "supplementary", "bioactivity"],
                        },
                    ),
                    "warnings": _dedupe(state.get("warnings", [])),
                }
            payload["traces"] = [r.model_dump(mode="json") for r in tracer.records]
            output_path = Path(state["run_dir"]) / "final_output.json"
            output_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
            return {"output_path": str(output_path)}

        return tracer.execute(
            "export_json",
            {"run_dir": state["run_dir"]},
            _run,
        )

    graph.add_node("ingest", ingest_node)
    graph.add_node("parse_layout", parse_layout_node)
    graph.add_node("classify_literature", classify_literature_node)
    graph.add_node("page_scope", page_scope_node)
    graph.add_node("bind_compounds", bind_compounds_node)
    graph.add_node("extract_activity", extract_activity_node)
    graph.add_node("merge", merge_node)
    graph.add_node("smiles_backfill", smiles_backfill_node)
    graph.add_node("quality_gate", quality_gate_node)
    graph.add_node("export", export_node)

    graph.set_entry_point("ingest")
    graph.add_edge("ingest", "parse_layout")
    graph.add_edge("parse_layout", "classify_literature")
    graph.add_edge("classify_literature", "page_scope")

    if mode == "parse_only":
        graph.add_edge("page_scope", "export")
    elif mode == "binding_only":
        graph.add_edge("page_scope", "bind_compounds")
        graph.add_edge("bind_compounds", "merge")
        graph.add_edge("merge", "smiles_backfill")
        graph.add_edge("smiles_backfill", "quality_gate")
        graph.add_edge("quality_gate", "export")
    else:
        graph.add_edge("page_scope", "bind_compounds")
        graph.add_edge("page_scope", "extract_activity")
        graph.add_edge(["bind_compounds", "extract_activity"], "merge")
        graph.add_edge("merge", "smiles_backfill")
        graph.add_edge("smiles_backfill", "quality_gate")
        graph.add_edge("quality_gate", "export")

    graph.add_edge("export", END)

    return graph.compile()


def run_pipeline(
    pdf_path: str,
    backend: str | None = None,
    output_root: str | None = None,
    mode: str | None = None,
    si_blocks_path: str = "",
    quiet: bool = False,
    should_abort: Callable[[], bool] | None = None,
) -> dict[str, str]:
    settings = Settings()
    run_id = generate_run_id()
    run_root = Path(output_root) if output_root else settings.output_root
    run_dir = run_root / run_id
    run_dir.mkdir(parents=True, exist_ok=True)
    steps_dir = run_dir / "steps"
    steps_dir.mkdir(parents=True, exist_ok=True)

    active_mode = _normalize_mode(mode or settings.pipeline_mode)

    prompt_file = Path(__file__).resolve().parents[1] / "prompts" / "extraction_prompts.yaml"
    tracer = PipelineTracer(run_dir=run_dir, enable_dump=settings.enable_intermediate_dump, quiet=quiet)

    layout_agent = LayoutParserAgent(settings, quiet=quiet, should_abort=should_abort)
    prompt_loader = PromptLoader(prompt_file)
    llm_client: QwenLLMClient | None = (
        QwenLLMClient(settings, should_abort=should_abort) if settings.dashscope_api_key else None
    )
    if llm_client is not None:
        llm_log = steps_dir / "full_llm_logs.jsonl"
        llm_client.set_log_file(llm_log)
        llm_client.set_log_context({"script": "main", "run_id": run_id})

    classifier_agent = LiteratureClassifierAgent(
        llm_client=llm_client,
        prompt_loader=prompt_loader,
        settings=settings,
    )

    activity_agent: ActivityExtractorAgent | None = None
    if active_mode == "full":
        activity_agent = ActivityExtractorAgent(llm_client=llm_client, prompt_loader=prompt_loader, settings=settings)
    verification_agent = VerificationAgent(settings=settings)

    workflow = build_workflow(
        settings=settings,
        tracer=tracer,
        layout_agent=layout_agent,
        classifier_agent=classifier_agent,
        activity_agent=activity_agent,
        verification_agent=verification_agent,
        llm_client=llm_client,
        prompt_loader=prompt_loader,
        mode=active_mode,
    )

    initial_state: AgentState = {
        "run_id": run_id,
        "pdf_path": str(pdf_path),
        "backend": backend or settings.parser_backend,
        "mode": active_mode,
        "run_dir": str(run_dir),
        "si_blocks_path": si_blocks_path,
        "parse_artifact": {},
        "journal_family": "generic",
        "article_type": "unknown",
        "classification_confidence": 0.0,
        "classification_evidence": {},
        "route_decision": {
            "journal_route": "generic",
            "type_route": "unknown",
            "route_version": "v1",
            "structure_scope": ["synthesis", "experimental", "characterization", "supplementary"],
            "activity_scope": ["results", "table", "figure", "supplementary", "bioactivity"],
        },
        "warnings": [],
    }

    final_state = workflow.invoke(initial_state)
    summary_path = tracer.finalize(
        extra={
            "output_path": final_state.get("output_path", ""),
            "mode": active_mode,
        }
    )

    structure_timing_path = steps_dir / "structure_timing_summary.json"
    structure_timing_summary: dict[str, Any] = {}
    if structure_timing_path.exists():
        try:
            structure_timing_summary = json.loads(structure_timing_path.read_text(encoding="utf-8"))
        except Exception:
            structure_timing_summary = {"error": "failed_to_load_structure_timing_summary"}

    main_step_timings = [
        {
            "step_index": record.step_index,
            "step_name": record.step_name,
            "duration_ms": record.duration_ms,
            "status": record.status,
        }
        for record in tracer.records
    ]
    full_timing_summary = {
        "generated_at": datetime.utcnow().isoformat() + "Z",
        "mode": active_mode,
        "backend": backend or settings.parser_backend,
        "total_duration_ms": round(sum(record.duration_ms for record in tracer.records), 3),
        "step_timings": main_step_timings,
        "module_timings_ms": {record.step_name: record.duration_ms for record in tracer.records},
        "structure_timing_path": str(structure_timing_path),
        "structure_timing_summary": structure_timing_summary,
        "trace_summary_path": str(summary_path),
        "output_path": str(final_state.get("output_path", "")),
    }
    timing_summary_path = steps_dir / "timing_summary.json"
    timing_summary_path.write_text(json.dumps(full_timing_summary, ensure_ascii=False, indent=2), encoding="utf-8")

    return {
        "run_id": run_id,
        "mode": active_mode,
        "run_dir": str(run_dir),
        "output_path": str(final_state.get("output_path", "")),
        "trace_summary_path": str(summary_path),
        "timing_summary_path": str(timing_summary_path),
    }
