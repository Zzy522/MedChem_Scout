from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from medchem_scout.agents.activity_extractor_agent import ActivityExtractorAgent
from medchem_scout.clients.llm_client import QwenLLMClient
from medchem_scout.config.settings import Settings
from medchem_scout.core.prompt_loader import PromptLoader
from medchem_scout.core.schemas import DocumentBlock


ALLOWED_TYPES = {"degrader", "inhibitor", "agonist"}
PROMPT_KEYS = {
    "degrader": "ACTIVITY_EXTRACT_PROMPT_DEGRADER",
    "inhibitor": "ACTIVITY_EXTRACT_PROMPT_INHIBITOR",
    "agonist": "ACTIVITY_EXTRACT_PROMPT_AGONIST",
}
EXPECTED_FIELDS = {
    "degrader": [
        "compound_id", "compound_name", "recruiting_protein", "primary_target",
        "cell_type", "dc50", "dmax", "ternary_kd", "other_targets", "pk", "page_index",
    ],
    "inhibitor": [
        "compound_id", "compound_name", "primary_target", "ic50_biochemical", "ki",
        "kd", "ic50_cellular", "emax_inhibition", "pk", "page_index",
    ],
    "agonist": [
        "compound_id", "compound_name", "primary_target", "ec50", "emax_activation",
        "kd", "other_targets", "pk", "page_index",
    ],
}
CSV_FIELDS = [
    "article_uid", "source_row_number", "sample_id", "journal", "article_type",
    "compound_id", "compound_name", "target", "metric_name", "extracted_value",
    "unit", "page_index", "recruiting_protein", "cell_type", "notes",
    "provider", "model_id", "api_mode", "prompt_variant", "table_boost",
    "parse_input", "parse_sha256", "prompt_sha256",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Run a three-class activity ablation from cached parse JSON and write one "
            "claim-level CSV. Literature classification is deliberately bypassed."
        )
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--parse-json", help="One cached parse JSON artifact")
    source.add_argument(
        "--parse-root",
        help="Batch root containing <dataset>/<sample_id>/main_parse_layout_output.json",
    )
    parser.add_argument(
        "--manifest",
        default=str(PROJECT_ROOT / "outputs" / "benchmark_release_20260907" / "activity" / "article_metrics.csv"),
        help="Frozen benchmark manifest/metrics CSV used with --parse-root",
    )
    parser.add_argument("--split", default="test", help="Manifest split to run (default: test)")
    parser.add_argument(
        "--article-type",
        choices=sorted(ALLOWED_TYPES),
        help="Required with --parse-json; ignored for manifest batches",
    )
    parser.add_argument("--article-uid", default="", help="Identifier for a single parse run")
    parser.add_argument("--sample-id", default="", help="Sample identifier for a single parse run")
    parser.add_argument("--journal", default="", help="Journal label for a single parse run")
    parser.add_argument(
        "--article-uids",
        default="",
        help="Optional comma-separated article_uid allowlist for smoke or resumed runs",
    )
    parser.add_argument(
        "--prompt-file",
        default=str(PROJECT_ROOT / "medchem_scout" / "prompts" / "extraction_prompts_noexp.yaml"),
    )
    parser.add_argument(
        "--variant",
        choices=["noexp", "expert"],
        default="noexp",
        help="Records the arm and enables schema-only validation for noexp",
    )
    parser.add_argument("--output", default="noexp.csv", help="Combined claim-level CSV")
    parser.add_argument("--checkpoint-dir", default="", help="Per-article JSON directory")
    parser.add_argument("--max-workers", type=int, default=1, help="Concurrent articles")
    parser.add_argument("--timeout", type=float, default=300.0, help="Per-attempt LLM timeout in seconds")
    parser.add_argument("--temperature", type=float, default=0.0, help="Activity extraction temperature")
    parser.add_argument("--force", action="store_true", help="Ignore compatible checkpoints")
    parser.add_argument("--dry-run", action="store_true", help="Validate and list jobs without LLM calls")
    parser.add_argument("--table-boost", dest="table_boost", action="store_true", default=True)
    parser.add_argument("--no-table-boost", dest="table_boost", action="store_false")
    parser.add_argument("--provider", choices=["default", "tokenhub", "gpugeek"], default="default")
    parser.add_argument("--model", default="", help="Explicit model id; required for cross-model runs")
    parser.add_argument(
        "--api-mode", choices=["chat_completions", "responses"], default="chat_completions"
    )
    parser.add_argument("--stream", action="store_true", help="Stream Chat Completions and aggregate final text")
    return parser.parse_args()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_json(path: Path) -> dict[str, Any]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError(f"JSON root must be an object: {path}")
    return payload


def load_blocks(payload: dict[str, Any]) -> list[DocumentBlock]:
    blocks = payload.get("layout_blocks")
    if not isinstance(blocks, list) or not blocks:
        artifact = payload.get("parse_artifact")
        blocks = artifact.get("layout_blocks") if isinstance(artifact, dict) else None
    if not isinstance(blocks, list) or not blocks:
        parsed = payload.get("parsed_document")
        blocks = parsed.get("blocks") if isinstance(parsed, dict) else None
    if not isinstance(blocks, list) or not blocks:
        raise ValueError("Parse artifact has no non-empty layout block list")
    return [DocumentBlock.model_validate(row) for row in blocks if isinstance(row, dict)]


def normalize_type(value: str) -> str:
    normalized = str(value or "").strip().lower()
    if normalized not in ALLOWED_TYPES:
        raise ValueError(
            f"Unsupported article type {value!r}; only degrader, inhibitor, and agonist are allowed"
        )
    return normalized


def validate_prompts(loader: PromptLoader, variant: str) -> None:
    forbidden = (
        "single-point", "dose-response", "accuracy over completeness",
        "narrative prose", "table content may be provided", "prefer the richer expression",
        "correct format", "must take precedence", "medicinal chemistry extraction assistant",
    )
    for article_type, key in PROMPT_KEYS.items():
        prompt = loader.get(key, default="").strip()
        if not prompt:
            raise ValueError(f"Missing prompt key: {key}")
        missing = [field for field in EXPECTED_FIELDS[article_type] if f'"{field}"' not in prompt]
        if missing:
            raise ValueError(f"{key} is missing schema fields: {missing}")
        few_shot = loader.get(f"ACTIVITY_FEW_SHOT_{article_type.upper()}", default="").strip()
        if variant == "noexp" and few_shot:
            raise ValueError(f"No-expert arm must have an empty few-shot block: {article_type}")
        if variant == "noexp":
            contamination = [phrase for phrase in forbidden if phrase in prompt.lower()]
            if contamination:
                raise ValueError(f"Expert-instruction contamination in {key}: {contamination}")


def unique_manifest_rows(path: Path, split: str) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    selected: dict[str, dict[str, str]] = {}
    for row in rows:
        if str(row.get("split", "")).strip().lower() != split.strip().lower():
            continue
        article_type = normalize_type(row.get("article_type", ""))
        uid = str(row.get("article_uid", "")).strip()
        if not uid:
            raise ValueError("Manifest contains a row without article_uid")
        normalized = dict(row)
        normalized["article_type"] = article_type
        previous = selected.get(uid)
        if previous and any(
            previous.get(key, "") != normalized.get(key, "")
            for key in ("dataset", "sample_id", "journal", "article_type", "split")
        ):
            raise ValueError(f"Conflicting manifest rows for {uid}")
        selected[uid] = normalized
    if not selected:
        raise ValueError(f"No manifest rows found for split={split!r}")
    return [selected[key] for key in sorted(selected)]


def locate_parse(parse_root: Path, dataset: str, sample_id: str) -> Path:
    sample_dir = parse_root / dataset / sample_id
    preferred = sample_dir / "main_parse_layout_output.json"
    if preferred.is_file():
        return preferred.resolve()
    direct = sorted(sample_dir.glob("*_parse_layout_output.json"))
    if len(direct) == 1:
        return direct[0].resolve()
    if not direct:
        raise FileNotFoundError(f"No parse artifact under {sample_dir}")
    raise ValueError(f"Ambiguous parse artifacts under {sample_dir}: {direct}")


def build_jobs(args: argparse.Namespace) -> list[dict[str, str]]:
    if args.parse_json:
        if not args.article_type:
            raise ValueError("--article-type is required with --parse-json")
        parse_path = Path(args.parse_json).resolve()
        if not parse_path.is_file():
            raise FileNotFoundError(parse_path)
        return [{
            "article_uid": args.article_uid.strip() or parse_path.parent.name,
            "sample_id": args.sample_id.strip(),
            "journal": args.journal.strip(),
            "article_type": normalize_type(args.article_type),
            "parse_input": str(parse_path),
        }]

    parse_root = Path(args.parse_root).resolve()
    manifest_path = Path(args.manifest).resolve()
    if not parse_root.is_dir():
        raise NotADirectoryError(parse_root)
    if not manifest_path.is_file():
        raise FileNotFoundError(manifest_path)
    jobs = []
    for row in unique_manifest_rows(manifest_path, args.split):
        parse_path = locate_parse(parse_root, row.get("dataset", ""), row.get("sample_id", ""))
        jobs.append({
            "article_uid": row["article_uid"],
            "sample_id": row.get("sample_id", ""),
            "journal": row.get("journal", ""),
            "article_type": row["article_type"],
            "parse_input": str(parse_path),
        })
    return jobs


def safe_name(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("._") or "article"


def checkpoint_signature_compatible(cached: dict[str, Any], expected: dict[str, Any]) -> bool:
    """Allow resume when only the operational read timeout changed.

    Timeout controls transport reliability rather than the experimental condition,
    so increasing it must not invalidate already successful article checkpoints.
    """
    cached_signature = cached.get("signature")
    if not isinstance(cached_signature, dict):
        return False
    ignored = {"timeout_seconds"}
    keys = (set(cached_signature) | set(expected)) - ignored
    return all(cached_signature.get(key) == expected.get(key) for key in keys)


def run_one(
    job: dict[str, str],
    prompt_path: Path,
    prompt_sha: str,
    variant: str,
    table_boost: bool,
    checkpoint_dir: Path,
    force: bool,
    provider: str,
    model_id: str,
    api_mode: str,
    timeout_seconds: float,
    temperature: float,
    stream: bool,
) -> dict[str, Any]:
    parse_path = Path(job["parse_input"])
    parse_sha = sha256_file(parse_path)
    checkpoint = checkpoint_dir / f"{safe_name(job['article_uid'])}.json"
    settings = Settings()
    if provider == "tokenhub":
        if not settings.tokenhub_api_key:
            raise RuntimeError("TOKENHUB_API_KEY is required for tokenhub runs")
        settings.dashscope_api_key = settings.tokenhub_api_key
        settings.dashscope_base_url = settings.tokenhub_base_url
    elif provider == "gpugeek":
        if not settings.gpugeek_api_key:
            raise RuntimeError("GPUGEEK_API_KEY is required for gpugeek runs")
        settings.dashscope_api_key = settings.gpugeek_api_key
        settings.dashscope_base_url = settings.gpugeek_base_url
    if model_id:
        settings.llm_model_strong = model_id
        settings.llm_model_long_context = model_id
    settings.llm_api_mode = api_mode
    settings.llm_stream = bool(stream)
    settings.llm_timeout_seconds = float(timeout_seconds)
    settings.llm_temperature = float(temperature)
    settings.llm_temperature_activity = float(temperature)
    signature = {
        "article_uid": job["article_uid"],
        "parse_sha256": parse_sha,
        "prompt_sha256": prompt_sha,
        "variant": variant,
        "table_boost": bool(table_boost),
        "article_type": job["article_type"],
        "model": str(settings.llm_model_long_context or settings.llm_model_strong),
        "temperature": float(settings.llm_temperature_activity),
        "provider": provider,
        "api_mode": api_mode,
        "timeout_seconds": float(timeout_seconds),
    }
    if checkpoint.is_file() and not force:
        cached = load_json(checkpoint)
        if (
            checkpoint_signature_compatible(cached, signature)
            and isinstance(cached.get("activity_records"), list)
        ):
            cached["checkpoint_reused"] = True
            return cached

    if not settings.dashscope_api_key:
        raise RuntimeError("DASHSCOPE_API_KEY is required for activity extraction")
    settings.activity_table_boost = bool(table_boost)
    prompt_loader = PromptLoader(prompt_path)
    llm_client = QwenLLMClient(settings)
    log_path = checkpoint_dir / "llm_logs" / f"{safe_name(job['article_uid'])}.jsonl"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    llm_client.set_log_file(log_path)
    llm_client.set_log_context({
        "script": "run_activity_ablation_from_parse",
        "article_uid": job["article_uid"],
        "variant": variant,
        "table_boost": bool(table_boost),
        "parse_input": str(parse_path),
    })

    payload = load_json(parse_path)
    blocks = load_blocks(payload)
    started = time.perf_counter()
    agent = ActivityExtractorAgent(llm_client=llm_client, prompt_loader=prompt_loader, settings=settings)
    result = agent.run(
        blocks=blocks,
        article_type=job["article_type"],
        journal_family=job.get("journal", "") or "generic",
        route_decision={},
    )
    output = {
        "signature": signature,
        "article_uid": job["article_uid"],
        "sample_id": job.get("sample_id", ""),
        "journal": job.get("journal", ""),
        "article_type": job["article_type"],
        "parse_input": str(parse_path),
        "llm_log_path": str(log_path.resolve()),
        "elapsed_ms": round((time.perf_counter() - started) * 1000, 3),
        "activity_records": [row.model_dump(mode="json") for row in result.get("activities", [])],
        "diagnostics": result.get("diagnostics", {}),
        "warnings": result.get("warnings", []),
        "checkpoint_reused": False,
    }
    checkpoint.write_text(json.dumps(output, ensure_ascii=False, indent=2), encoding="utf-8")
    return output


def flatten_results(results: list[dict[str, Any]], variant: str, table_boost: bool) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for result in sorted(results, key=lambda item: item["article_uid"]):
        signature = result["signature"]
        for index, record in enumerate(result.get("activity_records", []), start=1):
            rows.append({
                "article_uid": result["article_uid"],
                "source_row_number": index,
                "sample_id": result.get("sample_id", ""),
                "journal": result.get("journal", ""),
                "article_type": result["article_type"].upper(),
                "compound_id": record.get("compound_id", ""),
                "compound_name": record.get("compound_name", ""),
                "target": record.get("target", ""),
                "metric_name": record.get("metric_name", "") or record.get("header", "TARGET_ONLY"),
                "extracted_value": record.get("extracted_value", ""),
                "unit": record.get("unit", ""),
                "page_index": record.get("page_index", ""),
                "recruiting_protein": record.get("recruiting_protein", ""),
                "cell_type": record.get("cell_type", ""),
                "notes": record.get("notes", ""),
                "provider": signature.get("provider", "default"),
                "model_id": signature.get("model", ""),
                "api_mode": signature.get("api_mode", "chat_completions"),
                "prompt_variant": variant,
                "table_boost": str(bool(table_boost)).lower(),
                "parse_input": result.get("parse_input", ""),
                "parse_sha256": signature["parse_sha256"],
                "prompt_sha256": signature["prompt_sha256"],
            })
    return rows


def write_csv(path: Path, rows: list[dict[str, Any]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    args = parse_args()
    prompt_path = Path(args.prompt_file).resolve()
    if not prompt_path.is_file():
        raise FileNotFoundError(prompt_path)
    loader = PromptLoader(prompt_path)
    validate_prompts(loader, args.variant)
    jobs = build_jobs(args)
    if args.article_uids.strip():
        allowed = {item.strip() for item in args.article_uids.split(",") if item.strip()}
        jobs = [job for job in jobs if job["article_uid"] in allowed]
        missing = sorted(allowed - {job["article_uid"] for job in jobs})
        if missing:
            raise ValueError(f"Unknown --article-uids: {missing}")
        if not jobs:
            raise ValueError("--article-uids selected no jobs")
    output_path = Path(args.output).resolve()
    if args.dry_run:
        counts: dict[str, int] = {}
        for job in jobs:
            key = job["article_type"]
            counts[key] = counts.get(key, 0) + 1
        print(json.dumps({
            "dry_run": True,
            "articles": len(jobs),
            "article_types": counts,
            "variant": args.variant,
            "table_boost": bool(args.table_boost),
            "prompt_file": str(prompt_path),
            "output": str(output_path),
            "first_job": jobs[0] if jobs else None,
            "last_job": jobs[-1] if jobs else None,
        }, ensure_ascii=False, indent=2))
        return 0
    checkpoint_dir = (
        Path(args.checkpoint_dir).resolve()
        if args.checkpoint_dir
        else output_path.parent / f"{output_path.stem}_checkpoints"
    )
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    prompt_sha = sha256_file(prompt_path)
    workers = max(1, int(args.max_workers))

    print(json.dumps({
        "event": "start",
        "articles": len(jobs),
        "variant": args.variant,
        "table_boost": bool(args.table_boost),
        "prompt_file": str(prompt_path),
        "output": str(output_path),
            "max_workers": workers,
            "provider": args.provider,
            "model": args.model,
            "api_mode": args.api_mode,
    }, ensure_ascii=False))

    results: list[dict[str, Any]] = []
    failures: list[dict[str, str]] = []
    with ThreadPoolExecutor(max_workers=workers) as executor:
        futures = {
            executor.submit(
                run_one, job, prompt_path, prompt_sha, args.variant,
                bool(args.table_boost), checkpoint_dir, bool(args.force),
                args.provider, args.model, args.api_mode,
                args.timeout,
                args.temperature,
                bool(args.stream),
            ): job
            for job in jobs
        }
        for future in as_completed(futures):
            job = futures[future]
            try:
                result = future.result()
                results.append(result)
                print(json.dumps({
                    "event": "article_complete",
                    "article_uid": job["article_uid"],
                    "records": len(result.get("activity_records", [])),
                    "checkpoint_reused": bool(result.get("checkpoint_reused")),
                }, ensure_ascii=False))
            except Exception as exc:
                failures.append({
                    "article_uid": job["article_uid"],
                    "parse_input": job["parse_input"],
                    "error": f"{type(exc).__name__}: {exc}",
                })
                print(json.dumps({"event": "article_failed", **failures[-1]}, ensure_ascii=False), file=sys.stderr)

    rows = flatten_results(results, args.variant, bool(args.table_boost))
    write_csv(output_path, rows, CSV_FIELDS)
    failure_path = output_path.with_name(f"{output_path.stem}_failures.csv")
    write_csv(failure_path, failures, ["article_uid", "parse_input", "error"])

    summary = {
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "articles_requested": len(jobs),
        "articles_completed": len(results),
        "articles_failed": len(failures),
        "activity_records": len(rows),
        "variant": args.variant,
        "table_boost": bool(args.table_boost),
        "prompt_file": str(prompt_path),
        "prompt_sha256": prompt_sha,
        "output": str(output_path),
        "output_sha256": sha256_file(output_path),
        "checkpoint_dir": str(checkpoint_dir),
        "provider": args.provider,
        "model": args.model,
        "api_mode": args.api_mode,
        "stream": bool(args.stream),
        "timeout_seconds": args.timeout,
        "temperature": args.temperature,
    }
    output_path.with_name(f"{output_path.stem}_run_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
