from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from medchem_scout.clients.llm_client import QwenLLMClient
from medchem_scout.config.settings import Settings


PROMPT_VERSION = "activity-semantic-bipartite-v1"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compact_record(row: dict[str, Any]) -> dict[str, Any]:
    raw = row.get("raw", {}) if isinstance(row.get("raw"), dict) else {}
    result = {
        "uid": row.get("row_uid", ""),
        "compound_id": row.get("compound_id", ""),
        "compound_name": row.get("compound_name", ""),
        "target": row.get("target", ""),
        "metric": row.get("metric", ""),
        "value": row.get("value", ""),
        "unit": row.get("unit", ""),
        "cell_type": row.get("cell", ""),
        "recruiting_protein": row.get("recruiter", ""),
        "assay_context": row.get("context", ""),
    }
    for key in ("source_evidence", "source_location", "notes"):
        if raw.get(key):
            result[key] = raw[key]
    return result


def load_groups(path: Path) -> dict[str, list[dict[str, Any]]]:
    candidates = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(candidates, list):
        raise ValueError("semantic_candidates.json must contain a list")
    grouped: dict[tuple[str, str, str], dict[str, Any]] = {}
    for item in candidates:
        pred = item["prediction"]
        gold = item["gold"]
        key = (pred["article_uid"], pred["compound_key"], pred["metric"])
        group = grouped.setdefault(key, {
            "group_id": "|".join(key), "article_uid": key[0],
            "compound_key": key[1], "metric": key[2],
            "predictions": {}, "gold": {}, "allowed_pairs": set(),
        })
        group["predictions"][item["pred_uid"]] = compact_record(pred)
        group["gold"][item["gold_uid"]] = compact_record(gold)
        group["allowed_pairs"].add((item["pred_uid"], item["gold_uid"]))

    by_article: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for group in grouped.values():
        group["predictions"] = [group["predictions"][key] for key in sorted(group["predictions"])]
        group["gold"] = [group["gold"][key] for key in sorted(group["gold"])]
        by_article[group["article_uid"]].append(group)
    for article in by_article:
        by_article[article].sort(key=lambda g: g["group_id"])
    return dict(by_article)


def public_group(group: dict[str, Any]) -> dict[str, Any]:
    return {key: group[key] for key in ("group_id", "compound_key", "metric", "predictions", "gold")}


def make_batches(by_article: dict[str, list[dict[str, Any]]], max_chars: int) -> list[dict[str, Any]]:
    batches: list[dict[str, Any]] = []
    for article_uid in sorted(by_article):
        current: list[dict[str, Any]] = []
        current_chars = 0
        batch_index = 1
        for group in by_article[article_uid]:
            size = len(json.dumps(public_group(group), ensure_ascii=False))
            if current and current_chars + size > max_chars:
                batches.append({"article_uid": article_uid, "batch_index": batch_index, "groups": current})
                batch_index += 1
                current, current_chars = [], 0
            current.append(group)
            current_chars += size
        if current:
            batches.append({"article_uid": article_uid, "batch_index": batch_index, "groups": current})
    return batches


def build_prompt(batch: dict[str, Any], policy_template: str = "") -> str:
    payload = [public_group(group) for group in batch["groups"]]
    if policy_template:
        placeholder = "{{CANDIDATE_GROUPS_JSON}}"
        if placeholder not in policy_template:
            raise ValueError(f"Strict policy prompt must contain {placeholder}")
        return policy_template.replace(
            placeholder,
            json.dumps(payload, ensure_ascii=False, separators=(",", ":")),
        )
    return f"""You are adjudicating medicinal-chemistry activity extraction against a frozen expert Gold set.
Use semantic understanding, not literal string or regular-expression equality.

Each group already has the same article, compound identity and metric. Determine a strict one-to-one matching between predictions and Gold records.

Decision rules:
1. Match only when target and necessary assay context are semantically compatible and the reported activity is substantively equivalent.
2. Equivalent unit conversions and harmless typography/order differences are acceptable.
3. A prediction may omit an uncertainty/SD and still match the same central value. A reported but wrong uncertainty is not equivalent.
4. Preserve comparison operators such as <, >, <= and >=. A changed operator or central value is not equivalent.
5. For PK and other_targets, compare the complete substantive facts. Reordering and formatting are harmless, but a missing, extra or wrong parameter/target/value is not equivalent.
6. Do not choose the nearest number merely because it is the only candidate.
7. Each prediction must appear exactly once: either in matches or unmatched_predictions. Each Gold uid may be used at most once.

Return strict JSON only:
{{
  "matches": [{{"pred_uid":"...","gold_uid":"...","reason":"concise semantic justification"}}],
  "unmatched_predictions": [{{"pred_uid":"...","reason":"concise reason it is not equivalent to any candidate"}}]
}}

Candidate groups:
{json.dumps(payload, ensure_ascii=False, separators=(',', ':'))}
"""


def validate_response(response: dict[str, Any], batch: dict[str, Any]) -> dict[str, Any]:
    matches = response.get("matches")
    unmatched = response.get("unmatched_predictions")
    if not isinstance(matches, list) or not isinstance(unmatched, list):
        raise ValueError("Response must contain matches and unmatched_predictions arrays")
    expected_preds = {
        row["uid"] for group in batch["groups"] for row in group["predictions"]
    }
    allowed_pairs = {
        pair for group in batch["groups"] for pair in group["allowed_pairs"]
    }
    seen_preds: set[str] = set()
    seen_gold: set[str] = set()
    clean_matches = []
    clean_unmatched = []
    for item in matches:
        pred_uid = str(item.get("pred_uid", "")).strip()
        gold_uid = str(item.get("gold_uid", "")).strip()
        if (pred_uid, gold_uid) not in allowed_pairs:
            raise ValueError(f"Invalid candidate pair: {(pred_uid, gold_uid)}")
        if pred_uid in seen_preds or gold_uid in seen_gold:
            raise ValueError(f"Non-one-to-one match: {(pred_uid, gold_uid)}")
        seen_preds.add(pred_uid)
        seen_gold.add(gold_uid)
        clean_matches.append({
            "pred_uid": pred_uid, "gold_uid": gold_uid,
            "reason": "LLM_SEMANTIC_EQUIVALENT: " + str(item.get("reason", "")).strip(),
        })
    for item in unmatched:
        pred_uid = str(item.get("pred_uid", "")).strip()
        if pred_uid not in expected_preds or pred_uid in seen_preds:
            raise ValueError(f"Invalid or duplicated unmatched prediction: {pred_uid}")
        seen_preds.add(pred_uid)
        clean_unmatched.append({
            "pred_uid": pred_uid,
            "reason": "LLM_NOT_EQUIVALENT: " + str(item.get("reason", "")).strip(),
        })
    missing = expected_preds - seen_preds
    extra = seen_preds - expected_preds
    if missing or extra:
        raise ValueError(f"Prediction coverage mismatch; missing={sorted(missing)[:5]}, extra={sorted(extra)[:5]}")
    return {"matches": clean_matches, "unmatched_predictions": clean_unmatched}


def safe_name(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("._") or "batch"


def run_batch(
    batch: dict[str, Any], checkpoint_dir: Path, candidate_sha: str,
    model: str, temperature: float, force: bool, provider: str,
    api_mode: str, prompt_version: str, policy_template: str,
) -> dict[str, Any]:
    batch_name = f"{safe_name(batch['article_uid'])}_{batch['batch_index']:03d}"
    checkpoint = checkpoint_dir / f"{batch_name}.json"
    expected_preds = sorted({row["uid"] for group in batch["groups"] for row in group["predictions"]})
    signature = {
        "prompt_version": prompt_version,
        "candidate_sha256": candidate_sha,
        "article_uid": batch["article_uid"],
        "batch_index": batch["batch_index"],
        "expected_preds": expected_preds,
        "model": model,
        "temperature": temperature,
    }
    if checkpoint.is_file() and not force:
        cached = json.loads(checkpoint.read_text(encoding="utf-8"))
        if cached.get("signature") == signature:
            cached["checkpoint_reused"] = True
            return cached

    settings = Settings()
    if provider == "tokenhub":
        if not settings.tokenhub_api_key:
            raise RuntimeError("TOKENHUB_API_KEY is required for tokenhub adjudication")
        settings.dashscope_api_key = settings.tokenhub_api_key
        settings.dashscope_base_url = settings.tokenhub_base_url
    settings.llm_api_mode = api_mode
    if not settings.dashscope_api_key:
        raise RuntimeError("DASHSCOPE_API_KEY is required")
    client = QwenLLMClient(settings)
    log_path = checkpoint_dir / "llm_logs" / f"{batch_name}.jsonl"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    client.set_log_file(log_path)
    prompt = build_prompt(batch, policy_template)
    last_error: Exception | None = None
    for semantic_attempt in range(1, 4):
        try:
            response = client.ask_json(
                prompt=prompt,
                model=model,
                temperature=temperature,
                log_context={
                    "script": "adjudicate_activity_semantics_llm",
                    "article_uid": batch["article_uid"],
                    "batch_index": batch["batch_index"],
                    "semantic_attempt": semantic_attempt,
                },
            )
            decisions = validate_response(response, batch)
            result = {
                "signature": signature,
                "decisions": decisions,
                "llm_log_path": str(log_path.resolve()),
                "checkpoint_reused": False,
            }
            checkpoint.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
            return result
        except Exception as exc:
            last_error = exc
            prompt += (
                "\n\nYour previous response failed validation. Return every prediction uid exactly once, "
                f"obey one-to-one matching, and emit valid JSON. Validation error: {type(exc).__name__}: {exc}"
            )
            time.sleep(semantic_attempt)
    raise RuntimeError(f"Semantic adjudication failed after 3 attempts: {last_error}")


def main() -> int:
    parser = argparse.ArgumentParser(description="LLM semantic adjudication for activity Gold candidates")
    parser.add_argument("semantic_candidates")
    parser.add_argument("--output", required=True)
    parser.add_argument("--checkpoint-dir", default="")
    parser.add_argument("--max-workers", type=int, default=16)
    parser.add_argument("--max-chars", type=int, default=70000)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--provider", choices=("default", "tokenhub"), default="default")
    parser.add_argument("--model", default="")
    parser.add_argument("--api-mode", choices=("chat_completions", "responses"), default="chat_completions")
    parser.add_argument("--temperature", type=float, default=None)
    parser.add_argument("--policy-prompt", default="")
    args = parser.parse_args()

    candidate_path = Path(args.semantic_candidates).resolve()
    output_path = Path(args.output).resolve()
    checkpoint_dir = (
        Path(args.checkpoint_dir).resolve()
        if args.checkpoint_dir else output_path.parent / f"{output_path.stem}_checkpoints"
    )
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    by_article = load_groups(candidate_path)
    batches = make_batches(by_article, max(10000, args.max_chars))
    settings = Settings()
    model = str(args.model or settings.llm_model_long_context or settings.llm_model_strong)
    temperature = float(settings.llm_temperature_activity if args.temperature is None else args.temperature)
    policy_template = ""
    prompt_version = PROMPT_VERSION
    if args.policy_prompt:
        prompt_path = Path(args.policy_prompt).resolve()
        policy_template = prompt_path.read_text(encoding="utf-8")
        prompt_version = f"strict-file:{prompt_path.name}:{sha256(prompt_path)}"
    candidate_sha = sha256(candidate_path)
    print(json.dumps({
        "event": "start", "candidate_file": str(candidate_path),
        "articles": len(by_article), "batches": len(batches),
        "model": model, "temperature": temperature, "provider": args.provider,
        "api_mode": args.api_mode, "prompt_version": prompt_version,
    }, ensure_ascii=False))

    results: list[dict[str, Any]] = []
    failures: list[dict[str, Any]] = []
    with ThreadPoolExecutor(max_workers=max(1, args.max_workers)) as executor:
        futures = {
            executor.submit(
                run_batch, batch, checkpoint_dir, candidate_sha,
                model, temperature, bool(args.force), args.provider,
                args.api_mode, prompt_version, policy_template,
            ): batch for batch in batches
        }
        for future in as_completed(futures):
            batch = futures[future]
            try:
                result = future.result()
                results.append(result)
                print(json.dumps({
                    "event": "batch_complete", "article_uid": batch["article_uid"],
                    "batch_index": batch["batch_index"],
                    "predictions": len(result["signature"]["expected_preds"]),
                    "checkpoint_reused": result.get("checkpoint_reused", False),
                }, ensure_ascii=False))
            except Exception as exc:
                failure = {
                    "article_uid": batch["article_uid"], "batch_index": batch["batch_index"],
                    "error": f"{type(exc).__name__}: {exc}",
                }
                failures.append(failure)
                print(json.dumps({"event": "batch_failed", **failure}, ensure_ascii=False), file=sys.stderr)

    pairs = []
    predictions = []
    for result in results:
        for item in result["decisions"]["matches"]:
            pairs.append({
                "pred_uid": item["pred_uid"], "gold_uid": item["gold_uid"],
                "verdict": "CORRECT", "reason": item["reason"],
                "has_error": False, "has_missing": False,
            })
        for item in result["decisions"]["unmatched_predictions"]:
            predictions.append({
                "pred_uid": item["pred_uid"], "status": "FP",
                "reason": item["reason"], "has_error": True, "has_missing": False,
            })
    review = {
        "reviewer": f"{model} strict semantic adjudicator via {args.provider} OpenAI-compatible API",
        "review_scope": "One-to-one semantic comparison of deterministic scorer candidates against frozen Gold",
        "prompt_version": PROMPT_VERSION,
        "candidate_file": str(candidate_path),
        "candidate_sha256": candidate_sha,
        "pairs": sorted(pairs, key=lambda x: x["pred_uid"]),
        "predictions": sorted(predictions, key=lambda x: x["pred_uid"]),
        "prediction_rules": [],
        "failures": failures,
    }
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(review, ensure_ascii=False, indent=2), encoding="utf-8")
    summary = {
        "batches": len(batches), "batches_completed": len(results), "batches_failed": len(failures),
        "semantic_matches": len(pairs), "unmatched_predictions": len(predictions),
        "output": str(output_path), "output_sha256": sha256(output_path),
    }
    output_path.with_name(f"{output_path.stem}_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
