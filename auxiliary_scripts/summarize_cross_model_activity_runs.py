from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path
from statistics import median
from typing import Any


MODELS = ("hy3", "qwen3.5-plus", "qwen3.5-flash")
ARMS = ("full", "no_expert", "no_table_boost")


def percentile(values: list[float], q: float) -> float | None:
    if not values:
        return None
    ordered = sorted(values)
    index = (len(ordered) - 1) * q
    lower = int(index)
    upper = min(lower + 1, len(ordered) - 1)
    fraction = index - lower
    return ordered[lower] * (1 - fraction) + ordered[upper] * fraction


def extract_int(line: str, name: str) -> int | None:
    match = re.search(rf'"{re.escape(name)}"\s*:\s*(\d+|null)', line)
    if not match or match.group(1) == "null":
        return None
    return int(match.group(1))


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description="Audit frozen cross-model activity extraction runs")
    parser.add_argument("--root", default="outputs/activity_ablation_cross_model_full")
    parser.add_argument("--output", default="outputs/activity_ablation_cross_model_full/run_audit.csv")
    args = parser.parse_args()
    root = Path(args.root).resolve()
    rows: list[dict[str, Any]] = []
    for model in MODELS:
        for arm in ARMS:
            run_dir = root / model / arm
            checkpoints = sorted((run_dir / "checkpoints").glob("*.json"))
            elapsed: list[float] = []
            activity_records = 0
            zero_articles: list[str] = []
            provider_counts: dict[str, int] = {}
            for path in checkpoints:
                payload = json.loads(path.read_text(encoding="utf-8"))
                records = payload.get("activity_records", [])
                activity_records += len(records)
                if not records:
                    zero_articles.append(str(payload.get("article_uid", path.stem)))
                elapsed.append(float(payload.get("elapsed_ms", 0.0)) / 1000.0)
                provider = str(payload.get("signature", {}).get("provider", ""))
                provider_counts[provider] = provider_counts.get(provider, 0) + 1

            calls = retries = parse_errors = usage_calls = 0
            prompt_tokens = completion_tokens = total_tokens = 0
            for log_path in sorted((run_dir / "checkpoints" / "llm_logs").glob("*.jsonl")):
                with log_path.open(encoding="utf-8", errors="replace") as handle:
                    for line in handle:
                        if '"event": "llm_retry"' in line:
                            retries += 1
                        if '"parse_error": "json_not_found"' in line:
                            parse_errors += 1
                        if '"event": "chat_completion"' not in line and '"event": "response_create"' not in line:
                            continue
                        calls += 1
                        total = extract_int(line, "total_tokens")
                        prompt = extract_int(line, "prompt_tokens")
                        completion = extract_int(line, "completion_tokens")
                        if total is not None:
                            usage_calls += 1
                            total_tokens += total
                        if prompt is not None:
                            prompt_tokens += prompt
                        if completion is not None:
                            completion_tokens += completion

            failure_path = run_dir / "predictions_failures.csv"
            failures = 0
            if failure_path.is_file():
                with failure_path.open(encoding="utf-8-sig", newline="") as handle:
                    failures = len(list(csv.DictReader(handle)))
            rows.append({
                "model": model,
                "arm": arm,
                "articles": len(checkpoints),
                "article_failures": failures,
                "activity_records": activity_records,
                "zero_record_articles": "|".join(sorted(zero_articles)),
                "provider_counts": "|".join(f"{key}:{value}" for key, value in sorted(provider_counts.items())),
                "completed_call_events": calls,
                "retry_events": retries,
                "json_parse_errors": parse_errors,
                "usage_covered_calls": usage_calls,
                "prompt_tokens": prompt_tokens,
                "completion_tokens": completion_tokens,
                "total_tokens": total_tokens,
                "elapsed_median_seconds": round(median(elapsed), 3) if elapsed else None,
                "elapsed_p90_seconds": round(percentile(elapsed, 0.9), 3) if elapsed else None,
                "elapsed_sum_hours": round(sum(elapsed) / 3600.0, 3),
            })
    output = Path(args.output).resolve()
    write_csv(output, rows)
    summary = {
        "models": list(MODELS),
        "arms": list(ARMS),
        "expected_article_runs": len(MODELS) * len(ARMS) * 48,
        "completed_article_runs": sum(int(row["articles"]) for row in rows),
        "article_failures": sum(int(row["article_failures"]) for row in rows),
        "activity_records": sum(int(row["activity_records"]) for row in rows),
        "recorded_total_tokens": sum(int(row["total_tokens"]) for row in rows),
        "usage_covered_calls": sum(int(row["usage_covered_calls"]) for row in rows),
        "completed_call_events": sum(int(row["completed_call_events"]) for row in rows),
        "output": str(output),
    }
    summary_path = output.with_suffix(".json")
    summary_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
