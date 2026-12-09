from __future__ import annotations

import csv
import json
import re
from pathlib import Path
from statistics import median
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
RUN_ROOT = ROOT / "outputs" / "activity_ablation_extended_models_20260910"
MODELS = ("deepseek-v3.2", "glm-5.3-flash", "GPT-5.6-luna")
ARMS = ("full", "no_expert", "no_table_boost")


def percentile(values: list[float], q: float) -> float | None:
    if not values:
        return None
    ordered = sorted(values)
    index = (len(ordered) - 1) * q
    lo, hi = int(index), min(int(index) + 1, len(ordered) - 1)
    return ordered[lo] * (hi - index) + ordered[hi] * (index - lo)


def token(line: str, name: str) -> int | None:
    match = re.search(rf'"{re.escape(name)}"\s*:\s*(\d+|null)', line)
    return None if not match or match.group(1) == "null" else int(match.group(1))


def main() -> int:
    rows: list[dict[str, Any]] = []
    for model in MODELS:
        for arm in ARMS:
            run_dir = RUN_ROOT / model / arm
            elapsed: list[float] = []
            records = 0
            zeros: list[str] = []
            checkpoints = sorted((run_dir / "checkpoints").glob("*.json"))
            for path in checkpoints:
                payload = json.loads(path.read_text(encoding="utf-8"))
                current = payload.get("activity_records", [])
                records += len(current)
                if not current:
                    zeros.append(str(payload.get("article_uid", path.stem)))
                elapsed.append(float(payload.get("elapsed_ms", 0)) / 1000)
            calls = retries = usage_calls = prompt_tokens = completion_tokens = total_tokens = 0
            for log in sorted((run_dir / "checkpoints" / "llm_logs").glob("*.jsonl")):
                for line in log.read_text(encoding="utf-8", errors="replace").splitlines():
                    retries += int('"event": "llm_retry"' in line)
                    if '"event": "chat_completion"' not in line and '"event": "response_create"' not in line:
                        continue
                    calls += 1
                    p, c, t = token(line, "prompt_tokens"), token(line, "completion_tokens"), token(line, "total_tokens")
                    if t is not None:
                        usage_calls += 1
                        total_tokens += t
                    prompt_tokens += p or 0
                    completion_tokens += c or 0
            rows.append({
                "model": model, "arm": arm, "articles": len(checkpoints),
                "activity_records": records, "zero_record_articles": "|".join(zeros),
                "completed_call_events": calls, "retry_events": retries,
                "usage_covered_calls": usage_calls, "prompt_tokens": prompt_tokens,
                "completion_tokens": completion_tokens, "total_tokens": total_tokens,
                "elapsed_median_seconds": round(median(elapsed), 3),
                "elapsed_p90_seconds": round(percentile(elapsed, 0.9) or 0, 3),
                "elapsed_sum_hours": round(sum(elapsed) / 3600, 3),
            })
    output = RUN_ROOT / "evaluation_summary" / "run_audit.csv"
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)
    summary = {
        "expected_article_runs": 432, "completed_article_runs": sum(r["articles"] for r in rows),
        "activity_records": sum(r["activity_records"] for r in rows),
        "completed_call_events": sum(r["completed_call_events"] for r in rows),
        "usage_covered_calls": sum(r["usage_covered_calls"] for r in rows),
        "recorded_total_tokens": sum(r["total_tokens"] for r in rows),
    }
    output.with_suffix(".json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
