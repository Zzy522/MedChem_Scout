from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from medchem_scout.config.settings import Settings


RUNNER = ROOT / "scripts" / "run_activity_ablation_from_parse.py"
PARSE_ROOT = Path(r"D:\Work\YJS\Agent\Test_pdf\All_in_output\boosttable")
OUTPUT_ROOT = ROOT / "outputs" / "activity_ablation_extended_models_20260910"
EXPERT = ROOT / "medchem_scout" / "prompts" / "extraction_prompts.yaml"
NO_EXPERT = ROOT / "medchem_scout" / "prompts" / "extraction_prompts_noexp.yaml"

MODELS = {
    "deepseek-v3.2": {"provider": "tokenhub", "api_mode": "chat_completions"},
    "glm-5.3-flash": {"provider": "tokenhub", "api_mode": "chat_completions"},
    "GPT-5.6-luna": {"provider": "gpugeek", "api_mode": "chat_completions"},
}
ARMS = {
    "full": {"variant": "expert", "prompt": EXPERT, "table_boost": True},
    "no_expert": {"variant": "noexp", "prompt": NO_EXPERT, "table_boost": True},
    "no_table_boost": {"variant": "expert", "prompt": EXPERT, "table_boost": False},
}
BALANCE_MARKERS = (
    "error code: 402",
    "insufficient_quota",
    "credit balance",
    "余额不足",
    "free trial quota",
    "postpaid billing",
)
RATE_LIMIT_MARKERS = (
    "error code: 429",
    "429001",
    "tpm limit",
    "rate limit",
    "rate exceeds",
    "too many requests",
)


def args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--models", default=",".join(MODELS))
    parser.add_argument("--arms", default=",".join(ARMS))
    parser.add_argument("--max-workers", type=int, default=25)
    parser.add_argument("--timeout", type=float, default=900.0)
    parser.add_argument("--article-uids", default="")
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def provider_available(provider: str) -> bool:
    settings = Settings()
    if provider == "tokenhub":
        return bool(settings.tokenhub_api_key)
    if provider == "gpugeek":
        return bool(settings.gpugeek_api_key)
    return bool(settings.dashscope_api_key)


def main() -> int:
    options = args()
    selected_models = [item.strip() for item in options.models.split(",") if item.strip()]
    selected_arms = [item.strip() for item in options.arms.split(",") if item.strip()]
    unknown_models = sorted(set(selected_models) - set(MODELS))
    unknown_arms = sorted(set(selected_arms) - set(ARMS))
    if unknown_models or unknown_arms:
        raise ValueError(f"Unknown models={unknown_models}, arms={unknown_arms}")

    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
    manifest_path = OUTPUT_ROOT / "run_manifest.json"
    started_at = datetime.now().isoformat(timespec="seconds")
    if manifest_path.is_file():
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, OSError):
            manifest = {}
    else:
        manifest = {}
    manifest.setdefault("runs", [])
    manifest.setdefault("sessions", [])
    session: dict[str, object] = {
        "started_at": started_at,
        "models": selected_models,
        "arms": selected_arms,
        "max_workers": min(25, max(1, options.max_workers)),
        "timeout_seconds": options.timeout,
        "temperature": 0.0,
        "runs": [],
    }
    manifest["sessions"].append(session)
    manifest["last_started_at"] = started_at
    missing_api_key = False

    for model in selected_models:
        model_spec = MODELS[model]
        provider = str(model_spec["provider"])
        if not provider_available(provider):
            missing_api_key = True
            record = {
                "model": model, "status": "blocked_missing_api_key", "provider": provider,
                "required_env": "GPUGEEK_API_KEY" if provider == "gpugeek" else "TOKENHUB_API_KEY",
                "observed_at": datetime.now().isoformat(timespec="seconds"),
            }
            manifest["runs"].append(record)
            session["runs"].append(record)
            manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
            print(json.dumps(record, ensure_ascii=False), flush=True)
            continue

        for arm in selected_arms:
            arm_spec = ARMS[arm]
            run_dir = OUTPUT_ROOT / model / arm
            output = run_dir / "predictions.csv"
            command = [
                sys.executable, str(RUNNER),
                "--parse-root", str(PARSE_ROOT), "--split", "test",
                "--provider", provider, "--model", model,
                "--api-mode", str(model_spec["api_mode"]),
                "--variant", str(arm_spec["variant"]),
                "--prompt-file", str(arm_spec["prompt"]),
                "--output", str(output),
                "--checkpoint-dir", str(run_dir / "checkpoints"),
                "--max-workers", str(min(25, max(1, options.max_workers))),
                "--timeout", str(options.timeout), "--temperature", "0",
                "--table-boost" if arm_spec["table_boost"] else "--no-table-boost",
            ]
            if options.article_uids:
                command.extend(["--article-uids", options.article_uids])
            if options.force:
                command.append("--force")
            started = datetime.now().isoformat(timespec="seconds")
            completed = subprocess.run(command, text=True, capture_output=True)
            failure_rows = rows(run_dir / "predictions_failures.csv")
            combined = f"{completed.stdout}\n{completed.stderr}".lower()
            balance_error = any(marker in combined for marker in BALANCE_MARKERS)
            rate_limit_error = any(marker in combined for marker in RATE_LIMIT_MARKERS)
            record = {
                "model": model, "arm": arm, "provider": provider,
                "api_mode": model_spec["api_mode"], "temperature": 0.0,
                "started_at": started, "finished_at": datetime.now().isoformat(timespec="seconds"),
                "return_code": completed.returncode,
                "balance_error": balance_error,
                "rate_limit_error": rate_limit_error,
                "article_failures": len(failure_rows), "output": str(output),
                "stdout_tail": (completed.stdout or "")[-5000:],
                "stderr_tail": (completed.stderr or "")[-5000:],
            }
            manifest["runs"].append(record)
            session["runs"].append(record)
            manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
            print(json.dumps({key: record[key] for key in ("model", "arm", "return_code", "balance_error", "rate_limit_error", "article_failures")}, ensure_ascii=False), flush=True)
            if completed.returncode != 0 or balance_error or rate_limit_error:
                session["finished_at"] = datetime.now().isoformat(timespec="seconds")
                session["status"] = "blocked_balance" if balance_error else "blocked_rate_limit" if rate_limit_error else "failed"
                manifest["last_finished_at"] = session["finished_at"]
                manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
                return completed.returncode or 2

    session["finished_at"] = datetime.now().isoformat(timespec="seconds")
    session["status"] = "partial_blocked_missing_api_key" if missing_api_key else "complete"
    manifest["last_finished_at"] = session["finished_at"]
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
