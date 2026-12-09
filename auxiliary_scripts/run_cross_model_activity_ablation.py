from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from datetime import datetime
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RUNNER = ROOT / "scripts" / "run_activity_ablation_from_parse.py"
DEFAULT_PARSE_ROOT = Path(r"D:\Work\YJS\Agent\Test_pdf\All_in_output\boosttable")
DEFAULT_OUTPUT = ROOT / "outputs" / "activity_ablation_cross_model"
EXPERT_PROMPT = ROOT / "medchem_scout" / "prompts" / "extraction_prompts.yaml"
NO_EXPERT_PROMPT = ROOT / "medchem_scout" / "prompts" / "extraction_prompts_noexp.yaml"
SMOKE_UIDS = "EJMC_AGONIST_01,EJMC_DEGRADER_01,EJMC_INHIBITOR_01"

MODEL_SPECS = {
    "hy3": "responses",
    "qwen3.5-plus": "chat_completions",
    "qwen3.5-flash": "chat_completions",
}
MODEL_TEMPERATURES = {model: 0.0 for model in MODEL_SPECS}
MODEL_STREAMING = {model: False for model in MODEL_SPECS}
ARM_SPECS = {
    "full": {"variant": "expert", "table_boost": True, "prompt": EXPERT_PROMPT},
    "no_expert": {"variant": "noexp", "table_boost": True, "prompt": NO_EXPERT_PROMPT},
    "no_table_boost": {"variant": "expert", "table_boost": False, "prompt": EXPERT_PROMPT},
}
QUOTA_MARKERS = (
    "insufficient_quota", "quota exceeded", "credit balance", "余额不足",
    "账户余额", "token exhausted", "tokens exhausted", "out of tokens", "billing",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run the frozen cross-model activity-ablation matrix")
    parser.add_argument("--stage", choices=["dry-run", "smoke", "full"], required=True)
    parser.add_argument("--models", default=",".join(MODEL_SPECS))
    parser.add_argument("--arms", default=",".join(ARM_SPECS))
    parser.add_argument("--parse-root", default=str(DEFAULT_PARSE_ROOT))
    parser.add_argument("--output-root", default=str(DEFAULT_OUTPUT))
    parser.add_argument("--max-workers", type=int, default=3)
    parser.add_argument("--timeout", type=float, default=300.0)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def selected(value: str, known: dict[str, object], label: str) -> list[str]:
    values = [item.strip() for item in value.split(",") if item.strip()]
    unknown = [item for item in values if item not in known]
    if unknown:
        raise ValueError(f"Unknown {label}: {unknown}")
    return values


def failure_is_quota(path: Path, process_text: str) -> bool:
    chunks = [process_text]
    if path.is_file():
        with path.open(encoding="utf-8-sig", newline="") as handle:
            chunks.extend(str(row.get("error", "")) for row in csv.DictReader(handle))
    text = "\n".join(chunks).lower()
    return any(marker in text for marker in QUOTA_MARKERS)


def main() -> int:
    args = parse_args()
    models = selected(args.models, MODEL_SPECS, "models")
    arms = selected(args.arms, ARM_SPECS, "arms")
    output_root = Path(args.output_root).resolve()
    output_root.mkdir(parents=True, exist_ok=True)
    manifest: dict[str, object] = {
        "started_at": datetime.now().isoformat(timespec="seconds"),
        "stage": args.stage,
        "parse_root": str(Path(args.parse_root).resolve()),
        "models": models,
        "arms": arms,
        "runs": [],
        "stopped_for_quota": False,
    }
    manifest_path = output_root / f"run_manifest_{args.stage}.json"
    if manifest_path.is_file():
        previous = json.loads(manifest_path.read_text(encoding="utf-8"))
        if isinstance(previous, dict) and isinstance(previous.get("runs"), list):
            manifest["runs"] = previous["runs"]

    for model in models:
        for arm in arms:
            spec = ARM_SPECS[arm]
            run_dir = output_root / model / arm
            run_dir.mkdir(parents=True, exist_ok=True)
            output_csv = run_dir / "predictions.csv"
            command = [
                sys.executable, str(RUNNER),
                "--parse-root", str(Path(args.parse_root).resolve()),
                "--split", "test",
                "--provider", "tokenhub",
                "--model", model,
                "--api-mode", MODEL_SPECS[model],
                "--variant", str(spec["variant"]),
                "--prompt-file", str(spec["prompt"]),
                "--output", str(output_csv),
                "--checkpoint-dir", str(run_dir / "checkpoints"),
                "--max-workers", str(max(1, args.max_workers)),
                "--timeout", str(args.timeout),
                "--temperature", str(MODEL_TEMPERATURES[model]),
            ]
            if MODEL_STREAMING[model]:
                command.append("--stream")
            command.append("--table-boost" if spec["table_boost"] else "--no-table-boost")
            if args.stage == "dry-run":
                command.append("--dry-run")
            elif args.stage == "smoke":
                command.extend(["--article-uids", SMOKE_UIDS])
            if args.force:
                command.append("--force")

            started = datetime.now().isoformat(timespec="seconds")
            completed = subprocess.run(command, text=True, capture_output=True)
            combined = (completed.stdout or "") + "\n" + (completed.stderr or "")
            failure_csv = run_dir / "predictions_failures.csv"
            quota = failure_is_quota(failure_csv, combined)
            record = {
                "model": model,
                "api_mode": MODEL_SPECS[model],
                "temperature": MODEL_TEMPERATURES[model],
                "stream": MODEL_STREAMING[model],
                "arm": arm,
                "started_at": started,
                "finished_at": datetime.now().isoformat(timespec="seconds"),
                "return_code": completed.returncode,
                "quota_error": quota,
                "output_csv": str(output_csv),
                "failure_csv": str(failure_csv),
                "stdout_tail": (completed.stdout or "")[-4000:],
                "stderr_tail": (completed.stderr or "")[-4000:],
            }
            manifest["runs"] = [
                item for item in manifest["runs"]
                if not (item.get("model") == model and item.get("arm") == arm)
            ]
            manifest["runs"].append(record)
            manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
            print(json.dumps({
                "event": "matrix_run_complete", "model": model, "arm": arm,
                "return_code": completed.returncode, "quota_error": quota,
            }, ensure_ascii=False), flush=True)
            if quota:
                manifest["stopped_for_quota"] = True
                manifest["finished_at"] = datetime.now().isoformat(timespec="seconds")
                manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
                print("TOKEN_OR_BALANCE_EXHAUSTED: stopping remaining matrix runs", file=sys.stderr)
                return 2
            if completed.returncode != 0:
                manifest["finished_at"] = datetime.now().isoformat(timespec="seconds")
                manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
                return completed.returncode

    manifest["finished_at"] = datetime.now().isoformat(timespec="seconds")
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
