from __future__ import annotations

import csv
import hashlib
import json
import shutil
from datetime import datetime
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RUN_ROOT = ROOT / "outputs" / "activity_ablation_extended_models_20260910"
MODEL = "glm-5.3-flash"
ARM = "no_table_boost"
ARTICLE_UID = "EJMC_AGONIST_03"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        return list(reader.fieldnames or []), list(reader)


def write_csv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    original_dir = RUN_ROOT / MODEL / ARM
    retry_dir = RUN_ROOT / "retry_temperature0" / MODEL / ARM
    audit_dir = RUN_ROOT / "repair_audit_temperature0" / MODEL / ARM
    audit_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = RUN_ROOT / "repair_audit_temperature0" / "repair_manifest.json"
    if manifest_path.exists():
        raise RuntimeError(f"Repair already applied: {manifest_path}")

    original_csv = original_dir / "predictions.csv"
    retry_csv = retry_dir / "predictions.csv"
    original_checkpoint = original_dir / "checkpoints" / f"{ARTICLE_UID}.json"
    retry_checkpoint = retry_dir / "checkpoints" / f"{ARTICLE_UID}.json"
    original_payload = json.loads(original_checkpoint.read_text(encoding="utf-8"))
    retry_payload = json.loads(retry_checkpoint.read_text(encoding="utf-8"))
    parse_error = (
        original_payload.get("diagnostics", {})
        .get("blocks", [{}])[0]
        .get("parse_error", "")
    )
    if parse_error != "json_not_found" or original_payload.get("activity_records"):
        raise ValueError("Original checkpoint is not the predeclared empty JSON-parse failure")
    if retry_payload.get("article_uid") != ARTICLE_UID or not retry_payload.get("activity_records"):
        raise ValueError("Retry checkpoint is empty or belongs to another article")

    fields, original_rows = read_csv(original_csv)
    retry_fields, retry_rows = read_csv(retry_csv)
    if fields != retry_fields:
        raise ValueError("Retry CSV schema differs from the frozen output schema")
    if {row.get("article_uid", "") for row in retry_rows} != {ARTICLE_UID}:
        raise ValueError("Retry CSV contains an unexpected article")

    backup_csv = audit_dir / "predictions_before_retry.csv"
    backup_checkpoint = audit_dir / f"{ARTICLE_UID}_checkpoint_before_retry.json"
    shutil.copy2(original_csv, backup_csv)
    shutil.copy2(original_checkpoint, backup_checkpoint)
    kept = [row for row in original_rows if row.get("article_uid", "") != ARTICLE_UID]
    merged = kept + retry_rows
    merged.sort(key=lambda row: (row.get("article_uid", ""), int(row.get("source_row_number", "0") or 0)))
    write_csv(original_csv, fields, merged)
    shutil.copy2(retry_checkpoint, original_checkpoint)

    summary_path = original_dir / "predictions_run_summary.json"
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    summary["activity_records"] = len(merged)
    summary["output_sha256"] = sha256(original_csv)
    summary["temperature0_retry_repair"] = {
        "article_uid": ARTICLE_UID,
        "reason": "json_not_found",
        "rows_inserted": len(retry_rows),
    }
    summary_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    manifest = {
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "policy": "Replace only the predeclared JSON-parse-failure output with a same-model, same-arm, temperature=0 retry.",
        "repair": {
            "model": MODEL,
            "arm": ARM,
            "article_uid": ARTICLE_UID,
            "original_parse_error": parse_error,
            "temperature": 0.0,
            "rows_before": len(original_rows),
            "rows_replaced": len(original_rows) - len(kept),
            "rows_inserted": len(retry_rows),
            "rows_after": len(merged),
            "original_sha256": sha256(backup_csv),
            "retry_sha256": sha256(retry_csv),
            "repaired_sha256": sha256(original_csv),
        },
    }
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(manifest, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
