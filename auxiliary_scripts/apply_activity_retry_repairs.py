from __future__ import annotations

import csv
import hashlib
import json
import shutil
from datetime import datetime
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RUN_ROOT = ROOT / "outputs" / "activity_ablation_cross_model_full"
RETRY_ROOT = RUN_ROOT / "retry_temperature0_20260909"
AUDIT_ROOT = RUN_ROOT / "repair_audit_temperature0_20260909"

REPAIRS = (
    ("hy3", "full", ("JMC_INHIBITOR_33",)),
    ("qwen3.5-plus", "full", ("JMC_AGONIST_03", "JMC_DEGRADER_06")),
    ("qwen3.5-plus", "no_table_boost", ("JMC_AGONIST_03",)),
)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        return list(reader.fieldnames or []), list(reader)


def write_csv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    AUDIT_ROOT.mkdir(parents=True, exist_ok=True)
    manifest_path = AUDIT_ROOT / "repair_manifest.json"
    if manifest_path.exists():
        raise RuntimeError(
            f"Repair was already applied; refusing to overwrite the original audit backup: {manifest_path}"
        )
    records: list[dict[str, object]] = []
    for model, arm, article_uids in REPAIRS:
        original_dir = RUN_ROOT / model / arm
        retry_dir = RETRY_ROOT / model / arm
        original_csv = original_dir / "predictions.csv"
        retry_csv = retry_dir / "predictions.csv"
        backup_dir = AUDIT_ROOT / model / arm
        backup_dir.mkdir(parents=True, exist_ok=True)
        backup_csv = backup_dir / "predictions_before_retry.csv"

        fields, original_rows = read_csv(original_csv)
        retry_fields, retry_rows = read_csv(retry_csv)
        if fields != retry_fields:
            raise ValueError(f"CSV schema mismatch for {model}/{arm}")
        allowed = set(article_uids)
        retry_seen = {row.get("article_uid", "") for row in retry_rows}
        if retry_seen != allowed:
            raise ValueError(
                f"Retry article mismatch for {model}/{arm}: expected {sorted(allowed)}, "
                f"found {sorted(retry_seen)}"
            )
        if any(not row.get("compound_id") and not row.get("compound_name") for row in retry_rows):
            raise ValueError(f"Retry contains unidentified compound row for {model}/{arm}")

        shutil.copy2(original_csv, backup_csv)
        kept = [row for row in original_rows if row.get("article_uid", "") not in allowed]
        merged = kept + retry_rows
        merged.sort(key=lambda row: (row.get("article_uid", ""), int(row.get("source_row_number", "0") or 0)))
        write_csv(original_csv, fields, merged)

        checkpoint_backups = backup_dir / "checkpoints_before_retry"
        checkpoint_backups.mkdir(parents=True, exist_ok=True)
        for uid in article_uids:
            original_checkpoint = original_dir / "checkpoints" / f"{uid}.json"
            retry_checkpoint = retry_dir / "checkpoints" / f"{uid}.json"
            payload = json.loads(retry_checkpoint.read_text(encoding="utf-8"))
            if payload.get("article_uid") != uid or not payload.get("activity_records"):
                raise ValueError(f"Invalid retry checkpoint: {retry_checkpoint}")
            shutil.copy2(original_checkpoint, checkpoint_backups / original_checkpoint.name)
            shutil.copy2(retry_checkpoint, original_checkpoint)

        records.append({
            "model": model,
            "arm": arm,
            "article_uids": list(article_uids),
            "temperature": 0.0,
            "rows_before": len(original_rows),
            "rows_replaced": len(original_rows) - len(kept),
            "rows_inserted": len(retry_rows),
            "rows_after": len(merged),
            "original_sha256": sha256(backup_csv),
            "retry_sha256": sha256(retry_csv),
            "repaired_sha256": sha256(original_csv),
            "original_backup": str(backup_csv),
            "retry_source": str(retry_csv),
            "repaired_output": str(original_csv),
        })

    manifest = {
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "policy": "Replace only the four predeclared JSON-parse-failure article outputs with successful temperature=0 retries.",
        "repairs": records,
    }
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(manifest, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
