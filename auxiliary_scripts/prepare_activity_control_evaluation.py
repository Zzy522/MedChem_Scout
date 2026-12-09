#!/usr/bin/env python
"""Build a test-only manifest for rescoring the frozen activity control."""

from __future__ import annotations

import csv
import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def main() -> int:
    split_rows = read_csv(ROOT / "outputs/benchmark_release_20260907/split_manifest.csv")
    frozen_predictions = read_csv(
        ROOT / "outputs/benchmark_release_20260907/activity/prediction_audit.csv"
    )
    predictions_by_article: dict[str, list[dict[str, str]]] = {}
    for row in frozen_predictions:
        predictions_by_article.setdefault(row["article_uid"], []).append(row)
    prediction_dir = ROOT / "outputs/activity_ablation/evaluation_inputs/control/predictions"
    prediction_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for split in split_rows:
        if split["split"] != "test":
            continue
        source_rows = predictions_by_article[split["article_uid"]]
        prediction_path = prediction_dir / f"{split['article_uid']}_activity.csv"
        fields = [
            "article_uid", "compound_id", "compound_name", "target", "metric_name",
            "extracted_value", "unit", "cell_type", "recruiting_protein", "assay_context",
        ]
        exported = [
            {
                "article_uid": row["article_uid"],
                "compound_id": row["compound_id"],
                "compound_name": row["compound_name"],
                "target": row["target"],
                "metric_name": row["metric"],
                "extracted_value": row["value"],
                "unit": row["unit"],
                "cell_type": row["cell"],
                "recruiting_protein": row["recruiter"],
                "assay_context": row["context"],
            }
            for row in source_rows
        ]
        with prediction_path.open("w", encoding="utf-8-sig", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(exported)
        prediction_rows = len(exported)
        relative_path = prediction_path.resolve().relative_to(ROOT.resolve()).as_posix()
        prediction_sha = hashlib.sha256(prediction_path.read_bytes()).hexdigest()
        rows.append(
            {
                "article_uid": split["article_uid"],
                "benchmark_group": split["benchmark_group"],
                "journal": split["journal"],
                "article_type": split["article_type"],
                "sample_id": split["sample_id"],
                "split": "test",
                "prediction_rows": prediction_rows,
                "activity_csv": relative_path,
                "activity_csv_sha256": prediction_sha,
            }
        )
    assert len(rows) == 48
    output = ROOT / "outputs/activity_ablation/evaluation_inputs/control/manifest.csv"
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(output.resolve())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
