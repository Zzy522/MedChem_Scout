from __future__ import annotations

import argparse
import csv
import hashlib
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def relative(path: Path) -> str:
    return str(path.resolve().relative_to(ROOT.resolve())).replace("\\", "/")


def main() -> int:
    parser = argparse.ArgumentParser(description="Prepare per-article inputs for the frozen activity Gold scorer")
    parser.add_argument("combined_csv")
    parser.add_argument("--name", required=True)
    parser.add_argument(
        "--article-metrics",
        default="outputs/benchmark_release_20260907/activity/article_metrics.csv",
    )
    parser.add_argument("--split", default="test")
    parser.add_argument("--output-root", default="outputs/activity_ablation/evaluation_inputs")
    args = parser.parse_args()

    combined = (ROOT / args.combined_csv).resolve()
    metrics_path = (ROOT / args.article_metrics).resolve()
    output = (ROOT / args.output_root / args.name).resolve()
    rows = read_csv(combined)
    metrics = read_csv(metrics_path)

    frozen: dict[str, dict[str, str]] = {}
    for row in metrics:
        if row.get("split", "").strip().lower() != args.split.strip().lower():
            continue
        uid = row.get("article_uid", "").strip()
        if uid:
            frozen.setdefault(uid, row)
    if len(frozen) != 48 and args.split == "test":
        raise ValueError(f"Expected 48 frozen test articles, found {len(frozen)}")

    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        uid = row.get("article_uid", "").strip()
        if uid not in frozen:
            raise ValueError(f"Prediction outside frozen {args.split} split: {uid}")
        grouped[uid].append(row)

    fields = list(rows[0]) if rows else [
        "article_uid", "compound_id", "compound_name", "target", "metric_name",
        "extracted_value", "unit", "page_index", "recruiting_protein", "cell_type", "notes",
    ]
    manifest: list[dict[str, str]] = []
    for uid in sorted(frozen):
        prediction_path = output / "predictions" / f"{uid}_activity.csv"
        article_rows = grouped.get(uid, [])
        write_csv(prediction_path, article_rows, fields)
        meta = frozen[uid]
        manifest.append({
            "article_uid": uid,
            "benchmark_group": meta.get("dataset", ""),
            "journal": meta.get("journal", ""),
            "article_type": meta.get("article_type", ""),
            "sample_id": meta.get("sample_id", ""),
            "split": meta.get("split", ""),
            "prediction_rows": str(len(article_rows)),
            "activity_csv": relative(prediction_path),
            "activity_csv_sha256": sha256(prediction_path),
            "source_combined_csv": relative(combined),
            "source_combined_sha256": sha256(combined),
        })
    manifest_path = output / "manifest.csv"
    write_csv(manifest_path, manifest, list(manifest[0]))
    print({
        "name": args.name,
        "articles": len(manifest),
        "prediction_rows": sum(int(row["prediction_rows"]) for row in manifest),
        "zero_prediction_articles": [row["article_uid"] for row in manifest if int(row["prediction_rows"]) == 0],
        "manifest": str(manifest_path),
        "manifest_sha256": sha256(manifest_path),
    })
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
