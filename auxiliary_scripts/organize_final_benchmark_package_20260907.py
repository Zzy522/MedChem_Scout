"""Assemble the single user-facing JCIM benchmark package.

The canonical Gold and benchmark release remain in place for reproducibility.
This script only copies verified current artifacts into a clean distribution
folder and writes a SHA-256 manifest. Superseded deletion is performed
separately after this package passes validation.
"""
from __future__ import annotations

import csv
import hashlib
import json
import shutil
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OUTPUTS = ROOT / "outputs"
GOLD = OUTPUTS / "GOLD_FINAL_60_v2"
RELEASE = OUTPUTS / "benchmark_release_20260907"
FINAL = OUTPUTS / "JCIM_BENCHMARK_FINAL_20260907"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def copy_file(source: Path, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, destination)


def copy_tree(source: Path, destination: Path) -> None:
    if not source.is_dir():
        raise FileNotFoundError(source)
    shutil.copytree(source, destination)


def main() -> None:
    if FINAL.exists():
        raise FileExistsError(f"Refusing to overwrite existing final package: {FINAL}")

    validation = json.loads((RELEASE / "validation_release.json").read_text(encoding="utf-8-sig"))
    if validation.get("status") != "PASS":
        raise AssertionError("Current benchmark release has not passed validation")
    gold_version = json.loads((GOLD / "GOLD_VERSION.json").read_text(encoding="utf-8-sig"))
    if gold_version.get("version") != "GOLD_FINAL_60_v2_20260907":
        raise AssertionError("Unexpected Gold version")

    # 01: final human Gold and its provenance.
    copy_tree(GOLD, FINAL / "01_GOLD_FINAL_60")

    # 02: all metric tables, ledgers, audit tables, and validation artifacts.
    results = FINAL / "02_BENCHMARK_RESULTS"
    results.mkdir(parents=True)
    for item in RELEASE.iterdir():
        if item.name in {"figures", "README_结果与方法.md", "FIGURE_CAPTIONS_中文.md", "PROGRESS.md"}:
            continue
        destination = results / item.name
        if item.is_dir():
            copy_tree(item, destination)
        else:
            copy_file(item, destination)

    # 03: one place for every paper figure and its exact source table.
    copy_tree(RELEASE / "figures", FINAL / "03_PAPER_FIGURES")
    copy_file(RELEASE / "FIGURE_CAPTIONS_中文.md", FINAL / "03_PAPER_FIGURES" / "FIGURE_CAPTIONS_中文.md")

    # 04: reader-facing method/result documentation.
    docs = FINAL / "04_DOCUMENTATION"
    copy_file(RELEASE / "README_结果与方法.md", docs / "README_结果与方法.md")
    copy_file(RELEASE / "PROGRESS.md", docs / "PROGRESS.md")
    copy_file(RELEASE / "validation_release.json", docs / "validation_release.json")
    copy_file(RELEASE / "validation_tests.txt", docs / "validation_tests.txt")

    readme = """# JCIM benchmark final package (2026-09-07)

This is the only user-facing benchmark package to use for manuscript tables and figures.

## Contents

- `01_GOLD_FINAL_60`: final structure and activity Gold, correction audit, and Gold version metadata.
- `02_BENCHMARK_RESULTS`: structure, activity, joint, CP, confidence-harness, chemistry-validation, article-level, and audit tables.
- `03_PAPER_FIGURES`: six figures in PNG/PDF/SVG plus one exact source CSV per figure and Chinese captions.
- `04_DOCUMENTATION`: methods/results report and release validation evidence.

## Main independent-test results

- Final structure, P1 stereo-sensitive: TP 1915, FP 8, FN 114; precision 99.58%, recall 94.38%, F1 96.91%.
- Activity entry: precision 96.39%, recall 97.04%, F1 96.72%.
- Activity compound-complete: precision 95.23%, recall 92.86%, F1 94.03%.
- Joint structure plus complete activity: precision 94.45%, recall 88.51%, F1 91.38%.

The SHA-256 manifest covers every file in this package except the manifest itself.
"""
    (FINAL / "README.md").write_text(readme, encoding="utf-8")

    deleted_items = [
        "outputs/GOLD_60",
        "outputs/GOLD_60.zip",
        "outputs/GOLD_FINAL_60",
        "outputs/benchmark_gold_clarification_20260905",
        "outputs/benchmark_v2_20260905",
        "outputs/benchmark_final_evaluation_20260906",
        "outputs/benchmark_release_20260906",
        "outputs/joint_structure_activity_evaluation_20260905",
        "outputs/activity_gold_evaluation_20260905",
        "outputs/cp_gold",
        "outputs/cp_no_gold",
        "outputs/all60_article_metrics.csv",
        "outputs/all60_gold_records.csv",
        "outputs/benchmark_scores_60_20260906.csv",
    ]
    deletion_log = FINAL / "04_DOCUMENTATION" / "DELETED_SUPERSEDED_ITEMS.csv"
    with deletion_log.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["path", "reason", "status"])
        writer.writeheader()
        writer.writerows(
            {
                "path": item,
                "reason": "Superseded by GOLD_FINAL_60_v2 and benchmark_release_20260907",
                "status": "REMOVED_AFTER_FINAL_PACKAGE_VALIDATION",
            }
            for item in deleted_items
        )

    figure_files = list((FINAL / "03_PAPER_FIGURES").iterdir())
    for extension in (".png", ".pdf", ".svg"):
        count = sum(path.suffix.lower() == extension for path in figure_files)
        if count != 6:
            raise AssertionError(f"Expected 6 {extension} figures, found {count}")
    source_csv_count = sum(path.name.endswith("_source.csv") for path in figure_files)
    # Figure 3 has separate entity-level and composition source tables.
    if source_csv_count != 7:
        raise AssertionError(f"Expected 7 figure source CSVs, found {source_csv_count}")

    manifest_rows = []
    for path in sorted(FINAL.rglob("*")):
        if not path.is_file() or path.name == "FINAL_MANIFEST.csv":
            continue
        relative = path.relative_to(FINAL).as_posix()
        manifest_rows.append(
            {
                "section": relative.split("/", 1)[0],
                "relative_path": relative,
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
        )
    manifest_path = FINAL / "FINAL_MANIFEST.csv"
    with manifest_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["section", "relative_path", "bytes", "sha256"])
        writer.writeheader()
        writer.writerows(manifest_rows)

    # Re-read and verify every manifest entry.
    with manifest_path.open(encoding="utf-8-sig", newline="") as handle:
        saved_rows = list(csv.DictReader(handle))
    for row in saved_rows:
        path = FINAL / row["relative_path"]
        if not path.is_file() or int(row["bytes"]) != path.stat().st_size or row["sha256"] != sha256(path):
            raise AssertionError(f"Manifest mismatch: {row['relative_path']}")

    print(
        json.dumps(
            {
                "status": "PASS",
                "final_package": str(FINAL),
                "manifest_files": len(saved_rows),
                "figures_each_format": 6,
                "figure_source_csvs": source_csv_count,
                "gold_structure_rows": gold_version["structure_rows"],
                "gold_activity_rows": gold_version["activity_rows"],
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
