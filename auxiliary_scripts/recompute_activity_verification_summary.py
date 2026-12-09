#!/usr/bin/env python
"""Recompute v1 activity-verification denominators without calling an API.

Legacy ``SKIP`` rows are mapped to ``NO_IN_SCOPE_ACTIVITY`` and excluded from
claim-level accuracy.  Existing verified CSV files are never overwritten.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import sys


PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from auxiliary_scripts.verify_activity_offline import ArticleSummary, write_summary_csv


def count_missing_candidates(path: Path) -> dict[str, int]:
    counts: dict[str, int] = {}
    if not path.exists():
        return counts
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            article_id = str(row.get("article_id", "")).strip()
            if article_id:
                counts[article_id] = counts.get(article_id, 0) + 1
    return counts


def recompute(verified_dir: Path) -> tuple[list[ArticleSummary], list[str]]:
    missing_counts = count_missing_candidates(verified_dir / "missing_all.csv")
    summaries: list[ArticleSummary] = []
    warnings: list[str] = []

    for path in sorted(verified_dir.glob("*_verified.csv")):
        article_id = path.name.removesuffix("_verified.csv")
        counts = {
            "CORRECT": 0,
            "INCORRECT": 0,
            "UNCERTAIN": 0,
            "OUT_OF_SCOPE": 0,
            "NO_IN_SCOPE_ACTIVITY": 0,
        }
        with path.open(encoding="utf-8-sig", newline="") as handle:
            for row_number, row in enumerate(csv.DictReader(handle), start=2):
                verdict = str(row.get("_verification", "")).strip().upper()
                if verdict == "SKIP":
                    verdict = "NO_IN_SCOPE_ACTIVITY"
                if verdict in counts:
                    counts[verdict] += 1
                elif verdict:
                    warnings.append(f"{path.name}:{row_number}: unknown verdict {verdict!r}")

        submitted = (
            counts["CORRECT"]
            + counts["INCORRECT"]
            + counts["UNCERTAIN"]
            + counts["OUT_OF_SCOPE"]
        )
        summaries.append(ArticleSummary(
            article_id=article_id,
            total=submitted,
            correct=counts["CORRECT"],
            incorrect=counts["INCORRECT"],
            uncertain=counts["UNCERTAIN"],
            out_of_scope=counts["OUT_OF_SCOPE"],
            no_in_scope_activity=counts["NO_IN_SCOPE_ACTIVITY"],
            skip=counts["NO_IN_SCOPE_ACTIVITY"],
            missing=missing_counts.get(article_id, 0),
        ))
    return summaries, warnings


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("verified_dir", type=Path, help="directory containing *_verified.csv")
    parser.add_argument("--output-name", default="summary_v1_recomputed.csv")
    args = parser.parse_args()

    verified_dir = args.verified_dir.resolve()
    summaries, warnings = recompute(verified_dir)
    if not summaries:
        print(f"No *_verified.csv files found in {verified_dir}")
        return 1
    write_summary_csv(verified_dir, summaries, filename=args.output_name)
    print(f"Recomputed {len(summaries)} articles without API calls.")
    for warning in warnings:
        print(f"WARNING: {warning}")
    return 0 if not warnings else 2


if __name__ == "__main__":
    sys.exit(main())
