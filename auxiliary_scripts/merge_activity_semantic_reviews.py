#!/usr/bin/env python
"""Merge completed and fallback semantic-review ledgers with UID validation."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--supplement", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    base = json.loads(args.base.read_text(encoding="utf-8"))
    supplement = json.loads(args.supplement.read_text(encoding="utf-8"))

    pair_uids = {item["pred_uid"] for item in base.get("pairs", [])}
    prediction_uids = {item["pred_uid"] for item in base.get("predictions", [])}
    occupied = pair_uids | prediction_uids
    incoming = [*supplement.get("pairs", []), *supplement.get("predictions", [])]
    incoming_uids = [item["pred_uid"] for item in incoming]
    duplicates = sorted(occupied.intersection(incoming_uids))
    if duplicates:
        raise ValueError(f"Supplement duplicates already-reviewed prediction UIDs: {duplicates}")
    if len(incoming_uids) != len(set(incoming_uids)):
        raise ValueError("Supplement contains duplicate prediction UIDs")

    base["pairs"] = [*base.get("pairs", []), *supplement.get("pairs", [])]
    base["predictions"] = [
        *base.get("predictions", []),
        *supplement.get("predictions", []),
    ]
    base["prediction_rules"] = [
        *base.get("prediction_rules", []),
        *supplement.get("prediction_rules", []),
    ]
    base["reviewer"] = f"{base.get('reviewer', '')}; {supplement.get('reviewer', '')}"
    base["review_scope"] = (
        f"{base.get('review_scope', '')}; supplement: "
        f"{supplement.get('review_scope', '')}"
    )
    base["failures"] = []

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(base, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "output": str(args.output.resolve()),
                "pairs": len(base["pairs"]),
                "predictions": len(base["predictions"]),
                "failures": len(base["failures"]),
            },
            ensure_ascii=False,
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
