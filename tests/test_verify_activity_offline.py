from __future__ import annotations

import csv

from auxiliary_scripts.verify_activity_offline import (
    ArticleSummary,
    VerificationResult,
    build_claims,
    write_summary_csv,
    write_verified_csv,
)


HEADERS = [
    "article_id",
    "compound_id",
    "target",
    "metric",
    "extracted_value",
]


def test_empty_activity_row_is_no_in_scope_activity_not_claim():
    rows = [
        {
            "article_id": "paper-1",
            "compound_id": "1",
            "target": "",
            "metric": "",
            "extracted_value": "",
        },
        {
            "article_id": "paper-1",
            "compound_id": "2",
            "target": "BTK",
            "metric": "ic50_biochemical",
            "extracted_value": "12 nM",
        },
    ]

    claims, no_scope = build_claims(rows, HEADERS)

    assert len(claims) == 1
    assert claims[0].compound_id == "2"
    assert no_scope == {0}


def test_verified_csv_uses_explicit_no_in_scope_state(tmp_path):
    rows = [
        {
            "article_id": "paper-1",
            "compound_id": "1",
            "target": "",
            "metric": "",
            "extracted_value": "",
        }
    ]

    write_verified_csv(tmp_path, "paper-1", rows, HEADERS, [], {0})

    with (tmp_path / "paper-1_verified.csv").open(encoding="utf-8-sig", newline="") as handle:
        saved = list(csv.DictReader(handle))
    assert saved[0]["_verification"] == "NO_IN_SCOPE_ACTIVITY"
    assert "excluded from the claim-level denominator" in saved[0]["_evidence"]


def test_summary_denominator_excludes_scope_states(tmp_path):
    summary = ArticleSummary(
        article_id="paper-1",
        total=5,
        correct=2,
        incorrect=1,
        uncertain=1,
        out_of_scope=1,
        no_in_scope_activity=3,
        skip=3,
        missing=2,
    )
    assert summary.total_evaluable == 4

    write_summary_csv(tmp_path, [summary])

    with (tmp_path / "summary.csv").open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    article, total = rows
    assert article["claims_submitted"] == "5"
    assert article["total_evaluable"] == "4"
    assert article["accuracy"] == "50.0%"
    assert article["resolved_accuracy"] == "66.7%"
    assert article["adjudication_coverage"] == "75.0%"
    assert total["out_of_scope"] == "1"
    assert total["no_in_scope_activity"] == "3"


def test_out_of_scope_verdict_is_not_evaluable():
    summary = ArticleSummary(
        article_id="paper-1",
        total=1,
        out_of_scope=1,
    )
    result = VerificationResult("OUT_OF_SCOPE", 0, "paper-1")

    assert result.verdict == "OUT_OF_SCOPE"
    assert summary.total_evaluable == 0
