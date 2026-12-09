from __future__ import annotations

import argparse
import json
import math
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable

import numpy as np
import pandas as pd


STAGES = ("A", "B", "C", "D", "E")
TRANSITIONS = (("A", "B"), ("B", "C"), ("C", "D"), ("D", "E"))
POLICIES = {
    "P1_strict_end_to_end": lambda note: True,
    "P2_exclude_A_B1": lambda note: note not in {"A", "B1"},
    "P3_exclude_A": lambda note: note != "A",
}
GROUPS = (
    ("EJMCAgonist", "EJMC", "Agonist"),
    ("EJMCDegrader", "EJMC", "Degrader"),
    ("EJMCInhibitor", "EJMC", "Inhibitor"),
    ("JMCAgonist", "JMC", "Agonist"),
    ("JMCDegrader", "JMC", "Degrader"),
    ("JMCInhibitor", "JMC", "Inhibitor"),
)
FINAL_FILES = {
    dataset: Path(dataset) / "export" / "compounds_smiles.csv"
    for dataset, _, _ in GROUPS
}
UNLINKABLE = {"", "UNASSIGNED", "UNKNOWN", "N/A", "NA", "NONE", "NULL"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Evaluate CP-A--E structures against SMILES Gold.")
    parser.add_argument(
        "--gold",
        type=Path,
        default=Path("outputs/cp_gold/deduplicated/SMILES_GOLD_within_paper_deduplicated.csv"),
    )
    parser.add_argument(
        "--ledger",
        type=Path,
        default=Path("outputs/cp_no_gold/entity_ledger.csv"),
    )
    parser.add_argument(
        "--final-root",
        type=Path,
        default=Path(r"D:\Work\YJS\Agent\Test_pdf\All_in_output\boosttable"),
    )
    parser.add_argument(
        "--output-root", type=Path, default=Path("outputs/cp_gold/evaluation")
    )
    parser.add_argument(
        "--excluded-identities",
        type=Path,
        default=None,
        help="Optional audited CSV of identities excluded from Gold (for example ambiguous structures).",
    )
    parser.add_argument("--bootstrap-iterations", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20260902)
    return parser.parse_args()


def clean(value: Any) -> str:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return ""
    return str(value).strip()


def split_pipe(value: Any) -> list[str]:
    text = clean(value)
    if not text:
        return []
    return [part.strip() for part in text.split(" | ") if part.strip()]


def bool_text(value: Any) -> bool:
    return clean(value).lower() in {"true", "1", "yes"}


def safe_div(n: float | int, d: float | int) -> float:
    return float(n) / float(d) if d else math.nan


def f1_score(precision: float, recall: float) -> float:
    if math.isnan(precision) or math.isnan(recall) or precision + recall == 0:
        return math.nan if math.isnan(precision) or math.isnan(recall) else 0.0
    return 2 * precision * recall / (precision + recall)


def labels_for_gold(row: pd.Series) -> list[str]:
    values: list[str] = []
    for column in ("compound_id", "duplicate_compound_ids", "compound_name", "duplicate_compound_names"):
        values.extend(split_pipe(row.get(column, "")))
    result: list[str] = []
    seen: set[str] = set()
    for value in values:
        if value.upper() in UNLINKABLE or value in seen:
            continue
        seen.add(value)
        result.append(value)
    return result


def prediction_state(
    raw_set: set[str],
    iso_set: set[str],
    conn_set: set[str],
    gold_iso: str,
    gold_conn: str,
    mode: str,
) -> str:
    if not raw_set:
        return "missing_prediction"
    if not iso_set:
        return "invalid_predicted_smiles"
    if mode == "stereo_sensitive":
        if iso_set == {gold_iso}:
            return "correct_unique"
        if gold_iso in iso_set:
            return "correct_with_conflict"
        if gold_conn in conn_set:
            return "stereo_only_error"
        return "wrong_connectivity"
    if conn_set == {gold_conn}:
        return "correct_unique"
    if gold_conn in conn_set:
        return "correct_with_conflict"
    return "wrong_connectivity"


def sets_from_ledger_rows(rows: list[pd.Series], stage: str) -> tuple[set[str], set[str], set[str]]:
    raw: set[str] = set()
    iso: set[str] = set()
    conn: set[str] = set()
    for row in rows:
        raw.update(split_pipe(row.get(f"smiles_{stage}", "")))
        iso.update(split_pipe(row.get(f"canonical_isomeric_{stage}", "")))
        conn.update(split_pipe(row.get(f"canonical_connectivity_{stage}", "")))
    return raw, iso, conn


def scope_subsets(frame: pd.DataFrame) -> Iterable[tuple[str, str, pd.DataFrame]]:
    yield "overall", "Overall", frame
    for dataset in sorted(frame["dataset"].unique()):
        yield "dataset", dataset, frame[frame["dataset"] == dataset]
    for journal in sorted(frame["journal"].unique()):
        yield "journal", journal, frame[frame["journal"] == journal]
    for article_type in sorted(frame["article_type"].unique()):
        yield "article_type", article_type, frame[frame["article_type"] == article_type]


def bootstrap_id_metrics(
    paper_counts: pd.DataFrame,
    iterations: int,
    rng: np.random.Generator,
) -> dict[str, tuple[float, float]]:
    if paper_counts.empty:
        return {key: (math.nan, math.nan) for key in ("accuracy", "precision", "recall", "f1")}
    values = paper_counts[["n_gold", "predicted", "correct"]].to_numpy(dtype=float)
    estimates: dict[str, list[float]] = defaultdict(list)
    for _ in range(iterations):
        sampled = values[rng.integers(0, len(values), len(values))]
        n_gold, predicted, correct = sampled.sum(axis=0)
        accuracy = safe_div(correct, n_gold)
        precision = safe_div(correct, predicted)
        recall = safe_div(correct, n_gold)
        estimates["accuracy"].append(accuracy)
        estimates["precision"].append(precision)
        estimates["recall"].append(recall)
        estimates["f1"].append(f1_score(precision, recall))
    return {
        key: tuple(np.nanpercentile(np.asarray(vals, dtype=float), [2.5, 97.5]))
        for key, vals in estimates.items()
    }


def bootstrap_set_metrics(
    paper_counts: pd.DataFrame,
    iterations: int,
    rng: np.random.Generator,
) -> dict[str, tuple[float, float]]:
    if paper_counts.empty:
        return {key: (math.nan, math.nan) for key in ("accuracy", "precision", "recall", "f1")}
    values = paper_counts[["tp", "fp", "fn"]].to_numpy(dtype=float)
    estimates: dict[str, list[float]] = defaultdict(list)
    for _ in range(iterations):
        sampled = values[rng.integers(0, len(values), len(values))]
        tp, fp, fn = sampled.sum(axis=0)
        precision = safe_div(tp, tp + fp)
        recall = safe_div(tp, tp + fn)
        estimates["accuracy"].append(safe_div(tp, tp + fp + fn))
        estimates["precision"].append(precision)
        estimates["recall"].append(recall)
        estimates["f1"].append(f1_score(precision, recall))
    return {
        key: tuple(np.nanpercentile(np.asarray(vals, dtype=float), [2.5, 97.5]))
        for key, vals in estimates.items()
    }


def summarize_id_metrics(
    detail: pd.DataFrame,
    iterations: int,
    rng: np.random.Generator,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    paper_rows: list[dict[str, Any]] = []
    summary_rows: list[dict[str, Any]] = []
    for policy in POLICIES:
        eligible_col = f"eligible_{policy}"
        for stage in STAGES:
            stage_data = detail[(detail["stage"] == stage) & detail[eligible_col]]
            for mode in ("stereo_sensitive", "connectivity_only"):
                state_col = f"state_{mode}"
                for (dataset, journal, article_type, sample_id), subset in stage_data.groupby(
                    ["dataset", "journal", "article_type", "sample_id"], sort=False
                ):
                    n_gold = len(subset)
                    predicted = int((subset[state_col] != "missing_prediction").sum())
                    valid = int(
                        (~subset[state_col].isin(["missing_prediction", "invalid_predicted_smiles"])).sum()
                    )
                    correct = int((subset[state_col] == "correct_unique").sum())
                    precision = safe_div(correct, predicted)
                    recall = safe_div(correct, n_gold)
                    paper_rows.append(
                        {
                            "evaluation_layer": "id_aligned",
                            "policy": policy,
                            "equivalence": mode,
                            "stage": stage,
                            "dataset": dataset,
                            "journal": journal,
                            "article_type": article_type,
                            "sample_id": sample_id,
                            "n_gold": n_gold,
                            "predicted": predicted,
                            "valid": valid,
                            "correct": correct,
                            "missing": int((subset[state_col] == "missing_prediction").sum()),
                            "invalid": int((subset[state_col] == "invalid_predicted_smiles").sum()),
                            "correct_with_conflict": int(
                                (subset[state_col] == "correct_with_conflict").sum()
                            ),
                            "stereo_only_error": int(
                                (subset[state_col] == "stereo_only_error").sum()
                            ),
                            "wrong_connectivity": int(
                                (subset[state_col] == "wrong_connectivity").sum()
                            ),
                            "accuracy": safe_div(correct, n_gold),
                            "precision": precision,
                            "recall": recall,
                            "f1": f1_score(precision, recall),
                        }
                    )
    paper = pd.DataFrame(paper_rows)

    for (policy, mode, stage), stage_data in paper.groupby(
        ["policy", "equivalence", "stage"], sort=False
    ):
        for scope_level, scope_key, subset in scope_subsets(stage_data):
            counts = subset[["n_gold", "predicted", "valid", "correct", "missing", "invalid", "correct_with_conflict", "stereo_only_error", "wrong_connectivity"]].sum()
            precision = safe_div(counts["correct"], counts["predicted"])
            recall = safe_div(counts["correct"], counts["n_gold"])
            cis = bootstrap_id_metrics(subset, iterations, rng)
            summary_rows.append(
                {
                    "evaluation_layer": "id_aligned",
                    "policy": policy,
                    "equivalence": mode,
                    "stage": stage,
                    "scope_level": scope_level,
                    "scope_key": scope_key,
                    "paper_count": len(subset),
                    **{key: int(value) for key, value in counts.items()},
                    "coverage": safe_div(counts["predicted"], counts["n_gold"]),
                    "rdkit_valid_yield": safe_div(counts["valid"], counts["n_gold"]),
                    "conditional_validity": safe_div(counts["valid"], counts["predicted"]),
                    "accuracy": recall,
                    "precision": precision,
                    "recall": recall,
                    "f1": f1_score(precision, recall),
                    "accuracy_ci_low": cis["accuracy"][0],
                    "accuracy_ci_high": cis["accuracy"][1],
                    "precision_ci_low": cis["precision"][0],
                    "precision_ci_high": cis["precision"][1],
                    "recall_ci_low": cis["recall"][0],
                    "recall_ci_high": cis["recall"][1],
                    "f1_ci_low": cis["f1"][0],
                    "f1_ci_high": cis["f1"][1],
                    "macro_accuracy": subset["accuracy"].mean(),
                    "macro_precision": subset["precision"].mean(),
                    "macro_recall": subset["recall"].mean(),
                    "macro_f1": subset["f1"].mean(),
                }
            )
    return paper, pd.DataFrame(summary_rows)


def summarize_set_metrics(
    gold: pd.DataFrame,
    ledger: pd.DataFrame,
    iterations: int,
    rng: np.random.Generator,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    paper_rows: list[dict[str, Any]] = []
    for policy in POLICIES:
        eligible_col = f"eligible_{policy}"
        for (dataset, journal, article_type, sample_id), paper_gold_all in gold.groupby(
            ["dataset", "journal", "article_type", "sample_id"], sort=False
        ):
            paper_ledger = ledger[
                (ledger["dataset"] == dataset) & (ledger["sample_id"] == sample_id)
            ]
            included_gold = paper_gold_all[paper_gold_all[eligible_col]]
            excluded_gold = paper_gold_all[~paper_gold_all[eligible_col]]
            included_labels = {
                label for _, row in included_gold.iterrows() for label in row["gold_labels"]
            }
            excluded_labels = {
                label for _, row in excluded_gold.iterrows() for label in row["gold_labels"]
            }
            for stage in STAGES:
                kept_ledger = []
                invalid_entities = 0
                for _, ledger_row in paper_ledger.iterrows():
                    label = clean(ledger_row["entity_key"]).removeprefix("LABEL::")
                    if label in excluded_labels and label not in included_labels:
                        continue
                    kept_ledger.append(ledger_row)
                    if bool_text(ledger_row.get(f"has_smiles_{stage}")) and not bool_text(
                        ledger_row.get(f"rdkit_valid_{stage}")
                    ):
                        invalid_entities += 1
                for mode, gold_col, pred_col in (
                    ("stereo_sensitive", "canonical_isomeric_smiles", f"canonical_isomeric_{stage}"),
                    ("connectivity_only", "canonical_connectivity_smiles", f"canonical_connectivity_{stage}"),
                ):
                    gold_set = set(included_gold[gold_col].dropna().astype(str)) - {""}
                    predicted_set: set[str] = set()
                    for ledger_row in kept_ledger:
                        predicted_set.update(split_pipe(ledger_row.get(pred_col, "")))
                    tp = len(gold_set & predicted_set)
                    fp = len(predicted_set - gold_set)
                    fn = len(gold_set - predicted_set)
                    precision = safe_div(tp, tp + fp)
                    recall = safe_div(tp, tp + fn)
                    paper_rows.append(
                        {
                            "evaluation_layer": "paper_structure_set",
                            "policy": policy,
                            "equivalence": mode,
                            "stage": stage,
                            "dataset": dataset,
                            "journal": journal,
                            "article_type": article_type,
                            "sample_id": sample_id,
                            "n_gold": len(gold_set),
                            "n_predicted_unique": len(predicted_set),
                            "tp": tp,
                            "fp": fp,
                            "fn": fn,
                            "invalid_entity_count": invalid_entities,
                            "accuracy": safe_div(tp, tp + fp + fn),
                            "precision": precision,
                            "recall": recall,
                            "f1": f1_score(precision, recall),
                        }
                    )
    paper = pd.DataFrame(paper_rows)
    summary_rows: list[dict[str, Any]] = []
    for (policy, mode, stage), stage_data in paper.groupby(
        ["policy", "equivalence", "stage"], sort=False
    ):
        for scope_level, scope_key, subset in scope_subsets(stage_data):
            counts = subset[["n_gold", "n_predicted_unique", "tp", "fp", "fn", "invalid_entity_count"]].sum()
            precision = safe_div(counts["tp"], counts["tp"] + counts["fp"])
            recall = safe_div(counts["tp"], counts["tp"] + counts["fn"])
            cis = bootstrap_set_metrics(subset, iterations, rng)
            summary_rows.append(
                {
                    "evaluation_layer": "paper_structure_set",
                    "policy": policy,
                    "equivalence": mode,
                    "stage": stage,
                    "scope_level": scope_level,
                    "scope_key": scope_key,
                    "paper_count": len(subset),
                    **{key: int(value) for key, value in counts.items()},
                    "accuracy": safe_div(counts["tp"], counts["tp"] + counts["fp"] + counts["fn"]),
                    "precision": precision,
                    "recall": recall,
                    "f1": f1_score(precision, recall),
                    "accuracy_ci_low": cis["accuracy"][0],
                    "accuracy_ci_high": cis["accuracy"][1],
                    "precision_ci_low": cis["precision"][0],
                    "precision_ci_high": cis["precision"][1],
                    "recall_ci_low": cis["recall"][0],
                    "recall_ci_high": cis["recall"][1],
                    "f1_ci_low": cis["f1"][0],
                    "f1_ci_high": cis["f1"][1],
                    "macro_accuracy": subset["accuracy"].mean(),
                    "macro_precision": subset["precision"].mean(),
                    "macro_recall": subset["recall"].mean(),
                    "macro_f1": subset["f1"].mean(),
                }
            )
    return paper, pd.DataFrame(summary_rows)


def transition_outcome(before_state: str, after_state: str, changed: bool = True) -> str:
    before_correct = before_state == "correct_unique"
    after_correct = after_state == "correct_unique"
    before_missing = before_state == "missing_prediction"
    after_missing = after_state == "missing_prediction"
    if before_missing and after_correct:
        return "correct_fill"
    if before_missing and not after_correct and not after_missing:
        return "wrong_fill"
    if before_missing and after_missing:
        return "remained_missing"
    if not before_correct and after_correct:
        return "corrected_error"
    if before_correct and not after_correct:
        return "introduced_error"
    if before_correct and after_correct:
        return "remained_correct"
    if after_missing:
        return "wrong_to_missing"
    return "changed_still_wrong" if changed else "remained_wrong"


def build_gold_transitions(entity_detail: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    indexed = entity_detail.set_index(["gold_row_id", "stage"], drop=False)
    for gold_row_id in entity_detail["gold_row_id"].unique():
        for before, after in TRANSITIONS:
            b = indexed.loc[(gold_row_id, before)]
            a = indexed.loc[(gold_row_id, after)]
            if isinstance(b, pd.DataFrame):
                b = b.iloc[0]
            if isinstance(a, pd.DataFrame):
                a = a.iloc[0]
            base = {
                "gold_row_id": gold_row_id,
                "dataset": b["dataset"],
                "journal": b["journal"],
                "article_type": b["article_type"],
                "sample_id": b["sample_id"],
                "compound_id": b["compound_id"],
                "missing_note": b["missing_note"],
                "transition": f"{before}->{after}",
                "before_iso_set": b["predicted_isomeric_set"],
                "after_iso_set": a["predicted_isomeric_set"],
                "before_conn_set": b["predicted_connectivity_set"],
                "after_conn_set": a["predicted_connectivity_set"],
            }
            for policy in POLICIES:
                base[f"eligible_{policy}"] = bool(b[f"eligible_{policy}"])
            for mode in ("stereo_sensitive", "connectivity_only"):
                before_state = b[f"state_{mode}"]
                after_state = a[f"state_{mode}"]
                set_col = "predicted_isomeric_set" if mode == "stereo_sensitive" else "predicted_connectivity_set"
                changed = b[set_col] != a[set_col]
                base[f"before_state_{mode}"] = before_state
                base[f"after_state_{mode}"] = after_state
                base[f"outcome_{mode}"] = transition_outcome(before_state, after_state, changed)
            rows.append(base)
    return pd.DataFrame(rows)


def summarize_module_contributions(transitions: pd.DataFrame) -> pd.DataFrame:
    output: list[dict[str, Any]] = []
    for policy in POLICIES:
        eligible = transitions[transitions[f"eligible_{policy}"]]
        for (transition, mode), stage_data in (
            (key, eligible[eligible["transition"] == key[0]])
            for key in [(transition, mode) for transition in [f"{a}->{b}" for a, b in TRANSITIONS] for mode in ("stereo_sensitive", "connectivity_only")]
        ):
            before_col = f"before_state_{mode}"
            after_col = f"after_state_{mode}"
            outcome_col = f"outcome_{mode}"
            for scope_level, scope_key, subset in scope_subsets(stage_data):
                counts = subset[outcome_col].value_counts().to_dict()
                correct_before = int((subset[before_col] == "correct_unique").sum())
                correct_after = int((subset[after_col] == "correct_unique").sum())
                output.append(
                    {
                        "policy": policy,
                        "equivalence": mode,
                        "transition": transition,
                        "scope_level": scope_level,
                        "scope_key": scope_key,
                        "n_gold": len(subset),
                        "correct_before": correct_before,
                        "correct_after": correct_after,
                        "net_correct_gain": correct_after - correct_before,
                        "correct_fill": counts.get("correct_fill", 0),
                        "wrong_fill": counts.get("wrong_fill", 0),
                        "corrected_error": counts.get("corrected_error", 0),
                        "introduced_error": counts.get("introduced_error", 0),
                        "changed_still_wrong": counts.get("changed_still_wrong", 0),
                        "remained_correct": counts.get("remained_correct", 0),
                        "remained_wrong": counts.get("remained_wrong", 0),
                        "remained_missing": counts.get("remained_missing", 0),
                        "wrong_to_missing": counts.get("wrong_to_missing", 0),
                    }
                )
    return pd.DataFrame(output)


def build_cp_d_adjudication(ledger: pd.DataFrame, gold: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    alias_map: dict[tuple[str, str, str], list[int]] = defaultdict(list)
    for idx, row in gold.iterrows():
        for label in row["gold_labels"]:
            alias_map[(row["dataset"], row["sample_id"], label)].append(idx)

    rows: list[dict[str, Any]] = []
    native_counts: dict[str, int] = defaultdict(int)
    for _, ledger_row in ledger.iterrows():
        raw_c, iso_c, conn_c = sets_from_ledger_rows([ledger_row], "C")
        raw_d, iso_d, conn_d = sets_from_ledger_rows([ledger_row], "D")
        if not raw_c and raw_d:
            change_class = "new_fill"
        elif raw_c and not raw_d:
            change_class = "structure_loss"
        elif raw_c and raw_d and iso_c == iso_d and iso_c:
            continue
        elif raw_c and raw_d and conn_c == conn_d and conn_c:
            change_class = "stereo_only_change"
        elif raw_c or raw_d:
            change_class = "connectivity_or_validity_change"
        else:
            continue
        native_counts[change_class] += 1

        label = clean(ledger_row["entity_key"]).removeprefix("LABEL::")
        matches = alias_map.get((ledger_row["dataset"], ledger_row["sample_id"], label), [])
        base: dict[str, Any] = {
            "dataset": ledger_row["dataset"],
            "journal": ledger_row["journal"],
            "article_type": ledger_row["article_type"],
            "sample_id": ledger_row["sample_id"],
            "entity_key": ledger_row["entity_key"],
            "compound_label": label,
            "native_change_class": change_class,
            "cp_c_smiles": " | ".join(sorted(raw_c)),
            "cp_d_smiles": " | ".join(sorted(raw_d)),
            "cp_c_canonical_isomeric": " | ".join(sorted(iso_c)),
            "cp_d_canonical_isomeric": " | ".join(sorted(iso_d)),
            "cp_c_canonical_connectivity": " | ".join(sorted(conn_c)),
            "cp_d_canonical_connectivity": " | ".join(sorted(conn_d)),
            "gold_match_count": len(matches),
        }
        if len(matches) != 1:
            base["gold_mapping_status"] = "unmatched" if not matches else "ambiguous"
            base["gold_row_id"] = ""
            base["gold_smiles"] = ""
            base["missing_note"] = ""
            for policy in POLICIES:
                base[f"eligible_{policy}"] = False
            for mode in ("stereo_sensitive", "connectivity_only"):
                base[f"cp_c_state_{mode}"] = "not_adjudicable"
                base[f"cp_d_state_{mode}"] = "not_adjudicable"
                base[f"outcome_{mode}"] = "not_adjudicable"
            rows.append(base)
            continue

        gold_row = gold.loc[matches[0]]
        base["gold_mapping_status"] = "matched_unique"
        base["gold_row_id"] = gold_row["gold_row_id"]
        base["gold_smiles"] = gold_row["smiles"]
        base["missing_note"] = gold_row["missing_note"]
        for policy in POLICIES:
            base[f"eligible_{policy}"] = bool(gold_row[f"eligible_{policy}"])
        for mode in ("stereo_sensitive", "connectivity_only"):
            c_state = prediction_state(
                raw_c,
                iso_c,
                conn_c,
                gold_row["canonical_isomeric_smiles"],
                gold_row["canonical_connectivity_smiles"],
                mode,
            )
            d_state = prediction_state(
                raw_d,
                iso_d,
                conn_d,
                gold_row["canonical_isomeric_smiles"],
                gold_row["canonical_connectivity_smiles"],
                mode,
            )
            base[f"cp_c_state_{mode}"] = c_state
            base[f"cp_d_state_{mode}"] = d_state
            base[f"outcome_{mode}"] = transition_outcome(c_state, d_state, True)
        rows.append(base)

    detail = pd.DataFrame(rows)
    # Native CP-D counts are data-dependent and therefore belong in the
    # generated audit tables, not in hard-coded regression assertions.  This
    # allows a versioned benchmark (for example, a newly completed paper) to
    # be evaluated without silently forcing the earlier snapshot totals.

    summary_rows: list[dict[str, Any]] = []
    for policy in POLICIES:
        eligible = detail[
            (detail["gold_mapping_status"] == "matched_unique")
            & detail[f"eligible_{policy}"]
        ]
        for mode in ("stereo_sensitive", "connectivity_only"):
            outcome_col = f"outcome_{mode}"
            for scope_level, scope_key, subset in scope_subsets(eligible):
                counts = subset[outcome_col].value_counts().to_dict()
                summary_rows.append(
                    {
                        "policy": policy,
                        "equivalence": mode,
                        "scope_level": scope_level,
                        "scope_key": scope_key,
                        "affected_native_total": len(detail) if scope_level == "overall" else len(
                            detail[
                                detail[
                                    {"dataset": "dataset", "journal": "journal", "article_type": "article_type"}.get(scope_level, "dataset")
                                ]
                                == scope_key
                            ]
                        ),
                        "gold_adjudicable": len(subset),
                        "correct_fill": counts.get("correct_fill", 0),
                        "wrong_fill": counts.get("wrong_fill", 0),
                        "corrected_error": counts.get("corrected_error", 0),
                        "introduced_error": counts.get("introduced_error", 0),
                        "changed_still_wrong": counts.get("changed_still_wrong", 0),
                        "remained_correct": counts.get("remained_correct", 0),
                        "wrong_to_missing": counts.get("wrong_to_missing", 0),
                        "correct_after": int(
                            (subset[f"cp_d_state_{mode}"] == "correct_unique").sum()
                        ),
                        "correct_before": int(
                            (subset[f"cp_c_state_{mode}"] == "correct_unique").sum()
                        ),
                    }
                )
    return detail, pd.DataFrame(summary_rows)


def build_reason_recovery(entity_detail: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    detail = entity_detail.copy()
    detail["reason_group"] = detail["missing_note"].replace("", "No_remark")
    for reason in sorted(detail["reason_group"].unique()):
        reason_data = detail[detail["reason_group"] == reason]
        for stage in STAGES:
            stage_data = reason_data[reason_data["stage"] == stage]
            for mode in ("stereo_sensitive", "connectivity_only"):
                state_col = f"state_{mode}"
                rows.append(
                    {
                        "reason_group": reason,
                        "stage": stage,
                        "equivalence": mode,
                        "n_gold": len(stage_data),
                        "correct": int((stage_data[state_col] == "correct_unique").sum()),
                        "missing": int((stage_data[state_col] == "missing_prediction").sum()),
                        "invalid": int((stage_data[state_col] == "invalid_predicted_smiles").sum()),
                        "accuracy": safe_div(
                            int((stage_data[state_col] == "correct_unique").sum()), len(stage_data)
                        ),
                    }
                )
    return pd.DataFrame(rows)


def build_risk_coverage(
    gold: pd.DataFrame,
    final_root: Path,
    excluded_identities: Path | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    final_frames: list[pd.DataFrame] = []
    for dataset, journal, article_type in GROUPS:
        path = final_root / FINAL_FILES[dataset]
        frame = pd.read_csv(path, dtype=str, keep_default_na=False, encoding="utf-8-sig")
        frame["dataset"] = dataset
        frame["journal"] = journal
        frame["article_type"] = article_type
        frame["sample_id"] = frame["sample_id"].map(clean)
        frame["compound_id"] = frame["compound_id"].map(clean)
        mask = (dataset == "EJMCAgonist") & (frame["sample_id"] == "3")
        frame.loc[mask, "compound_id"] = frame.loc[mask, "compound_id"].str.replace(
            r"^4月(\d+)日$", lambda m: f"4-{int(m.group(1))}", regex=True
        )
        final_frames.append(frame)
    final = pd.concat(final_frames, ignore_index=True)

    # A deleted ambiguous Gold row must not re-enter set precision as an
    # apparent extra prediction.  The separate audit file preserves its labels
    # without treating the row as structure truth.
    if excluded_identities is not None:
        excluded = pd.read_csv(
            excluded_identities, dtype=str, keep_default_na=False, encoding="utf-8-sig"
        )
        masks = pd.Series(False, index=final.index)
        for _, row in excluded.iterrows():
            labels = {
                clean(row.get(column, ""))
                for column in (
                    "compound_id", "compound_name", "duplicate_compound_ids", "duplicate_compound_names"
                )
                if clean(row.get(column, ""))
            }
            labels = {part.strip() for label in labels for part in label.split(" | ") if part.strip()}
            masks |= (
                (final["dataset"] == clean(row.get("dataset", "")))
                & (final["sample_id"] == clean(row.get("sample_id", "")))
                & (final["compound_id"].isin(labels) | final["compound_name"].isin(labels))
            )
        final = final[~masks].copy()

    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.error")
    iso_values: list[str] = []
    conn_values: list[str] = []
    valid_values: list[bool] = []
    for raw in final["smiles"]:
        text = clean(raw)
        mol = Chem.MolFromSmiles(text) if text else None
        valid_values.append(mol is not None)
        iso_values.append(Chem.MolToSmiles(mol, True) if mol else "")
        conn_values.append(Chem.MolToSmiles(mol, False) if mol else "")
    final["rdkit_valid"] = valid_values
    final["canonical_isomeric"] = iso_values
    final["canonical_connectivity"] = conn_values

    tiers = [
        ("High only", {"High-Confidence"}),
        ("Medium only", {"Medium-Confidence"}),
        ("High + Medium", {"High-Confidence", "Medium-Confidence"}),
        ("Tentative only (manual review)", {"Tentative"}),
        ("High + Medium + Tentative", {"High-Confidence", "Medium-Confidence", "Tentative"}),
        ("All statuses", {"High-Confidence", "Medium-Confidence", "Tentative", "Pending"}),
    ]
    paper_rows: list[dict[str, Any]] = []
    for policy in POLICIES:
        eligible_col = f"eligible_{policy}"
        for (dataset, journal, article_type, sample_id), paper_gold_all in gold.groupby(
            ["dataset", "journal", "article_type", "sample_id"], sort=False
        ):
            paper_final_all = final[
                (final["dataset"] == dataset) & (final["sample_id"] == sample_id)
            ]
            included_gold = paper_gold_all[paper_gold_all[eligible_col]]
            excluded_gold = paper_gold_all[~paper_gold_all[eligible_col]]
            included_labels = {
                label for _, row in included_gold.iterrows() for label in row["gold_labels"]
            }
            excluded_labels = {
                label for _, row in excluded_gold.iterrows() for label in row["gold_labels"]
            }
            for tier_index, (tier_name, accepted_statuses) in enumerate(tiers, start=1):
                accepted = paper_final_all[
                    paper_final_all["verification_status"].isin(accepted_statuses)
                ]
                accepted = accepted[
                    ~(
                        accepted["compound_id"].isin(excluded_labels)
                        & ~accepted["compound_id"].isin(included_labels)
                    )
                ]
                for mode, gold_col, pred_col in (
                    ("stereo_sensitive", "canonical_isomeric_smiles", "canonical_isomeric"),
                    ("connectivity_only", "canonical_connectivity_smiles", "canonical_connectivity"),
                ):
                    gold_set = set(included_gold[gold_col]) - {""}
                    pred_set = set(accepted.loc[accepted["rdkit_valid"], pred_col]) - {""}
                    tp = len(gold_set & pred_set)
                    fp = len(pred_set - gold_set)
                    fn = len(gold_set - pred_set)
                    precision = safe_div(tp, tp + fp)
                    recall = safe_div(tp, tp + fn)
                    paper_rows.append(
                        {
                            "policy": policy,
                            "equivalence": mode,
                            "tier_index": tier_index,
                            "acceptance_tier": tier_name,
                            "dataset": dataset,
                            "journal": journal,
                            "article_type": article_type,
                            "sample_id": sample_id,
                            "n_gold": len(gold_set),
                            "accepted_unique_structures": len(pred_set),
                            "tp": tp,
                            "fp": fp,
                            "fn": fn,
                            "precision": precision,
                            "recall": recall,
                            "f1": f1_score(precision, recall),
                            "risk": 1 - precision if not math.isnan(precision) else math.nan,
                        }
                    )
    paper = pd.DataFrame(paper_rows)
    summary_rows: list[dict[str, Any]] = []
    for (policy, mode, tier_index, tier_name), subset in paper.groupby(
        ["policy", "equivalence", "tier_index", "acceptance_tier"], sort=False
    ):
        counts = subset[["n_gold", "accepted_unique_structures", "tp", "fp", "fn"]].sum()
        precision = safe_div(counts["tp"], counts["tp"] + counts["fp"])
        recall = safe_div(counts["tp"], counts["tp"] + counts["fn"])
        summary_rows.append(
            {
                "policy": policy,
                "equivalence": mode,
                "tier_index": tier_index,
                "acceptance_tier": tier_name,
                **{key: int(value) for key, value in counts.items()},
                "precision": precision,
                "recall": recall,
                "f1": f1_score(precision, recall),
                "risk": 1 - precision if not math.isnan(precision) else math.nan,
                "manual_review_load": 1 - recall if not math.isnan(recall) else math.nan,
            }
        )
    return paper, pd.DataFrame(summary_rows)


def write_csv(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, encoding="utf-8-sig")


def main() -> None:
    args = parse_args()
    args.output_root.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    gold_all = pd.read_csv(args.gold, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    gold_all["sample_id"] = gold_all["sample_id"].map(clean)
    gold_all["compound_id"] = gold_all["compound_id"].map(clean)
    gold_all["missing_note"] = gold_all["SMILES缺失备注"].map(clean)
    gold_all["gold_labels"] = gold_all.apply(labels_for_gold, axis=1)
    gold_all["gold_row_id"] = [f"G{idx + 1:05d}" for idx in range(len(gold_all))]
    gold_all["exclusion_reason"] = ""
    gold_all.loc[
        gold_all["gold_structure_status"] == "non_molecular_excluded", "exclusion_reason"
    ] = "non_molecular"
    gold_all.loc[
        gold_all["compound_id"].str.upper().isin(UNLINKABLE), "exclusion_reason"
    ] = "unassigned_identity"
    gold = gold_all[gold_all["exclusion_reason"] == ""].copy().reset_index(drop=True)
    for policy, rule in POLICIES.items():
        gold[f"eligible_{policy}"] = gold["missing_note"].map(rule)

    ledger = pd.read_csv(args.ledger, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    ledger = ledger[ledger["scenario"] == "primary_complete_case"].copy()
    ledger["sample_id"] = ledger["sample_id"].map(clean)
    ledger["ledger_label"] = ledger["entity_key"].map(
        lambda value: clean(value).removeprefix("LABEL::")
    )
    ledger_lookup: dict[tuple[str, str, str], list[pd.Series]] = defaultdict(list)
    for _, row in ledger.iterrows():
        ledger_lookup[(row["dataset"], row["sample_id"], row["ledger_label"])].append(row)

    detail_rows: list[dict[str, Any]] = []
    alignment_rows: list[dict[str, Any]] = []
    for _, gold_row in gold.iterrows():
        matched_rows_by_key: dict[str, pd.Series] = {}
        for label in gold_row["gold_labels"]:
            for ledger_row in ledger_lookup.get(
                (gold_row["dataset"], gold_row["sample_id"], label), []
            ):
                matched_rows_by_key[ledger_row["entity_key"]] = ledger_row
        matched_rows = list(matched_rows_by_key.values())
        alignment_rows.append(
            {
                "gold_row_id": gold_row["gold_row_id"],
                "dataset": gold_row["dataset"],
                "journal": gold_row["journal"],
                "article_type": gold_row["article_type"],
                "sample_id": gold_row["sample_id"],
                "compound_id": gold_row["compound_id"],
                "gold_labels": " | ".join(gold_row["gold_labels"]),
                "matched_ledger_entity_count": len(matched_rows),
                "matched_ledger_entity_keys": " | ".join(sorted(matched_rows_by_key)),
                "alignment_status": (
                    "unmatched" if not matched_rows else "matched_unique" if len(matched_rows) == 1 else "matched_multiple_aliases"
                ),
            }
        )
        for stage in STAGES:
            raw_set, iso_set, conn_set = sets_from_ledger_rows(matched_rows, stage)
            base = {
                "gold_row_id": gold_row["gold_row_id"],
                "dataset": gold_row["dataset"],
                "journal": gold_row["journal"],
                "article_type": gold_row["article_type"],
                "sample_id": gold_row["sample_id"],
                "compound_id": gold_row["compound_id"],
                "gold_labels": " | ".join(gold_row["gold_labels"]),
                "missing_note": gold_row["missing_note"],
                "gold_smiles": gold_row["smiles"],
                "gold_canonical_isomeric": gold_row["canonical_isomeric_smiles"],
                "gold_canonical_connectivity": gold_row["canonical_connectivity_smiles"],
                "stage": stage,
                "mapped_ledger_entity_count": len(matched_rows),
                "mapped_ledger_entity_keys": " | ".join(sorted(matched_rows_by_key)),
                "predicted_raw_smiles_set": " | ".join(sorted(raw_set)),
                "predicted_isomeric_set": " | ".join(sorted(iso_set)),
                "predicted_connectivity_set": " | ".join(sorted(conn_set)),
                "raw_exact_match": gold_row["smiles"] in raw_set,
            }
            for policy in POLICIES:
                base[f"eligible_{policy}"] = bool(gold_row[f"eligible_{policy}"])
            for mode in ("stereo_sensitive", "connectivity_only"):
                base[f"state_{mode}"] = prediction_state(
                    raw_set,
                    iso_set,
                    conn_set,
                    gold_row["canonical_isomeric_smiles"],
                    gold_row["canonical_connectivity_smiles"],
                    mode,
                )
            detail_rows.append(base)

    entity_detail = pd.DataFrame(detail_rows)
    alignment = pd.DataFrame(alignment_rows)
    id_paper, id_summary = summarize_id_metrics(
        entity_detail, args.bootstrap_iterations, rng
    )
    set_paper, set_summary = summarize_set_metrics(
        gold, ledger, args.bootstrap_iterations, rng
    )
    transitions = build_gold_transitions(entity_detail)
    module_summary = summarize_module_contributions(transitions)
    cp_d_detail, cp_d_summary = build_cp_d_adjudication(ledger, gold)
    reason_recovery = build_reason_recovery(entity_detail)
    risk_paper, risk_summary = build_risk_coverage(
        gold, args.final_root, args.excluded_identities
    )

    normalization_audit = gold_all[
        (gold_all["gold_correction_applied"] != "")
        | (gold_all["exclusion_reason"] != "")
    ][
        [
            "dataset",
            "sample_id",
            "compound_id_original",
            "compound_id",
            "smiles_original",
            "smiles",
            "gold_correction_applied",
            "gold_structure_status",
            "exclusion_reason",
            "source_gold_file",
            "source_row_numbers",
        ]
    ].copy()

    outputs = {
        "gold_normalization_audit.csv": normalization_audit,
        "gold_cp_alignment_audit.csv": alignment,
        "entity_stage_detail.csv": entity_detail,
        "id_aligned_paper_metrics.csv": id_paper,
        "id_aligned_summary_metrics.csv": id_summary,
        "structure_set_paper_metrics.csv": set_paper,
        "structure_set_summary_metrics.csv": set_summary,
        "gold_entity_transition_detail.csv": transitions,
        "module_contribution_summary.csv": module_summary,
        "cp_d_change_adjudication.csv": cp_d_detail,
        "cp_d_change_summary.csv": cp_d_summary,
        "missing_reason_recovery.csv": reason_recovery,
        "risk_coverage_paper_metrics.csv": risk_paper,
        "risk_coverage_summary.csv": risk_summary,
    }
    for filename, frame in outputs.items():
        write_csv(frame, args.output_root / filename)

    p1_e_iso = id_summary[
        (id_summary["policy"] == "P1_strict_end_to_end")
        & (id_summary["equivalence"] == "stereo_sensitive")
        & (id_summary["stage"] == "E")
        & (id_summary["scope_level"] == "overall")
    ].iloc[0]
    run_summary = {
        "gold_rows_deduplicated": int(len(gold_all)),
        "gold_rows_evaluable_strict": int(len(gold)),
        "excluded_non_molecular": int((gold_all["exclusion_reason"] == "non_molecular").sum()),
        "excluded_unassigned_unique": int((gold_all["exclusion_reason"] == "unassigned_identity").sum()),
        "gold_rdkit_valid_after_correction": int(
            (gold_all["gold_structure_status"] == "rdkit_valid").sum()
        ),
        "date_ids_normalized": int(
            gold_all["gold_correction_applied"].str.contains("excel_date", regex=False).sum()
        ),
        "legacy_B1_mapped": int(
            gold_all["gold_correction_applied"].str.contains("legacy_iupac", regex=False).sum()
        ),
        "cp_d_native_affected": int(len(cp_d_detail)),
        "cp_d_gold_matched_unique": int(
            (cp_d_detail["gold_mapping_status"] == "matched_unique").sum()
        ),
        "primary_P1_stage_E_stereo": {
            "n_gold": int(p1_e_iso["n_gold"]),
            "predicted": int(p1_e_iso["predicted"]),
            "correct": int(p1_e_iso["correct"]),
            "accuracy": float(p1_e_iso["accuracy"]),
            "precision": float(p1_e_iso["precision"]),
            "recall": float(p1_e_iso["recall"]),
            "f1": float(p1_e_iso["f1"]),
        },
        "bootstrap_iterations": args.bootstrap_iterations,
        "seed": args.seed,
        "files": sorted(outputs),
    }
    (args.output_root / "run_summary.json").write_text(
        json.dumps(run_summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(run_summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
