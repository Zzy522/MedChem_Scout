from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

import numpy as np


MODELS = ("hy3", "qwen3.5-plus", "qwen3.5-flash")
ARMS = ("full", "no_expert", "no_table_boost")
COUNT_FIELDS = ("tp", "fp", "fn", "gold_compounds", "complete_correct", "missing_compounds", "error_compounds")
METRIC_FIELDS = ("precision", "recall", "f1", "compound_complete_correct_rate", "compound_missing_rate", "compound_error_rate")


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def metrics(counts: dict[str, float]) -> dict[str, float]:
    tp, fp, fn = counts["tp"], counts["fp"], counts["fn"]
    gold = counts["gold_compounds"]
    return {
        "precision": tp / (tp + fp) if tp + fp else float("nan"),
        "recall": tp / (tp + fn) if tp + fn else float("nan"),
        "f1": 2 * tp / (2 * tp + fp + fn) if 2 * tp + fp + fn else float("nan"),
        "compound_complete_correct_rate": counts["complete_correct"] / gold if gold else float("nan"),
        "compound_missing_rate": counts["missing_compounds"] / gold if gold else float("nan"),
        "compound_error_rate": counts["error_compounds"] / gold if gold else float("nan"),
    }


def aggregate(rows: list[dict[str, str]], indices: np.ndarray | None = None) -> dict[str, float]:
    chosen = rows if indices is None else [rows[int(index)] for index in indices]
    counts = {field: sum(float(row[field]) for row in chosen) for field in COUNT_FIELDS}
    return {**counts, **metrics(counts)}


def main() -> int:
    parser = argparse.ArgumentParser(description="Summarize final cross-model activity metrics and paired effects")
    parser.add_argument("--root", default="outputs/activity_ablation_cross_model_full/evaluation_final")
    parser.add_argument("--output", default="outputs/activity_ablation_cross_model_full/evaluation_summary")
    parser.add_argument("--bootstrap", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20260909)
    args = parser.parse_args()
    root = Path(args.root).resolve()
    output = Path(args.output).resolve()
    output.mkdir(parents=True, exist_ok=True)

    article_data: dict[tuple[str, str], list[dict[str, str]]] = {}
    summary_rows: list[dict[str, Any]] = []
    for model in MODELS:
        for arm in ARMS:
            rows = read_csv(root / f"{model}__{arm}" / "article_metrics.csv")
            rows.sort(key=lambda row: row["article_uid"])
            if len(rows) != 48:
                raise ValueError(f"Expected 48 articles for {model}/{arm}, found {len(rows)}")
            article_data[(model, arm)] = rows
            overall = aggregate(rows)
            summary_rows.append({"model": model, "arm": arm, "articles": len(rows), **overall})

    rng = np.random.default_rng(args.seed)
    effects: list[dict[str, Any]] = []
    comparisons = (("no_expert", "expert_prompt"), ("no_table_boost", "table_boost"))
    for model in MODELS:
        full_rows = article_data[(model, "full")]
        for ablation_arm, component in comparisons:
            ablation_rows = article_data[(model, ablation_arm)]
            if [row["article_uid"] for row in full_rows] != [row["article_uid"] for row in ablation_rows]:
                raise ValueError(f"Article pairing mismatch for {model}/{ablation_arm}")
            strata = [("overall", "ALL", list(range(48)))]
            for article_type in ("AGONIST", "DEGRADER", "INHIBITOR"):
                idx = [i for i, row in enumerate(full_rows) if row["article_type"] == article_type]
                strata.append(("article_type", article_type, idx))
            for level, name, base_indices in strata:
                full_selected = [full_rows[i] for i in base_indices]
                ablation_selected = [ablation_rows[i] for i in base_indices]
                point_full = aggregate(full_selected)
                point_ablation = aggregate(ablation_selected)
                boot = {metric: [] for metric in METRIC_FIELDS}
                for _ in range(args.bootstrap):
                    draw = rng.integers(0, len(base_indices), len(base_indices))
                    fm = aggregate(full_selected, draw)
                    am = aggregate(ablation_selected, draw)
                    for metric in METRIC_FIELDS:
                        delta = fm[metric] - am[metric]
                        if np.isfinite(delta):
                            boot[metric].append(delta)
                row: dict[str, Any] = {
                    "model": model,
                    "component": component,
                    "comparison": f"full-{ablation_arm}",
                    "level": level,
                    "name": name,
                    "articles": len(base_indices),
                    "bootstrap_replicates": args.bootstrap,
                    "seed": args.seed,
                }
                for metric in METRIC_FIELDS:
                    values = boot[metric]
                    row[f"full_{metric}"] = point_full[metric]
                    row[f"ablation_{metric}"] = point_ablation[metric]
                    row[f"delta_{metric}"] = point_full[metric] - point_ablation[metric]
                    row[f"delta_{metric}_ci95_low"] = float(np.quantile(values, 0.025))
                    row[f"delta_{metric}_ci95_high"] = float(np.quantile(values, 0.975))
                effects.append(row)

    write_csv(output / "metrics_by_model_arm.csv", summary_rows)
    write_csv(output / "paired_effects_bootstrap.csv", effects)
    overall_effects = [row for row in effects if row["level"] == "overall"]
    lines = [
        "# Cross-model activity extraction metrics",
        "",
        "## Overall metrics",
        "",
        "| Model | Arm | Precision | Recall | F1 | Compound complete |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for row in summary_rows:
        lines.append(
            f"| {row['model']} | {row['arm']} | {row['precision']:.2%} | {row['recall']:.2%} | "
            f"{row['f1']:.2%} | {row['compound_complete_correct_rate']:.2%} |"
        )
    lines += [
        "",
        "## Paired effects (full minus ablation)",
        "",
        "| Model | Component | Delta F1 | 95% CI |",
        "|---|---|---:|---:|",
    ]
    for row in overall_effects:
        lines.append(
            f"| {row['model']} | {row['component']} | {row['delta_f1']:+.2%} | "
            f"[{row['delta_f1_ci95_low']:+.2%}, {row['delta_f1_ci95_high']:+.2%}] |"
        )
    lines += ["", f"Paired article bootstrap: {args.bootstrap} replicates; seed={args.seed}.", ""]
    (output / "cross_model_metrics_report.md").write_text("\n".join(lines), encoding="utf-8")
    validation = {
        "models": list(MODELS),
        "arms": list(ARMS),
        "combinations": len(summary_rows),
        "all_articles_48": all(row["articles"] == 48 for row in summary_rows),
        "paired_effect_rows": len(effects),
        "bootstrap_replicates": args.bootstrap,
        "seed": args.seed,
    }
    (output / "validation.json").write_text(json.dumps(validation, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(validation, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
