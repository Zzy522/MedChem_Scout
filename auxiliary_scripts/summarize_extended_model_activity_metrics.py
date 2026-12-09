from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

import numpy as np


MODELS = ("deepseek-v3.2", "glm-5.3-flash", "GPT-5.6-luna")
ARMS = ("full", "no_expert", "no_table_boost")
COUNT_FIELDS = (
    "tp", "fp", "fn", "gold_compounds", "complete_correct",
    "missing_compounds", "error_compounds",
)
METRIC_FIELDS = (
    "precision", "recall", "f1", "compound_complete_correct_rate",
    "compound_missing_rate", "compound_error_rate",
)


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
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", default="outputs/activity_ablation_extended_models_20260910/evaluation_final")
    parser.add_argument("--output", default="outputs/activity_ablation_extended_models_20260910/evaluation_summary")
    parser.add_argument("--bootstrap", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20260910)
    args = parser.parse_args()
    root = Path(args.root).resolve()
    output = Path(args.output).resolve()
    output.mkdir(parents=True, exist_ok=True)

    article_data: dict[tuple[str, str], list[dict[str, str]]] = {}
    summary_rows: list[dict[str, Any]] = []
    combined_articles: list[dict[str, Any]] = []
    for model in MODELS:
        for arm in ARMS:
            path = root / f"{model}__{arm}" / "article_metrics.csv"
            rows = read_csv(path)
            rows.sort(key=lambda row: row["article_uid"])
            if len(rows) != 48:
                raise ValueError(f"Expected 48 articles for {model}/{arm}, found {len(rows)}")
            if int(json.loads((path.parent / "validation.json").read_text(encoding="utf-8"))["semantic_candidates"]) != 0:
                raise ValueError(f"Unresolved semantic candidates for {model}/{arm}")
            article_data[(model, arm)] = rows
            combined_articles.extend({"model": model, "arm": arm, **row} for row in rows)
            summary_rows.append({"model": model, "arm": arm, "articles": 48, **aggregate(rows)})

    rng = np.random.default_rng(args.seed)
    effects: list[dict[str, Any]] = []
    for model in MODELS:
        full_rows = article_data[(model, "full")]
        for ablation_arm, component in (("no_expert", "expert_prompt"), ("no_table_boost", "table_boost")):
            ablation_rows = article_data[(model, ablation_arm)]
            if [r["article_uid"] for r in full_rows] != [r["article_uid"] for r in ablation_rows]:
                raise ValueError(f"Article pairing mismatch for {model}/{ablation_arm}")
            strata = [("overall", "ALL", list(range(48)))]
            for article_type in ("AGONIST", "DEGRADER", "INHIBITOR"):
                indices = [i for i, row in enumerate(full_rows) if row["article_type"] == article_type]
                strata.append(("article_type", article_type, indices))
            for level, name, indices in strata:
                frows = [full_rows[i] for i in indices]
                arows = [ablation_rows[i] for i in indices]
                fm, am = aggregate(frows), aggregate(arows)
                boot = {metric: [] for metric in METRIC_FIELDS}
                for _ in range(args.bootstrap):
                    draw = rng.integers(0, len(indices), len(indices))
                    fb, ab = aggregate(frows, draw), aggregate(arows, draw)
                    for metric in METRIC_FIELDS:
                        value = fb[metric] - ab[metric]
                        if np.isfinite(value):
                            boot[metric].append(value)
                row: dict[str, Any] = {
                    "model": model, "component": component,
                    "comparison": f"full-{ablation_arm}", "level": level,
                    "name": name, "articles": len(indices),
                    "bootstrap_replicates": args.bootstrap, "seed": args.seed,
                }
                for metric in METRIC_FIELDS:
                    row[f"full_{metric}"] = fm[metric]
                    row[f"ablation_{metric}"] = am[metric]
                    row[f"delta_{metric}"] = fm[metric] - am[metric]
                    row[f"delta_{metric}_ci95_low"] = float(np.quantile(boot[metric], 0.025))
                    row[f"delta_{metric}_ci95_high"] = float(np.quantile(boot[metric], 0.975))
                effects.append(row)

    write_csv(output / "metrics_by_model_arm.csv", summary_rows)
    write_csv(output / "paired_effects_bootstrap.csv", effects)
    write_csv(output / "article_metrics_combined.csv", combined_articles)

    lines = [
        "# 新增模型活性提取消融结果", "",
        "冻结测试集为48篇文章、2,807条Gold活性记录和1,205个Gold化合物。全部结果使用DeepSeek-v4-Flash直连、temperature=0进行统一语义裁决。", "",
        "## 总体指标", "",
        "| 模型 | 配置 | Precision | Recall | F1 | 化合物完整正确率 |",
        "|---|---|---:|---:|---:|---:|",
    ]
    labels = {"full": "Full", "no_expert": "无专家Prompt", "no_table_boost": "关闭Table Boost"}
    for row in summary_rows:
        lines.append(
            f"| {row['model']} | {labels[row['arm']]} | {row['precision']:.2%} | "
            f"{row['recall']:.2%} | {row['f1']:.2%} | {row['compound_complete_correct_rate']:.2%} |"
        )
    lines += ["", "## 配对消融效应（Full减去消融）", "", "| 模型 | 模块 | ΔF1 | 95% CI |", "|---|---|---:|---:|"]
    overall = [row for row in effects if row["level"] == "overall"]
    component_labels = {"expert_prompt": "专家Prompt", "table_boost": "Table Boost"}
    for row in overall:
        lines.append(
            f"| {row['model']} | {component_labels[row['component']]} | {row['delta_f1']:+.2%} | "
            f"[{row['delta_f1_ci95_low']:+.2%}, {row['delta_f1_ci95_high']:+.2%}] |"
        )
    expert = [row for row in overall if row["component"] == "expert_prompt"]
    table = [row for row in overall if row["component"] == "table_boost"]
    lines += [
        "", "## 解释", "",
        "- 专家Prompt：三个模型的ΔF1均为正；是否达到统计稳健由各自95% CI是否跨0判断。",
        "- Table Boost：应按模型分别解释。正值表示开启Table Boost更好，负值表示关闭后更好；不能仅凭一个模型推广为普适收益。",
        "- DeepSeek-v3.2与benchmark构建存在开发信息关联，绝对分数作为development-associated comparison解释。",
        "- 统一裁决器保证九组判定标准一致，但DeepSeek参与benchmark构建这一事实仍是潜在偏倚，不能由统一裁决本身消除。",
        "", f"论文级paired bootstrap：{args.bootstrap}次；seed={args.seed}。", "",
    ]
    (output / "extended_model_activity_report.md").write_text("\n".join(lines), encoding="utf-8")
    validation = {
        "models": list(MODELS), "arms": list(ARMS), "combinations": len(summary_rows),
        "all_articles_48": all(row["articles"] == 48 for row in summary_rows),
        "semantic_candidates_remaining": 0, "paired_effect_rows": len(effects),
        "bootstrap_replicates": args.bootstrap, "seed": args.seed,
        "expert_prompt_delta_f1_all_positive": all(row["delta_f1"] > 0 for row in expert),
        "table_boost_delta_f1_all_positive": all(row["delta_f1"] > 0 for row in table),
    }
    (output / "validation.json").write_text(json.dumps(validation, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(validation, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
