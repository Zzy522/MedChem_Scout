#!/usr/bin/env python
"""Create a reproducible 48-paper activity-ablation comparison table."""

from __future__ import annotations

import csv
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RELEASE = ROOT / "outputs" / "benchmark_release_20260907" / "activity"
ABLATION = ROOT / "outputs" / "activity_ablation" / "evaluation"
OUT_DIR = ABLATION


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def control_rows() -> dict[str, dict[str, float | int]]:
    summary = read_csv(RELEASE / "summary_metrics.csv")
    entries = {
        row["scope_key"]: row
        for row in summary
        if row["task"] == "activity_entry"
        and row["split"] == "test"
        and row["scope_level"] in {"overall", "article_type"}
    }
    audit = [
        row
        for row in read_csv(RELEASE / "compound_audit.csv")
        if row["split"] == "test" and row["in_gold"] == "1"
    ]
    result: dict[str, dict[str, float | int]] = {}
    for scope, row in entries.items():
        compounds = [
            item
            for item in audit
            if scope == "ALL" or item["article_type"] == scope
        ]
        complete = sum(item["complete_correct"] == "1" for item in compounds)
        result[scope] = {
            "articles": int(row["articles_evaluable"]),
            "tp": int(row["tp"]),
            "fp": int(row["fp"]),
            "fn": int(row["fn"]),
            "gold_compounds": len(compounds),
            "complete_correct": complete,
            "precision": float(row["precision"]),
            "recall": float(row["recall"]),
            "f1": float(row["f1"]),
            "compound_complete_correct_rate": complete / len(compounds),
        }
    return result


def ablation_rows(folder: str) -> dict[str, dict[str, float | int]]:
    rows = read_csv(ABLATION / folder / "summary_metrics.csv")
    result: dict[str, dict[str, float | int]] = {}
    for row in rows:
        if row["level"] not in {"overall", "article_type"}:
            continue
        result[row["name"]] = {
            key: int(row[key])
            for key in [
                "articles",
                "tp",
                "fp",
                "fn",
                "gold_compounds",
                "complete_correct",
            ]
        }
        result[row["name"]].update(
            {
                key: float(row[key])
                for key in [
                    "precision",
                    "recall",
                    "f1",
                    "compound_complete_correct_rate",
                ]
            }
        )
    return result


def main() -> int:
    variants = [
        ("control_expert_table_boost", control_rows()),
        ("ablation_no_expert_table_boost", ablation_rows("noexp_final")),
        ("ablation_expert_no_table_boost", ablation_rows("no_table_boost_final")),
    ]
    baseline = variants[0][1]
    records: list[dict[str, object]] = []
    for variant, scopes in variants:
        for scope in ["ALL", "AGONIST", "DEGRADER", "INHIBITOR"]:
            item = scopes[scope]
            base = baseline[scope]
            record: dict[str, object] = {"variant": variant, "scope": scope, **item}
            for metric in ["precision", "recall", "f1", "compound_complete_correct_rate"]:
                record[f"delta_{metric}_pp_vs_control"] = 100 * (
                    float(item[metric]) - float(base[metric])
                )
            records.append(record)

    csv_path = OUT_DIR / "activity_ablation_metrics_comparison.csv"
    with csv_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)

    overall = [row for row in records if row["scope"] == "ALL"]
    lines = [
        "# 48篇独立测试集：活性提取消融结果",
        "",
        "全部结果使用冻结 Gold 与同一评分器。难以由确定性规则判断的候选，先进行一对一语义裁决；最终两组消融的未决候选数均为 0。",
        "",
        "| 条件 | Precision | Recall | F1 | 化合物完整正确率 | 完整正确/Gold化合物 |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    labels = {
        "control_expert_table_boost": "完整对照（专家提示词 + table boost）",
        "ablation_no_expert_table_boost": "A：无专家提示词（保留 table boost）",
        "ablation_expert_no_table_boost": "B：专家提示词（关闭 table boost）",
    }
    for row in overall:
        lines.append(
            "| {label} | {p:.2%} | {r:.2%} | {f:.2%} | {c:.2%} | {cc}/{gc} |".format(
                label=labels[str(row["variant"])],
                p=float(row["precision"]),
                r=float(row["recall"]),
                f=float(row["f1"]),
                c=float(row["compound_complete_correct_rate"]),
                cc=int(row["complete_correct"]),
                gc=int(row["gold_compounds"]),
            )
        )
    lines.extend(
        [
            "",
            "CSV 同时包含 AGONIST、DEGRADER、INHIBITOR 分层结果，以及相对完整对照组的百分点变化。",
            "",
            "化合物身份以冻结 Gold 的 ID/name 关系为准。预测只允许挂接到唯一 Gold 实体，不允许通过预测侧别名链合并两个 Gold 化合物；因此三组 Gold 化合物分母均固定为 1205。",
            "",
            "语义裁决来源：DeepSeek V4 Flash 完成无专家提示词全部候选及关闭 table boost 的 47 篇；后者剩余 JMC_INHIBITOR_35 因 API 余额中断，由 GPT 按相同一对一复合字段完整性规则完成并留存裁决账本。",
        ]
    )
    report_path = OUT_DIR / "活性提取消融结果_48篇.md"
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(csv_path.resolve())
    print(report_path.resolve())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
