from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

import numpy as np
from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
CURRENT_ROOT = ROOT / "outputs" / "activity_ablation_cross_model_full" / "evaluation_final"
DEEPSEEK_ROOT = ROOT / "outputs" / "activity_ablation" / "evaluation"
DEEPSEEK_FULL = ROOT / "outputs" / "benchmark_release_20260907" / "activity" / "article_metrics.csv"
OUT = ROOT / "outputs" / "activity_ablation_four_models_20260909"

# Keep the first three in the exact order used by the existing bootstrap script,
# so their seeded confidence intervals remain reproducible and unchanged.
BOOTSTRAP_ORDER = ("hy3", "qwen3.5-plus", "qwen3.5-flash", "deepseek-v4-flash")
DISPLAY_ORDER = ("deepseek-v4-flash", "hy3", "qwen3.5-plus", "qwen3.5-flash")
ARMS = ("full", "no_expert", "no_table_boost")
LABELS = {
    "deepseek-v4-flash": "DeepSeek V4 Flash",
    "hy3": "HY3",
    "qwen3.5-plus": "Qwen3.5 Plus",
    "qwen3.5-flash": "Qwen3.5 Flash",
}
ARM_LABELS = {
    "full": "Full",
    "no_expert": "No expert prompt",
    "no_table_boost": "No table boost",
}
COLORS = {
    "full": "#176B6B",
    "no_expert": "#D97706",
    "no_table_boost": "#3B82B9",
}
FONT_DIR = Path("C:/Windows/Fonts")
COUNTS = ("tp", "fp", "fn", "gold_compounds", "complete_correct")
METRICS = ("precision", "recall", "f1", "compound_complete_correct_rate")


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def standard_rows(path: Path) -> list[dict[str, Any]]:
    rows = []
    for row in read_csv(path):
        rows.append({
            "article_uid": row["article_uid"],
            "article_type": row["article_type"],
            **{key: int(row[key]) for key in COUNTS},
        })
    return sorted(rows, key=lambda row: row["article_uid"])


def deepseek_full_rows() -> list[dict[str, Any]]:
    raw = read_csv(DEEPSEEK_FULL)
    entries = {
        row["article_uid"]: row
        for row in raw
        if row.get("split") == "test" and row.get("task") == "activity_entry"
    }
    compounds = {
        row["article_uid"]: row
        for row in raw
        if row.get("split") == "test" and row.get("task") == "activity_compound"
    }
    if len(entries) != 48 or set(entries) != set(compounds):
        raise ValueError("DeepSeek frozen release does not contain 48 paired test articles")
    return [
        {
            "article_uid": uid,
            "article_type": entries[uid]["article_type"],
            "tp": int(entries[uid]["tp"]),
            "fp": int(entries[uid]["fp"]),
            "fn": int(entries[uid]["fn"]),
            "gold_compounds": int(compounds[uid]["n_gold"]),
            "complete_correct": int(compounds[uid]["tp"]),
        }
        for uid in sorted(entries)
    ]


def load_all() -> dict[tuple[str, str], list[dict[str, Any]]]:
    data: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for model in BOOTSTRAP_ORDER[:-1]:
        for arm in ARMS:
            data[(model, arm)] = standard_rows(CURRENT_ROOT / f"{model}__{arm}" / "article_metrics.csv")
    data[("deepseek-v4-flash", "full")] = deepseek_full_rows()
    data[("deepseek-v4-flash", "no_expert")] = standard_rows(
        DEEPSEEK_ROOT / "noexp_final" / "article_metrics.csv"
    )
    data[("deepseek-v4-flash", "no_table_boost")] = standard_rows(
        DEEPSEEK_ROOT / "no_table_boost_final" / "article_metrics.csv"
    )
    expected = [row["article_uid"] for row in data[("deepseek-v4-flash", "full")]]
    for key, rows in data.items():
        if len(rows) != 48 or [row["article_uid"] for row in rows] != expected:
            raise ValueError(f"Article pairing mismatch for {key}")
    return data


def aggregate(rows: list[dict[str, Any]], indices: np.ndarray | None = None) -> dict[str, float]:
    chosen = rows if indices is None else [rows[int(index)] for index in indices]
    values = {key: sum(float(row[key]) for row in chosen) for key in COUNTS}
    tp, fp, fn = values["tp"], values["fp"], values["fn"]
    values.update({
        "precision": tp / (tp + fp) if tp + fp else float("nan"),
        "recall": tp / (tp + fn) if tp + fn else float("nan"),
        "f1": 2 * tp / (2 * tp + fp + fn) if 2 * tp + fp + fn else float("nan"),
        "compound_complete_correct_rate": values["complete_correct"] / values["gold_compounds"],
    })
    return values


def summarize(data: dict[tuple[str, str], list[dict[str, Any]]]) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    summaries = []
    for model in DISPLAY_ORDER:
        for arm in ARMS:
            summaries.append({"model": model, "model_label": LABELS[model], "arm": arm, "articles": 48, **aggregate(data[(model, arm)])})

    rng = np.random.default_rng(20260909)
    effects = []
    comparisons = (("no_expert", "expert_prompt"), ("no_table_boost", "table_boost"))
    for model in BOOTSTRAP_ORDER:
        full_rows = data[(model, "full")]
        for ablation, component in comparisons:
            other_rows = data[(model, ablation)]
            strata = [("overall", "ALL", list(range(48)))]
            for article_type in ("AGONIST", "DEGRADER", "INHIBITOR"):
                strata.append(("article_type", article_type, [i for i, row in enumerate(full_rows) if row["article_type"] == article_type]))
            for level, name, indices in strata:
                full_selected = [full_rows[i] for i in indices]
                other_selected = [other_rows[i] for i in indices]
                full_point, other_point = aggregate(full_selected), aggregate(other_selected)
                bootstrap = {metric: [] for metric in METRICS}
                for _ in range(2000):
                    draw = rng.integers(0, len(indices), len(indices))
                    fm, om = aggregate(full_selected, draw), aggregate(other_selected, draw)
                    for metric in METRICS:
                        bootstrap[metric].append(fm[metric] - om[metric])
                result: dict[str, Any] = {
                    "model": model,
                    "model_label": LABELS[model],
                    "component": component,
                    "comparison": f"full-{ablation}",
                    "level": level,
                    "name": name,
                    "articles": len(indices),
                    "bootstrap_replicates": 2000,
                    "seed": 20260909,
                }
                for metric in METRICS:
                    values = np.asarray(bootstrap[metric])
                    result[f"full_{metric}"] = full_point[metric]
                    result[f"ablation_{metric}"] = other_point[metric]
                    result[f"delta_{metric}"] = full_point[metric] - other_point[metric]
                    result[f"delta_{metric}_ci95_low"] = float(np.quantile(values, 0.025))
                    result[f"delta_{metric}_ci95_high"] = float(np.quantile(values, 0.975))
                effects.append(result)
    return summaries, effects


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    path = FONT_DIR / ("arialbd.ttf" if bold else "arial.ttf")
    return ImageFont.truetype(str(path), size) if path.exists() else ImageFont.load_default()


def centered(draw: ImageDraw.ImageDraw, x: float, y: float, value: str, text_font, fill: str = "#111827") -> None:
    box = draw.textbbox((0, 0), value, font=text_font)
    draw.text((x - (box[2] - box[0]) / 2, y), value, font=text_font, fill=fill)


def metric_panel(draw: ImageDraw.ImageDraw, box: tuple[int, int, int, int], title: str, metric: str, lookup) -> None:
    left, top, right, bottom = box
    plot_left, plot_top, plot_right, plot_bottom = left + 78, top + 58, right - 28, bottom - 92
    draw.text((left + 12, top), title, font=font(27, True), fill="#111827")
    for tick in range(0, 101, 20):
        y = plot_bottom - tick / 100 * (plot_bottom - plot_top)
        draw.line((plot_left, y, plot_right, y), fill="#D9DEE3", width=2)
        draw.text((plot_left - 48, y - 10), str(tick), font=font(17), fill="#4B5563")
    draw.line((plot_left, plot_top, plot_left, plot_bottom), fill="#4B5563", width=2)
    draw.line((plot_left, plot_bottom, plot_right, plot_bottom), fill="#4B5563", width=2)
    group_width = (plot_right - plot_left) / len(DISPLAY_ORDER)
    bar_width = min(48, group_width * 0.22)
    for model_index, model in enumerate(DISPLAY_ORDER):
        center = plot_left + group_width * (model_index + 0.5)
        for arm_index, arm in enumerate(ARMS):
            value = lookup[(model, arm)][metric] * 100
            x0 = center + (arm_index - 1) * (bar_width + 5) - bar_width / 2
            y0 = plot_bottom - value / 100 * (plot_bottom - plot_top)
            draw.rounded_rectangle((x0, y0, x0 + bar_width, plot_bottom), radius=4, fill=COLORS[arm])
            centered(draw, x0 + bar_width / 2, y0 - 24, f"{value:.1f}", font(14))
        label = LABELS[model].replace(" ", "\n", 1).split("\n")
        for line_index, line in enumerate(label):
            centered(draw, center, plot_bottom + 18 + 20 * line_index, line, font(16), "#374151")


def plot_metrics(summaries: list[dict[str, Any]]) -> None:
    lookup = {(row["model"], row["arm"]): row for row in summaries}
    image = Image.new("RGB", (2200, 1500), "white")
    draw = ImageDraw.Draw(image)
    centered(draw, 1100, 25, "Four-model activity extraction ablation matrix", font(39, True))
    legend_x = 560
    for index, arm in enumerate(ARMS):
        x = legend_x + index * 390
        draw.rounded_rectangle((x, 82, x + 42, 108), radius=4, fill=COLORS[arm])
        draw.text((x + 55, 80), ARM_LABELS[arm], font=font(21), fill="#1F2937")
    panels = (
        ("precision", "Precision"), ("recall", "Recall"),
        ("f1", "F1"), ("compound_complete_correct_rate", "Compound complete correct rate"),
    )
    boxes = ((35, 145, 1085, 780), (1115, 145, 2165, 780), (35, 815, 1085, 1450), (1115, 815, 2165, 1450))
    for box, (metric, title) in zip(boxes, panels):
        metric_panel(draw, box, title, metric, lookup)
    centered(draw, 1100, 1468, "48-paper test set; frozen Gold: 2,807 activity entries and 1,205 compounds; micro-averaged scores.", font(18), "#4B5563")
    image.save(OUT / "fig1_four_model_overall_metrics.png", dpi=(300, 300))
    image.save(OUT / "fig1_four_model_overall_metrics.pdf", "PDF", resolution=300.0)


def effect_panel(draw: ImageDraw.ImageDraw, box: tuple[int, int, int, int], title: str, component: str, overall) -> None:
    left, top, right, bottom = box
    plot_left, plot_top, plot_right, plot_bottom = left + 230, top + 90, right - 55, bottom - 80
    draw.text((left + 20, top), title, font=font(27, True), fill="#111827")
    lows = [overall[(m, component)]["delta_f1_ci95_low"] * 100 for m in DISPLAY_ORDER]
    highs = [overall[(m, component)]["delta_f1_ci95_high"] * 100 for m in DISPLAY_ORDER]
    axis_low = min(-12.0, min(lows) - 4)
    axis_high = max(45.0, max(highs) + 4)
    def xpos(value: float) -> float:
        return plot_left + (value - axis_low) / (axis_high - axis_low) * (plot_right - plot_left)
    for tick in range(int(np.floor(axis_low / 10) * 10), int(np.ceil(axis_high / 10) * 10) + 1, 10):
        x = xpos(tick)
        draw.line((x, plot_top, x, plot_bottom), fill="#E5E7EB", width=2)
        centered(draw, x, plot_bottom + 18, str(tick), font(17), "#4B5563")
    zero_x = xpos(0)
    draw.line((zero_x, plot_top, zero_x, plot_bottom), fill="#374151", width=3)
    row_height = (plot_bottom - plot_top) / len(DISPLAY_ORDER)
    for index, model in enumerate(DISPLAY_ORDER):
        row = overall[(model, component)]
        point = row["delta_f1"] * 100
        low, high = row["delta_f1_ci95_low"] * 100, row["delta_f1_ci95_high"] * 100
        y = plot_top + row_height * (index + 0.5)
        color = "#176B6B" if low > 0 else "#B91C1C" if high < 0 else "#6B7280"
        draw.text((left + 20, y - 13), LABELS[model], font=font(19), fill="#1F2937")
        draw.line((xpos(low), y, xpos(high), y), fill=color, width=5)
        draw.line((xpos(low), y - 9, xpos(low), y + 9), fill=color, width=3)
        draw.line((xpos(high), y - 9, xpos(high), y + 9), fill=color, width=3)
        radius = 8
        draw.ellipse((xpos(point) - radius, y - radius, xpos(point) + radius, y + radius), fill=color)
        draw.text((min(xpos(point) + 12, plot_right - 58), y - 27), f"{point:+.1f}", font=font(17, True), fill=color)
    centered(draw, (plot_left + plot_right) / 2, plot_bottom + 48, "Paired ΔF1 (percentage points), 95% CI", font(18), "#4B5563")


def plot_effects(effects: list[dict[str, Any]]) -> None:
    overall = {(row["model"], row["component"]): row for row in effects if row["level"] == "overall"}
    image = Image.new("RGB", (2200, 880), "white")
    draw = ImageDraw.Draw(image)
    centered(draw, 1100, 24, "Article-level paired bootstrap effects", font(39, True))
    effect_panel(draw, (30, 100, 1085, 835), "Expert prompt: full minus no-expert", "expert_prompt", overall)
    effect_panel(draw, (1115, 100, 2170, 835), "Table boost: full minus no-table", "table_boost", overall)
    image.save(OUT / "fig2_four_model_paired_effects.png", dpi=(300, 300))
    image.save(OUT / "fig2_four_model_paired_effects.pdf", "PDF", resolution=300.0)


def write_report(summaries: list[dict[str, Any]], effects: list[dict[str, Any]]) -> None:
    overall = [row for row in effects if row["level"] == "overall"]
    lines = [
        "# 四模型活性提取消融矩阵（48篇测试集）", "",
        "DeepSeek V4 Flash为2026-09-08完成的历史扩展模型；其full采用最终benchmark release，两个消融组采用同一冻结Gold评分器的final结果。HY3与两个Qwen端点采用JSON失败统一重试后的修复结果。", "",
        "## 总体指标", "",
        "| 模型 | 配置 | Precision | Recall | F1 | 化合物完整正确率 |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for row in summaries:
        lines.append(f"| {row['model_label']} | {ARM_LABELS[row['arm']]} | {row['precision']:.2%} | {row['recall']:.2%} | {row['f1']:.2%} | {row['compound_complete_correct_rate']:.2%} |")
    lines += ["", "## 配对消融效应", "", "| 模型 | 模块 | ΔF1 | 95% CI |", "|---|---|---:|---:|"]
    for model in DISPLAY_ORDER:
        for component in ("expert_prompt", "table_boost"):
            row = next(item for item in overall if item["model"] == model and item["component"] == component)
            component_label = "专家Prompt" if component == "expert_prompt" else "Table Boost"
            lines.append(f"| {row['model_label']} | {component_label} | {row['delta_f1']*100:+.2f} pp | [{row['delta_f1_ci95_low']*100:+.2f}, {row['delta_f1_ci95_high']*100:+.2f}] pp |")
    lines += [
        "", "## 分析", "",
        "- 完整配置下，DeepSeek V4 Flash的F1与化合物完整正确率均最高；另外三个模型的full F1集中在75%–79%。",
        "- 专家Prompt在四个端点均产生大幅正向ΔF1，且所有95% CI均高于0，是跨模型最稳健的模块。",
        "- Table Boost具有明显模型依赖性：DeepSeek呈强正向；HY3呈负向趋势；两个Qwen端点呈小幅正向趋势。后三者区间跨0。",
        "- 因此不能用四模型结果支持Table Boost的普适增益；更准确的机制解释是模型与表格增强之间存在交互。",
        "- 分文章类型看，DeepSeek的Table Boost增益主要见于AGONIST（+13.20 pp，95% CI +6.89至+20.79）和INHIBITOR（+10.58 pp，+1.22至+25.02），DEGRADER区间跨0。",
        "- Qwen3.5 Flash在INHIBITOR子组出现+4.77 pp（+0.08至+9.14）的边界显著增益，但总体效应不显著，且该结果属于多重子组比较，不宜单独作强结论。",
        "- HY3的Table Boost在三个文章类型中均为负向点估计，其中INHIBITOR降幅最大（-8.00 pp），但三个子组区间均跨0。",
        "", "## 方法学限制", "",
        "DeepSeek V4 Flash同时参与了语义裁决。把它作为第四个被测模型后，裁决器相对DeepSeek不再独立，可能偏好其表达风格。此外DeepSeek full来自较早的冻结benchmark release，而另外三个模型来自后续统一跨模型运行。四模型表适合作为扩展/历史参照；若用于论文主比较，应对全部模型的语义候选采用盲法人工复核或不属于四个被测模型的第二裁决器重新裁决。", "",
        "统计：48篇论文级配对bootstrap，2,000次，seed=20260909。", "",
    ]
    (OUT / "四模型活性提取消融分析.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    data = load_all()
    summaries, effects = summarize(data)
    write_csv(OUT / "metrics_by_model_arm.csv", summaries)
    write_csv(OUT / "paired_effects_bootstrap.csv", effects)
    article_rows = []
    for model in DISPLAY_ORDER:
        for arm in ARMS:
            article_rows.extend({"model": model, "arm": arm, **row} for row in data[(model, arm)])
    write_csv(OUT / "article_metrics_long.csv", article_rows)
    plot_metrics(summaries)
    plot_effects(effects)
    write_report(summaries, effects)
    validation = {
        "models": list(DISPLAY_ORDER), "arms": list(ARMS), "articles_per_cell": 48,
        "matrix_cells": len(summaries), "paired_effect_rows": len(effects),
        "bootstrap_replicates": 2000, "seed": 20260909,
        "deepseek_role_warning": "DeepSeek V4 Flash is both a tested historical endpoint and the semantic adjudicator.",
    }
    (OUT / "validation.json").write_text(json.dumps(validation, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(validation, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
