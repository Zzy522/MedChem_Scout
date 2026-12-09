#!/usr/bin/env python
"""Plot publication-ready activity-ablation results from the comparison CSV."""

from __future__ import annotations

import csv
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "outputs/activity_ablation/evaluation/activity_ablation_metrics_comparison.csv"
OUT = ROOT / "outputs/activity_ablation/evaluation/figures"
VARIANTS = ["control_expert_table_boost", "ablation_no_expert_table_boost", "ablation_expert_no_table_boost"]
LABELS = {"control_expert_table_boost": "Full system", "ablation_no_expert_table_boost": "No expert prompts", "ablation_expert_no_table_boost": "No table boost"}
COLORS = {"control_expert_table_boost": "#176B6B", "ablation_no_expert_table_boost": "#D97706", "ablation_expert_no_table_boost": "#3B82B9"}
FONT_DIR = Path("C:/Windows/Fonts")


def font(size: int, bold: bool = False):
    candidate = FONT_DIR / ("arialbd.ttf" if bold else "arial.ttf")
    return ImageFont.truetype(str(candidate), size) if candidate.exists() else ImageFont.load_default()


def read_rows() -> dict[tuple[str, str], dict[str, str]]:
    with DATA.open(encoding="utf-8-sig", newline="") as handle:
        return {(row["variant"], row["scope"]): row for row in csv.DictReader(handle)}


def centered(draw, xy, text, text_font, fill="#111827"):
    box = draw.textbbox((0, 0), text, font=text_font)
    draw.text((xy[0] - (box[2] - box[0]) / 2, xy[1]), text, font=text_font, fill=fill)


def panel(draw, box, categories, values, title, letter, multiline=None):
    left, top, right, bottom = box
    plot_left, plot_top, plot_right, plot_bottom = left + 72, top + 74, right - 28, bottom - 76
    draw.text((left, top), letter, font=font(30, True), fill="#111827")
    draw.text((left + 45, top + 3), title, font=font(23, True), fill="#111827")
    for tick in range(0, 101, 20):
        y = plot_bottom - tick / 100 * (plot_bottom - plot_top)
        draw.line((plot_left, y, plot_right, y), fill="#D9DEE3", width=2)
        label = str(tick)
        width = draw.textbbox((0, 0), label, font=font(16))[2]
        draw.text((plot_left - width - 12, y - 9), label, font=font(16), fill="#4B5563")
    draw.line((plot_left, plot_top, plot_left, plot_bottom), fill="#4B5563", width=2)
    draw.line((plot_left, plot_bottom, plot_right, plot_bottom), fill="#4B5563", width=2)
    draw.text((left + 2, plot_top - 34), "Score (%)", font=font(16), fill="#4B5563")
    group_width = (plot_right - plot_left) / len(categories)
    bar_width = min(54, group_width * 0.22)
    for group_index, category in enumerate(categories):
        center = plot_left + group_width * (group_index + 0.5)
        for variant_index, variant in enumerate(VARIANTS):
            value = values[(variant, category)]
            x0 = center + (variant_index - 1) * (bar_width + 5) - bar_width / 2
            y0 = plot_bottom - value * (plot_bottom - plot_top)
            draw.rounded_rectangle((x0, y0, x0 + bar_width, plot_bottom), radius=4, fill=COLORS[variant])
            centered(draw, (x0 + bar_width / 2, y0 - 24), f"{100 * value:.1f}", font(14))
        for line_index, line in enumerate((multiline or {}).get(category, [category])):
            centered(draw, (center, plot_bottom + 17 + 20 * line_index), line, font(16), "#374151")


def main() -> int:
    rows = read_rows()
    OUT.mkdir(parents=True, exist_ok=True)
    image = Image.new("RGB", (1800, 1120), "white")
    draw = ImageDraw.Draw(image)
    centered(draw, (900, 24), "Activity extraction ablation study", font(34, True))
    legend_y, legend_width, legend_start = 77, 300, 450
    for index, variant in enumerate(VARIANTS):
        x = legend_start + index * legend_width
        draw.rounded_rectangle((x, legend_y, x + 36, legend_y + 24), radius=3, fill=COLORS[variant])
        draw.text((x + 48, legend_y - 1), LABELS[variant], font=font(18), fill="#1F2937")
    overall_categories = ["precision", "recall", "f1", "compound_complete_correct_rate"]
    overall_values = {(v, m): float(rows[(v, "ALL")][m]) for v in VARIANTS for m in overall_categories}
    panel(draw, (55, 130, 1745, 610), overall_categories, overall_values, "Overall performance on the 48-paper independent test set", "A", {"precision": ["Precision"], "recall": ["Recall"], "f1": ["F1"], "compound_complete_correct_rate": ["Compound complete", "correct rate"]})
    article_types = ["AGONIST", "DEGRADER", "INHIBITOR"]
    f1_values = {(v, t): float(rows[(v, t)]["f1"]) for v in VARIANTS for t in article_types}
    complete_values = {(v, t): float(rows[(v, t)]["compound_complete_correct_rate"]) for v in VARIANTS for t in article_types}
    panel(draw, (55, 650, 885, 1055), article_types, f1_values, "F1 by article type", "B")
    panel(draw, (915, 650, 1745, 1055), article_types, complete_values, "Compound complete correct rate by article type", "C")
    centered(draw, (900, 1084), "Same frozen Gold set for all conditions: 2,807 activity entries and 1,205 compounds.", font(16), "#4B5563")
    png = OUT / "activity_ablation_48_papers.png"
    pdf = OUT / "activity_ablation_48_papers.pdf"
    image.save(png, dpi=(300, 300))
    image.save(pdf, "PDF", resolution=300.0)
    print(png.resolve())
    print(pdf.resolve())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
