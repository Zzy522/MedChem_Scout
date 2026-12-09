from __future__ import annotations

import csv
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont, JpegImagePlugin  # noqa: F401


ROOT = Path(__file__).resolve().parents[1]
SUMMARY = ROOT / "outputs" / "activity_ablation_extended_models_20260910" / "evaluation_summary"
OUT = SUMMARY / "figures"
MODELS = ("deepseek-v3.2", "glm-5.3-flash", "GPT-5.6-luna")
DISPLAY = {"deepseek-v3.2": "DeepSeek V3.2", "glm-5.3-flash": "GLM-5.3 Flash", "GPT-5.6-luna": "GPT-5.6 Luna"}
ARMS = ("full", "no_expert", "no_table_boost")
ARM_LABELS = {"full": "Full", "no_expert": "No expert prompt", "no_table_boost": "No table boost"}
COLORS = {"full": "#176B6B", "no_expert": "#D97706", "no_table_boost": "#3B82B9"}
FONT_DIR = Path("C:/Windows/Fonts")


def font(size: int, bold: bool = False):
    path = FONT_DIR / ("arialbd.ttf" if bold else "arial.ttf")
    return ImageFont.truetype(str(path), size) if path.exists() else ImageFont.load_default()


def rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def centered(draw: ImageDraw.ImageDraw, x: float, y: float, value: str, fnt, fill="#111827"):
    box = draw.textbbox((0, 0), value, font=fnt)
    draw.text((x - (box[2] - box[0]) / 2, y), value, font=fnt, fill=fill)


def main_figure(metrics: list[dict[str, str]], effects: list[dict[str, str]]) -> Image.Image:
    image = Image.new("RGB", (1800, 1050), "white")
    draw = ImageDraw.Draw(image)
    centered(draw, 900, 24, "Activity extraction ablation across three additional LLMs", font(34, True))
    for i, arm in enumerate(ARMS):
        x = 510 + i * 300
        draw.rounded_rectangle((x, 82, x + 34, 106), radius=3, fill=COLORS[arm])
        draw.text((x + 45, 80), ARM_LABELS[arm], font=font(18), fill="#1F2937")

    # Panel A: grouped F1 bars.
    left, top, right, bottom = 70, 155, 1730, 610
    draw.text((left, top - 22), "A", font=font(29, True), fill="#111827")
    draw.text((left + 44, top - 18), "Overall F1 on the frozen 48-paper test set", font=font(23, True), fill="#111827")
    plot_l, plot_t, plot_r, plot_b = left + 80, top + 45, right - 30, bottom - 85
    for tick in range(0, 101, 20):
        y = plot_b - tick / 100 * (plot_b - plot_t)
        draw.line((plot_l, y, plot_r, y), fill="#D9DEE3", width=2)
        draw.text((plot_l - 50, y - 10), str(tick), font=font(16), fill="#4B5563")
    draw.line((plot_l, plot_t, plot_l, plot_b), fill="#4B5563", width=2)
    draw.line((plot_l, plot_b, plot_r, plot_b), fill="#4B5563", width=2)
    lookup = {(r["model"], r["arm"]): float(r["f1"]) for r in metrics}
    group_w = (plot_r - plot_l) / len(MODELS)
    bar_w = 85
    for mi, model in enumerate(MODELS):
        center = plot_l + group_w * (mi + 0.5)
        for ai, arm in enumerate(ARMS):
            value = lookup[(model, arm)]
            x0 = center + (ai - 1) * 105 - bar_w / 2
            y0 = plot_b - value * (plot_b - plot_t)
            draw.rounded_rectangle((x0, y0, x0 + bar_w, plot_b), radius=5, fill=COLORS[arm])
            centered(draw, x0 + bar_w / 2, y0 - 27, f"{value*100:.1f}", font(16, True))
        centered(draw, center, plot_b + 24, DISPLAY[model], font(18, True), "#374151")
    draw.text((left + 5, plot_t - 34), "F1 (%)", font=font(17), fill="#4B5563")

    # Panel B: paired delta F1 with 95% CI.
    left, top, right, bottom = 70, 675, 1730, 1015
    draw.text((left, top - 12), "B", font=font(29, True), fill="#111827")
    draw.text((left + 44, top - 8), "Paired effect on F1 (Full minus ablation)", font=font(23, True), fill="#111827")
    plot_l, plot_t, plot_r, plot_b = left + 215, top + 45, right - 50, bottom - 30
    xmin, xmax = -0.12, 0.42
    sx = lambda v: plot_l + (v - xmin) / (xmax - xmin) * (plot_r - plot_l)
    for tick in (-0.1, 0.0, 0.1, 0.2, 0.3, 0.4):
        x = sx(tick)
        draw.line((x, plot_t, x, plot_b), fill="#D9DEE3" if tick else "#6B7280", width=2)
        centered(draw, x, plot_b + 8, f"{tick*100:+.0f}", font(15), "#4B5563")
    effect_rows = [r for r in effects if r["level"] == "overall"]
    effect_map = {(r["model"], r["component"]): r for r in effect_rows}
    ypos = [plot_t + 35, plot_t + 105, plot_t + 175]
    for mi, model in enumerate(MODELS):
        y = ypos[mi]
        draw.text((left + 5, y - 12), DISPLAY[model], font=font(17, True), fill="#374151")
        for component, dy, color in (("expert_prompt", -10, "#D97706"), ("table_boost", 15, "#3B82B9")):
            r = effect_map[(model, component)]
            value, lo, hi = map(float, (r["delta_f1"], r["delta_f1_ci95_low"], r["delta_f1_ci95_high"]))
            yy = y + dy
            draw.line((sx(lo), yy, sx(hi), yy), fill=color, width=5)
            draw.line((sx(lo), yy - 8, sx(lo), yy + 8), fill=color, width=3)
            draw.line((sx(hi), yy - 8, sx(hi), yy + 8), fill=color, width=3)
            draw.ellipse((sx(value) - 8, yy - 8, sx(value) + 8, yy + 8), fill=color)
    draw.text((plot_l, plot_t - 28), "Expert prompt", font=font(16, True), fill="#D97706")
    draw.text((plot_l + 165, plot_t - 28), "Table boost", font=font(16, True), fill="#3B82B9")
    centered(draw, (plot_l + plot_r) / 2, plot_b + 33, "Delta F1 (percentage points)", font(16), "#4B5563")
    return image


def type_figure(effects: list[dict[str, str]]) -> Image.Image:
    image = Image.new("RGB", (1650, 930), "white")
    draw = ImageDraw.Draw(image)
    centered(draw, 825, 24, "Ablation effect by article type", font(34, True))
    types = ("AGONIST", "DEGRADER", "INHIBITOR")
    components = (("expert_prompt", "Expert prompt", "#D97706"), ("table_boost", "Table boost", "#3B82B9"))
    lookup = {(r["model"], r["component"], r["name"]): float(r["delta_f1"]) for r in effects if r["level"] == "article_type"}
    for ci, (component, title, color) in enumerate(components):
        x0, x1 = 70 + ci * 790, 790 + ci * 790
        draw.text((x0, 90), chr(65 + ci), font=font(29, True), fill="#111827")
        draw.text((x0 + 45, 94), f"{title}: Full minus ablation", font=font(22, True), fill="#111827")
        grid_t, cell_h, label_w, cell_w = 160, 180, 205, 170
        for ti, typ in enumerate(types):
            centered(draw, x0 + label_w + cell_w * (ti + 0.5), grid_t - 35, typ.title(), font(16, True), "#374151")
        for mi, model in enumerate(MODELS):
            y = grid_t + mi * cell_h
            draw.text((x0, y + 65), DISPLAY[model], font=font(16, True), fill="#374151")
            for ti, typ in enumerate(types):
                value = lookup[(model, component, typ)]
                intensity = min(1.0, abs(value) / 0.45)
                if value >= 0:
                    base = (217, 119, 6)
                else:
                    base = (59, 130, 185)
                fill = tuple(round(245 + (channel - 245) * intensity) for channel in base)
                cx0 = x0 + label_w + ti * cell_w
                draw.rounded_rectangle((cx0 + 8, y + 10, cx0 + cell_w - 8, y + cell_h - 12), radius=10, fill=fill)
                centered(draw, cx0 + cell_w / 2, y + 67, f"{value*100:+.1f} pp", font(20, True), "#111827")
        draw.text((x0 + 5, grid_t + 3 * cell_h + 20), "Positive values favor the full system.", font=font(15), fill="#4B5563")
    return image


def main() -> int:
    metrics = rows(SUMMARY / "metrics_by_model_arm.csv")
    effects = rows(SUMMARY / "paired_effects_bootstrap.csv")
    OUT.mkdir(parents=True, exist_ok=True)
    fig1 = main_figure(metrics, effects)
    fig1.save(OUT / "Fig1_extended_model_activity_ablation.png", dpi=(300, 300))
    fig1.save(OUT / "Fig1_extended_model_activity_ablation.pdf", resolution=300)
    fig2 = type_figure(effects)
    fig2.save(OUT / "FigS1_extended_model_ablation_by_type.png", dpi=(300, 300))
    fig2.save(OUT / "FigS1_extended_model_ablation_by_type.pdf", resolution=300)
    print({"figures": 4, "output": str(OUT)})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
