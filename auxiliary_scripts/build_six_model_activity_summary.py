from __future__ import annotations

import csv
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
OLD = ROOT / "outputs" / "activity_ablation_cross_model_full" / "evaluation_summary"
NEW = ROOT / "outputs" / "activity_ablation_extended_models_20260910" / "evaluation_summary"
OUT = NEW / "six_model_integration"
MODELS = (
    "hy3", "qwen3.5-plus", "qwen3.5-flash",
    "deepseek-v3.2", "glm-5.3-flash", "GPT-5.6-luna",
)
DISPLAY = {
    "hy3": "HY3", "qwen3.5-plus": "Qwen3.5 Plus", "qwen3.5-flash": "Qwen3.5 Flash",
    "deepseek-v3.2": "DeepSeek V3.2*", "glm-5.3-flash": "GLM-5.3 Flash",
    "GPT-5.6-luna": "GPT-5.6 Luna",
}
ARMS = ("full", "no_expert", "no_table_boost")
FONT_DIR = Path("C:/Windows/Fonts")


def load(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def save(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def font(size: int, bold: bool = False):
    p = FONT_DIR / ("arialbd.ttf" if bold else "arial.ttf")
    return ImageFont.truetype(str(p), size) if p.exists() else ImageFont.load_default()


def centered(draw, x, y, text, fnt, fill="#111827"):
    box = draw.textbbox((0, 0), text, font=fnt)
    draw.text((x - (box[2] - box[0]) / 2, y), text, font=fnt, fill=fill)


def chart(metrics: list[dict[str, str]], effects: list[dict[str, str]]) -> Image.Image:
    img = Image.new("RGB", (1900, 1120), "white")
    d = ImageDraw.Draw(img)
    centered(d, 950, 24, "Six-model activity-extraction ablation summary", font(36, True))
    colors = {"full": "#176B6B", "no_expert": "#D97706", "no_table_boost": "#3B82B9"}
    labels = {"full": "Full", "no_expert": "No expert prompt", "no_table_boost": "No table boost"}
    for i, arm in enumerate(ARMS):
        x = 570 + i * 300
        d.rounded_rectangle((x, 84, x + 34, 108), radius=3, fill=colors[arm])
        d.text((x + 44, 81), labels[arm], font=font(18), fill="#374151")

    # F1 bars
    left, top, right, bottom = 70, 155, 1830, 625
    d.text((left, top - 24), "A", font=font(30, True))
    d.text((left + 45, top - 19), "Overall F1 on the frozen 48-paper test set", font=font(24, True))
    pl, pt, pr, pb = left + 75, top + 45, right - 20, bottom - 95
    for tick in range(0, 101, 20):
        y = pb - tick / 100 * (pb - pt)
        d.line((pl, y, pr, y), fill="#D9DEE3", width=2)
        d.text((pl - 48, y - 10), str(tick), font=font(15), fill="#4B5563")
    lookup = {(r["model"], r["arm"]): float(r["f1"]) for r in metrics}
    gw, bw = (pr - pl) / len(MODELS), 54
    for mi, model in enumerate(MODELS):
        cx = pl + gw * (mi + 0.5)
        for ai, arm in enumerate(ARMS):
            v = lookup[(model, arm)]
            x0 = cx + (ai - 1) * 62 - bw / 2
            y0 = pb - v * (pb - pt)
            d.rounded_rectangle((x0, y0, x0 + bw, pb), radius=4, fill=colors[arm])
        centered(d, cx, pb + 18, DISPLAY[model], font(15, True), "#374151")
        centered(d, cx, pb + 45, f"Full {lookup[(model, 'full')]*100:.1f}%", font(14), "#4B5563")
    d.text((left + 4, pt - 32), "F1 (%)", font=font(16), fill="#4B5563")

    # Effect forest panels
    effect = {(r["model"], r["component"]): r for r in effects if r["level"] == "overall"}
    for pi, (component, title, x0, x1, color) in enumerate((
        ("expert_prompt", "Expert prompt effect", 70, 920, "#D97706"),
        ("table_boost", "Table boost effect", 980, 1830, "#3B82B9"),
    )):
        top = 690
        d.text((x0, top - 10), chr(66 + pi), font=font(30, True))
        d.text((x0 + 45, top - 5), f"{title}: Full minus ablation", font=font(22, True))
        pl, pr, pt, pb = x0 + 210, x1 - 35, top + 55, 1060
        xmin, xmax = (-0.15, 0.50) if component == "expert_prompt" else (-0.15, 0.15)
        ticks = [-0.1, 0, 0.1, 0.2, 0.3, 0.4] if component == "expert_prompt" else [-0.1, -0.05, 0, 0.05, 0.1]
        sx = lambda v: pl + (v - xmin) / (xmax - xmin) * (pr - pl)
        for tick in ticks:
            x = sx(tick)
            d.line((x, pt, x, pb), fill="#6B7280" if tick == 0 else "#E5E7EB", width=2)
            centered(d, x, pb + 8, f"{tick*100:+.0f}", font(14), "#4B5563")
        for mi, model in enumerate(MODELS):
            y = pt + 24 + mi * 48
            d.text((x0 + 4, y - 11), DISPLAY[model], font=font(15, True), fill="#374151")
            r = effect[(model, component)]
            v, lo, hi = (float(r[k]) for k in ("delta_f1", "delta_f1_ci95_low", "delta_f1_ci95_high"))
            d.line((sx(lo), y, sx(hi), y), fill=color, width=5)
            d.line((sx(lo), y - 7, sx(lo), y + 7), fill=color, width=3)
            d.line((sx(hi), y - 7, sx(hi), y + 7), fill=color, width=3)
            d.ellipse((sx(v) - 7, y - 7, sx(v) + 7, y + 7), fill=color)
        centered(d, (pl + pr) / 2, pb + 38, "Delta F1 (percentage points)", font(15), "#4B5563")
    d.text((70, 1090), "* DeepSeek-family results are development-associated because DeepSeek assisted benchmark construction.", font=font(16), fill="#4B5563")
    return img


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    metric_rows = load(OLD / "metrics_by_model_arm.csv") + load(NEW / "metrics_by_model_arm.csv")
    metric_rows = sorted(metric_rows, key=lambda r: (MODELS.index(r["model"]), ARMS.index(r["arm"])))
    effect_rows = load(OLD / "paired_effects_bootstrap.csv") + load(NEW / "paired_effects_bootstrap.csv")
    effect_rows = sorted(effect_rows, key=lambda r: (MODELS.index(r["model"]), r["component"], r["level"], r["name"]))
    save(OUT / "six_model_metrics.csv", metric_rows, list(metric_rows[0]))
    save(OUT / "six_model_paired_effects.csv", effect_rows, list(effect_rows[0]))
    overall = [r for r in effect_rows if r["level"] == "overall"]
    save(OUT / "six_model_overall_effects.csv", overall, list(overall[0]))
    fig = chart(metric_rows, effect_rows)
    fig.save(OUT / "Fig2_six_model_activity_ablation.png", dpi=(300, 300))
    fig.save(OUT / "Fig2_six_model_activity_ablation.pdf", resolution=300)
    print({"models": len(MODELS), "metric_rows": len(metric_rows), "effect_rows": len(effect_rows), "output": str(OUT)})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
