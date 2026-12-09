from __future__ import annotations

import argparse
import math
from pathlib import Path
from xml.sax.saxutils import escape

import numpy as np
import pandas as pd


GROUPS = [
    "EJMCAgonist",
    "EJMCDegrader",
    "EJMCInhibitor",
    "JMCAgonist",
    "JMCDegrader",
    "JMCInhibitor",
]
GROUP_LABELS = {
    "EJMCAgonist": "EJMC Agonist",
    "EJMCDegrader": "EJMC Degrader",
    "EJMCInhibitor": "EJMC Inhibitor",
    "JMCAgonist": "JMC Agonist",
    "JMCDegrader": "JMC Degrader",
    "JMCInhibitor": "JMC Inhibitor",
}
GROUP_COLORS = {
    "EJMCAgonist": "#0072B2",
    "EJMCDegrader": "#56B4E9",
    "EJMCInhibitor": "#009E73",
    "JMCAgonist": "#E69F00",
    "JMCDegrader": "#D55E00",
    "JMCInhibitor": "#CC79A7",
}
STAGES = ["A", "B", "C", "D", "E"]
TYPES = ["Agonist", "Degrader", "Inhibitor"]

BLACK = "#202124"
MUTED = "#5F6368"
GRID = "#D9DDE3"
FRAME = "#9AA0A6"
WHITE = "#FFFFFF"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Create publication figures for CP-A--E no-Gold analysis")
    parser.add_argument("--input-root", type=Path, default=Path("outputs/cp_no_gold"))
    parser.add_argument("--output-root", type=Path, default=Path("outputs/cp_no_gold/figures"))
    parser.add_argument("--bootstrap-iterations", type=int, default=5000)
    parser.add_argument("--seed", type=int, default=20260831)
    return parser.parse_args()


def svg_start(width: int, height: int, title: str, desc: str) -> list[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        f"<title>{escape(title)}</title>",
        f"<desc>{escape(desc)}</desc>",
        '<rect x="0" y="0" width="100%" height="100%" fill="#FFFFFF"/>',
        "<defs>",
        '<pattern id="unresolvedPattern" width="10" height="10" patternUnits="userSpaceOnUse">',
        '<rect width="10" height="10" fill="#ECEFF1"/>',
        '<path d="M-2,2 L2,-2 M0,10 L10,0 M8,12 L12,8" stroke="#B0B6BC" stroke-width="1"/>',
        "</pattern>",
        "</defs>",
    ]


def text(
    out: list[str], x: float, y: float, value: object, *, size: int = 24,
    weight: int = 400, anchor: str = "start", fill: str = BLACK,
    rotate: float | None = None, italic: bool = False,
) -> None:
    transform = f' transform="rotate({rotate} {x} {y})"' if rotate is not None else ""
    style = "italic" if italic else "normal"
    out.append(
        f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" fill="{fill}" '
        f'font-family="Arial, Helvetica, sans-serif" font-size="{size}" font-weight="{weight}" '
        f'font-style="{style}"{transform}>{escape(str(value))}</text>'
    )


def line(out: list[str], x1: float, y1: float, x2: float, y2: float, *, stroke: str = GRID,
         width: float = 1.5, dash: str = "") -> None:
    dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
    out.append(
        f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
        f'stroke="{stroke}" stroke-width="{width}"{dash_attr}/>'
    )


def rect(out: list[str], x: float, y: float, width: float, height: float, *, fill: str,
         stroke: str = "none", stroke_width: float = 0, opacity: float = 1.0, rx: float = 0) -> None:
    out.append(
        f'<rect x="{x:.1f}" y="{y:.1f}" width="{max(width, 0):.1f}" height="{max(height, 0):.1f}" '
        f'fill="{fill}" stroke="{stroke}" stroke-width="{stroke_width}" opacity="{opacity}" rx="{rx}"/>'
    )


def circle(out: list[str], x: float, y: float, radius: float, *, fill: str, stroke: str = WHITE,
           stroke_width: float = 2, opacity: float = 1.0) -> None:
    out.append(
        f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{radius:.1f}" fill="{fill}" '
        f'stroke="{stroke}" stroke-width="{stroke_width}" opacity="{opacity}"/>'
    )


def square(out: list[str], x: float, y: float, half: float, *, fill: str, stroke: str = WHITE,
           stroke_width: float = 2, opacity: float = 1.0) -> None:
    rect(out, x - half, y - half, half * 2, half * 2, fill=fill, stroke=stroke,
         stroke_width=stroke_width, opacity=opacity)


def polyline(out: list[str], points: list[tuple[float, float]], *, stroke: str, width: float = 4,
             fill: str = "none") -> None:
    coords = " ".join(f"{x:.1f},{y:.1f}" for x, y in points)
    out.append(
        f'<polyline points="{coords}" fill="{fill}" stroke="{stroke}" stroke-width="{width}" '
        'stroke-linejoin="round" stroke-linecap="round"/>'
    )


def save_svg(out: list[str], path: Path) -> None:
    out.append("</svg>")
    path.write_text("\n".join(out), encoding="utf-8")


def fmt_pct(value: float) -> str:
    return f"{100 * value:.1f}%"


def load_data(root: Path) -> dict[str, pd.DataFrame]:
    return {
        "checkpoint": pd.read_csv(root / "aggregate_checkpoint_summary.csv"),
        "transition": pd.read_csv(root / "aggregate_transition_summary.csv"),
        "paper_ae": pd.read_csv(root / "paper_A_to_E_summary.csv"),
    }


def group_checkpoint_table(checkpoint: pd.DataFrame) -> pd.DataFrame:
    subset = checkpoint[
        (checkpoint["scenario"] == "primary_complete_case")
        & (checkpoint["aggregation_level"] == "group")
    ].copy()
    table = subset.pivot(index="aggregation_key", columns="checkpoint", values="micro_structure_coverage")
    table = table.loc[GROUPS, STAGES]
    denom = subset[subset["checkpoint"] == "A"].set_index("aggregation_key")["fixed_universe_size_sum"]
    table["fixed_universe"] = denom.loc[GROUPS].astype(int)
    return table.reset_index().rename(columns={"aggregation_key": "dataset"})


def group_transition_table(transition: pd.DataFrame) -> pd.DataFrame:
    return transition[
        (transition["scenario"] == "primary_complete_case")
        & (transition["aggregation_level"] == "group")
    ].copy()


def plot_trajectory(table: pd.DataFrame, output: Path) -> None:
    width, height = 1800, 1160
    out = svg_start(
        width, height,
        "CP-A–E structure coverage trajectories by benchmark group",
        "Six small-multiple line charts showing fixed-universe structure coverage at checkpoints A through E.",
    )
    text(out, 90, 60, "Structure coverage across CP-A–E", size=38, weight=500)
    text(out, 90, 96, "Primary complete-case analysis; fixed linkable-entity denominator within each paper", size=21, fill=MUTED)

    left, right, top, bottom = 105, 45, 145, 95
    gap_x, gap_y = 44, 58
    panel_w = (width - left - right - 2 * gap_x) / 3
    panel_h = (height - top - bottom - gap_y) / 2
    y_min, y_max = 0.50, 1.00
    y_ticks = np.arange(0.5, 1.01, 0.1)

    for idx, group in enumerate(GROUPS):
        row = idx // 3
        col = idx % 3
        px = left + col * (panel_w + gap_x)
        py = top + row * (panel_h + gap_y)
        plot_left, plot_right = px + 66, px + panel_w - 18
        plot_top, plot_bottom = py + 58, py + panel_h - 62
        frame_w, frame_h = plot_right - plot_left, plot_bottom - plot_top
        record = table[table["dataset"] == group].iloc[0]

        text(out, px + 8, py + 28, GROUP_LABELS[group], size=25, weight=500)
        text(out, px + panel_w - 8, py + 28, f"N={int(record['fixed_universe'])} entities", size=18,
             anchor="end", fill=MUTED)

        for tick in y_ticks:
            yy = plot_bottom - (tick - y_min) / (y_max - y_min) * frame_h
            line(out, plot_left, yy, plot_right, yy, stroke=GRID, width=1.2)
            if col == 0:
                text(out, plot_left - 12, yy + 7, f"{tick * 100:.0f}", size=17, anchor="end", fill=MUTED)
        rect(out, plot_left, plot_top, frame_w, frame_h, fill="none", stroke=FRAME, stroke_width=1.2)

        points: list[tuple[float, float]] = []
        for s_idx, stage in enumerate(STAGES):
            xx = plot_left + s_idx * frame_w / 4
            value = float(record[stage])
            yy = plot_bottom - (value - y_min) / (y_max - y_min) * frame_h
            points.append((xx, yy))
            text(out, xx, plot_bottom + 33, f"CP-{stage}", size=17, anchor="middle", fill=MUTED)
        polyline(out, points, stroke=GROUP_COLORS[group], width=4.5)
        for s_idx, (xx, yy) in enumerate(points):
            circle(out, xx, yy, 7.2, fill=GROUP_COLORS[group], stroke=WHITE, stroke_width=2.2)
            label_y = yy - 15 if s_idx % 2 == 0 else yy + 29
            text(out, xx, label_y, fmt_pct(float(record[STAGES[s_idx]])), size=17, anchor="middle", weight=500)

        if col == 0:
            text(out, px + 8, py + panel_h / 2, "Coverage (%)", size=18, anchor="middle", rotate=-90, fill=MUTED)

    text(out, width / 2, height - 28, "Checkpoint", size=22, anchor="middle", fill=MUTED)
    save_svg(out, output)


def plot_module_contribution(
    cp_table: pd.DataFrame, transition_table: pd.DataFrame, output: Path,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    width, height = 1800, 1040
    out = svg_start(
        width, height,
        "Module contributions to structure coverage and CP-C entity expansion",
        "Panel a shows coverage gains from IUPAC repair, CSV override, and backfill. Panel b shows new linkable entries introduced at CP-C without structure gain.",
    )
    text(out, 85, 58, "Module contributions across benchmark groups", size=38, weight=500)
    text(out, 85, 94, "Structure-resolution gain is separated from CP-C entity expansion", size=21, fill=MUTED)

    transition_index = transition_table.set_index(["aggregation_key", "transition"])
    rows: list[dict[str, object]] = []
    expansion_rows: list[dict[str, object]] = []
    for group in GROUPS:
        denom = int(cp_table.loc[cp_table["dataset"] == group, "fixed_universe"].iloc[0])
        contrib = {
            "IUPAC repair (A→B)": int(transition_index.loc[(group, "A->B"), "net_structure_gain_sum"]),
            "Entity merge (B→C)": int(transition_index.loc[(group, "B->C"), "net_structure_gain_sum"]),
            "Author CSV (C→D)": int(transition_index.loc[(group, "C->D"), "net_structure_gain_sum"]),
            "Backfill (D→E)": int(transition_index.loc[(group, "D->E"), "net_structure_gain_sum"]),
        }
        rows.append({"dataset": group, "fixed_universe": denom, **contrib})
        expansion_rows.append({
            "dataset": group,
            "new_linkable_entries_at_C": int(transition_index.loc[(group, "B->C"), "entry_first_appeared_sum"]),
            "structure_gain_at_C": int(transition_index.loc[(group, "B->C"), "net_structure_gain_sum"]),
        })
    contribution = pd.DataFrame(rows)
    expansion = pd.DataFrame(expansion_rows)

    modules = ["IUPAC repair (A→B)", "Author CSV (C→D)", "Backfill (D→E)"]
    module_colors = {
        "IUPAC repair (A→B)": "#009E73",
        "Author CSV (C→D)": "#0072B2",
        "Backfill (D→E)": "#E69F00",
    }

    # Panel a
    ax_x, ax_y, ax_w, ax_h = 260, 190, 875, 620
    text(out, 85, 148, "a", size=30, weight=500)
    text(out, 125, 148, "Incremental structure-coverage gain", size=27, weight=500)
    max_pp = 36.0
    for tick in range(0, 37, 5):
        xx = ax_x + tick / max_pp * ax_w
        line(out, xx, ax_y, xx, ax_y + ax_h, stroke=GRID, width=1.2)
        text(out, xx, ax_y + ax_h + 32, tick, size=18, anchor="middle", fill=MUTED)
    bar_h = 68
    row_gap = (ax_h - len(GROUPS) * bar_h) / (len(GROUPS) - 1)
    for i, group in enumerate(GROUPS):
        yy = ax_y + i * (bar_h + row_gap)
        text(out, ax_x - 16, yy + bar_h / 2 + 7, GROUP_LABELS[group], size=20, anchor="end")
        current_x = ax_x
        total_pp = 0.0
        for module in modules:
            count = int(contribution.loc[contribution["dataset"] == group, module].iloc[0])
            denom = int(contribution.loc[contribution["dataset"] == group, "fixed_universe"].iloc[0])
            pp = 100 * count / denom
            seg_w = pp / max_pp * ax_w
            if seg_w > 0:
                rect(out, current_x, yy, seg_w, bar_h, fill=module_colors[module])
                if seg_w >= 54:
                    text(out, current_x + seg_w / 2, yy + bar_h / 2 + 7, f"{pp:.1f}", size=17,
                         anchor="middle", fill=WHITE, weight=500)
            current_x += seg_w
            total_pp += pp
        text(out, current_x + 12, yy + bar_h / 2 + 7, f"+{total_pp:.1f} pp", size=19, weight=500)
    text(out, ax_x + ax_w / 2, ax_y + ax_h + 68, "Incremental coverage gain (percentage points)",
         size=21, anchor="middle", fill=MUTED)

    legend_positions = [180, 485, 750]
    for module, legend_x in zip(modules, legend_positions, strict=True):
        rect(out, legend_x, 948, 24, 18, fill=module_colors[module])
        text(out, legend_x + 34, 964, module, size=18)
    text(out, 1030, 964, "B→C structure gain = 0 in all groups", size=18, fill=MUTED, italic=True)

    # Panel b
    bx, by, bw, bh = 1380, 190, 300, 620
    text(out, 1205, 148, "b", size=30, weight=500)
    text(out, 1245, 148, "CP-C entity expansion", size=27, weight=500)
    max_entries = max(150, int(math.ceil(expansion["new_linkable_entries_at_C"].max() / 25) * 25))
    for tick in range(0, max_entries + 1, 25):
        xx = bx + tick / max_entries * bw
        line(out, xx, by, xx, by + bh, stroke=GRID, width=1.2)
        text(out, xx, by + bh + 32, tick, size=18, anchor="middle", fill=MUTED)
    for i, group in enumerate(GROUPS):
        yy = by + i * (bar_h + row_gap)
        value = int(expansion.loc[expansion["dataset"] == group, "new_linkable_entries_at_C"].iloc[0])
        w = value / max_entries * bw
        rect(out, bx, yy, w, bar_h, fill="#9AA0A6")
        text(out, bx + w + 10, yy + bar_h / 2 + 7, value, size=19, weight=500)
    text(out, bx + bw / 2, by + bh + 68, "New linkable entries (count)", size=21, anchor="middle", fill=MUTED)
    text(out, bx + bw / 2, 920, "371 entries overall; 0 structures added", size=18, anchor="middle", fill=MUTED, italic=True)

    save_svg(out, output)
    return contribution, expansion


def plot_cpd_composition(transition_table: pd.DataFrame, output: Path) -> pd.DataFrame:
    width, height = 1800, 1300
    out = svg_start(
        width, height,
        "CP-D author CSV structural impact composition",
        "Panel a shows the complete C-to-D transition composition. Panel b enlarges the affected outcomes: fills, stereo-only changes, and connectivity changes.",
    )
    text(out, 85, 60, "CP-D author-CSV structural impact", size=38, weight=500)
    text(out, 85, 96, "Changes indicate snapshot disagreement, not proven correction without Gold structures", size=21, fill=MUTED)

    cd = transition_table[transition_table["transition"] == "C->D"].set_index("aggregation_key")
    rows: list[dict[str, object]] = []
    for group in GROUPS:
        r = cd.loc[group]
        fixed = int(r["fixed_universe_size_sum"])
        unchanged = int(r["isomeric_equivalent_sum"])
        stereo = int(r["stereo_only_changed_sum"])
        connectivity = int(r["connectivity_changed_sum"])
        filled = int(r["gross_structure_gain_sum"])
        ambiguous = int(r["ambiguous_conflict_sum"])
        loss = int(r["structure_loss_sum"])
        unresolved = fixed - unchanged - stereo - connectivity - filled - ambiguous - loss
        assert unresolved >= 0
        rows.append({
            "dataset": group,
            "fixed_universe": fixed,
            "unchanged_isomeric": unchanged,
            "newly_filled": filled,
            "stereo_only_changed": stereo,
            "connectivity_changed": connectivity,
            "unresolved_after_D": unresolved,
            "structure_loss": loss,
        })
    composition = pd.DataFrame(rows)

    categories = [
        ("unchanged_isomeric", "Unchanged isomeric", "#B8BEC5"),
        ("stereo_only_changed", "Stereo-only changed", "#CC79A7"),
        ("connectivity_changed", "Connectivity changed", "#D55E00"),
        ("newly_filled", "Newly filled", "#0072B2"),
        ("unresolved_after_D", "Unresolved after CP-D", "url(#unresolvedPattern)"),
    ]

    # Panel a: 100% composition
    text(out, 85, 154, "a", size=30, weight=500)
    text(out, 125, 154, "Complete C→D transition composition", size=27, weight=500)
    ax_x, ax_y, ax_w, ax_h = 260, 210, 1300, 510
    for tick in range(0, 101, 20):
        xx = ax_x + tick / 100 * ax_w
        line(out, xx, ax_y, xx, ax_y + ax_h, stroke=GRID, width=1.2)
        text(out, xx, ax_y + ax_h + 32, tick, size=18, anchor="middle", fill=MUTED)
    bar_h = 58
    gap = (ax_h - len(GROUPS) * bar_h) / (len(GROUPS) - 1)
    for i, group in enumerate(GROUPS):
        yy = ax_y + i * (bar_h + gap)
        row = composition[composition["dataset"] == group].iloc[0]
        fixed = int(row["fixed_universe"])
        text(out, ax_x - 16, yy + bar_h / 2 + 7, GROUP_LABELS[group], size=20, anchor="end")
        current_x = ax_x
        for key, _, color in categories:
            count = int(row[key])
            pct = 100 * count / fixed
            seg_w = pct / 100 * ax_w
            rect(out, current_x, yy, seg_w, bar_h, fill=color)
            if pct >= 4.5:
                label_fill = WHITE if key in {"newly_filled", "connectivity_changed"} else BLACK
                text(out, current_x + seg_w / 2, yy + bar_h / 2 + 7, f"{pct:.1f}%", size=17,
                     anchor="middle", fill=label_fill, weight=500)
            current_x += seg_w
        affected = int(row["newly_filled"] + row["stereo_only_changed"] + row["connectivity_changed"])
        text(out, width - 70, yy + bar_h / 2 + 7, f"affected n={affected}", size=18, anchor="end", fill=MUTED)
    text(out, ax_x + ax_w / 2, ax_y + ax_h + 69, "Share of fixed linkable-entity universe (%)",
         size=21, anchor="middle", fill=MUTED)

    legend_x = 270
    for _, label, color in categories:
        rect(out, legend_x, 795, 24, 18, fill=color, stroke=FRAME if color.startswith("url") else "none", stroke_width=1)
        text(out, legend_x + 34, 811, label, size=18)
        legend_x += 265 if label != "Unresolved after CP-D" else 0

    # Panel b: affected-only counts
    text(out, 85, 880, "b", size=30, weight=500)
    text(out, 125, 880, "Affected structures only", size=27, weight=500)
    bx, by, bw, bh = 150, 925, 1510, 220
    max_count = max(130, int(math.ceil(composition[["newly_filled", "stereo_only_changed", "connectivity_changed"]].to_numpy().max() / 20) * 20))
    for tick in range(0, max_count + 1, 20):
        yy = by + bh - tick / max_count * bh
        line(out, bx, yy, bx + bw, yy, stroke=GRID, width=1.2)
        text(out, bx - 12, yy + 6, tick, size=17, anchor="end", fill=MUTED)
    group_width = bw / len(GROUPS)
    keys = ["newly_filled", "stereo_only_changed", "connectivity_changed"]
    colors = ["#0072B2", "#CC79A7", "#D55E00"]
    for g_idx, group in enumerate(GROUPS):
        row = composition[composition["dataset"] == group].iloc[0]
        center = bx + (g_idx + 0.5) * group_width
        bar_width = 42
        for k_idx, (key, color) in enumerate(zip(keys, colors, strict=True)):
            value = int(row[key])
            x = center + (k_idx - 1) * 50 - bar_width / 2
            h = value / max_count * bh
            rect(out, x, by + bh - h, bar_width, h, fill=color)
            if value > 0:
                text(out, x + bar_width / 2, by + bh - h - 9, value, size=16, anchor="middle", weight=500)
        journal, article_type = GROUP_LABELS[group].split(" ", maxsplit=1)
        text(out, center, by + bh + 31, journal, size=16, anchor="middle", fill=MUTED)
        text(out, center, by + bh + 52, article_type, size=16, anchor="middle", fill=MUTED)
    text(out, 33, by + bh / 2, "Entity count", size=19, anchor="middle", rotate=-90, fill=MUTED)
    text(out, width - 90, height - 28, "Overall: 198 fills; 12 stereo-only changes; 51 connectivity changes; 0 structure losses",
         size=19, anchor="end", fill=MUTED, italic=True)

    save_svg(out, output)
    return composition


def bootstrap_ci(values: np.ndarray, iterations: int, rng: np.random.Generator) -> tuple[float, float, float]:
    values = values[np.isfinite(values)]
    if len(values) == 0:
        return math.nan, math.nan, math.nan
    means = np.empty(iterations, dtype=float)
    for i in range(iterations):
        means[i] = rng.choice(values, size=len(values), replace=True).mean()
    return float(values.mean()), float(np.quantile(means, 0.025)), float(np.quantile(means, 0.975))


def plot_interaction(
    paper_ae: pd.DataFrame, output: Path, iterations: int, seed: int,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    data = paper_ae[paper_ae["scenario"] == "primary_complete_case"].copy()
    metrics = [
        ("structure_coverage_fixed_A", "CP-A coverage"),
        ("structure_coverage_fixed_E", "CP-E coverage"),
        ("coverage_gain_A_to_E", "A→E gain"),
    ]
    rng = np.random.default_rng(seed)
    summaries: list[dict[str, object]] = []
    for metric, label in metrics:
        for journal in ["EJMC", "JMC"]:
            for article_type in TYPES:
                values = data[(data["journal"] == journal) & (data["article_type"] == article_type)][metric].to_numpy(float)
                mean, low, high = bootstrap_ci(values, iterations, rng)
                summaries.append({
                    "metric": metric,
                    "metric_label": label,
                    "journal": journal,
                    "article_type": article_type,
                    "n_papers": len(values),
                    "mean": mean,
                    "ci_low": low,
                    "ci_high": high,
                })
    summary = pd.DataFrame(summaries)

    width, height = 1800, 900
    out = svg_start(
        width, height,
        "Journal by article-type interaction in structure coverage",
        "Three panels show paper-level CP-A coverage, CP-E coverage, and A-to-E gain for EJMC and JMC across agonist, degrader, and inhibitor papers.",
    )
    text(out, 85, 60, "Journal × article-type interaction", size=38, weight=500)
    text(out, 85, 96, "Points are papers; markers are macro means; whiskers are 95% bootstrap confidence intervals", size=21, fill=MUTED)

    journal_colors = {"EJMC": "#0072B2", "JMC": "#D55E00"}
    offsets = {"EJMC": -0.12, "JMC": 0.12}
    left, right, top, bottom, gap = 100, 50, 155, 105, 55
    panel_w = (width - left - right - 2 * gap) / 3
    panel_h = height - top - bottom
    jitter_rng = np.random.default_rng(seed + 77)

    for panel_idx, (metric, label) in enumerate(metrics):
        px = left + panel_idx * (panel_w + gap)
        py = top
        plot_left, plot_right = px + 70, px + panel_w - 22
        plot_top, plot_bottom = py + 55, py + panel_h - 72
        pw, ph = plot_right - plot_left, plot_bottom - plot_top
        text(out, px + 8, py + 24, chr(ord("a") + panel_idx), size=28, weight=500)
        text(out, px + 46, py + 24, label, size=26, weight=500)
        for tick in range(0, 101, 20):
            yy = plot_bottom - tick / 100 * ph
            line(out, plot_left, yy, plot_right, yy, stroke=GRID, width=1.2)
            text(out, plot_left - 12, yy + 7, tick, size=17, anchor="end", fill=MUTED)
        rect(out, plot_left, plot_top, pw, ph, fill="none", stroke=FRAME, stroke_width=1.2)
        x_positions = [plot_left + (i + 0.5) * pw / 3 for i in range(3)]
        for x, article_type in zip(x_positions, TYPES, strict=True):
            text(out, x, plot_bottom + 34, article_type, size=18, anchor="middle", fill=MUTED)

        for journal in ["EJMC", "JMC"]:
            mean_points: list[tuple[float, float]] = []
            for type_idx, article_type in enumerate(TYPES):
                base_x = x_positions[type_idx] + offsets[journal] * pw / 3
                values = data[(data["journal"] == journal) & (data["article_type"] == article_type)][metric].to_numpy(float)
                for value in values:
                    jitter = jitter_rng.uniform(-0.035, 0.035) * pw / 3
                    yy = plot_bottom - float(value) * ph
                    if journal == "EJMC":
                        circle(out, base_x + jitter, yy, 5.5, fill=journal_colors[journal], stroke=WHITE,
                               stroke_width=1.2, opacity=0.42)
                    else:
                        square(out, base_x + jitter, yy, 5.0, fill=journal_colors[journal], stroke=WHITE,
                               stroke_width=1.2, opacity=0.42)
                s = summary[(summary["metric"] == metric) & (summary["journal"] == journal) & (summary["article_type"] == article_type)].iloc[0]
                mean = float(s["mean"])
                low = float(s["ci_low"])
                high = float(s["ci_high"])
                yy = plot_bottom - mean * ph
                y_low = plot_bottom - low * ph
                y_high = plot_bottom - high * ph
                line(out, base_x, y_high, base_x, y_low, stroke=journal_colors[journal], width=2.6)
                line(out, base_x - 8, y_high, base_x + 8, y_high, stroke=journal_colors[journal], width=2.6)
                line(out, base_x - 8, y_low, base_x + 8, y_low, stroke=journal_colors[journal], width=2.6)
                if journal == "EJMC":
                    circle(out, base_x, yy, 8.0, fill=journal_colors[journal], stroke=WHITE, stroke_width=2)
                else:
                    square(out, base_x, yy, 7.2, fill=journal_colors[journal], stroke=WHITE, stroke_width=2)
                mean_points.append((base_x, yy))
            polyline(out, mean_points, stroke=journal_colors[journal], width=3.2)
        text(out, px + 12, plot_top + ph / 2, "Paper-level value (%)", size=18, anchor="middle", rotate=-90, fill=MUTED)

    legend_y = height - 30
    circle(out, 710, legend_y - 6, 7, fill=journal_colors["EJMC"], stroke=WHITE, stroke_width=1.5)
    text(out, 728, legend_y, "EJMC", size=19)
    square(out, 830, legend_y - 6, 6.5, fill=journal_colors["JMC"], stroke=WHITE, stroke_width=1.5)
    text(out, 848, legend_y, "JMC", size=19)
    text(out, 945, legend_y, "Lines are descriptive; journal effects are confounded with paper type and CSV availability", size=18,
         fill=MUTED, italic=True)

    save_svg(out, output)
    return data, summary


def main() -> int:
    args = parse_args()
    input_root = args.input_root.resolve()
    output_root = args.output_root.resolve()
    source_root = output_root / "source_data"
    output_root.mkdir(parents=True, exist_ok=True)
    source_root.mkdir(parents=True, exist_ok=True)

    data = load_data(input_root)
    cp_table = group_checkpoint_table(data["checkpoint"])
    transition_table = group_transition_table(data["transition"])

    plot_trajectory(cp_table, output_root / "Fig2_CP_AE_trajectories_2x3.svg")
    contribution, expansion = plot_module_contribution(
        cp_table, transition_table, output_root / "Fig3_module_contributions.svg"
    )
    composition = plot_cpd_composition(
        transition_table, output_root / "Fig4_CPD_structural_impact.svg"
    )
    paper_points, interaction = plot_interaction(
        data["paper_ae"], output_root / "Fig5_journal_type_interaction.svg",
        args.bootstrap_iterations, args.seed,
    )

    cp_table.to_csv(source_root / "Fig2_CP_AE_trajectories.csv", index=False, encoding="utf-8-sig")
    contribution.to_csv(source_root / "Fig3_module_contributions.csv", index=False, encoding="utf-8-sig")
    expansion.to_csv(source_root / "Fig3_CP_C_entity_expansion.csv", index=False, encoding="utf-8-sig")
    composition.to_csv(source_root / "Fig4_CPD_structural_impact.csv", index=False, encoding="utf-8-sig")
    paper_points.to_csv(source_root / "Fig5_paper_level_points.csv", index=False, encoding="utf-8-sig")
    interaction.to_csv(source_root / "Fig5_interaction_summary.csv", index=False, encoding="utf-8-sig")

    expected = {
        "A": 2029,
        "B": 2038,
        "C": 2038,
        "D": 2236,
        "E": 2287,
    }
    checkpoint_overall = data["checkpoint"][
        (data["checkpoint"]["scenario"] == "primary_complete_case")
        & (data["checkpoint"]["aggregation_level"] == "overall")
    ].set_index("checkpoint")
    observed = checkpoint_overall["entities_with_smiles_sum"].astype(int).to_dict()
    assert all(observed[key] == value for key, value in expected.items()), (observed, expected)
    assert int(expansion["new_linkable_entries_at_C"].sum()) == 371
    assert int(composition["newly_filled"].sum()) == 198
    assert int(composition["stereo_only_changed"].sum()) == 12
    assert int(composition["connectivity_changed"].sum()) == 51
    assert int(composition["structure_loss"].sum()) == 0

    print(
        f"Created 4 SVG figures in {output_root}\n"
        f"Source-data tables: {source_root}\n"
        f"Primary fixed universe: {int(checkpoint_overall.loc['A', 'fixed_universe_size_sum'])}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
