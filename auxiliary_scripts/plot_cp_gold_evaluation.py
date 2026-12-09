from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from plot_cp_no_gold_figures import (
    BLACK,
    FRAME,
    GRID,
    MUTED,
    WHITE,
    circle,
    fmt_pct,
    line,
    polyline,
    rect,
    save_svg,
    svg_start,
    text,
)


STAGES = ["A", "B", "C", "D", "E"]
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
POLICY_LABELS = {
    "P1_strict_end_to_end": "P1 Strict end-to-end",
    "P2_exclude_A_B1": "P2 Exclude A and B1",
    "P3_exclude_A": "P3 Exclude A only",
}
POLICY_COLORS = {
    "P1_strict_end_to_end": "#0072B2",
    "P2_exclude_A_B1": "#009E73",
    "P3_exclude_A": "#E69F00",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot CP SMILES Gold evaluation figures")
    parser.add_argument("--input-root", type=Path, default=Path("outputs/cp_gold/evaluation"))
    parser.add_argument(
        "--output-root", type=Path, default=Path("outputs/cp_gold/evaluation/figures")
    )
    return parser.parse_args()


def draw_axes(
    out: list[str], x: float, y: float, w: float, h: float,
    ymin: float, ymax: float, ticks: list[float], ylabel: str = "",
) -> None:
    for tick in ticks:
        yy = y + h - (tick - ymin) / (ymax - ymin) * h
        line(out, x, yy, x + w, yy, stroke=GRID, width=1.2)
        text(out, x - 12, yy + 6, f"{tick * 100:.0f}", size=17, anchor="end", fill=MUTED)
    rect(out, x, y, w, h, fill="none", stroke=FRAME, stroke_width=1.2)
    if ylabel:
        text(out, x - 78, y + h / 2, ylabel, size=18, anchor="middle", rotate=-90, fill=MUTED)


def plot_policy_accuracy(summary: pd.DataFrame, output: Path, source: Path) -> None:
    data = summary[
        (summary["scope_level"] == "overall")
        & (summary["equivalence"].isin(["stereo_sensitive", "connectivity_only"]))
    ].copy()
    data.to_csv(source, index=False, encoding="utf-8-sig")
    width, height = 1800, 720
    out = svg_start(width, height, "Gold accuracy trajectories", "Three policy panels showing stereo-sensitive and connectivity-only accuracy across CP-A through CP-E.")
    text(out, 85, 58, "Gold-referenced accuracy across CP-A–E", size=38, weight=500)
    text(out, 85, 94, "ID-aligned micro accuracy; error bars are paper-cluster bootstrap 95% CIs", size=21, fill=MUTED)
    left, top, gap, panel_w, panel_h = 110, 155, 50, 500, 430
    for idx, policy in enumerate(POLICY_LABELS):
        px = left + idx * (panel_w + gap)
        x0, y0, w, h = px + 60, top + 55, panel_w - 85, panel_h - 100
        draw_axes(out, x0, y0, w, h, 0.75, 1.0, [0.75, 0.80, 0.85, 0.90, 0.95, 1.0], "Accuracy (%)" if idx == 0 else "")
        text(out, px, top + 27, POLICY_LABELS[policy], size=24, weight=500)
        for mode, color, dash, label in (
            ("stereo_sensitive", "#0072B2", "", "Stereo-sensitive"),
            ("connectivity_only", "#D55E00", "8,6", "Connectivity-only"),
        ):
            sub = data[(data["policy"] == policy) & (data["equivalence"] == mode)].set_index("stage").loc[STAGES]
            pts = []
            for i, stage in enumerate(STAGES):
                xx = x0 + i * w / 4
                val = float(sub.loc[stage, "accuracy"])
                yy = y0 + h - (val - 0.75) / 0.25 * h
                pts.append((xx, yy))
                text(out, xx, y0 + h + 29, f"CP-{stage}", size=16, anchor="middle", fill=MUTED)
                circle(out, xx, yy, 6.5, fill=color, stroke=WHITE, stroke_width=2)
            polyline(out, pts, stroke=color, width=4)
            text(out, x0 + w - 2, y0 + (20 if mode == "stereo_sensitive" else 46), label, size=16, anchor="end", fill=color)
        final = data[(data["policy"] == policy) & (data["equivalence"] == "stereo_sensitive") & (data["stage"] == "E")].iloc[0]
        text(out, px + panel_w / 2, top + panel_h + 24, f"CP-E ACC {100*float(final['accuracy']):.2f}%", size=20, weight=500, anchor="middle")
    text(out, width / 2, height - 34, "ACC = unique correct structures / eligible Gold entities", size=18, anchor="middle", fill=MUTED)
    save_svg(out, output)


def plot_coverage_yield(summary: pd.DataFrame, output: Path, source: Path) -> None:
    data = summary[
        (summary["scope_level"] == "overall")
        & (summary["policy"] == "P1_strict_end_to_end")
        & (summary["equivalence"] == "stereo_sensitive")
    ].copy().set_index("stage").loc[STAGES].reset_index()
    data.to_csv(source, index=False, encoding="utf-8-sig")
    width, height = 1500, 760
    out = svg_start(width, height, "Coverage versus correct structure yield", "Strict-policy coverage and Gold-correct structure yield across CP-A through CP-E.")
    text(out, 85, 60, "Coverage versus Gold-correct structure yield", size=38, weight=500)
    text(out, 85, 96, "The gap quantifies produced but non-unique-correct structures", size=21, fill=MUTED)
    x0, y0, w, h = 170, 175, 1170, 430
    draw_axes(out, x0, y0, w, h, 0.75, 1.0, [0.75, 0.80, 0.85, 0.90, 0.95, 1.0], "Percent of strict Gold")
    series = [("coverage", "#56B4E9", "Structure coverage"), ("accuracy", "#0072B2", "Correct-structure yield / ACC")]
    for col, color, label in series:
        pts = []
        for i, row in data.iterrows():
            xx = x0 + i * w / 4
            val = float(row[col])
            yy = y0 + h - (val - 0.75) / 0.25 * h
            pts.append((xx, yy))
            circle(out, xx, yy, 8, fill=color, stroke=WHITE, stroke_width=2)
            text(out, xx, yy - 15 if col == "coverage" else yy + 31, f"{100*val:.2f}%", size=17, anchor="middle", fill=color, weight=500)
            if col == "coverage":
                text(out, xx, y0 + h + 34, f"CP-{row['stage']}", size=18, anchor="middle", fill=MUTED)
        polyline(out, pts, stroke=color, width=5)
    rect(out, 470, 650, 18, 18, fill="#56B4E9"); text(out, 500, 666, "Coverage", size=19)
    rect(out, 725, 650, 18, 18, fill="#0072B2"); text(out, 755, 666, "Gold-correct yield", size=19)
    save_svg(out, output)


def plot_cpd_outcomes(detail: pd.DataFrame, output: Path, source: Path) -> None:
    rows = []
    for group in GROUPS:
        subset = detail[detail["dataset"] == group]
        matched = subset[subset["gold_mapping_status"] == "matched_unique"]
        counts = matched["outcome_stereo_sensitive"].value_counts().to_dict()
        rows.append({
            "scope_key": group,
            "affected_native_total": len(subset),
            "gold_adjudicable": len(matched),
            "correct_fill": counts.get("correct_fill", 0),
            "corrected_error": counts.get("corrected_error", 0),
            "wrong_fill": counts.get("wrong_fill", 0),
            "introduced_error": counts.get("introduced_error", 0),
            "changed_still_wrong": counts.get("changed_still_wrong", 0),
            "unmatched": int((subset["gold_mapping_status"] != "matched_unique").sum()),
        })
    data = pd.DataFrame(rows)
    data.to_csv(source, index=False, encoding="utf-8-sig")
    categories = ["correct_fill", "corrected_error", "wrong_fill", "introduced_error", "changed_still_wrong", "unmatched"]
    colors = {"correct_fill": "#0072B2", "corrected_error": "#009E73", "wrong_fill": "#E69F00", "introduced_error": "#D55E00", "changed_still_wrong": "#CC79A7", "unmatched": "#AAB0B6"}
    labels = {"correct_fill": "Correct fill", "corrected_error": "Error corrected", "wrong_fill": "Wrong fill", "introduced_error": "Introduced error", "changed_still_wrong": "Changed, still wrong", "unmatched": "No Gold mapping"}
    width, height = 1650, 870
    out = svg_start(width, height, "CP-D Gold adjudication", "Stacked bars showing outcomes for every CP-D affected structure by dataset.")
    text(out, 80, 60, "What did the CP-D author-CSV module actually do?", size=38, weight=500)
    text(out, 80, 96, "All 261 native changes retained; stereo-sensitive Gold adjudication", size=21, fill=MUTED)
    x0, y0, w, h = 280, 180, 1200, 500
    max_n = max(data["affected_native_total"].astype(int).max(), 1)
    for tick in range(0, max_n + 1, 20):
        xx = x0 + tick / max_n * w
        line(out, xx, y0, xx, y0 + h, stroke=GRID, width=1.2)
        text(out, xx, y0 + h + 30, tick, size=17, anchor="middle", fill=MUTED)
    bar_h = 56
    for i, group in enumerate(GROUPS):
        row = data[data["scope_key"] == group].iloc[0]
        yy = y0 + i * 78
        text(out, x0 - 18, yy + 37, GROUP_LABELS[group], size=20, anchor="end")
        cursor = x0
        for cat in categories:
            count = int(row[cat])
            ww = count / max_n * w
            if count:
                rect(out, cursor, yy, ww, bar_h, fill=colors[cat])
                if ww > 35:
                    text(out, cursor + ww / 2, yy + 37, count, size=18, anchor="middle", fill=WHITE if cat != "unmatched" else BLACK, weight=500)
            cursor += ww
        text(out, x0 + w + 16, yy + 37, f"n={int(row['affected_native_total'])}", size=18, fill=MUTED)
    lx, ly = 250, 755
    for i, cat in enumerate(categories):
        xx = lx + (i % 3) * 430
        yy = ly + (i // 3) * 42
        rect(out, xx, yy, 18, 18, fill=colors[cat]); text(out, xx + 29, yy + 16, labels[cat], size=18)
    save_svg(out, output)


def plot_cpd_transition(detail: pd.DataFrame, output: Path, source: Path) -> None:
    data = detail[(detail["gold_mapping_status"] == "matched_unique") & (detail["eligible_P1_strict_end_to_end"].astype(str).str.lower() == "true")].copy()
    table = pd.crosstab(data["cp_c_state_stereo_sensitive"], data["cp_d_state_stereo_sensitive"]).reset_index()
    table.to_csv(source, index=False, encoding="utf-8-sig")
    row_order = ["missing_prediction", "stereo_only_error", "wrong_connectivity", "correct_with_conflict", "correct_unique"]
    col_order = ["correct_unique", "wrong_connectivity", "stereo_only_error", "correct_with_conflict", "missing_prediction"]
    active_rows = [r for r in row_order if r in set(data["cp_c_state_stereo_sensitive"])]
    active_cols = [c for c in col_order if c in set(data["cp_d_state_stereo_sensitive"])]
    matrix = pd.crosstab(data["cp_c_state_stereo_sensitive"], data["cp_d_state_stereo_sensitive"]).reindex(index=active_rows, columns=active_cols, fill_value=0)
    width, height = 1350, 760
    out = svg_start(width, height, "CP-D state transition matrix", "Heatmap of Gold-relative states before and after CP-D for Gold-adjudicable affected entities.")
    text(out, 75, 58, "CP-D Gold-relative state transitions", size=38, weight=500)
    text(out, 75, 94, "Only structures changed or filled by CP-D; n=258 Gold-adjudicable", size=21, fill=MUTED)
    x0, y0, cell_w, cell_h = 430, 190, 270, 105
    max_val = max(matrix.to_numpy().max(), 1)
    label_map = {"missing_prediction": "Missing", "stereo_only_error": "Stereo error", "wrong_connectivity": "Wrong connectivity", "correct_with_conflict": "Correct + conflict", "correct_unique": "Unique correct"}
    text(out, x0 + len(active_cols)*cell_w/2, y0 - 70, "CP-D state", size=23, anchor="middle", weight=500)
    text(out, 100, y0 + len(active_rows)*cell_h/2, "CP-C state", size=23, anchor="middle", rotate=-90, weight=500)
    for j, col in enumerate(active_cols):
        text(out, x0 + j*cell_w + cell_w/2, y0 - 24, label_map[col], size=19, anchor="middle")
    for i, row in enumerate(active_rows):
        text(out, x0 - 20, y0 + i*cell_h + cell_h/2 + 7, label_map[row], size=19, anchor="end")
        for j, col in enumerate(active_cols):
            val = int(matrix.loc[row, col])
            intensity = val / max_val
            shade = int(245 - 145*intensity)
            color = f"rgb({shade},{min(250,shade+32)},{min(255,shade+58)})"
            rect(out, x0+j*cell_w, y0+i*cell_h, cell_w-4, cell_h-4, fill=color, stroke=WHITE, stroke_width=2)
            text(out, x0+j*cell_w+cell_w/2, y0+i*cell_h+cell_h/2+9, val, size=28, anchor="middle", weight=600)
    save_svg(out, output)


def plot_reason_recovery(reason: pd.DataFrame, output: Path, source: Path) -> None:
    data = reason[(reason["equivalence"] == "stereo_sensitive") & (reason["reason_group"].isin(["A", "B", "B1", "C", "D"]))].copy()
    data.to_csv(source, index=False, encoding="utf-8-sig")
    colors = {"A": "#0072B2", "B": "#56B4E9", "B1": "#E69F00", "C": "#D55E00", "D": "#009E73"}
    width, height = 1500, 820
    out = svg_start(width, height, "Missing reason recovery", "Accuracy trajectories for manually assigned A, B, B1, C, and D failure reasons.")
    text(out, 75, 60, "Recovery of predefined failure categories", size=38, weight=500)
    text(out, 75, 96, "Stereo-sensitive accuracy at each cumulative checkpoint", size=21, fill=MUTED)
    x0, y0, w, h = 170, 170, 1140, 470
    draw_axes(out, x0, y0, w, h, 0, 1, [0, .2, .4, .6, .8, 1], "Accuracy (%)")
    for reason_group in ["A", "B", "B1", "C", "D"]:
        sub = data[data["reason_group"] == reason_group].set_index("stage").reindex(STAGES)
        pts = []
        for i, stage in enumerate(STAGES):
            xx = x0 + i*w/4
            val = float(sub.loc[stage, "accuracy"])
            yy = y0 + h - val*h
            pts.append((xx, yy)); circle(out, xx, yy, 7, fill=colors[reason_group], stroke=WHITE, stroke_width=2)
            if reason_group == "A": text(out, xx, y0+h+33, f"CP-{stage}", size=18, anchor="middle", fill=MUTED)
        polyline(out, pts, stroke=colors[reason_group], width=4)
    lx, ly = 340, 710
    for i, reason_group in enumerate(["A", "B", "B1", "C", "D"]):
        rect(out, lx+i*180, ly, 18, 18, fill=colors[reason_group]);
        n = int(data[(data["reason_group"] == reason_group) & (data["stage"] == "E")]["n_gold"].iloc[0])
        text(out, lx+28+i*180, ly+16, f"{reason_group} (n={n})", size=18)
    save_svg(out, output)


def plot_group_forest(summary: pd.DataFrame, output: Path, source: Path) -> None:
    data = summary[
        (summary["policy"] == "P1_strict_end_to_end")
        & (summary["stage"] == "E")
        & (summary["scope_level"] == "dataset")
    ].copy()
    data.to_csv(source, index=False, encoding="utf-8-sig")
    width, height = 1500, 830
    out = svg_start(width, height, "Group final accuracy forest plot", "Stage-E stereo-sensitive and connectivity-only accuracy with paper-bootstrap confidence intervals across six benchmark groups.")
    text(out, 75, 58, "Final CP-E structure accuracy by benchmark group", size=38, weight=500)
    text(out, 75, 94, "ID-aligned strict Policy 1; paper-cluster bootstrap 95% CI", size=21, fill=MUTED)
    x0, y0, w = 360, 180, 1000
    xmin, xmax = 0.75, 1.0
    for tick in [0.75, .80, .85, .90, .95, 1.0]:
        xx = x0 + (tick-xmin)/(xmax-xmin)*w
        line(out, xx, y0-20, xx, y0+6*88, stroke=GRID, width=1.2)
        text(out, xx, y0+6*88+35, f"{100*tick:.0f}", size=17, anchor="middle", fill=MUTED)
    for i, group in enumerate(GROUPS):
        yy = y0+i*88+25
        text(out, x0-24, yy+7, GROUP_LABELS[group], size=20, anchor="end")
        for mode, color, offset in [("stereo_sensitive", "#0072B2", -11), ("connectivity_only", "#D55E00", 11)]:
            row = data[(data["scope_key"] == group) & (data["equivalence"] == mode)].iloc[0]
            val, lo, hi = map(float, [row["accuracy"], row["accuracy_ci_low"], row["accuracy_ci_high"]])
            xx, xl, xh = [x0+(v-xmin)/(xmax-xmin)*w for v in (val, lo, hi)]
            line(out, xl, yy+offset, xh, yy+offset, stroke=color, width=4)
            line(out, xl, yy+offset-6, xl, yy+offset+6, stroke=color, width=2)
            line(out, xh, yy+offset-6, xh, yy+offset+6, stroke=color, width=2)
            circle(out, xx, yy+offset, 7, fill=color, stroke=WHITE, stroke_width=2)
        text(out, x0+w+18, yy+7, f"n={int(data[data['scope_key']==group]['n_gold'].iloc[0])}", size=17, fill=MUTED)
    rect(out, 540, 745, 18, 18, fill="#0072B2"); text(out, 570, 761, "Stereo-sensitive", size=18)
    rect(out, 820, 745, 18, 18, fill="#D55E00"); text(out, 850, 761, "Connectivity-only", size=18)
    save_svg(out, output)


def plot_module_waterfall(module: pd.DataFrame, output: Path, source: Path) -> None:
    data = module[
        (module["policy"] == "P1_strict_end_to_end")
        & (module["equivalence"] == "stereo_sensitive")
        & (module["scope_level"] == "overall")
    ].copy()
    data.to_csv(source, index=False, encoding="utf-8-sig")
    width, height = 1450, 800
    out = svg_start(width, height, "Module net correct gains", "Waterfall plot of Gold-correct structure gains across CP transitions.")
    text(out, 75, 60, "Net contribution of each module to Gold-correct structures", size=38, weight=500)
    text(out, 75, 96, "Strict Policy 1; stereo-sensitive unique correctness", size=21, fill=MUTED)
    labels = {"A->B": "IUPAC repair\nA→B", "B->C": "Entity merge\nB→C", "C->D": "Author CSV\nC→D", "D->E": "Backfill\nD→E"}
    x_positions = [270, 560, 850, 1140]
    baseline = 620
    scale = 1.65
    cumulative = int(data[data["transition"] == "A->B"]["correct_before"].iloc[0])
    text(out, 105, baseline - cumulative*0.17, f"CP-A correct = {cumulative}", size=20, fill=MUTED)
    for i, transition in enumerate(["A->B", "B->C", "C->D", "D->E"]):
        row = data[data["transition"] == transition].iloc[0]
        gain = int(row["net_correct_gain"])
        height_bar = max(abs(gain)*scale, 4)
        color = "#009E73" if gain >= 0 else "#D55E00"
        rect(out, x_positions[i]-65, baseline-height_bar, 130, height_bar, fill=color)
        text(out, x_positions[i], baseline-height_bar-15, f"{gain:+d}", size=25, anchor="middle", weight=600, fill=color)
        parts = labels[transition].split("\n")
        text(out, x_positions[i], baseline+38, parts[0], size=20, anchor="middle")
        text(out, x_positions[i], baseline+65, parts[1], size=18, anchor="middle", fill=MUTED)
        detail = f"fill {int(row['correct_fill'])} / correction {int(row['corrected_error'])}"
        if height_bar > 45:
            text(out, x_positions[i], baseline-height_bar/2+7, detail, size=14, anchor="middle", fill=WHITE)
        else:
            text(out, x_positions[i], baseline-height_bar-43, detail, size=13, anchor="middle", fill=MUTED)
    line(out, 150, baseline, 1300, baseline, stroke=FRAME, width=2)
    final_correct = int(data[data["transition"] == "D->E"]["correct_after"].iloc[0])
    text(out, 725, 745, f"CP-E unique correct structures = {final_correct}", size=24, anchor="middle", weight=500)
    save_svg(out, output)


def plot_risk_coverage(risk: pd.DataFrame, output: Path, source: Path) -> None:
    data = risk[
        (risk["policy"] == "P1_strict_end_to_end")
        & (risk["equivalence"] == "stereo_sensitive")
    ].sort_values("tier_index").copy()
    data.to_csv(source, index=False, encoding="utf-8-sig")
    width, height = 1400, 820
    out = svg_start(width, height, "Risk coverage curve", "Selective structure-set risk versus Gold recall across verification-status acceptance tiers.")
    text(out, 75, 60, "Automatic-entry risk–coverage trade-off", size=38, weight=500)
    text(out, 75, 96, "Strict Policy 1; paper-level unique structure sets; lower risk is better", size=21, fill=MUTED)
    x0, y0, w, h = 170, 175, 1080, 470
    xmin, xmax, ymin, ymax = 0, 1, 0, max(float(data["risk"].max())*1.30, 0.0025)
    for tick in [0, .2, .4, .6, .8, 1.0]:
        xx=x0+tick*w; line(out,xx,y0,xx,y0+h,stroke=GRID,width=1.2); text(out,xx,y0+h+32,f"{100*tick:.0f}",size=17,anchor="middle",fill=MUTED)
    for tick in np.linspace(0,ymax,6):
        yy=y0+h-tick/ymax*h; line(out,x0,yy,x0+w,yy,stroke=GRID,width=1.2); text(out,x0-12,yy+6,f"{100*tick:.2f}",size=17,anchor="end",fill=MUTED)
    rect(out,x0,y0,w,h,fill="none",stroke=FRAME,stroke_width=1.2)
    pts=[]
    point_rows = list(data.iterrows())
    for idx, (_, row) in enumerate(point_rows):
        xx=x0+float(row["recall"])*w; yy=y0+h-float(row["risk"])/ymax*h; pts.append((xx,yy)); circle(out,xx,yy,9,fill="#0072B2",stroke=WHITE,stroke_width=2)
        label = row["acceptance_tier"]
        # The final two tiers can be numerically identical when there are no Pending
        # structures. Offset and explicitly mark the coincident point.
        duplicate_previous = idx > 0 and abs(xx-pts[idx-1][0]) < 1 and abs(yy-pts[idx-1][1]) < 1
        if duplicate_previous:
            pass
        elif idx == len(point_rows)-2:
            text(out,xx-8,yy-15,label,size=16,anchor="end",fill=BLACK)
        else:
            text(out,xx+12,yy-12,label,size=16,fill=BLACK)
    polyline(out,pts,stroke="#0072B2",width=4)
    if len(pts) >= 2 and abs(pts[-1][0]-pts[-2][0]) < 1 and abs(pts[-1][1]-pts[-2][1]) < 1:
        text(out,x0+w-4,y0+h+58,"All statuses coincides with High + Medium + Tentative",size=15,anchor="end",fill=MUTED)
    text(out,x0+w/2,735,"Coverage / Gold recall (%)",size=21,anchor="middle",fill=MUTED)
    text(out,70,y0+h/2,"Residual risk (%)",size=21,anchor="middle",rotate=-90,fill=MUTED)
    save_svg(out,output)


def main() -> None:
    args = parse_args()
    args.output_root.mkdir(parents=True, exist_ok=True)
    source = args.output_root / "source_data"
    source.mkdir(parents=True, exist_ok=True)
    id_summary = pd.read_csv(args.input_root / "id_aligned_summary_metrics.csv")
    cp_d_summary = pd.read_csv(args.input_root / "cp_d_change_summary.csv")
    cp_d_detail = pd.read_csv(args.input_root / "cp_d_change_adjudication.csv")
    reason = pd.read_csv(args.input_root / "missing_reason_recovery.csv")
    module = pd.read_csv(args.input_root / "module_contribution_summary.csv")
    risk = pd.read_csv(args.input_root / "risk_coverage_summary.csv")

    plot_policy_accuracy(id_summary, args.output_root / "Fig6_policy_accuracy_trajectories.svg", source / "Fig6_policy_accuracy_trajectories.csv")
    plot_coverage_yield(id_summary, args.output_root / "Fig7_coverage_vs_correct_yield.svg", source / "Fig7_coverage_vs_correct_yield.csv")
    plot_cpd_outcomes(cp_d_detail, args.output_root / "Fig8_CPD_outcome_composition.svg", source / "Fig8_CPD_outcome_composition.csv")
    plot_cpd_transition(cp_d_detail, args.output_root / "Fig9_CPD_state_transition.svg", source / "Fig9_CPD_state_transition.csv")
    plot_reason_recovery(reason, args.output_root / "Fig10_failure_reason_recovery.svg", source / "Fig10_failure_reason_recovery.csv")
    plot_group_forest(id_summary, args.output_root / "Fig11_group_final_accuracy_forest.svg", source / "Fig11_group_final_accuracy_forest.csv")
    plot_module_waterfall(module, args.output_root / "Fig12_module_net_correct_gain.svg", source / "Fig12_module_net_correct_gain.csv")
    plot_risk_coverage(risk, args.output_root / "Fig13_risk_coverage.svg", source / "Fig13_risk_coverage.csv")
    print(f"Created 8 SVG figures and source-data tables in {args.output_root.resolve()}")


if __name__ == "__main__":
    main()
