"""Build individually editable manuscript figure panels and colocated source tables.

All outputs are derived from frozen local evaluation artifacts. No API calls are made.
"""
from __future__ import annotations

import csv
import math
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
BENCH = ROOT / "outputs" / "benchmark_release_20260907"
ABL_OLD = ROOT / "outputs" / "activity_ablation_cross_model_full"
ABL_NEW = ROOT / "outputs" / "activity_ablation_extended_models_20260910" / "evaluation_summary"
OUT = ROOT / "outputs" / "manuscript_figures_20260910"

NAVY = "#17365D"
TEAL = "#176B6B"
BLUE = "#3B82B9"
ORANGE = "#D97706"
GREEN = "#198754"
RED = "#B6423A"
PURPLE = "#7C5CFC"
GREY = "#6B7280"
LIGHT = "#E5E7EB"
PALE = "#F3F4F6"
BLACK = "#111827"

MODELS = ["hy3", "qwen3.5-plus", "qwen3.5-flash", "deepseek-v3.2", "glm-5.3-flash", "GPT-5.6-luna"]
DISPLAY = {
    "hy3": "HY3",
    "qwen3.5-plus": "Qwen3.5 Plus",
    "qwen3.5-flash": "Qwen3.5 Flash",
    "deepseek-v3.2": "DeepSeek V3.2*",
    "glm-5.3-flash": "GLM-5.3 Flash",
    "GPT-5.6-luna": "GPT-5.6 Luna",
}
ARMS = ["full", "no_expert", "no_table_boost"]
ARM_LABEL = {"full": "Full", "no_expert": "No expert prompt", "no_table_boost": "No table boost"}
ARM_COLOR = {"full": TEAL, "no_expert": ORANGE, "no_table_boost": BLUE}
GROUPS = ["EJMCAgonist", "EJMCDegrader", "EJMCInhibitor", "JMCAgonist", "JMCDegrader", "JMCInhibitor"]
GROUP_LABEL = {
    "EJMCAgonist": "EJMC\nAgonist", "EJMCDegrader": "EJMC\nDegrader", "EJMCInhibitor": "EJMC\nInhibitor",
    "JMCAgonist": "JMC\nAgonist", "JMCDegrader": "JMC\nDegrader", "JMCInhibitor": "JMC\nInhibitor",
}
TYPE_ORDER = ["AGONIST", "DEGRADER", "INHIBITOR"]

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.labelsize": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.dpi": 300,
})


def panel_dir(number: int, slug: str) -> Path:
    path = OUT / f"Figure{number}_{slug}"
    path.mkdir(parents=True, exist_ok=True)
    return path


def si_dir() -> Path:
    path = OUT / "Supporting_Information"
    path.mkdir(parents=True, exist_ok=True)
    return path


def save_panel(fig: plt.Figure, folder: Path, stem: str, sources: dict[str, pd.DataFrame]) -> None:
    fig.savefig(folder / f"{stem}.png", bbox_inches="tight", dpi=300, facecolor="white")
    fig.savefig(folder / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    fig.savefig(folder / f"{stem}.svg", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    for suffix, frame in sources.items():
        name = f"{stem}_source.csv" if suffix == "source" else f"{stem}_{suffix}.csv"
        frame.to_csv(folder / name, index=False, encoding="utf-8-sig")


def annotate_bars(ax, bars, fmt="{:.1f}", dy=1.0, fontsize=8) -> None:
    for bar in bars:
        value = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2, value + dy, fmt.format(value), ha="center", va="bottom", fontsize=fontsize, color=BLACK)


def load_sources() -> dict[str, pd.DataFrame]:
    return {
        "trajectory": pd.read_csv(BENCH / "figures" / "Fig1_CP_trajectories_source.csv"),
        "module": pd.read_csv(BENCH / "figures" / "Fig2_module_contribution_source.csv"),
        "cpd": pd.read_csv(BENCH / "figures" / "Fig3_CP_D_outcomes_source.csv"),
        "journal_type": pd.read_csv(BENCH / "figures" / "Fig4_journal_type_comparison_source.csv"),
        "harness": pd.read_csv(BENCH / "figures" / "Fig5_structure_harness_source.csv"),
        "core": pd.read_csv(BENCH / "figures" / "Fig6_core_scores_source.csv"),
        "compound": pd.read_csv(BENCH / "activity" / "compound_audit.csv"),
        "split": pd.read_csv(BENCH / "split_manifest.csv"),
        "inventory": pd.read_csv(BENCH / "benchmark_inventory.csv"),
        "metrics6": pd.read_csv(ABL_NEW / "six_model_integration" / "six_model_metrics.csv"),
        "effects6": pd.read_csv(ABL_NEW / "six_model_integration" / "six_model_paired_effects.csv"),
        "audit": pd.read_csv(ABL_NEW / "run_audit.csv"),
    }


def figure1(data: dict[str, pd.DataFrame]) -> list[dict[str, str]]:
    folder = panel_dir(1, "system_benchmark_design")
    records = []

    # 1A system pipeline.
    steps = pd.DataFrame([
        (1, "Document ingestion", "PDF", "layout blocks"),
        (2, "Literature classification", "title + abstract", "journal/type route"),
        (3, "Page-scope selection", "layout + route", "activity/IUPAC pages"),
        (4, "Compound binding", "text/tables", "compound identities"),
        (5, "Activity extraction", "scoped pages", "activity records + evidence"),
        (6, "Record merge", "compounds + activities", "linked records"),
        (7, "Structure resolution", "IUPAC/CSV/database", "canonical structures"),
        (8, "Quality gate", "linked records", "status + warnings"),
        (9, "Structured export", "validated records", "JSON/CSV"),
    ], columns=["order", "module", "input", "output"])
    fig, ax = plt.subplots(figsize=(12.0, 3.2))
    ax.set_xlim(0, 12); ax.set_ylim(0, 3); ax.axis("off")
    x_positions = np.linspace(0.8, 11.2, len(steps))
    colors = [NAVY, NAVY, NAVY, TEAL, TEAL, PURPLE, BLUE, BLUE, GREEN]
    for idx, (x, row, color) in enumerate(zip(x_positions, steps.itertuples(), colors)):
        box = FancyBboxPatch((x-0.55, 1.25), 1.1, 0.78, boxstyle="round,pad=0.03,rounding_size=0.06", facecolor=color, edgecolor="none")
        ax.add_patch(box)
        ax.text(x, 1.64, row.module.replace(" ", "\n", 1), ha="center", va="center", color="white", fontsize=8.2, weight="bold")
        ax.text(x, 0.96, row.output, ha="center", va="top", color=GREY, fontsize=7.5, rotation=18)
        if idx < len(steps)-1:
            ax.annotate("", xy=(x_positions[idx+1]-0.58, 1.64), xytext=(x+0.58, 1.64), arrowprops=dict(arrowstyle="-|>", color=GREY, lw=1.4))
    ax.text(0.25, 2.65, "PDF-to-record workflow with evidence-preserving outputs", fontsize=14, weight="bold", color=BLACK)
    ax.text(0.25, 2.32, "Activity and structure branches are linked before quality gating and export.", fontsize=9.5, color=GREY)
    save_panel(fig, folder, "Figure1A_system_pipeline", {"source": steps})
    records.append({"figure":"Figure 1","panel":"A","file":"Figure1A_system_pipeline","title":"System pipeline"})

    # 1B benchmark composition.
    split = data["split"].groupby(["benchmark_group", "journal", "article_type", "split"]).size().unstack(fill_value=0).reset_index()
    for col in ["development", "test"]:
        if col not in split: split[col] = 0
    split = split.set_index("benchmark_group").loc[GROUPS].reset_index()
    fig, ax = plt.subplots(figsize=(8.8, 4.4))
    x = np.arange(len(split))
    b1 = ax.bar(x, split["test"], color=TEAL, label="Frozen test")
    b2 = ax.bar(x, split["development"], bottom=split["test"], color=ORANGE, label="Development")
    for i, row in split.iterrows():
        ax.text(i, row["test"]/2, str(int(row["test"])), ha="center", va="center", color="white", weight="bold")
        ax.text(i, row["test"]+row["development"]/2, str(int(row["development"])), ha="center", va="center", color="white", weight="bold")
    ax.set_xticks(x, [GROUP_LABEL[g] for g in split["benchmark_group"]])
    ax.set_ylabel("Number of papers")
    ax.set_ylim(0, 11.5); ax.set_yticks(range(0, 11, 2)); ax.grid(axis="y", alpha=.2)
    ax.legend(ncol=2, loc="upper center")
    ax.set_title("Benchmark composition: 60 papers across six balanced strata", weight="bold")
    ax.text(.5, -0.22, "Membership reflects author-reported historical development use documented after score review; the 48-paper set was subsequently frozen.", transform=ax.transAxes, ha="center", fontsize=8.5, color=GREY)
    save_panel(fig, folder, "Figure1B_benchmark_composition", {"source": split})
    records.append({"figure":"Figure 1","panel":"B","file":"Figure1B_benchmark_composition","title":"Benchmark composition"})

    # 1C evaluation levels.
    core = data["core"].copy()
    eval_rows = []
    descriptions = {
        "Structure": "Canonical structure matched to the Gold compound identity",
        "Activity entry": "Individual activity relation/value/unit entry",
        "Activity compound": "All Gold activity entries for a compound recovered without extras",
        "Joint complete": "Structure and complete activity record jointly correct",
    }
    for row in core.itertuples():
        label = str(row.task_label)
        eval_rows.append({"evaluation_level": label, "gold_denominator": int(row.n_gold), "description": descriptions[label]})
    eval_df = pd.DataFrame(eval_rows)
    fig, ax = plt.subplots(figsize=(10.0, 4.2)); ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(0, 4.2)
    box_colors = [NAVY, TEAL, BLUE, PURPLE]
    for i, row in eval_df.iterrows():
        y = 3.35 - i*.86
        ax.add_patch(FancyBboxPatch((.45, y-.28), 2.2, .58, boxstyle="round,pad=.03", facecolor=box_colors[i], edgecolor="none"))
        ax.text(1.55, y, row["evaluation_level"], ha="center", va="center", color="white", weight="bold", fontsize=10)
        ax.text(2.95, y+.08, f"Gold n = {row['gold_denominator']:,}", ha="left", va="center", weight="bold", fontsize=10, color=BLACK)
        ax.text(2.95, y-.16, row["description"], ha="left", va="center", fontsize=9, color=GREY)
        if i < 3: ax.annotate("", xy=(1.55, y-.49), xytext=(1.55, y-.31), arrowprops=dict(arrowstyle="-|>", color=GREY))
    ax.set_title("Four prespecified evaluation levels", loc="left", fontsize=14, weight="bold")
    save_panel(fig, folder, "Figure1C_evaluation_levels", {"source": eval_df})
    records.append({"figure":"Figure 1","panel":"C","file":"Figure1C_evaluation_levels","title":"Evaluation levels"})
    return records


def figure2(data: dict[str, pd.DataFrame]) -> list[dict[str, str]]:
    folder = panel_dir(2, "end_to_end_performance")
    records = []
    core = data["core"].copy()
    # 2A score and CI dot plot.
    metrics = [("precision", "Precision", BLUE), ("recall", "Recall", ORANGE), ("f1", "F1", GREEN)]
    labels = list(core["task_label"])
    fig, ax = plt.subplots(figsize=(9.0, 4.8))
    ybase = np.arange(len(core))[::-1]
    offsets = [.20, 0, -.20]
    src = []
    for (metric, label, color), off in zip(metrics, offsets):
        vals = core[metric].to_numpy()*100
        lo = core[f"{metric}_ci95_low"].to_numpy()*100
        hi = core[f"{metric}_ci95_high"].to_numpy()*100
        ax.errorbar(vals, ybase+off, xerr=[vals-lo, hi-vals], fmt="o", color=color, capsize=3, label=label, ms=6)
        for x, y in zip(vals, ybase+off): ax.text(x+.35, y, f"{x:.1f}", va="center", fontsize=8, color=color)
        for idx, row in core.iterrows():
            src.append({"evaluation_level":row["task_label"],"metric":metric,"estimate":row[metric],"ci95_low":row[f"{metric}_ci95_low"],"ci95_high":row[f"{metric}_ci95_high"],"n_gold":row["n_gold"],"bootstrap_replicates":row["bootstrap_replicates"]})
    ax.set_yticks(ybase, labels)
    ax.set_xlim(75, 102); ax.set_xlabel("Score (%)"); ax.grid(axis="x", alpha=.2)
    ax.legend(ncol=3, loc="lower center", bbox_to_anchor=(.5, 1.01))
    ax.set_title("End-to-end performance on the frozen 48-paper test set", weight="bold", pad=35)
    save_panel(fig, folder, "Figure2A_four_level_performance", {"source": pd.DataFrame(src)})
    records.append({"figure":"Figure 2","panel":"A","file":"Figure2A_four_level_performance","title":"Four-level performance"})

    # 2B compound completeness by article type.
    comp = data["compound"].query("split == 'test' and in_gold == 1").copy()
    count = comp.groupby(["article_type", "status"]).size().unstack(fill_value=0).reindex(TYPE_ORDER)
    for col in ["COMPLETE_CORRECT","MISSING_ONLY","ERROR_ONLY"]:
        if col not in count: count[col] = 0
    count = count[["COMPLETE_CORRECT","MISSING_ONLY","ERROR_ONLY"]]
    pct = count.div(count.sum(axis=1), axis=0)*100
    src = count.reset_index().merge(pct.reset_index(), on="article_type", suffixes=("_n","_pct"))
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    bottom = np.zeros(len(pct)); colors = [TEAL, ORANGE, RED]; names = ["Complete correct","Missing only","Error only"]
    for col, name, color in zip(count.columns, names, colors):
        bars = ax.bar(np.arange(len(pct)), pct[col], bottom=bottom, color=color, label=name)
        for i, (b, val, n) in enumerate(zip(bottom, pct[col], count[col])):
            if val >= 3:
                label = f"{int(n)} ({val:.1f}%)" if val < 5 else f"{int(n)}\n({val:.1f}%)"
                ax.text(i, b+val/2, label, ha="center", va="center", color="white", fontsize=7.5 if val < 5 else 8, weight="bold", clip_on=False)
        bottom += pct[col].to_numpy()
    ax.set_xticks(range(3), [x.title() for x in TYPE_ORDER]); ax.set_ylabel("Gold compounds (%)"); ax.set_ylim(0,104)
    ax.legend(ncol=3, loc="lower center", bbox_to_anchor=(.5,1.01)); ax.set_title("Compound-level activity completeness", weight="bold", pad=30)
    save_panel(fig, folder, "Figure2B_compound_completeness", {"source": src})
    records.append({"figure":"Figure 2","panel":"B","file":"Figure2B_compound_completeness","title":"Compound completeness"})

    # 2C journal/type descriptive comparison.
    jt = data["journal_type"].copy()
    fig, axes = plt.subplots(1, 3, figsize=(11.0, 3.8), sharey=True)
    panel_names = ["Structure (Final)", "Activity entries", "Complete activity compounds"]
    for ax, panel in zip(axes, panel_names):
        sub = jt[jt["panel"] == panel]
        for journal, color, marker in [("EJMC", BLUE, "o"), ("JMC", ORANGE, "s")]:
            rows = []
            for typ in TYPE_ORDER:
                rows.append(sub[sub["scope_key"] == journal + typ.title()].iloc[0])
            vals = np.array([r["f1"] for r in rows])*100
            lo = np.array([r["f1_ci95_low"] for r in rows])*100
            hi = np.array([r["f1_ci95_high"] for r in rows])*100
            ax.errorbar(range(3), vals, yerr=[vals-lo, hi-vals], marker=marker, color=color, capsize=3, label=journal)
            for x, y in enumerate(vals): ax.text(x+( -.08 if journal=="EJMC" else .08), y+1.0, f"{y:.1f}", ha="center", fontsize=7.5, color=color)
        ax.set_xticks(range(3), [t.title() for t in TYPE_ORDER], rotation=15); ax.set_title(panel, weight="bold"); ax.grid(axis="y", alpha=.2)
    axes[0].set_ylabel("Micro-F1 (%)"); axes[0].set_ylim(50,103); axes[-1].legend(loc="lower right")
    fig.suptitle("Descriptive journal × article-type comparison (8 test papers per cell)", weight="bold", y=1.03)
    save_panel(fig, folder, "Figure2C_journal_article_type", {"source": jt})
    records.append({"figure":"Figure 2","panel":"C","file":"Figure2C_journal_article_type","title":"Journal and article type"})
    return records


def figure3(data: dict[str, pd.DataFrame]) -> list[dict[str, str]]:
    folder = panel_dir(3, "structure_resolution")
    records=[]
    traj = data["trajectory"].copy()
    # 3A trajectories.
    fig, axes = plt.subplots(2,3,figsize=(11.2,6.2),sharex=True,sharey=True)
    for ax, group in zip(axes.flat, GROUPS):
        sub=traj[traj.scope_key==group].set_index("stage").loc[list("ABCDE")]
        x=np.arange(5); non=sub.nonempty_coverage.to_numpy()*100; rec=sub.recall.to_numpy()*100
        ax.plot(x,non,"o--",color=GREY,label="Nonempty structure"); ax.plot(x,rec,"o-",color=BLUE,label="Gold-correct structure")
        for xx,val in zip(x,rec): ax.text(xx,val-4.3,f"{val:.1f}",ha="center",fontsize=7,color=BLUE)
        ax.set_title(GROUP_LABEL[group].replace("\n"," "),weight="bold"); ax.set_xticks(x,list("ABCDE")); ax.set_ylim(45,103); ax.grid(axis="y",alpha=.2)
        ax.text(.02,.91,f"Gold n={int(sub.n_gold.iloc[0])}",transform=ax.transAxes,fontsize=8,color=GREY)
    axes[0,0].set_ylabel("Coverage of fixed Gold (%)"); axes[1,0].set_ylabel("Coverage of fixed Gold (%)")
    for ax in axes[1,:]: ax.set_xlabel("Checkpoint")
    handles, labels = axes[0,0].get_legend_handles_labels()
    fig.legend(handles, labels, fontsize=8, ncol=2, loc="upper center", bbox_to_anchor=(.5,.965))
    fig.suptitle("Stage-wise structure recovery",weight="bold",y=1.035); fig.tight_layout(rect=(0,0,1,.93))
    save_panel(fig,folder,"Figure3A_CP_trajectories",{"source":traj})
    records.append({"figure":"Figure 3","panel":"A","file":"Figure3A_CP_trajectories","title":"CP trajectories"})

    # 3B sequential contributions.
    mod=data["module"].copy(); order=["A->B","B->C","C->D","D->E","E->Final"]; mod=mod.set_index("transition").loc[order].reset_index()
    x=np.arange(len(mod)); fill=mod.correct_fill.to_numpy(); repair=mod.corrected_error.to_numpy(); loss=-(mod.introduced_error+mod.correct_to_missing).to_numpy()
    fig,ax=plt.subplots(figsize=(8.7,4.5)); b1=ax.bar(x,fill,color=BLUE,label="Missing → correct"); b2=ax.bar(x,repair,bottom=fill,color=GREEN,label="Wrong → correct"); ax.bar(x,loss,color=RED,label="Correct lost")
    net=mod.net_correct_gain.to_numpy(); ax.scatter(x,net,marker="D",color=BLACK,label="Net correct gain",zorder=4)
    for xx,n,top in zip(x,net,fill+repair): ax.text(xx,top+7,f"net {int(n):+d}",ha="center",weight="bold")
    ax.axhline(0,color=BLACK,lw=.8); ax.set_xticks(x,["A→B\nRepair","B→C\nMerge","C→D\nAuthor CSV","D→E\nBackfill","E→Final\nAudit"])
    ax.set_ylabel("Change in Gold-correct structures"); ax.set_title("Sequential stage contributions (not independent ablations)",weight="bold",pad=34); ax.legend(ncol=4,loc="lower center",bbox_to_anchor=(.5,1.01),fontsize=8); ax.grid(axis="y",alpha=.15)
    save_panel(fig,folder,"Figure3B_sequential_module_contribution",{"source":mod})
    records.append({"figure":"Figure 3","panel":"B","file":"Figure3B_sequential_module_contribution","title":"Sequential module contribution"})

    # 3C CP-D outcomes.
    cpd=data["cpd"].copy(); pivot=cpd.pivot_table(index="dataset",columns="outcome",values="changed_entities",aggfunc="sum",fill_value=0).reindex(GROUPS)
    keep=[c for c in ["correct_fill","corrected_error","introduced_error","wrong_fill","correct_to_missing"] if c in pivot.columns and pivot[c].sum()>0]
    fig,ax=plt.subplots(figsize=(8.5,4.5)); bottom=np.zeros(len(pivot)); palette={"correct_fill":BLUE,"corrected_error":GREEN,"introduced_error":RED,"wrong_fill":ORANGE,"correct_to_missing":PURPLE}; names={"correct_fill":"Missing → correct","corrected_error":"Wrong → correct","introduced_error":"Correct → wrong","wrong_fill":"Missing → wrong","correct_to_missing":"Correct → missing"}
    for col in keep:
        bars=ax.bar(range(len(pivot)),pivot[col],bottom=bottom,color=palette[col],label=names[col])
        for i,(b,n) in enumerate(zip(bottom,pivot[col])):
            if n: ax.text(i,b+n/2,str(int(n)),ha="center",va="center",color="white",weight="bold",fontsize=8)
        bottom += pivot[col].to_numpy()
    for i,n in enumerate(bottom): ax.text(i,n+3,f"n={int(n)}",ha="center",fontsize=8)
    ax.set_xticks(range(6),[GROUP_LABEL[g] for g in GROUPS]); ax.set_ylabel("Gold identities changed at C→D"); ax.set_title("Correctness of author-CSV-induced structural changes",weight="bold"); ax.legend(); ax.grid(axis="y",alpha=.15)
    save_panel(fig,folder,"Figure3C_CPD_outcomes",{"source":pivot.reset_index()})
    records.append({"figure":"Figure 3","panel":"C","file":"Figure3C_CPD_outcomes","title":"CP-D outcomes"})
    return records


def forest_panel(rows: pd.DataFrame, component: str, title: str, stem: str, folder: Path, color: str) -> None:
    sub=rows[(rows.level=="overall")&(rows.component==component)].copy(); sub["order"]=sub.model.map({m:i for i,m in enumerate(MODELS)}); sub=sub.sort_values("order")
    y=np.arange(len(sub))[::-1]; val=sub.delta_f1.to_numpy()*100; lo=sub.delta_f1_ci95_low.to_numpy()*100; hi=sub.delta_f1_ci95_high.to_numpy()*100
    fig,ax=plt.subplots(figsize=(8.1,4.8)); ax.errorbar(val,y,xerr=[val-lo,hi-val],fmt="o",color=color,capsize=4,ms=7)
    ax.axvline(0,color=BLACK,lw=1); ax.grid(axis="x",alpha=.2); ax.set_yticks(y,[DISPLAY[m] for m in sub.model]); ax.set_xlabel("Paired ΔF1 (percentage points), 95% CI")
    ax.set_title(title,weight="bold")
    span=max(hi)-min(lo)
    for x,yy,l,h in zip(val,y,lo,hi): ax.text(h+span*.015,yy,f"{x:+.1f} [{l:+.1f}, {h:+.1f}]",va="center",fontsize=8,color=color)
    xmin=min(lo.min(),-1)-3; xmax=max(hi.max(),1)+max(8,span*.20); ax.set_xlim(xmin,xmax)
    ax.text(.0,-.17,"* Development-associated DeepSeek-family extraction result.",transform=ax.transAxes,fontsize=8,color=GREY)
    save_panel(fig,folder,stem,{"source":sub.drop(columns="order")})


def figure4(data: dict[str,pd.DataFrame]) -> list[dict[str,str]]:
    folder=panel_dir(4,"cross_model_activity_ablation"); records=[]; met=data["metrics6"].copy(); eff=data["effects6"].copy()
    met["model_order"]=met.model.map({m:i for i,m in enumerate(MODELS)}); met["arm_order"]=met.arm.map({a:i for i,a in enumerate(ARMS)}); met=met.sort_values(["model_order","arm_order"])
    # 4A F1 bars.
    fig,ax=plt.subplots(figsize=(10.5,4.8)); x=np.arange(6); width=.24
    for j,arm in enumerate(ARMS):
        sub=met[met.arm==arm].set_index("model").loc[MODELS]; vals=sub.f1.to_numpy()*100; bars=ax.bar(x+(j-1)*width,vals,width,color=ARM_COLOR[arm],label=ARM_LABEL[arm]); annotate_bars(ax,bars,dy=.8,fontsize=7.5)
    ax.set_xticks(x,[DISPLAY[m] for m in MODELS],rotation=12); ax.set_ylim(0,100); ax.set_ylabel("Micro-F1 (%)"); ax.grid(axis="y",alpha=.2); ax.legend(ncol=3,loc="lower center",bbox_to_anchor=(.5,1.01)); ax.set_title("Activity-extraction F1 across six LLM endpoints",weight="bold",pad=30)
    ax.text(.5,-.24,"All configurations used the same frozen 48-paper Gold and DeepSeek-v4-Flash semantic adjudicator. * Development-associated.",transform=ax.transAxes,ha="center",fontsize=8,color=GREY)
    save_panel(fig,folder,"Figure4A_six_model_F1_matrix",{"source":met.drop(columns=["model_order","arm_order"])})
    records.append({"figure":"Figure 4","panel":"A","file":"Figure4A_six_model_F1_matrix","title":"Six-model F1 matrix"})
    forest_panel(eff,"expert_prompt","Expert prompt effect: Full − No expert","Figure4B_expert_prompt_effect",folder,ORANGE)
    records.append({"figure":"Figure 4","panel":"B","file":"Figure4B_expert_prompt_effect","title":"Expert prompt effect"})
    forest_panel(eff,"table_boost","Table boost effect: Full − No table boost","Figure4C_table_boost_effect",folder,BLUE)
    records.append({"figure":"Figure 4","panel":"C","file":"Figure4C_table_boost_effect","title":"Table boost effect"})

    # 4D article-type heatmap.
    sub=eff[eff.level=="article_type"].copy(); fig,axes=plt.subplots(1,2,figsize=(10.2,4.9),sharey=True)
    heat_sources=[]
    for ax,(component,title,cmap) in zip(axes,[("expert_prompt","Expert prompt","YlOrBr"),("table_boost","Table boost","RdBu_r")]):
        pv=sub[sub.component==component].pivot(index="model",columns="name",values="delta_f1").reindex(index=MODELS,columns=TYPE_ORDER)*100
        vmax=max(abs(pv.to_numpy()).max(),1); vmin=0 if component=="expert_prompt" else -vmax
        im=ax.imshow(pv,cmap=cmap,vmin=vmin,vmax=vmax,aspect="auto")
        for i in range(6):
            for j in range(3): ax.text(j,i,f"{pv.iloc[i,j]:+.1f}",ha="center",va="center",fontsize=8,color=BLACK,weight="bold")
        ax.set_xticks(range(3),[t.title() for t in TYPE_ORDER]); ax.set_title(f"{title}: ΔF1 (pp)",weight="bold"); fig.colorbar(im,ax=ax,fraction=.045,pad=.03)
        heat_sources.append(pv.reset_index().assign(component=component))
    axes[0].set_yticks(range(6),[DISPLAY[m] for m in MODELS]); axes[1].tick_params(labelleft=False)
    fig.suptitle("Ablation effects by article type",weight="bold",y=1.02); fig.text(.5,.01,"Positive values favor the full system; each stratum contains 16 papers.",ha="center",fontsize=8,color=GREY)
    save_panel(fig,folder,"Figure4D_article_type_effect_heatmap",{"source":pd.concat(heat_sources,ignore_index=True)})
    records.append({"figure":"Figure 4","panel":"D","file":"Figure4D_article_type_effect_heatmap","title":"Article-type effect heatmap"})
    return records


def collect_six_article_metrics() -> pd.DataFrame:
    rows=[]
    for model in MODELS[:3]:
        for arm in ARMS:
            p=ABL_OLD/"evaluation_final"/f"{model}__{arm}"/"article_metrics.csv"
            d=pd.read_csv(p); d.insert(0,"arm",arm); d.insert(0,"model",model); rows.append(d)
    rows.append(pd.read_csv(ABL_NEW/"article_metrics_combined.csv"))
    return pd.concat(rows,ignore_index=True,sort=False)


def figure5(data: dict[str,pd.DataFrame]) -> list[dict[str,str]]:
    folder=panel_dir(5,"reliability_error_boundaries"); records=[]; harness=data["harness"].copy()
    # 5A tier accuracy.
    y=harness.precision.to_numpy()*100; lo=harness.precision_binomial_ci95_low.to_numpy()*100; hi=harness.precision_binomial_ci95_high.to_numpy()*100; x=np.arange(len(harness))
    fig,ax=plt.subplots(figsize=(7.8,4.5)); colors=[TEAL,TEAL,TEAL,ORANGE]
    for i in range(len(harness)):
        ax.errorbar(i,y[i],yerr=[[y[i]-lo[i]],[hi[i]-y[i]]],fmt="o",color=colors[i],capsize=4,ms=7)
        ax.text(i,y[i]+.22,f"{y[i]:.2f}%\n{int(harness.tp.iloc[i])}/{int(harness.n_pred_scored.iloc[i])}",ha="center",fontsize=8)
    ax.set_xticks(x,["High","Medium","High +\nMedium","Tentative\n(review)"]); ax.set_ylim(94,100.55); ax.set_ylabel("Correct among accepted (%)"); ax.grid(axis="y",alpha=.2); ax.set_title("Structure acceptance-tier accuracy (exact binomial 95% CI)",weight="bold")
    save_panel(fig,folder,"Figure5A_structure_tier_accuracy",{"source":harness})
    records.append({"figure":"Figure 5","panel":"A","file":"Figure5A_structure_tier_accuracy","title":"Tier accuracy"})
    # 5B risk coverage.
    fig,ax=plt.subplots(figsize=(7.6,4.5)); xx=harness.decision_coverage.to_numpy()*100; yy=harness.risk.to_numpy()*100
    ax.scatter(xx,yy,c=colors,s=60,zorder=3)
    risk_label_offsets = {
        "High only": (-103, 18),
        "Medium only": (12, 35),
        "High + Medium": (11, 13),
        "Tentative (review)": (10, 8),
    }
    for i,row in harness.iterrows():
        ax.annotate(f"{row.acceptance_tier}\n({100*row.decision_coverage:.1f}%, {100*row.risk:.2f}%)",(100*row.decision_coverage,100*row.risk),xytext=risk_label_offsets.get(row.acceptance_tier,(6,8)),textcoords="offset points",fontsize=8)
    ax.set_xlim(0,100); ax.set_ylim(-.15,max(3.3,yy.max()*1.18)); ax.set_xlabel("Coverage of Gold-matched candidates (%)"); ax.set_ylabel("Observed error rate (%)"); ax.grid(alpha=.2); ax.set_title("Structure-only risk–coverage by acceptance tier",weight="bold")
    save_panel(fig,folder,"Figure5B_structure_risk_coverage",{"source":harness})
    records.append({"figure":"Figure 5","panel":"B","file":"Figure5B_structure_risk_coverage","title":"Risk coverage"})

    articles=collect_six_article_metrics(); full=articles[articles.arm=="full"].copy()
    # 5C exclusive compound outcomes.
    agg=full.groupby("model")[["gold_compounds","complete_correct","missing_compounds","error_compounds","both_compounds"]].sum().reindex(MODELS)
    agg["missing_only"]=agg.missing_compounds-agg.both_compounds; agg["error_only"]=agg.error_compounds-agg.both_compounds
    cats=["complete_correct","missing_only","error_only","both_compounds"]; names=["Complete correct","Missing only","Error only","Missing + error"]; colors2=[TEAL,ORANGE,RED,PURPLE]
    pct=agg[cats].div(agg.gold_compounds,axis=0)*100
    src=agg.reset_index().merge(pct.reset_index(),on="model",suffixes=("_n","_pct"))
    fig,ax=plt.subplots(figsize=(9.2,4.8)); bottom=np.zeros(6)
    for cat,name,color in zip(cats,names,colors2):
        vals=pct[cat].to_numpy(); ax.bar(range(6),vals,bottom=bottom,color=color,label=name)
        for i,(b,v) in enumerate(zip(bottom,vals)):
            if v>0: ax.text(i,b+v/2,f"{v:.1f}",ha="center",va="center",fontsize=7.5 if v>=4 else 6.2,color="white",weight="bold")
        bottom+=vals
    ax.set_xticks(range(6),[DISPLAY[m] for m in MODELS],rotation=12); ax.set_ylim(0,100); ax.set_ylabel("Gold compounds (%)"); ax.legend(ncol=4,loc="lower center",bbox_to_anchor=(.5,1.01)); ax.set_title("Exclusive compound-level outcomes for full configurations",weight="bold",pad=30)
    ax.text(.5,-.23,"* Development-associated DeepSeek-family extraction result.",transform=ax.transAxes,ha="center",fontsize=8,color=GREY)
    save_panel(fig,folder,"Figure5C_activity_compound_error_profile",{"source":src})
    records.append({"figure":"Figure 5","panel":"C","file":"Figure5C_activity_compound_error_profile","title":"Activity compound errors"})

    # 5D article-level F1 distributions.
    source=full[["model","article_uid","journal","article_type","f1","gold_rows","tp","fp","fn"]].copy()
    arrays=[source[source.model==m].f1.dropna().to_numpy()*100 for m in MODELS]
    fig,ax=plt.subplots(figsize=(9.2,4.8)); parts=ax.violinplot(arrays,positions=np.arange(6),showmedians=True,showextrema=False,widths=.75)
    for body in parts["bodies"]: body.set_facecolor(BLUE); body.set_edgecolor(NAVY); body.set_alpha(.35)
    parts["cmedians"].set_color(TEAL); parts["cmedians"].set_linewidth(2)
    rng=np.random.default_rng(20260910)
    for i,vals in enumerate(arrays):
        jitter=rng.normal(0,.045,len(vals)); ax.scatter(np.full(len(vals),i)+jitter,vals,s=9,color=NAVY,alpha=.35); ax.text(i,102,f"median {np.median(vals):.1f}",ha="center",fontsize=7.5)
    ax.set_xticks(range(6),[DISPLAY[m] for m in MODELS],rotation=12); ax.set_ylabel("Article-level F1 (%)"); ax.set_ylim(-3,106); ax.grid(axis="y",alpha=.2); ax.set_title("Between-article variability for full configurations",weight="bold")
    save_panel(fig,folder,"Figure5D_article_level_F1_distribution",{"source":source})
    records.append({"figure":"Figure 5","panel":"D","file":"Figure5D_article_level_F1_distribution","title":"Article-level variability"})
    return records


def figure6(data: dict[str,pd.DataFrame]) -> list[dict[str,str]]:
    folder=panel_dir(6,"resource_efficiency"); records=[]; audit=data["audit"].copy(); audit["model_order"]=audit.model.map({m:i for i,m in enumerate(MODELS[3:])}); audit["arm_order"]=audit.arm.map({a:i for i,a in enumerate(ARMS)}); audit=audit.sort_values(["model_order","arm_order"])
    new_models=MODELS[3:]; x=np.arange(3); width=.24
    # 6A latency median and p90.
    fig,axes=plt.subplots(1,2,figsize=(10.0,4.2),sharex=True)
    for ax,col,title in [(axes[0],"elapsed_median_seconds","Median"),(axes[1],"elapsed_p90_seconds","P90")]:
        for j,arm in enumerate(ARMS):
            sub=audit[audit.arm==arm].set_index("model").loc[new_models]; vals=sub[col].to_numpy(); bars=ax.bar(x+(j-1)*width,vals,width,color=ARM_COLOR[arm],label=ARM_LABEL[arm]); annotate_bars(ax,bars,fmt="{:.1f}",dy=max(vals)*.025,fontsize=7)
        ax.set_xticks(x,[DISPLAY[m].replace("*","") for m in new_models],rotation=10); ax.set_ylabel("Seconds per article"); ax.set_title(f"{title} latency",weight="bold"); ax.grid(axis="y",alpha=.2)
    axes[0].legend(ncol=3,loc="lower center",bbox_to_anchor=(1.1,1.02)); fig.suptitle("Observed extraction latency for the three added endpoints",weight="bold",y=1.08)
    save_panel(fig,folder,"Figure6A_extraction_latency",{"source":audit.drop(columns=["model_order","arm_order"])})
    records.append({"figure":"Figure 6","panel":"A","file":"Figure6A_extraction_latency","title":"Extraction latency"})
    # 6B tokens per article.
    audit["tokens_per_article"]=audit.total_tokens/audit.articles
    fig,ax=plt.subplots(figsize=(8.3,4.6))
    for j,arm in enumerate(ARMS):
        sub=audit[audit.arm==arm].set_index("model").loc[new_models]; vals=sub.tokens_per_article.to_numpy()/1000; bars=ax.bar(x+(j-1)*width,vals,width,color=ARM_COLOR[arm],label=ARM_LABEL[arm]); annotate_bars(ax,bars,fmt="{:.1f}",dy=1.2,fontsize=7.5)
    ax.set_xticks(x,[DISPLAY[m].replace("*","") for m in new_models],rotation=8); ax.set_ylabel("Recorded tokens per article (thousands)"); ax.grid(axis="y",alpha=.2); ax.legend(ncol=3,loc="lower center",bbox_to_anchor=(.5,1.01)); ax.set_title("Extraction token use",weight="bold",pad=30)
    save_panel(fig,folder,"Figure6B_tokens_per_article",{"source":audit.drop(columns=["model_order","arm_order"])})
    records.append({"figure":"Figure 6","panel":"B","file":"Figure6B_tokens_per_article","title":"Token use"})
    # 6C records per million tokens.
    audit["records_per_million_tokens"]=audit.activity_records/audit.total_tokens*1_000_000
    fig,ax=plt.subplots(figsize=(8.3,4.6))
    for j,arm in enumerate(ARMS):
        sub=audit[audit.arm==arm].set_index("model").loc[new_models]; vals=sub.records_per_million_tokens.to_numpy(); bars=ax.bar(x+(j-1)*width,vals,width,color=ARM_COLOR[arm],label=ARM_LABEL[arm]); annotate_bars(ax,bars,fmt="{:.0f}",dy=max(vals)*.025,fontsize=7.5)
    ax.set_xticks(x,[DISPLAY[m].replace("*","") for m in new_models],rotation=8); ax.set_ylabel("Extracted records per million recorded tokens"); ax.grid(axis="y",alpha=.2); ax.legend(ncol=3,loc="lower center",bbox_to_anchor=(.5,1.01)); ax.set_title("Raw extraction throughput (not quality-adjusted)",weight="bold",pad=30)
    save_panel(fig,folder,"Figure6C_raw_token_throughput",{"source":audit.drop(columns=["model_order","arm_order"])})
    records.append({"figure":"Figure 6","panel":"C","file":"Figure6C_raw_token_throughput","title":"Raw token throughput"})
    return records


def supporting(data: dict[str,pd.DataFrame]) -> list[dict[str,str]]:
    folder=si_dir(); records=[]; met=data["metrics6"].copy()
    # S1 all-metric heatmaps by arm.
    columns=["precision","recall","f1","compound_complete_correct_rate"]
    fig,axes=plt.subplots(1,3,figsize=(12.2,5.2),sharey=True)
    src=[]
    for ax,arm in zip(axes,ARMS):
        sub=met[met.arm==arm].set_index("model").reindex(MODELS)[columns]*100
        im=ax.imshow(sub,vmin=0,vmax=100,cmap="YlGnBu",aspect="auto")
        for i in range(6):
            for j in range(4): ax.text(j,i,f"{sub.iloc[i,j]:.1f}",ha="center",va="center",fontsize=7.5,color=BLACK,weight="bold")
        ax.set_xticks(range(4),["Precision","Recall","F1","Compound\ncomplete"],rotation=35,ha="right"); ax.set_title(ARM_LABEL[arm],weight="bold"); src.append(sub.reset_index().assign(arm=arm))
    axes[0].set_yticks(range(6),[DISPLAY[m] for m in MODELS]); axes[1].tick_params(labelleft=False); axes[2].tick_params(labelleft=False); fig.colorbar(im,ax=axes.ravel().tolist(),fraction=.02,pad=.02,label="Score (%)"); fig.suptitle("Six-model full metric matrix",weight="bold")
    save_panel(fig,folder,"FigureS1_six_model_all_metrics",{"source":pd.concat(src,ignore_index=True)})
    records.append({"figure":"Figure S1","panel":"","file":"FigureS1_six_model_all_metrics","title":"Six-model all metrics"})

    # S2 development-associated DeepSeek V4 historical sensitivity.
    ds=pd.read_csv(ROOT/"outputs"/"activity_ablation_article_package_20260909"/"tables"/"TableS4_deepseek_historical_ablation.csv"); ds=ds[ds.scope=="ALL"].copy(); map_arm={"control_expert_table_boost":"Full","ablation_no_expert_table_boost":"No expert prompt","ablation_expert_no_table_boost":"No table boost"}; ds["configuration"]=ds.variant.map(map_arm)
    fig,axes=plt.subplots(1,2,figsize=(9.2,4.1)); colors=[TEAL,ORANGE,BLUE]
    vals=ds.f1.to_numpy()*100; bars=axes[0].bar(range(3),vals,color=colors); annotate_bars(axes[0],bars,dy=1); axes[0].set_xticks(range(3),ds.configuration,rotation=15); axes[0].set_ylim(0,100); axes[0].set_ylabel("Micro-F1 (%)"); axes[0].set_title("Historical DeepSeek V4 Flash",weight="bold")
    deltas=-ds.delta_f1_pp_vs_control.to_numpy()[1:]; bars=axes[1].bar(range(2),deltas,color=[ORANGE,BLUE]); annotate_bars(axes[1],bars,fmt="{:.1f}",dy=1); axes[1].set_xticks(range(2),["Expert prompt\ncontribution","Table boost\ncontribution"]); axes[1].set_ylabel("Full − ablation ΔF1 (pp)"); axes[1].set_title("Development-associated sensitivity",weight="bold")
    fig.suptitle("DeepSeek V4 Flash extraction result reported separately",weight="bold",y=1.04); fig.text(.5,-.03,"DeepSeek assisted benchmark construction; this result is not an independent generalization estimate.",ha="center",fontsize=8,color=GREY)
    save_panel(fig,folder,"FigureS2_DeepSeekV4_development_associated",{"source":ds})
    records.append({"figure":"Figure S2","panel":"","file":"FigureS2_DeepSeekV4_development_associated","title":"DeepSeek V4 sensitivity"})
    return records


def main() -> int:
    OUT.mkdir(parents=True,exist_ok=True)
    data=load_sources(); manifest=[]
    for builder in [figure1,figure2,figure3,figure4,figure5,figure6,supporting]: manifest.extend(builder(data))
    manifest_df=pd.DataFrame(manifest)
    manifest_df["formats"]="PNG; PDF; SVG; source CSV"
    manifest_df.to_csv(OUT/"PANEL_ASSEMBLY_MAP.csv",index=False,encoding="utf-8-sig")
    print({"panels":len(manifest_df),"output":str(OUT),"files":sum(1 for p in OUT.rglob('*') if p.is_file())})
    return 0


if __name__=="__main__":
    raise SystemExit(main())
