"""Generate publication-ready vector diagrams for MedChem Scout technical documentation.

Default output: docs/figures/, with SVG, PDF and 300-dpi PNG for each figure.
Fig1_system_architecture_{en,cn}: layered system overview.
Fig2_document_pipeline_{en,cn}: document data flow, six checkpoints, concurrency and barriers.
Fig3_structure_resolution_cascade_{en,cn}: resolution cascade with CP-A/CP-B snapshots; CP-C..E are downstream.
Fig4_batch_scheduling_{en,cn}: job creation, concurrency, manifests, resume and interruption.

Requires matplotlib, available in the local RDkit environment:
  conda run -n RDkit python auxiliary_scripts/make_architecture_figures.py"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT_DIR = PROJECT_ROOT / "docs" / "figures"

# Color palette
C_INPUT = "#DCEBFB"
C_SCHED = "#E8E1F8"
C_PARSE = "#D9F0E3"
C_PIPE = "#FDE9D9"
C_TOOL = "#F2F3F5"
C_CP = "#FFF3C4"
C_ACT = "#D6EAF8"
C_STR = "#FADBD8"
C_OUT = "#E4F5D9"
C_WARN = "#FDEBD0"
C_NOTE = "#F7F9FC"
EDGE = "#3C4858"
GREY = "#8A94A6"
GOLD = "#9A7B00"

# Display text
L: dict[str, dict[str, str]] = {
    # Fig 1
    "f1.title": {"cn": "MedChemAgent 系统全景架构", "en": "MedChemAgent System Architecture"},
    "f1.l1": {"cn": "输入层", "en": "Input"},
    "f1.l2": {"cn": "批量调度层（run_batch_from_folder.py）", "en": "Batch scheduling (run_batch_from_folder.py)"},
    "f1.l3": {"cn": "解析阶段", "en": "Parsing"},
    "f1.l4": {"cn": "单篇流水线（run_full_from_parse.py）", "en": "Per-document pipeline (run_full_from_parse.py)"},
    "f1.l5": {"cn": "外部工具 / 客户端（clients/，按需调用）", "en": "External tools / clients (clients/, called on demand)"},
    "f1.pdf": {"cn": "正文 PDF", "en": "Main PDF"},
    "f1.si": {"cn": "SI：PDF 文本流 / Word", "en": "SI: PDF text stream / Word"},
    "f1.csv": {"cn": "样本目录 *.csv\n权威 Compound→SMILES", "en": "Sample *.csv\nauthoritative Compound→SMILES"},
    "f1.scan": {"cn": "扫描样本目录\n_build_jobs_for_sample", "en": "Scan samples\n_build_jobs_for_sample"},
    "f1.jobs": {"cn": "job 队列\nmain + si_01..si_NN", "en": "Job queue\nmain + si_01..si_NN"},
    "f1.pool": {"cn": "ThreadPoolExecutor\n--max-workers", "en": "ThreadPoolExecutor\n--max-workers"},
    "f1.check": {"cn": "完整性检查 / 断点续跑\nbatch_manifest.jsonl", "en": "Completeness check / resume\nbatch_manifest.jsonl"},
    "f1.parsename": {"cn": "MinerU / PaddleOCR-VL\nLayoutParserAgent", "en": "MinerU / PaddleOCR-VL\nLayoutParserAgent"},
    "f1.sitext": {"cn": "SI 文本流（不出 OCR）\nPyMuPDF / OOXML 兜底", "en": "SI text stream (no OCR)\nPyMuPDF / OOXML fallback"},
    "f1.a1": {"cn": "parse 产物\n02_parse_layout_output.json", "en": "parse artifact\n02_parse_layout_output.json"},
    "f1.a2": {"cn": "page_index → page_scope\n置信度闸门 0.3", "en": "page_index → page_scope\ngate 0.3"},
    "f1.a3": {"cn": "classify\n期刊家族 + 文章类型 + 路由", "en": "classify\njournal family + type + route"},
    "f1.a4": {"cn": "IUPAC 提取 + SI 融合\niupac_source = main / si", "en": "IUPAC extraction + SI fusion\niupac_source = main / si"},
    "f1.a5": {"cn": "staged 结构解析\nPubChem → OPSIN → 修复", "en": "staged resolution\nPubChem → OPSIN → repair"},
    "f1.a6": {"cn": "merge + 智能重匹配\nCSV 权威覆盖 + SMILES 回填", "en": "merge + smart rematch\nCSV override + SMILES backfill"},
    "f1.a7": {"cn": "活性提取（并行）\n5 类 Schema · 表格强化", "en": "Activity extraction (parallel)\n5 schemas · table boost"},
    "f1.a8": {"cn": "quality_gate → final_output_from_parse.json", "en": "quality_gate → final_output_from_parse.json"},
    "f1.caption": {"cn": "虚线 = 控制/接口关系；蓝色 = 活性通路；红色 = 结构通路（详见 Fig. 2）",
                   "en": "Dashed = control/interface; blue = activity branch; red = structure branch (see Fig. 2)"},
    "f1.llm": {"cn": "DeepSeek LLM", "en": "DeepSeek LLM"},
    "f1.pubchem": {"cn": "PubChem PUG-REST", "en": "PubChem PUG-REST"},
    "f1.opsin": {"cn": "OPSIN JAR v2.9.0", "en": "OPSIN JAR v2.9.0"},
    "f1.rdkit": {"cn": "RDKit 校验", "en": "RDKit validation"},

    # Fig 2
    "f2.title": {"cn": "单篇流水线数据流与断点续跑检查点",
                 "en": "Per-document pipeline data flow and resumable checkpoints"},
    "f2.parse": {"cn": "parse 产物\n02_parse_layout_output.json", "en": "parse artifact\n02_parse_layout_output.json"},
    "f2.cp1": {"cn": "CP-1  page_index\n（页面摘要）", "en": "CP-1  page_index\n(page summaries)"},
    "f2.cp2": {"cn": "CP-2  page_scope\nIUPAC / 活性页范围 · 闸门 0.3", "en": "CP-2  page_scope\nIUPAC / activity page ranges · gate 0.3"},
    "f2.cp3": {"cn": "CP-3  classify\n期刊家族 + 文章类型 + 路由 · 闸门 0.5 / 0.72",
               "en": "CP-3  classify\njournal family + type + route · gate 0.5 / 0.72"},
    "f2.cp4": {"cn": "CP-4  活性提取\n（后台线程，5 类 Schema · 表格强化）",
               "en": "CP-4  Activity extraction\n(background thread, 5 schemas · table boost)"},
    "f2.cp5": {"cn": "CP-5  主文 IUPAC 提取\n（section 级并发 5）", "en": "CP-5  Main IUPAC extraction\n(section-level concurrency 5)"},
    "f2.si": {"cn": "SI job（并行）\n文本流 → IUPAC 提取\nsi_XX_si_iupac_from_text.json",
              "en": "SI job (parallel)\ntext stream → IUPAC\nsi_XX_si_iupac_from_text.json"},
    "f2.fuse": {"cn": "SI 融合（barrier：OPSIN 前等待）\niupac_source = main / si",
                "en": "SI fusion (barrier: wait before OPSIN)\niupac_source = main / si"},
    "f2.cp6": {"cn": "CP-6  staged 结构解析\n统一 OPSIN（只跑一次）", "en": "CP-6  staged structure resolution\nsingle OPSIN pass"},
    "f2.merge": {"cn": "merge_records（join）\nname / ID 绑定 + 活性挂载", "en": "merge_records (join)\nname ↔ ID binding + activity attachment"},
    "f2.rematch": {"cn": "llm_smart_rematch\n结构 / 活性错配纠正", "en": "llm_smart_rematch\nstructure ↔ activity rematch"},
    "f2.cpd": {"cn": "CP-D  CSV 权威 SMILES 覆盖\n（最高优先级）", "en": "CP-D  CSV authoritative SMILES override\n(highest priority)"},
    "f2.cpe": {"cn": "CP-E  SMILES backfill\n三策略级联（反循环保证）", "en": "CP-E  SMILES backfill\n3-strategy cascade (no loops)"},
    "f2.out": {"cn": "quality_gate（warnings 汇总）→ final_output_from_parse.json",
               "en": "quality_gate (warnings) → final_output_from_parse.json"},
    "f2.parallel": {"cn": "结构通路 ∥ 活性通路", "en": "structure ∥ activity"},
    "f2.side": {"cn": "join", "en": "join"},

    # Fig 3
    "f3.title": {"cn": "结构解析级联（staged structure resolution）与消融快照",
                 "en": "Staged structure resolution cascade and ablation snapshots"},
    "f3.src": {"cn": "IUPAC records\n正文 + SI 融合后", "en": "IUPAC records\nmain + SI fused"},
    "f3.s1": {"cn": "① PubChem PUG-REST\n名称 / IUPAC → SMILES + CID + Formula\n（--skip-pubchem 可整体跳过）",
              "en": "① PubChem PUG-REST\nname / IUPAC → SMILES + CID + Formula\n(--skip-pubchem to bypass)"},
    "f3.s2": {"cn": "② OPSIN 本地批量（JAR）\ninput.txt → output.txt（行对行）",
              "en": "② OPSIN local batch (JAR)\ninput.txt → output.txt (line-by-line)"},
    "f3.s3": {"cn": "③ Chirality 大小写规则修复 + 批量重试",
              "en": "③ Chirality case fix + batch retry"},
    "f3.s4": {"cn": "④ LLM 修复 IUPAC + OPSIN 重试\n（IUPACRepairAgent，不递归）",
              "en": "④ LLM IUPAC repair + OPSIN retry\n(IUPACRepairAgent, non-recursive)"},
    "f3.s5": {"cn": "⑤ 逐记录候选融合与校验\nRDKit：分子式 + m/z + adduct · ppm ≤ 0.5%",
              "en": "⑤ Per-record candidate fusion & validation\nRDKit: formula + m/z + adduct · ppm ≤ 0.5%"},
    "f3.s6": {"cn": "⑥ 结构图回退（可选）\nOCR / DECIMER（默认关闭，decimer_enabled=False）",
              "en": "⑥ Structure-image fallback (optional)\nOCR / DECIMER (off by default)"},
    "f3.s7": {"cn": "⑦ LLM 仲裁\n冲突消解 + 置信度定级 + 备注溯源",
              "en": "⑦ LLM arbitration\nconflict resolution + confidence tier + provenance"},
    "f3.cpa": {"cn": "CP-A 快照\n仅 PubChem + OPSIN 原始结果", "en": "CP-A snapshot\nPubChem + raw OPSIN only"},
    "f3.cpb": {"cn": "CP-B 快照\nOPSIN + chirality + LLM 修复后", "en": "CP-B snapshot\nafter chirality + LLM repair"},
    "f3.down": {"cn": "下游消融快照（见 Fig. 2）\nCP-C merge + rematch\nCP-D CSV 权威覆盖\nCP-E SMILES backfill",
                "en": "Downstream snapshots (see Fig. 2)\nCP-C merge + rematch\nCP-D CSV override\nCP-E SMILES backfill"},
    "f3.res": {"cn": "resolved SMILES\nHigh / Medium 置信度",
               "en": "resolved SMILES\nHigh / Medium confidence"},
    "f3.review": {"cn": "human_review_queue\n人工复核队列", "en": "human_review_queue\nmanual review queue"},
    "f3.crash": {"cn": "崩溃兜底：由 opsin_resolution_map.json 抢救重建 SMILES（opsin_fallback）",
                 "en": "Crash fallback: rebuild SMILES from opsin_resolution_map.json (opsin_fallback)"},
    "f3.note": {"cn": "级联任一层失败都不会丢弃整篇结果：未解析记录进入复核对列，其余字段（活性、身份）保留",
                "en": "Failure at any layer never drops the whole record: unresolved entries go to the review queue"},

    # Fig 4
    "f4.title": {"cn": "批处理调度、并发与断点续跑", "en": "Batch scheduling, concurrency and resume"},
    "f4.in": {"cn": "input_root\n每个一级子目录 = 一篇文献", "en": "input_root\neach subfolder = one article"},
    "f4.build": {"cn": "_build_jobs_for_sample\n正文 / SI 识别，Word 归入 SI",
                 "en": "_build_jobs_for_sample\nmain / SI detection, Word → SI"},
    "f4.jobs": {"cn": "job 队列（按样本）\nmain · si_01 · si_02 …", "en": "job queue (per sample)\nmain · si_01 · si_02 …"},
    "f4.check": {"cn": "_check_doc_completeness\ncomplete → 跳过\nincomplete → 清理 / 续跑",
                 "en": "_check_doc_completeness\ncomplete → skip\nincomplete → cleanup / resume"},
    "f4.s1": {"cn": "--stage parse_only\n仅并行 OCR 解析", "en": "--stage parse_only\nparallel OCR parsing only"},
    "f4.s2": {"cn": "--stage downstream_only\n复用 parse 产物，仅跑下游", "en": "--stage downstream_only\nreuse parse artifacts, downstream only"},
    "f4.s3": {"cn": "--stage all\n每 job：parse → downstream", "en": "--stage all\nper job: parse → downstream"},
    "f4.pool": {"cn": "ThreadPoolExecutor\n--max-workers（默认 4）", "en": "ThreadPoolExecutor\n--max-workers (default 4)"},
    "f4.main": {"cn": "main job\nrun_full_from_parse.py\n在 OPSIN 前等待 SI（barrier）",
                "en": "main job\nrun_full_from_parse.py\nwaits for SI before OPSIN (barrier)"},
    "f4.si": {"cn": "SI job（si_mode=text_only）\n文本流 → IUPAC 提取\n方案 A：不单独跑 staged",
              "en": "SI job (si_mode=text_only)\ntext stream → IUPAC\nStrategy A: no separate staged"},
    "f4.out": {"cn": "每 job 产物：{doc_key}_final_output_from_parse.json ｜ {doc_key}_activity_from_parse_output.json ｜ {doc_key}_si_iupac_from_text.json",
               "en": "Per-job artifacts: {doc_key}_final_output_from_parse.json | {doc_key}_activity_from_parse_output.json | {doc_key}_si_iupac_from_text.json"},
    "f4.resume": {"cn": "断点续跑\nall：只删残缺 final，保留 steps/ 与所有 checkpoint\ndownstream：保留 parse 产物，只清下游",
                  "en": "Resume\nall: delete only broken final, keep steps/ and checkpoints\ndownstream: keep parse artifacts, clean downstream only"},
    "f4.interrupt": {"cn": "中断处理\n1 次 Ctrl+C：当前 job 完成后优雅退出并写 manifest\n2 次 Ctrl+C：os._exit(1) 强制退出（绕过线程池等待）",
                     "en": "Interrupt handling\n1st Ctrl+C: graceful exit after current job, manifest saved\n2nd Ctrl+C: os._exit(1) force quit (bypass thread-pool wait)"},
    "f4.sub": {"cn": "子进程调用：Popen + wait(0.5) 轮询；should_abort → kill；超时 3600s → rc=124",
               "en": "Subprocess: Popen + wait(0.5) polling; should_abort → kill; timeout 3600s → rc=124"},
    "f4.caption": {"cn": "并行度来自跨 job（--max-workers）；每个 job 内部再启动“结构 ∥ 活性”两条线程",
                   "en": "Parallelism comes from jobs (--max-workers); inside each job, structure ∥ activity run as threads"},
}


def t(key: str, lang: str) -> str:
    return L[key][lang]


def new_canvas(w: float, h: float, title: str):
    fig, ax = plt.subplots(figsize=(w, h))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")
    ax.set_title(title, fontsize=14.5, fontweight="bold", pad=10, color="#1B2A41")
    return fig, ax


def box(ax, x, y, w, h, text, fc="#FFFFFF", fs=8.2, weight="normal", ec=EDGE, lw=1.0, ls="-", tc="#16202E"):
    ax.add_patch(
        mpatches.FancyBboxPatch(
            (x, y), w, h,
            boxstyle=mpatches.BoxStyle("Round", pad=0.35, rounding_size=1.5),
            linewidth=lw, edgecolor=ec, facecolor=fc, linestyle=ls, zorder=2,
        )
    )
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs,
            fontweight=weight, color=tc, zorder=3, linespacing=1.45)


def label(ax, x, y, text, fs=8.0, color="#4A5568", ha="center", va="center", style="normal", weight="normal"):
    ax.text(x, y, text, ha=ha, va=va, fontsize=fs, color=color, zorder=4,
            style=style, fontweight=weight, linespacing=1.4)


def lane(ax, y, h, name, fc, title_fs=9.0):
    ax.add_patch(
        mpatches.FancyBboxPatch(
            (0.5, y), 99.0, h,
            boxstyle=mpatches.BoxStyle("Round", pad=0.3, rounding_size=1.2),
            linewidth=0.9, edgecolor="#C3CBD8", facecolor=fc, alpha=0.45, zorder=1,
        )
    )
    ax.text(2.0, y + h - 1.2, name, ha="left", va="top", fontsize=title_fs,
            fontweight="bold", color="#33415C", zorder=3)


def arrow(ax, p1, p2, style="-|>", color=EDGE, lw=1.2, ls="-", rad=0.0, zorder=5):
    ax.add_patch(
        mpatches.FancyArrowPatch(
            p1, p2, arrowstyle=style, mutation_scale=11, linewidth=lw, color=color,
            linestyle=ls, shrinkA=1.0, shrinkB=1.0,
            connectionstyle=f"arc3,rad={rad}", zorder=zorder,
        )
    )


def polyline(ax, pts, color=EDGE, lw=1.2, ls="-", zorder=5):
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    ax.plot(xs, ys, color=color, linewidth=lw, linestyle=ls, zorder=zorder, solid_capstyle="round")


# ─────────────────────────── Fig 1 ───────────────────────────
def fig1(lang: str):
    fig, ax = new_canvas(12.8, 7.6, t("f1.title", lang))

    lane(ax, 86.0, 13.0, t("f1.l1", lang), C_INPUT)
    lane(ax, 70.0, 15.5, t("f1.l2", lang), C_SCHED)
    lane(ax, 58.0, 11.0, t("f1.l3", lang), C_PARSE)
    lane(ax, 20.0, 37.0, t("f1.l4", lang), C_PIPE)
    lane(ax, 6.0, 12.0, t("f1.l5", lang), C_TOOL)

    # Input layer
    box(ax, 6, 87.5, 20, 6.5, t("f1.pdf", lang), C_INPUT)
    box(ax, 32, 87.5, 26, 6.5, t("f1.si", lang), C_INPUT)
    box(ax, 68, 87.5, 26, 6.5, t("f1.csv", lang), C_OUT)

    # Scheduling layer
    box(ax, 5, 72, 20, 6.5, t("f1.scan", lang), C_SCHED, fs=7.8)
    box(ax, 27, 72, 20, 6.5, t("f1.jobs", lang), C_SCHED, fs=7.8)
    box(ax, 49, 72, 18, 6.5, t("f1.pool", lang), C_SCHED, fs=7.8)
    box(ax, 69, 72, 26, 6.5, t("f1.check", lang), C_SCHED, fs=7.6)

    # Parsing layer
    box(ax, 8, 59.5, 32, 6.5, t("f1.parsename", lang), C_PARSE, fs=7.8)
    box(ax, 52, 59.5, 36, 6.5, t("f1.sitext", lang), C_PARSE, fs=7.8)

    # Pipeline layer: main chain
    box(ax, 3, 44, 12, 7, t("f1.a1", lang), C_PIPE, fs=6.8)
    box(ax, 16.5, 44, 14, 7, t("f1.a2", lang), C_PIPE, fs=6.8)
    box(ax, 32.5, 44, 13, 7, t("f1.a3", lang), C_PIPE, fs=6.8)
    box(ax, 47.5, 44, 15, 7, t("f1.a4", lang), C_STR, fs=6.8)
    box(ax, 64.5, 44, 15, 7, t("f1.a5", lang), C_STR, fs=6.8)
    box(ax, 81.5, 44, 15.5, 7, t("f1.a6", lang), C_PIPE, fs=6.6)
    # Pipeline layer: parallel activity extraction and output
    box(ax, 47.5, 29, 15, 7, t("f1.a7", lang), C_ACT, fs=6.8)
    box(ax, 64.5, 29, 32.5, 7, t("f1.a8", lang), C_OUT, fs=8.0, weight="bold")

    # Tool layer
    for key, x in [("f1.llm", 6), ("f1.pubchem", 29), ("f1.opsin", 52), ("f1.rdkit", 75)]:
        box(ax, x, 8, 20, 6.5, t(key, lang), C_TOOL, fs=7.8)

    # Arrows between layers
    arrow(ax, (26, 90.7), (14, 78.5), rad=0.06)
    arrow(ax, (45, 90.7), (58, 78.5), rad=-0.06)
    arrow(ax, (85, 87.5), (85, 78.5), ls="--", color=GREY)
    polyline(ax, [(94, 90.7), (97.5, 90.7), (97.5, 51.0)], color=GREY, ls="--")
    arrow(ax, (97.5, 51.0), (97.0, 51.2), color=GREY, ls="--")

    arrow(ax, (25, 75.2), (27, 75.2))
    arrow(ax, (47, 75.2), (49, 75.2))
    arrow(ax, (62, 72), (30, 66), rad=0.12)
    arrow(ax, (63, 72), (70, 66), rad=-0.12)

    arrow(ax, (24, 59.5), (9, 51.0), rad=0.10)
    arrow(ax, (70, 59.5), (58, 51.0), rad=-0.10)

    for x in (15, 30.5, 45.5, 62.5, 79.5):
        arrow(ax, (x, 47.5), (x + 1.5, 47.5))

    arrow(ax, (45.5, 44.0), (55, 36.0), rad=0.16)
    arrow(ax, (62.5, 32.5), (88, 44.0), rad=-0.16)
    arrow(ax, (88, 44.0), (88, 36.0))
    label(ax, 72, 25.2, t("f2.parallel", lang), fs=7.6, color="#2C6E9B", weight="bold")

    label(ax, 2, 23.0, t("f1.caption", lang), fs=7.4, color="#6B7280", ha="left")

    fig.tight_layout()
    return fig


# ─────────────────────────── Fig 2 ───────────────────────────
def fig2(lang: str):
    fig, ax = new_canvas(9.8, 12.8, t("f2.title", lang), )

    def row_y(i: int) -> float:
        return 91.9 - 7.8 * i

    H = 5.6
    single = (12.0, 88.0)
    tri = [(3.0, 33.0), (36.0, 64.0), (67.0, 97.0)]

    rows = [
        ("f2.parse", C_PARSE, "single", 8.0),
        ("f2.cp1", C_CP, "single", 8.0),
        ("f2.cp2", C_CP, "single", 7.8),
        ("f2.cp3", C_CP, "single", 7.8),
        ("tri", None, "tri", 7.2),
        ("f2.fuse", C_CP, "single", 7.8),
        ("f2.cp6", C_STR, "single", 7.8),
        ("f2.merge", C_PIPE, "single", 7.8),
        ("f2.rematch", C_PIPE, "single", 7.8),
        ("f2.cpd", C_CP, "single", 7.8),
        ("f2.cpe", C_CP, "single", 7.8),
        ("f2.out", C_OUT, "single", 8.0),
    ]

    for i, (key, fc, kind, fs) in enumerate(rows):
        y = row_y(i)
        if kind == "single":
            box(ax, single[0], y, single[1] - single[0], H, t(key, lang), fc, fs=fs,
                weight="bold" if i == len(rows) - 1 else "normal")
        else:
            box(ax, tri[0][0], y, tri[1][0] - tri[0][0], H, t("f2.cp4", lang), C_ACT, fs=fs)
            box(ax, tri[1][0], y, tri[2][0] - tri[1][0], H, t("f2.cp5", lang), C_STR, fs=fs)
            box(ax, tri[2][0], y, tri[2][1] - tri[2][0], H, t("f2.si", lang), C_STR, fs=fs)

    # Vertical arrows along the main chain
    cx = 50.0
    for i in (0, 1, 2, 4, 5, 6, 7, 8, 9, 10):
        arrow(ax, (cx, row_y(i)), (cx, row_y(i + 1) + H))

    # CP-3 -> three parallel branches
    arrow(ax, (cx, row_y(3)), (18.0, row_y(4) + H), rad=-0.10)
    arrow(ax, (cx, row_y(3)), (cx, row_y(4) + H))
    arrow(ax, (cx, row_y(3)), (82.0, row_y(4) + H), rad=0.10)

    # Branches -> fusion
    arrow(ax, (cx, row_y(4)), (cx, row_y(5) + H))
    arrow(ax, (82.0, row_y(4)), (58.0, row_y(5) + H), rad=0.16)
    label(ax, 69.0, row_y(4) - 1.3, "barrier", fs=8.0, color=GOLD, weight="bold")

    # Activity side branch -> merge (join)
    polyline(ax, [(18.0, row_y(4)), (18.0, row_y(7) + H / 2)], color="#2C6E9B", lw=1.2)
    arrow(ax, (18.0, row_y(7) + H / 2), (single[0], row_y(7) + H / 2), color="#2C6E9B")
    label(ax, 22.0, row_y(7) + H / 2 + 1.8, t("f2.side", lang), fs=7.8, color="#2C6E9B", weight="bold")

    label(ax, 50.0, 1.5, t("f2.parallel", lang), fs=7.6, color="#B03A2E", weight="bold")

    fig.tight_layout()
    return fig


# ─────────────────────────── Fig 3 ───────────────────────────
def fig3(lang: str):
    fig, ax = new_canvas(10.4, 12.4, t("f3.title", lang))

    xs, xe = 4.0, 40.0
    stage_y = [92.0, 81.0, 70.0, 59.0, 48.0, 37.0, 26.0]
    H = 7.0
    cx = (xs + xe) / 2

    stages = ["f3.s1", "f3.s2", "f3.s3", "f3.s4", "f3.s5", "f3.s6", "f3.s7"]
    for key, y in zip(stages, stage_y):
        fc = C_PARSE if key in ("f3.s1", "f3.s2", "f3.s3", "f3.s4") else C_PIPE
        box(ax, xs, y, xe - xs, H, t(key, lang), fc, fs=6.8)

    # Cascade arrows
    for i in range(len(stage_y) - 1):
        arrow(ax, (cx - 8, stage_y[i]), (cx - 8, stage_y[i + 1] + H))

    # Snapshot column
    box(ax, 46, 81, 24, H, t("f3.cpa", lang), C_CP, fs=7.0, ls="--")
    box(ax, 46, 59, 24, H, t("f3.cpb", lang), C_CP, fs=7.0, ls="--")
    box(ax, 46, 33.5, 24, 21.5, t("f3.down", lang), C_NOTE, fs=7.0, ls="--", ec=GREY)
    label(ax, 58, 68.6, "CP-A / CP-B = code-level snapshots", fs=6.8, color=GOLD)

    arrow(ax, (xe, 84.5), (46, 84.5), ls="--", color=GOLD)
    arrow(ax, (xe, 62.5), (46, 62.5), ls="--", color=GOLD)

    # Result column
    box(ax, 74, 26, 24, 10, t("f3.res", lang), C_OUT, fs=7.2, weight="bold")
    box(ax, 74, 13, 24, 10, t("f3.review", lang), C_WARN, fs=7.2)

    # Crash fallback
    box(ax, 4, 13, 66, 8, t("f3.crash", lang), "#FDF2F0", fs=7.0, ls="--", ec="#C0392B")

    arrow(ax, (xe, 29.5), (74, 31.0), rad=0.0)
    arrow(ax, (86, 26), (86, 23), ls="--", color=GREY)

    label(ax, 50.0, 6.5, t("f3.note", lang), fs=7.4, color="#6B7280")

    fig.tight_layout()
    return fig


# ─────────────────────────── Fig 4 ───────────────────────────
def fig4(lang: str):
    fig, ax = new_canvas(13.0, 7.4, t("f4.title", lang))

    box(ax, 4, 86, 22, 8, t("f4.in", lang), C_INPUT, fs=7.8)
    box(ax, 28.5, 86, 24, 8, t("f4.build", lang), C_SCHED, fs=7.6)
    box(ax, 56, 86, 20, 8, t("f4.jobs", lang), C_SCHED, fs=7.8)
    box(ax, 80, 86, 17, 8, t("f4.check", lang), C_SCHED, fs=6.8)

    box(ax, 4, 68, 26, 8, t("f4.s1", lang), C_PARSE, fs=7.8)
    box(ax, 34, 68, 28, 8, t("f4.s2", lang), C_PARSE, fs=7.8)
    box(ax, 66, 68, 31, 8, t("f4.s3", lang), C_PARSE, fs=7.8)

    box(ax, 4, 47, 22, 9, t("f4.pool", lang), C_SCHED, fs=7.8)
    box(ax, 31, 47, 30, 9, t("f4.main", lang), C_STR, fs=7.2)
    box(ax, 66, 47, 31, 9, t("f4.si", lang), C_ACT, fs=7.2)
    arrow(ax, (61, 51.5), (66, 51.5), style="<|-|>", color="#B03A2E", lw=1.1)

    box(ax, 31, 31, 66, 8, t("f4.out", lang), C_OUT, fs=7.0)

    box(ax, 4, 15, 44, 11, t("f4.resume", lang), C_NOTE, fs=7.2, ls="--")
    box(ax, 52, 15, 45, 11, t("f4.interrupt", lang), "#FFF7F2", fs=7.2, ls="--")
    box(ax, 4, 3, 93, 8, t("f4.sub", lang), C_TOOL, fs=7.2, ls="--", ec=GREY)

    arrow(ax, (26, 90), (28.5, 90))
    arrow(ax, (52.5, 90), (56, 90))
    arrow(ax, (66, 86), (60, 76), rad=0.08)

    arrow(ax, (88.5, 86), (88.5, 76), ls="--", color=GREY)
    arrow(ax, (85, 76), (85, 56), ls="--", color=GREY)
    arrow(ax, (17, 68), (15.5, 56), rad=0.0)
    arrow(ax, (48, 68), (35, 56), rad=0.10)
    arrow(ax, (81, 68), (81, 56), rad=0.0)

    arrow(ax, (26, 51.5), (31, 51.5))
    arrow(ax, (46, 47), (46, 39), rad=0.0)
    arrow(ax, (81, 47), (81, 39), rad=0.0)
    arrow(ax, (60, 31), (50, 26), rad=0.10, ls="--", color=GREY)
    arrow(ax, (70, 31), (72, 26), rad=-0.10, ls="--", color=GREY)

    label(ax, 50, 0.5, t("f4.caption", lang), fs=7.2, color="#6B7280")

    fig.tight_layout()
    return fig


FIGURES = {
    "Fig1_system_architecture": fig1,
    "Fig2_document_pipeline": fig2,
    "Fig3_structure_resolution_cascade": fig3,
    "Fig4_batch_scheduling": fig4,
}


def main() -> int:
    ap = argparse.ArgumentParser(description="生成 MedChemAgent 架构/流程框图")
    ap.add_argument("--out-dir", default=str(DEFAULT_OUT_DIR), help="输出目录（默认 docs/figures）")
    ap.add_argument("--langs", default="cn,en", help="语言：cn,en（逗号分隔）")
    ap.add_argument("--dpi", type=int, default=300, help="PNG 分辨率")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    langs = [s.strip() for s in args.langs.split(",") if s.strip()]

    count = 0
    for lang in langs:
        plt.rcParams["font.sans-serif"] = ["Microsoft YaHei" if lang == "cn" else "DejaVu Sans", "DejaVu Sans"]
        plt.rcParams["axes.unicode_minus"] = False
        for name, builder in FIGURES.items():
            fig = builder(lang)
            for ext in ("svg", "pdf", "png"):
                fig.savefig(out_dir / f"{name}_{lang}.{ext}", dpi=args.dpi,
                            bbox_inches="tight", facecolor="white")
                count += 1
            plt.close(fig)
            print(f"[ok] {name}_{lang} (.svg/.pdf/.png)")

    print(f"[done] {count} files written to {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
