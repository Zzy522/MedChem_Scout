#!/usr/bin/env python3
"""
活性数据离线核对脚本 (Activity Verification Offline)

功能：
  对每条活性词条调用高级 LLM 与原文（parse_layout_output.json）逐条核对，
  判定正误并检测缺失活性。

两种运行模式:
  传统模式: 从预先准备好的 CSV + article_id 列运行 (--csv)
  一键模式: 直接从文件夹的 main_final_output_from_parse.json 自动提取 (--from-folders)

输入:
  --csv          导出的 CSV 文件（含 article_id 列）。与 --from-folders 互斥
  --from-folders 从 layout-root 子目录的 main_final_output_from_parse.json 自动构建 CSV
  --layout-root  包含各文章子目录的根目录（两种模式均需要）
  --model        LLM 模型名（默认: deepseek-v4-pro）
  --output       输出目录（默认: verified_results）
  --dry-run      仅模拟运行，不调 LLM
  --sample       只处理指定 sample（逗号分隔，如 1,2,3）
  --limit N      最多处理 N 篇文章（0=不限制），在 --sample 之后生效

输出:
  {output}/
    auto_generated_merged.csv  一键模式下的中间产物 CSV（审计溯源用）
    summary.csv                汇总统计
    {article_id}_verified.csv  原CSV行 + _verification 列
    missing_all.csv            所有缺失活性
    verification_log.jsonl     调试日志

传统模式准备
Step 1：从 final_output_viewer.html 导出 CSV

每篇文章打开 final_output_viewer.html → 加载 JSON → 点击「📥 导出 CSV」。导出列包括： id, compound_id, name, smiles, target, metric, extracted_value, value, unit, page, source, is_manual, ...

Step 2：合并 CSV + 添加 article_id 列

id,article_id,compound_id,name,smiles,target,metric,extracted_value,value,unit,page,source,is_manual,...
1, in1, 6m, , C=C1..., MCF7, ic50_cellular, 0.94 ± 0.02 µM, 0.94, µM, 3, auto, 否, ...
2, in1, 6m, , C=C1..., MDA-MB-231, ic50_cellular, 1.55 ± 0.12 µM, 1.55, µM, 3, auto, 否, ...
...
49,in2, 4a, , ..., EGFR, ic50_biochemical, 12 nM, 12, nM, 5, auto, 否, ...    

# Step 3：模拟运行（不调 LLM，检查文件配对和数据量）
python auxiliary_scripts/verify_activity_offline.py \
  --csv all_export.csv \
  --layout-root D:/Work/YJS/Agent/Test_pdf/EJMCword_output \
  --dry-run

# Step 4：16篇测试运行（用 deepseek-v4-pro 核对）
python auxiliary_scripts/verify_activity_offline.py \
  --csv all_export.csv \
  --layout-root D:/Work/YJS/Agent/Test_pdf/EJMCword_output \
  --sample in1,in2,in3,... \
  --output verified_results/

# Step 5：全量运行
python auxiliary_scripts/verify_activity_offline.py \
  --csv all_export.csv \
  --layout-root D:/Work/YJS/Agent/Test_pdf/EJMCword_output \
  --output verified_results/

  
python auxiliary_scripts/verify_activity_offline.py \
  --csv all_export.csv \
  --layout-root D:/Work/YJS/Agent/Test_pdf/JMC8test \
  --output verified/JMC_resultstest/

一键模式（省去 Step 1+2）
  
python auxiliary_scripts/verify_activity_offline.py \
  --from-folders \
  --layout-root D:/Work/YJS/Agent/Test_pdf/JMC8test \
  --output verified/JMC_resultstest/

    
python auxiliary_scripts/verify_activity_offline.py --from-folders --layout-root D:/Work/YJS/Agent/Test_pdf/JMC8test --output verified/JMC_resultstest/

python auxiliary_scripts/verify_activity_offline.py --from-folders --layout-root D:/Work/YJS/Agent/Test_pdf/JMC12test --output verified/JMC_resultstest/


# 配合 sample 过滤
python auxiliary_scripts/verify_activity_offline.py \
  --from-folders \
  --layout-root D:/Work/YJS/Agent/Test_pdf/EJMCword_output \
  --sample 1,2,3 \
  --output verified_results/

# 配合 dry-run 预览
python auxiliary_scripts/verify_activity_offline.py \
  --from-folders \
  --layout-root D:/Work/YJS/Agent/Test_pdf/EJMCword_output \
  --dry-run
"""

from __future__ import annotations

import argparse
import csv
import html as html_lib
import json
import re
import sys
import time
from dataclasses import dataclass, field
from datetime import datetime
from io import StringIO
from pathlib import Path
from typing import Any, Optional

# 修复 Windows GBK 编码环境下的 Unicode 输出
if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from openai import OpenAI

from medchem_scout.config.settings import settings

# ── 类型路由 → 提取 Schema 映射 ───────────────────────────────────
# 每个 type_route 对应: (关注列列表, 提取规则概要)
# 用于告知高级核对 LLM：该文章类型应提取哪些字段、按什么标准提取

TYPE_SCHEMA_MAP = {
    "inhibitor": {
        "label": "Inhibitor",
        "columns": [
            "compound_id", "compound_name", "primary_target",
            "ic50_biochemical", "ki", "kd", "ic50_cellular",
            "emax_inhibition", "pk"
        ],
        "what_to_extract": (
            "- compound_id, compound_name: compound number/name (e.g., '7b', 'Sorafenib')\n"
            "- primary_target: target, including mutation/cell line info (e.g., 'EGFR T790M, Ba/F3')\n"
            "- ic50_biochemical: enzyme-level IC50 (purified protein assay)\n"
            "- ki / kd: binding affinity constants\n"
            "- ic50_cellular: cell-based IC50 (cell viability, proliferation, etc.)\n"
            "- emax_inhibition: maximal inhibition % (only from complete dose-response curves)\n"
            "- pk: pharmacokinetic parameters, format [Species, Route, Dose] Param=Value Unit\n"
            "- Single-point screening data (e.g., '85% at 10 uM') is NOT ic50/emax; include it in the primary_target description"
        ),
    },
    "degrader": {
        "label": "Degrader/PROTAC",
        "columns": [
            "compound_id", "compound_name", "recruiting_protein", "primary_target",
            "cell_type", "dc50", "dmax", "ternary_kd", "other_targets", "pk"
        ],
        "what_to_extract": (
            "- compound_id, compound_name: compound number/name\n"
            "- recruiting_protein: recruited E3 ligase (e.g., CRBN, VHL)\n"
            "- primary_target: primary degradation target\n"
            "- cell_type: cell line (e.g., HEK293, Jurkat)\n"
            "- dc50: half-maximal degradation concentration\n"
            "- dmax: maximal degradation % (only from complete dose-response curves). "
            "If the paper defines E_max as 'the lowest percentage of target protein remaining after compound treatment', "
            "then it is residual protein percentage E_max, NOT degradation rate D_max. "
            "Convert: D_max = 100% - E_max.\n"
            "- ternary_kd: ternary complex dissociation constant\n"
            "- other_targets: other degraded targets\n"
            "- pk: pharmacokinetic parameters\n"
            "- Single-point degradation data (e.g., '12% at 10 nM, 24h') is NOT dc50/dmax; retain only basic identifiers"
        ),
    },
    "agonist": {
        "label": "Agonist/Activator",
        "columns": [
            "compound_id", "compound_name", "primary_target",
            "ec50", "emax_activation", "kd", "other_targets", "pk"
        ],
        "what_to_extract": (
            "- compound_id, compound_name: compound number/name\n"
            "- primary_target: target + pathway/assay method (e.g., 'GLP-1R (cAMP assay)')\n"
            "- ec50: half-maximal effective concentration\n"
            "- emax_activation: maximal activation % (only from complete dose-response curves)\n"
            "- kd: binding affinity constant\n"
            "- other_targets: other targets\n"
            "- pk: pharmacokinetic parameters (in vivo)\n"
            "- Fold activation values should NOT be entered as emax_activation (%)\n"
            "- Single-point activation data is NOT ec50/emax; retain only basic identifiers"
        ),
    },
    "dualtarget": {
        "label": "Dual-target Inhibitor",
        "columns": [
            "compound_id", "compound_name",
            "primary_target", "ic50_biochemical", "ki", "kd",
            "ic50_cellular", "emax_inhibition",
            "secondary_target", "secondary_ic50_biochemical",
            "secondary_ki", "secondary_kd", "pk"
        ],
        "what_to_extract": (
            "- compound_id, compound_name: compound number/name\n"
            "- primary_target: primary target (assigned by potency priority)\n"
            "- ic50_biochemical / ki / kd: primary target enzyme-level activity\n"
            "- ic50_cellular: primary target cellular IC50\n"
            "- emax_inhibition: maximal inhibition %\n"
            "- secondary_target: secondary target (merge multiple targets with semicolons for selectivity panels, e.g., 'JAK2;HDAC1;HDAC4')\n"
            "- secondary_ic50_biochemical / secondary_ki / secondary_kd: secondary target activity "
            "(for multiple targets, separate values with semicolons in order, use NA as placeholder)\n"
            "- pk: pharmacokinetic parameters\n"
            "- When only one target has quantitative activity,keep the quantified target as primary_target. Only retain secondary_target if additional target information exists."
        ),
    },
    "unknown": {
        "label": "Generic",
        "columns": [
            "compound_id", "compound_name", "target", "metric_name", "value", "unit"
        ],
        "what_to_extract": (
            "- compound_id, compound_name: compound number/name\n"
            "- target: target name\n"
            "- metric_name: activity metric type (e.g., IC50, EC50, Ki, etc.)\n"
            "- value + unit: numeric value + unit"
        ),
    },
}


# ── Prompt 模板 ─────────────────────────────────────────────

SYSTEM_PROMPT = """\
You are a STRICT medicinal chemistry data auditor.
Your first task is claim verification: determine whether each extracted value follows the
predefined extraction ontology and is supported by the source. Do not penalize an individual
claim merely because other optional data are absent. Your separate second task is the explicit
in-scope missing-activity scan requested in the user prompt.
The extraction strategy is:
PRECISION FIRST.
EMPTY FIELD IS VALID.
WRONG ASSIGNMENT IS INVALID.
CORE PRINCIPLES:
1. A claim is CORRECT when:
   - the extracted compound identity is supported by the source;
   - the target/context is supported by the source;
   - the metric type follows the schema definition;
   - the value is explicitly supported by the source OR correctly left empty according to extraction rules.
2. Missing optional values are NOT errors.
   Example:
   A degrader paper only reports "80% degradation at 1 μM".
   Correct extraction:
       dc50=""
       dmax=""
   This MUST NOT be marked INCORRECT.
   Omitting only a reported ±SD term is also NOT an error when the compound,
   target/context, metric, central value, comparator, and unit all match.
   Example: source="15.64 ± 1.8 nM", extraction="15.64 nM" → CORRECT.
   This exception does NOT cover a rounded/wrong central value, wrong unit,
   missing comparator, or an explicitly reported but wrong SD.
3. Incorrect activity classification is a critical error.
   Example:
       single-point degradation → dmax
       cellular IC50 → biochemical IC50
       activation fold → emax_activation
   These MUST be marked INCORRECT.
4. Metric type accuracy is critical — common misclassifications to catch:
   - HTRF, AlphaLISA, SPR, FP, and ITC are assay technologies, not endpoint classes. Classify the reported endpoint first: Kd → kd; Ki → ki; cell-free enzymatic or competition/binding IC50 → ic50_biochemical (retain assay context); cellular IC50 → ic50_cellular; ambiguous endpoint/context → UNCERTAIN.
   - ic50_cellular: cell-based IC50 (cell viability, cell proliferation, CellTiter-Glo, pERK, cellular activity, etc.).Specify the target and cell type: For cell lines or cell types (for example: "HEK293", "Jurkat", "MCF7", "HeLa").
   - kd: binding affinity (SPR, ITC, FP) — NOT the same as IC50
   - ki: enzyme inhibition constant (distinct from IC50)
   - dc50/dmax: degradation assays ONLY.A genuine Dmax or DC50 is indicated by:Multiple concentrations tested (e.g., "0.001–10 μM".Dose-response curve or concentration gradient.Phrases like "concentration-dependent", "dose-response", "DC50 =", "Dmax =".A declared DC50/Dmax value in the paper's own tables or prose.If the text only describes a single concentration or single timepoint measurement.DO NOT fill the activity columns for that row.
   - ec50/emax_activation: agonism/activation assays ONLY.
   - pk: Since the pk field is a single text column, you MUST use the following micro-structured format to condense and extract the data: [Species, Route, Dose] Param = Value Unit.
  Format Template: "[Species, Route, Dose] Param1 = Value Unit, Param2 = Value Unit"
  Parameter Priority (From high to low; if multiple parameters coexist, merge them into a single line separated by commas):
  In vivo PK Core Parameters: F (Bioavailability), T1/2 (Half-life), Cl (Clearance), Cmax (Peak Concentration), AUC (Area Under the Curve).
  In vitro ADME Parameters (Extract ONLY if in vivo PK data is unavailable): Microsome T1/2 (Liver microsomal half-life), PPB (Plasma Protein Binding, or fu for fraction unbound).
  Standardized Routes of Administration: IV (Intravenous), PO (Oral), IG(Intragastric), IP (Intraperitoneal), SC (Subcutaneous).
  Strict Formatting Requirement: A single space MUST separate the numeric value and the unit (e.g., "2.5 h", "65 %", "15 mL/min/kg").
5. "<0.002" matches "<0.002". ">10" matches ">10". Unit must match (µM ≠ nM).
6. EMPTY FIELD POLICY:
The following empty values are valid:No dose-response curve:dc50=""dmax=""ec50=""emax="";No binding assay:kd=""ki="";No PK experiment:pk="";No cell information:cell_type="";Never mark a claim INCORRECT because optional fields are empty.
7. When in doubt, mark UNCERTAIN.

You MUST return exactly one valid JSON object. No markdown, no commentary, no extra text."""

USER_PROMPT_TEMPLATE = """\
## Source Text (activity-relevant pages)
{source_text}

## Extraction Schema Used
Article type: {type_label}
Expected columns: {expected_columns}
Extraction rules:
{what_to_extract}

## Claims to Verify ({claims_count} entries)
INDEX | COMPOUND_ID | TARGET | METRIC | EXTRACTED_VALUE
{claims_formatted}

## Verification Rules
For EACH claim:
1. Locate the EXACT source location (Table X / Figure Y / paragraph)
2. Compare ALL 4 fields:
   - compound_id: same compound number/name in source?
   - target: same target incl. mutation/isoform/cell line?
   - metric: correctly classified? 
   - value: matches? Unit correct?
3. Verdict (burden of proof is on CORRECT):
    CORRECT:
    - Extracted information is supported by source.
    - Field mapping follows schema.
    - Empty optional fields are acceptable.
    - If the only difference is omission of the source's ±SD term while the
      central value and all other required fields match, mark CORRECT and note
      SD_OMITTED_NONCRITICAL in the explanation/evidence.
    INCORRECT:
    Any of the following:
    - Wrong compound
    - Wrong target
    - Wrong assay category
    - Wrong metric mapping
    - Value exists but contradicts source
    - Single-point data incorrectly assigned to dose-response fields
    UNCERTAIN:
    - Source contains ambiguous information.
    - Assay context cannot be determined.
    - Exact value cannot be located.
    OUT_OF_SCOPE:
    - The source observation is real, but its endpoint is not included in the
      article-type schema above (for example, a qualitative statement or an
      efficacy endpoint that has no destination field in the frozen ontology).
    - OUT_OF_SCOPE is an audit state, not an extraction error.
    - If an out-of-scope observation was incorrectly written into an in-scope
      field, use INCORRECT instead.

## Missing Activities (MANDATORY active scan)
Actively scan EVERY table listed in the "Tables on Activity Pages" section below AND the source text for compounds with data matching the Schema but NOT in Claims.
Check for: unextracted compounds, additional targets/cell lines, and PK data when those fields are present in the schema. Do NOT report as missing: single-point measurements excluded by extraction rules, in-vivo efficacy endpoints without a destination field in the schema, or any other OUT_OF_SCOPE observation.
Exclude: literature references to other papers, qualitative-only descriptions without specific numeric values.

## Tables on Activity Pages (CSV format, re-listed for completeness check — verify NOTHING is missed)
{tables_digest}

## Output Format
{{
  "verdicts": [
    {{"v":"CORRECT","e":"Table 1: compound 6m, MCF7 IC50=0.94±0.02 µM — all fields match"}},
    {{"v":"INCORRECT","e":"Table 4: AlphaLISA reports Kd=5 nM, but claim metric=ic50_biochemical — endpoint type does not match"}},
    {{"v":"UNCERTAIN","e":"Value 0.94 µM not located in source; closest is 0.98 µM in Table 1 — cannot confirm"}}
  ],
  "missing": [
    {{"compound_id":"7b","compound_name":"Sorafenib","primary_target":"TrxR1","ic50_biochemical":"5.2 µM","page":3,"location":"Table 2 row 4"}}
  ],
  "missing_scan": "Checked Tables 1-4 (pages 3-5). Found 2 missing compounds listed above. No in vivo/PK data in schema scope."
}}

CRITICAL:
- verdicts length MUST equal {claims_count}
- "v" MUST be CORRECT/INCORRECT/UNCERTAIN/OUT_OF_SCOPE; "e" MUST cite specific table/figure/page + quote source value
- "e" for INCORRECT MUST explain which field is wrong
- "missing_scan" is MANDATORY (never omit); state which tables/pages you checked and what you found
- "missing" is [] ONLY if missing_scan confirms nothing missing
- For missing entries: fill ALL available columns from the Extraction Schema; use "" for unknown
- NO markdown fences, NO extra text before or after the JSON
"""

# ── 数据模型 ─────────────────────────────────────────────────

@dataclass
class Claim:
    """单条需要核对的活性声明"""
    row_index: int          # CSV 原始行号（0-based）
    article_id: str
    compound_id: str
    target: str
    metric: str
    extracted_value: str
    # 保留原始 CSV 行数据以便写回
    original_row: dict[str, str] = field(default_factory=dict)


@dataclass
class VerificationResult:
    """单条核对结果"""
    verdict: str            # CORRECT / INCORRECT / UNCERTAIN / OUT_OF_SCOPE
    row_index: int
    article_id: str
    evidence: str = ""      # LLM 给出的判定依据（原文出处 + 引用值）


@dataclass
class MissingActivity:
    """LLM 检测到的缺失活性（支持类型特定的动态字段）"""
    compound_id: str = ""
    compound_name: str = ""           # 新增：化合物名称
    target: str = ""
    metric: str = ""
    value: str = ""
    page: int = 0
    location: str = ""
    article_id: str = ""
    type_route: str = "unknown"       # 新增：文章类型路由
    extra: dict[str, str] = field(default_factory=dict)  # 新增：类型特定的动态字段


@dataclass
class ArticleSummary:
    """单篇文章的核对统计"""
    article_id: str
    total: int = 0          # 实际提交核对的 claims 数（不含无活性空行）
    correct: int = 0
    incorrect: int = 0
    uncertain: int = 0
    out_of_scope: int = 0
    no_in_scope_activity: int = 0
    skip: int = 0           # 向后兼容别名；等于 no_in_scope_activity
    missing: int = 0
    error: str = ""

    @property
    def total_evaluable(self) -> int:
        """用于 claim-level accuracy 的分母。

        OUT_OF_SCOPE 与 NO_IN_SCOPE_ACTIVITY 均不属于冻结本体内的可评价 claim，
        因而不能进入准确率分母。
        """
        return self.correct + self.incorrect + self.uncertain


# ── 布局加载器 ───────────────────────────────────────────────

class LayoutLoader:
    """加载 parse_layout_output.json 与 page_scope.json"""

    def __init__(self, layout_root: Path):
        self.layout_root = Path(layout_root)

    def find_parse_layout(self, article_id: str) -> Optional[Path]:
        """查找某篇文章的 parse_layout_output.json"""
        article_dir = self.layout_root / article_id
        if not article_dir.is_dir():
            return None
        # 优先匹配 main_parse_layout_output.json
        candidates = [
            article_dir / "main_parse_layout_output.json",
            article_dir / f"{article_id}_parse_layout_output.json",
        ]
        for c in candidates:
            if c.exists():
                return c
        # 模糊匹配
        for f in sorted(article_dir.glob("*_parse_layout_output.json")):
            return f
        return None

    def find_page_scope(self, article_id: str) -> Optional[dict]:
        """查找某篇文章的 page_scope.json，返回 activity_scope"""
        article_dir = self.layout_root / article_id
        runs_dir = article_dir / "runs"
        if not runs_dir.is_dir():
            return None

        run_dirs = sorted(runs_dir.iterdir(), key=lambda p: p.stat().st_mtime, reverse=True)
        for run_dir in run_dirs:
            scope_path = run_dir / "steps" / "page_scope.json"
            if scope_path.exists():
                try:
                    data = json.loads(scope_path.read_text(encoding="utf-8"))
                    return data.get("activity_scope")
                except Exception:
                    continue
        return None

    def load_layout_blocks(self, article_id: str) -> tuple[list[dict], Optional[dict]]:
        """返回 (layout_blocks, activity_scope)"""
        layout_path = self.find_parse_layout(article_id)
        if not layout_path:
            return [], None

        data = json.loads(layout_path.read_text(encoding="utf-8"))
        blocks = data.get("layout_blocks", [])
        activity_scope = self.find_page_scope(article_id)
        return blocks, activity_scope

    @staticmethod
    def get_scoped_pages(activity_scope: Optional[dict]) -> set[int]:
        """从 activity_scope 或提取有效页面范围"""
        if activity_scope and "expanded_pages" in activity_scope:
            pages = activity_scope["expanded_pages"]
            if pages:
                return set(pages)
        if activity_scope and "start_page" in activity_scope and "end_page" in activity_scope:
            start = max(1, int(activity_scope.get("expanded_start_page", activity_scope["start_page"])))
            end = int(activity_scope.get("expanded_end_page", activity_scope["end_page"]))
            return set(range(start, end + 1))
        return set()  # 空集 = 无限制


# ── 提示词构建器 ─────────────────────────────────────────────

class PromptBuilder:

    MAX_SOURCE_CHARS = 100_000  # 源文本最大字符数
    MAX_TABLES_DIGEST_CHARS = 30_000  # 表格强化区最大字符数

    # HTML 表格解析正则（与 ActivityExtractorAgent 保持一致）
    TABLE_ROW_RE = re.compile(r"<tr\b[^>]*>.*?</tr>", re.IGNORECASE | re.DOTALL)
    TABLE_CELL_RE = re.compile(r"<t[dh]\b[^>]*>(.*?)</t[dh]>", re.IGNORECASE | re.DOTALL)

    def build_source_text(
        self, blocks: list[dict], activity_scope: Optional[dict] = None
    ) -> str:
        """从 layout_blocks 拼接源文本，按 activity_scope 过滤页面"""
        scoped_pages = LayoutLoader.get_scoped_pages(activity_scope)

        # 按页分组
        pages: dict[int, list[str]] = {}
        for b in blocks:
            pi = b.get("page_index", 0)
            text = b.get("text", "")
            if text:
                if scoped_pages and pi not in scoped_pages:
                    continue
                pages.setdefault(pi, []).append(text)

        # 拼接
        parts = []
        total_chars = 0
        for pi in sorted(pages.keys()):
            header = f"=== PAGE {pi} ==="
            body = "\n".join(pages[pi])
            segment = f"{header}\n{body}\n"
            if total_chars + len(segment) > self.MAX_SOURCE_CHARS:
                remaining = self.MAX_SOURCE_CHARS - total_chars
                if remaining > 200:
                    segment = segment[:remaining] + "\n...[TRUNCATED]"
                    parts.append(segment)
                break
            parts.append(segment)
            total_chars += len(segment)

        return "\n".join(parts)

    def build_tables_digest(
        self, blocks: list[dict], activity_scope: Optional[dict] = None
    ) -> str:
        """提取活性页内所有 table block 的结构化内容，用于 prompt 末尾强化。

        与 ActivityExtractorAgent._build_tables_digest 保持一致：
        始终将 HTML 表格转为 CSV（含转置检测），用 [TABLE_START]/[TABLE_END]
        标记包裹，避免原始 HTML（含 <img> 等噪声）干扰 LLM 解析。

        table block 的 text 形如:
          images/xxx.jpg text Table 1 text Caption... <table><tr>...</tr></table> complex_table 1
        """
        scoped_pages = LayoutLoader.get_scoped_pages(activity_scope)
        digest_parts: list[str] = []
        table_idx = 0
        total_chars = 0

        for b in blocks:
            if b.get("block_type") != "table":
                continue
            pi = b.get("page_index", 0)
            if scoped_pages and pi not in scoped_pages:
                continue
            text = b.get("text", "") or ""
            if not text:
                continue

            table_idx += 1

            # 清理 OCR 噪声：图片路径与 equation_inline 标记（与正文处理一致）
            clean = re.sub(r"\bimages?/\S+\.(?:jpg|png|jpeg|webp)\b", "", text, flags=re.IGNORECASE)
            clean = re.sub(r"\bequation_inline\b", "", clean, flags=re.IGNORECASE)

            # 提取标题/说明：去掉 HTML 表格、complex/simple_table 标记、text 标记
            title = clean
            title = re.sub(r"<table>.*?</table>", "", title, flags=re.DOTALL)
            title = re.sub(r"\s*complex_table\s*\d+\s*$", "", title)
            title = re.sub(r"\s*simple_table\s*\d+\s*$", "", title)
            title = re.sub(r"(?i)\btext\b", " ", title)
            title = re.sub(r"\s+", " ", title).strip()

            # 始终走 HTML→CSV 转换（与正文 _build_full_document_text 一致）
            table_content = ""
            table_start = clean.lower().find("<table")
            table_end = clean.lower().rfind("</table>")
            if table_start >= 0 and table_end > table_start:
                html_part = clean[table_start:table_end + len("</table>")]
                rows = self._html_table_to_rows(html_part)
                if len(rows) > 1:
                    csv_text = self._rows_to_csv(rows)
                    # 检测并转换转置表格（化合物作为列 → 行）
                    csv_text = self._normalize_transposed_csv(csv_text)
                    table_content = f"[TABLE_START]\n{csv_text}\n[TABLE_END]"

            if not table_content and not title:
                continue

            part = (
                f"--- Table #{table_idx} (page {pi}) ---\n"
                f"Caption: {title or '(none)'}\n"
                f"{table_content or '(no table structure extracted)'}"
            )

            if total_chars + len(part) > self.MAX_TABLES_DIGEST_CHARS:
                remaining = self.MAX_TABLES_DIGEST_CHARS - total_chars
                if remaining > 200:
                    digest_parts.append(part[:remaining] + "\n...[TRUNCATED]")
                break

            digest_parts.append(part)
            total_chars += len(part)

        if not digest_parts:
            return "(no tables found on activity pages)"

        header = (
            "[TABLES_DIGEST] Total tables on activity pages: "
            f"{table_idx}. Re-listed below for completeness check — "
            "verify NOTHING is missed.\n"
            "Note: The following tables are reproduced in CSV format "
            "(table boost section), not new tables. "
            "Please cross-check the data in the tables; do not ignore any "
            "activity data that needs to be extracted."
        )
        return header + "\n\n" + "\n\n".join(digest_parts)

    # ── 表格 HTML→CSV 转换辅助（移植自 ActivityExtractorAgent）──

    def _html_table_to_rows(self, text: str) -> list[list[str]]:
        """将 <table><tr><td>...</td></tr></table> 解析为二维列表。"""
        rows = self.TABLE_ROW_RE.findall(text)
        parsed: list[list[str]] = []
        for row in rows:
            cells = self.TABLE_CELL_RE.findall(row)
            cleaned = [self._strip_html(cell) for cell in cells]
            if any(cleaned):
                parsed.append(cleaned)
        return parsed

    @staticmethod
    def _strip_html(value: str) -> str:
        """去除 HTML 标签 + 反转义实体 + 折叠空白。"""
        text = re.sub(r"<[^>]+>", " ", str(value or ""))
        text = html_lib.unescape(text)
        text = re.sub(r"\s+", " ", text).strip()
        return text

    @staticmethod
    def _rows_to_csv(rows: list[list[str]]) -> str:
        """二维列表 → CSV 文本（每行一行，逗号分隔，自动加引号）。"""
        buf = StringIO()
        writer = csv.writer(buf)
        for row in rows:
            writer.writerow(["" if cell is None else str(cell) for cell in row])
        return buf.getvalue().strip()

    @staticmethod
    def _normalize_transposed_csv(csv_text: str) -> str:
        """检测转置表格（化合物作为列头）并转换为"每化合物一行"格式。

        与 ActivityExtractorAgent._normalize_transposed_csv 完全一致。
        """
        lines = csv_text.replace("\r", "").strip().split("\n")
        if len(lines) < 2:
            return csv_text

        reader = csv.reader(StringIO(csv_text))
        all_rows = list(reader)
        if len(all_rows) < 2:
            return csv_text

        # 收集以 "Compound" 开头的段落
        sections: list[list[list[str]]] = []
        current: list[list[str]] = []
        header_found = False

        for row in all_rows:
            first_cell = (row[0].strip().lower() if row else "")
            if first_cell == "compound":
                if current and header_found:
                    sections.append(current)
                elif current and not header_found:
                    return csv_text  # 非转置表，原样返回
                current = [row]
                header_found = True
            elif header_found:
                current.append(row)

        if current and header_found:
            sections.append(current)

        if not sections:
            return csv_text

        # 检查列头是否确实含化合物 ID（如 6m, 4a, 12b）
        any_compound = False
        for section in sections:
            header = section[0]
            for col_idx in range(1, len(header)):
                cell = header[col_idx].strip()
                if cell and re.match(r'^[A-Za-z]?\d+[a-z]?$', cell, re.IGNORECASE):
                    any_compound = True
                    break
            if any_compound:
                break

        if not any_compound:
            return csv_text

        # 转置：每个化合物列 → 一行，附带 metric=value
        out_lines: list[str] = []
        for section in sections:
            header = section[0]
            compounds = [c.strip() for c in header[1:] if c.strip()]
            metric_rows = section[1:]

            for col_idx, compound_id in enumerate(compounds):
                values: list[str] = [compound_id]
                for metric_row in metric_rows:
                    metric_name = (metric_row[0].strip() if metric_row else "")
                    val_idx = col_idx + 1
                    val = metric_row[val_idx].strip() if val_idx < len(metric_row) else ""
                    if val:
                        values.append(f"{metric_name}={val}")
                out_lines.append(", ".join(values))

        return "\n".join(out_lines) if out_lines else csv_text

    def build_user_prompt(
        self,
        source_text: str,
        claims: list[Claim],
        type_route: str = "unknown",
        tables_digest: str = "",
    ) -> str:
        """构造完整用户提示词，含类型路由对应的提取 Schema 与表格强化摘要"""
        # 获取对应类型的 Schema
        schema = TYPE_SCHEMA_MAP.get(
            type_route,
            TYPE_SCHEMA_MAP["unknown"],
        )
        type_label = schema["label"]
        expected_columns = ", ".join(schema["columns"])
        what_to_extract = schema["what_to_extract"]

        claims_formatted = "\n".join(
            f"{i} | {c.compound_id or '-'} | {c.target or '-'} | {c.metric or '-'} | {c.extracted_value or '-'}"
            for i, c in enumerate(claims)
        )
        return USER_PROMPT_TEMPLATE.format(
            source_text=source_text,
            claims_count=len(claims),
            claims_formatted=claims_formatted,
            type_label=type_label,
            expected_columns=expected_columns,
            what_to_extract=what_to_extract,
            tables_digest=tables_digest or "(no tables found on activity pages)",
        )


# ── JSON 解析器 ──────────────────────────────────────────────

def parse_llm_json(raw: str) -> Optional[dict]:
    """从 LLM 原始响应中提取 JSON"""
    raw = raw.strip()
    if not raw:
        return None

    # 直接解析
    try:
        obj = json.loads(raw)
        if isinstance(obj, dict):
            return obj
    except Exception:
        pass

    # 提取 JSON 代码块
    m = re.search(r"```(?:json)?\s*(\{.*?\})\s*```", raw, re.DOTALL)
    if m:
        try:
            return json.loads(m.group(1))
        except Exception:
            pass

    # 提取最外层 {}
    first = raw.find("{")
    last = raw.rfind("}")
    if first >= 0 and last > first:
        try:
            return json.loads(raw[first:last + 1])
        except Exception:
            pass

    return None


# ── 核对引擎 ─────────────────────────────────────────────────

# 已知的忽略键（不是类型特定的活性字段）
_IGNORED_KEYS = {"compound_id", "compound_name", "target", "metric", "value", "page", "location"}


class VerificationEngine:

    def __init__(
        self,
        model: str = "deepseek-v4-pro",
        temperature: float = 0.0,
        dry_run: bool = False,
        log_file: Optional[Path] = None,
    ):
        self.model = model
        self.temperature = temperature
        self.dry_run = dry_run
        self.log_file = log_file

        self.client = OpenAI(
            api_key=settings.dashscope_api_key,
            base_url=settings.dashscope_base_url,
        )
        self.loader = LayoutLoader(Path("."))  # 会在 run 时重新设置
        self.prompt_builder = PromptBuilder()

    def _log(self, entry: dict):
        if not self.log_file:
            return
        entry["timestamp"] = datetime.utcnow().isoformat() + "Z"
        with self.log_file.open("a", encoding="utf-8") as f:
            f.write(json.dumps(entry, ensure_ascii=False) + "\n")

    def verify_article(
        self,
        article_id: str,
        claims: list[Claim],
        layout_root: Path,
        type_route: str = "unknown",
    ) -> tuple[list[VerificationResult], list[MissingActivity], ArticleSummary]:
        """核对单篇文章的全部 claims"""
        summary = ArticleSummary(article_id=article_id, total=len(claims))
        results: list[VerificationResult] = []
        missing: list[MissingActivity] = []

        # 加载原文
        self.loader = LayoutLoader(layout_root)
        blocks, activity_scope = self.loader.load_layout_blocks(article_id)
        if not blocks:
            summary.error = "no_parse_layout"
            for c in claims:
                results.append(VerificationResult("UNCERTAIN", c.row_index, article_id))
                summary.uncertain += 1
            return results, missing, summary

        # 构造 source text + 表格摘要
        source_text = self.prompt_builder.build_source_text(blocks, activity_scope)
        tables_digest = self.prompt_builder.build_tables_digest(blocks, activity_scope)
        scoped_pages = LayoutLoader.get_scoped_pages(activity_scope)
        scope_info = f"pages {min(scoped_pages)}-{max(scoped_pages)}" if scoped_pages else "all pages"
        table_count = tables_digest.count("--- Table #") if "no tables found" not in tables_digest else 0

        if not source_text.strip():
            summary.error = "empty_source_text"
            for c in claims:
                results.append(VerificationResult("UNCERTAIN", c.row_index, article_id))
                summary.uncertain += 1
            return results, missing, summary

        # Dry run
        if self.dry_run:
            schema_info = TYPE_SCHEMA_MAP.get(type_route, TYPE_SCHEMA_MAP["unknown"])["label"]
            print(f"  [{article_id}] DRY RUN: {len(claims)} claims, type={type_route}({schema_info}), source={len(source_text)} chars, tables={table_count} ({scope_info})")
            return results, missing, summary

        # 调用 LLM
        user_prompt = self.prompt_builder.build_user_prompt(
            source_text, claims, type_route, tables_digest=tables_digest,
        )
        schema_info = TYPE_SCHEMA_MAP.get(type_route, TYPE_SCHEMA_MAP["unknown"])["label"]
        print(f"  [{article_id}] 发送 {len(claims)} 条 claims, type={type_route}({schema_info}), source={len(source_text)} chars, tables={table_count} ({scope_info}) ...")

        llm_response = self._call_llm_with_retry(user_prompt, article_id, source_text, claims)
        parsed = parse_llm_json(llm_response)

        if not parsed:
            # JSON 解析失败：全部标 UNCERTAIN
            print(f"  [{article_id}] ⚠ JSON 解析失败，全部标为 UNCERTAIN")
            for c in claims:
                results.append(VerificationResult("UNCERTAIN", c.row_index, article_id))
                summary.uncertain += 1
            summary.error = "json_parse_failed"
            return results, missing, summary

        # 解析 verdicts（支持带 evidence 的对象数组 {"v":..,"e":..}，兼容旧格式纯字符串）
        verdicts_raw = parsed.get("verdicts", [])
        if not isinstance(verdicts_raw, list):
            verdicts_raw = []

        valid_verdicts = {"CORRECT", "INCORRECT", "UNCERTAIN", "OUT_OF_SCOPE"}
        for i, c in enumerate(claims):
            evidence = ""
            if i < len(verdicts_raw):
                item = verdicts_raw[i]
                if isinstance(item, dict):
                    v = str(item.get("v", "")).strip().upper()
                    evidence = str(item.get("e", "")).strip()
                else:
                    v = str(item).strip().upper()
                if v not in valid_verdicts:
                    v = "UNCERTAIN"
            else:
                v = "UNCERTAIN"
            results.append(VerificationResult(v, c.row_index, article_id, evidence))

        # 统计
        for r in results:
            if r.verdict == "CORRECT":
                summary.correct += 1
            elif r.verdict == "INCORRECT":
                summary.incorrect += 1
            elif r.verdict == "OUT_OF_SCOPE":
                summary.out_of_scope += 1
            else:
                summary.uncertain += 1

        # 解析 missing（支持动态字段）
        missing_raw = parsed.get("missing", [])
        if isinstance(missing_raw, list):
            for m in missing_raw:
                if isinstance(m, dict):
                    # 基础字段
                    compound_id = str(m.get("compound_id", ""))
                    compound_name = str(m.get("compound_name", ""))
                    target = str(m.get("target", ""))
                    metric = str(m.get("metric", ""))
                    value = str(m.get("value", ""))
                    pg = int(m.get("page", 0))
                    loc = str(m.get("location", ""))

                    # 动态字段：LLM 返回的其他所有键都作为类型特定字段
                    extra: dict[str, str] = {}
                    for k, v in m.items():
                        if k in _IGNORED_KEYS:
                            continue
                        if v is not None and str(v).strip():
                            extra[k] = str(v)

                    missing.append(MissingActivity(
                        compound_id=compound_id,
                        compound_name=compound_name,
                        target=target or extra.get("primary_target", "") or extra.get("recruiting_protein", ""),
                        metric=metric,
                        value=value,
                        page=pg,
                        location=loc,
                        article_id=article_id,
                        type_route=type_route,
                        extra=extra,
                    ))

        summary.missing = len(missing)
        print(
            f"  [{article_id}] 结果: C:{summary.correct} I:{summary.incorrect} "
            f"U:{summary.uncertain} OOS:{summary.out_of_scope} "
            f"MissingCandidates:{summary.missing}"
        )

        return results, missing, summary

    def _call_llm_with_retry(
        self, user_prompt: str, article_id: str, source_text: str, claims: list[Claim]
    ) -> str:
        """调用 LLM（最多重试 1 次）"""
        messages = [
            {"role": "system", "content": SYSTEM_PROMPT},
            {"role": "user", "content": user_prompt},
        ]

        for attempt in range(2):
            try:
                resp = self.client.chat.completions.create(
                    model=self.model,
                    messages=messages,
                    temperature=self.temperature,
                    timeout=settings.llm_timeout_seconds,
                )
                content = resp.choices[0].message.content or ""

                self._log({
                    "event": "llm_call",
                    "article_id": article_id,
                    "attempt": attempt,
                    "model": self.model,
                    "claims_count": len(claims),
                    "source_chars": len(source_text),
                    "system_prompt": SYSTEM_PROMPT,
                    "user_prompt": user_prompt,
                    "response_text": content,
                })
                return content

            except Exception as exc:
                self._log({
                    "event": "llm_error",
                    "article_id": article_id,
                    "attempt": attempt,
                    "error": str(exc),
                })
                if attempt == 0:
                    time.sleep(3)
                else:
                    raise

        return ""


# ── CSV 工具 ─────────────────────────────────────────────────

REQUIRED_COLUMNS = {
    "compound_id",
    "target",
    "metric",
    "extracted_value",
}
OPTIONAL_COLUMNS_FOR_VERIFICATION = {"article_id"}

# 与 HTML 导出保持一致的列顺序（新增 type_route）
AUTO_CSV_HEADERS = [
    "id", "article_id", "compound_id", "name", "smiles",
    "recruiting_protein", "target", "metric", "extracted_value", "value", "unit",
    "page", "source", "is_manual",
    "nameMatch", "structCorrect", "activityCorrect",
    "article_type", "doi", "type_route",
]

# PK/ADME fields are compound-level pharmacokinetic data, not target-bound.
# Must be kept in sync with ActivityExtractorAgent.PK_FIELDS.
# When exporting to CSV, the target column is forced empty for these metrics.
PK_FIELDS = frozenset({
    "pk", "pk_iv", "pk_po", "pk_sc", "pk_ip", "pk_ig",
    "adme", "pharmacokinetics", "pharmacokinetic",
})


def extract_unit_from_value(extracted_value: str) -> str:
    """从 extracted_value 字符串中提取单位。

    例: "0.94 ± 0.02 µM" → "µM"
        "12 nM" → "nM"
        ">10 µM" → "µM"
        "<0.002" → ""
    """
    ev = extracted_value.strip()
    if not ev:
        return ""
    # 去掉开头的可选比较符和数值（含可能的 ± 误差），剩余部分即为 unit
    # 匹配: 可选比较符 + 数值 + 可选(± 数值) + 剩余
    m = re.match(r"\s*(?:[<>]=?\s*)?[\d.]+\s*(?:[±]\s*[\d.]+\s*)?(.*)", ev)
    if m:
        return m.group(1).strip()
    return ev


def _extract_type_route(data: dict) -> str:
    """从 main_final_output_from_parse.json 中提取 type_route。

    查找顺序:
      1. data["route_decision"]["type_route"]
      2. data["article_type"]
      3. 默认 "unknown"
    """
    route_decision = data.get("route_decision", {})
    if isinstance(route_decision, dict):
        tr = route_decision.get("type_route", "")
        if tr:
            return str(tr).strip()
    tr = data.get("article_type", "")
    if tr:
        return str(tr).strip()
    return "unknown"


def build_csv_from_json_folders(
    layout_root: Path,
    sample_filter: Optional[set[str]] = None,
) -> tuple[list[dict], list[str]]:
    """扫描 layout_root 子目录，从 main_final_output_from_parse.json 构建 CSV。

    目录结构:
        {layout_root}/
          1/
            main_final_output_from_parse.json
            main_parse_layout_output.json
            ...
          2/
            ...
    """
    if not layout_root.is_dir():
        print(f"❌ layout-root 目录不存在: {layout_root}")
        sys.exit(1)

    rows: list[dict] = []
    row_counter = 0

    # 收集所有有效的子目录
    subdirs = sorted(
        [d for d in layout_root.iterdir() if d.is_dir()],
        key=lambda d: d.name,
    )

    # --sample 白名单过滤
    if sample_filter:
        subdirs = [d for d in subdirs if d.name in sample_filter]
        if not subdirs:
            print(f"❌ 没有匹配的 sample: {sample_filter}")
            sys.exit(1)

    valid_count = 0
    for subdir in subdirs:
        json_path = subdir / "main_final_output_from_parse.json"
        if not json_path.exists():
            print(f"  ⚠ [{subdir.name}] 无 main_final_output_from_parse.json，跳过")
            continue

        article_id = subdir.name
        try:
            data = json.loads(json_path.read_text(encoding="utf-8"))
        except Exception as exc:
            print(f"  ⚠ [{subdir.name}] JSON 解析失败: {exc}，跳过")
            continue

        type_route = _extract_type_route(data)

        compounds = data.get("compounds", [])
        if not compounds:
            print(f"  ⚠ [{subdir.name}] compounds 为空，跳过")
            continue

        article_activity_count = 0
        for compound in (compounds or []):
            compound_id = str(compound.get("compound_id", ""))
            compound_name = str(compound.get("compound_name", ""))
            smiles = str(compound.get("smiles", ""))

            activities = compound.get("activities", [])
            if not activities:
                # 无活性的化合物也生成一行（与 HTML 导出行为一致）
                row_counter += 1
                rows.append({
                    "id": str(row_counter),
                    "article_id": article_id,
                    "compound_id": compound_id,
                    "name": compound_name,
                    "smiles": smiles,
                    "recruiting_protein": "",
                    "target": "",
                    "metric": "",
                    "extracted_value": "",
                    "value": "",
                    "unit": "",
                    "page": "",
                    "source": "auto",
                    "is_manual": "否",
                    "nameMatch": "",
                    "structCorrect": "",
                    "activityCorrect": "",
                    "article_type": "",
                    "doi": "",
                    "type_route": type_route,
                })
                continue

            for activity in activities:
                if not isinstance(activity, dict):
                    continue

                ev = str(activity.get("extracted_value", ""))
                val = activity.get("value")
                page = activity.get("page_index")
                if page is not None:
                    page = str(page)
                else:
                    page = ""

                metric_name = str(activity.get("metric_name", "") or activity.get("header", ""))
                # PK/ADME fields are compound-level data, not target-bound.
                # Force target empty to avoid leaking target info into PK rows.
                if metric_name.strip().lower() in PK_FIELDS:
                    target_val = ""
                else:
                    target_val = str(activity.get("target", ""))

                row_counter += 1
                rows.append({
                    "id": str(row_counter),
                    "article_id": article_id,
                    "compound_id": compound_id,
                    "name": compound_name,
                    "smiles": smiles,
                    "recruiting_protein": str(activity.get("recruiting_protein", "")),
                    "target": target_val,
                    "metric": metric_name,
                    "extracted_value": ev,
                    "value": str(val) if val is not None else "",
                    "unit": extract_unit_from_value(ev),
                    "page": page,
                    "source": "auto",
                    "is_manual": "否",
                    "nameMatch": "",
                    "structCorrect": "",
                    "activityCorrect": "",
                    "article_type": "",
                    "doi": "",
                    "type_route": type_route,
                })
                article_activity_count += 1

        valid_count += 1
        print(f"  [{article_id}] 加载: {len(compounds)} 个化合物, {article_activity_count} 条活性, type={type_route}")

    print(f"\n  共 {valid_count} 篇文章, {row_counter} 行数据")
    return rows, AUTO_CSV_HEADERS


def load_csv(csv_path: Path) -> tuple[list[dict], list[str]]:
    """加载 CSV，返回 (rows, headers)"""
    text = csv_path.read_text(encoding="utf-8-sig")
    reader = csv.DictReader(StringIO(text))
    headers = reader.fieldnames or []
    rows = list(reader)
    return rows, headers


def validate_csv(headers: list[str], rows: list[dict]) -> list[str]:
    """校验 CSV 列完整性"""
    header_set = set(h.lower() for h in headers)
    errors = []

    for col in REQUIRED_COLUMNS:
        if col not in header_set:
            # 模糊匹配
            matched = [h for h in headers if col in h.lower()]
            if not matched:
                errors.append(f"缺少列: {col}")

    if "article_id" not in header_set:
        errors.append("缺少列: article_id（请在 CSV 中添加此列，标明每条词条所属的文章目录名）")

    return errors


def build_claims(rows: list[dict], headers: list[str]) -> tuple[list[Claim], set[int]]:
    """从 CSV 行构建 Claim 列表，跳过手动条目并标记无本体内活性的行。

    Returns:
        (active_claims, no_in_scope_activity_row_indices)
        无活性判定: target / metric / extracted_value 三者全为空（或仅空白字符）
    """
    header_lower = [h.lower() for h in headers]
    claims: list[Claim] = []
    skipped: set[int] = set()

    for idx, row in enumerate(rows):
        # 跳过手动条目
        is_manual = row.get("is_manual", "").strip()
        if is_manual == "是":
            continue

        # 映射列名（大小写不敏感）
        get_val = lambda key: row.get(key, "") or row.get(
            next((h for h in headers if h.lower() == key.lower()), ""), ""
        )

        article_id = get_val("article_id").strip()
        if not article_id:
            continue

        target = get_val("target").strip()
        metric = get_val("metric").strip()
        extracted_value = get_val("extracted_value").strip()

        # 无本体内活性词条：三者全为空 → NO_IN_SCOPE_ACTIVITY，不送 LLM
        if not target and not metric and not extracted_value:
            skipped.add(idx)
            continue

        claim = Claim(
            row_index=idx,
            article_id=article_id,
            compound_id=get_val("compound_id").strip(),
            target=target,
            metric=metric,
            extracted_value=extracted_value,
            original_row=dict(row),
        )
        claims.append(claim)

    return claims, skipped


def write_auto_generated_csv(output_dir: Path, rows: list[dict], headers: list[str]):
    """保存自动生成的合并 CSV（用于审计溯源）"""
    path = output_dir / "auto_generated_merged.csv"
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=headers)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    print(f"  中间产物 CSV 已保存: {path.name} ({len(rows)} 行)")


def write_verified_csv(
    output_dir: Path,
    article_id: str,
    csv_rows: list[dict],
    headers: list[str],
    results: list[VerificationResult],
    skipped_rows: set[int] | None = None,
):
    """写回带 _verification 列的 CSV（每篇文章一个文件）"""
    if skipped_rows is None:
        skipped_rows = set()

    out_path = output_dir / f"{article_id}_verified.csv"
    new_headers = list(headers) + ["_verification", "_evidence"]

    # 合并 LLM 核对结果与本地判定为无本体内活性的行
    all_row_indices = {r.row_index for r in results} | skipped_rows

    with out_path.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=new_headers)
        writer.writeheader()
        for ri in sorted(all_row_indices):
            evidence = ""
            if ri in skipped_rows:
                verdict = "NO_IN_SCOPE_ACTIVITY"
                evidence = (
                    "Local scope rule: target, metric, and extracted_value are all empty; "
                    "excluded from the claim-level denominator."
                )
            else:
                match = next((r for r in results if r.row_index == ri), None)
                verdict = match.verdict if match else ""
                evidence = match.evidence if match else ""
            new_row = dict(csv_rows[ri])
            new_row["_verification"] = verdict
            new_row["_evidence"] = evidence
            writer.writerow(new_row)

    print(f"  [{article_id}] 已写入 {out_path.name} ({len(all_row_indices)} 行)")


def write_missing_csv(output_dir: Path, all_missing: list[MissingActivity]):
    """写缺失活性清单（含 compound_name、type_route 及类型特定的动态字段）"""
    if not all_missing:
        return

    # 收集所有出现的 extra key（按出现顺序）
    all_extra_keys: list[str] = []
    for m in all_missing:
        for k in m.extra:
            if k not in all_extra_keys:
                all_extra_keys.append(k)

    path = output_dir / "missing_all.csv"
    headers = [
        "article_id", "type_route", "compound_id", "compound_name",
        "target", "metric", "value", "page", "location",
    ] + all_extra_keys

    with path.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=headers)
        writer.writeheader()
        for m in all_missing:
            row = {
                "article_id": m.article_id,
                "type_route": m.type_route,
                "compound_id": m.compound_id,
                "compound_name": m.compound_name,
                "target": m.target,
                "metric": m.metric,
                "value": m.value,
                "page": str(m.page),
                "location": m.location,
            }
            row.update(m.extra)
            writer.writerow(row)

    print(f"  缺失活性清单已写入 {path.name} ({len(all_missing)} 条, {len(headers)} 列)")


def write_summary_csv(
    output_dir: Path,
    summaries: list[ArticleSummary],
    filename: str = "summary.csv",
):
    """写汇总统计"""
    path = output_dir / filename
    fieldnames = [
        "article_id", "claims_submitted", "total_evaluable", "correct",
        "incorrect", "uncertain", "out_of_scope", "no_in_scope_activity",
        "skip_legacy_alias", "missing_candidates", "accuracy", "resolved_accuracy",
        "adjudication_coverage", "error"
    ]
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for s in summaries:
            evaluable = s.total_evaluable
            resolved = s.correct + s.incorrect
            accuracy = f"{s.correct / evaluable * 100:.1f}%" if evaluable > 0 else "N/A"
            resolved_accuracy = f"{s.correct / resolved * 100:.1f}%" if resolved > 0 else "N/A"
            adjudication_coverage = f"{resolved / evaluable * 100:.1f}%" if evaluable > 0 else "N/A"
            writer.writerow({
                "article_id": s.article_id,
                "claims_submitted": s.total,
                "total_evaluable": evaluable,
                "correct": s.correct,
                "incorrect": s.incorrect,
                "uncertain": s.uncertain,
                "out_of_scope": s.out_of_scope,
                "no_in_scope_activity": s.no_in_scope_activity,
                "skip_legacy_alias": s.skip,
                "missing_candidates": s.missing,
                "accuracy": accuracy,
                "resolved_accuracy": resolved_accuracy,
                "adjudication_coverage": adjudication_coverage,
                "error": s.error,
            })

    # 追加汇总行
    submitted_all = sum(s.total for s in summaries)
    correct_all = sum(s.correct for s in summaries)
    incorrect_all = sum(s.incorrect for s in summaries)
    uncertain_all = sum(s.uncertain for s in summaries)
    evaluable_all = correct_all + incorrect_all + uncertain_all
    resolved_all = correct_all + incorrect_all
    if summaries:
        with path.open("a", encoding="utf-8-sig", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writerow({
                "article_id": "TOTAL",
                "claims_submitted": submitted_all,
                "total_evaluable": evaluable_all,
                "correct": correct_all,
                "incorrect": incorrect_all,
                "uncertain": uncertain_all,
                "out_of_scope": sum(s.out_of_scope for s in summaries),
                "no_in_scope_activity": sum(s.no_in_scope_activity for s in summaries),
                "skip_legacy_alias": sum(s.skip for s in summaries),
                "missing_candidates": sum(s.missing for s in summaries),
                "accuracy": f"{correct_all / evaluable_all * 100:.1f}%" if evaluable_all > 0 else "N/A",
                "resolved_accuracy": f"{correct_all / resolved_all * 100:.1f}%" if resolved_all > 0 else "N/A",
                "adjudication_coverage": f"{resolved_all / evaluable_all * 100:.1f}%" if evaluable_all > 0 else "N/A",
                "error": "",
            })

    print(f"  汇总已写入 {path.name}")


# ── Article → type_route 查找辅助函数 ─────────────────────────

def build_article_type_map(
    rows: list[dict],
    headers: list[str],
    layout_root: Path,
    from_folders: bool = False,
) -> dict[str, str]:
    """构建 article_id → type_route 的映射。

    优先顺序:
      1. CSV 行中的 type_route 列
      2. 若是 --from-folders 模式，从 main_final_output_from_parse.json 中读取
      3. 默认 "unknown"
    """
    type_map: dict[str, str] = {}

    # 方式1: 从 CSV 行的 type_route 列读取
    has_type_route_col = any(h.lower() == "type_route" for h in headers)
    if has_type_route_col:
        for row in rows:
            aid = row.get("article_id", "").strip()
            tr = row.get("type_route", "").strip()
            if aid and tr:
                type_map[aid] = tr

    # 方式2: 若是 --from-folders 模式且 CSV 没有 type_route，则退回到 JSON 读取
    if from_folders:
        layout_root = Path(layout_root)
        for subdir in sorted(d for d in layout_root.iterdir() if d.is_dir()):
            aid = subdir.name
            if aid in type_map and type_map[aid] and type_map[aid] != "unknown":
                continue  # CSV 已有，优先
            json_path = subdir / "main_final_output_from_parse.json"
            if json_path.exists():
                try:
                    data = json.loads(json_path.read_text(encoding="utf-8"))
                    tr = _extract_type_route(data)
                    type_map[aid] = tr
                except Exception:
                    pass

    # 对还没有映射的 article_id 补充默认值
    all_aids = set()
    for row in rows:
        aid = row.get("article_id", "").strip()
        if aid:
            all_aids.add(aid)
    for aid in all_aids:
        if aid not in type_map:
            type_map[aid] = "unknown"

    return type_map


# ── Main ────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="活性数据离线核对 —— 用高级 LLM 对 CSV 词条逐条核对正误",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
示例:
  # 传统模式：从 CSV 运行
  python auxiliary_scripts/verify_activity_offline.py --csv all.csv --layout-root D:/data/output --dry-run
  python auxiliary_scripts/verify_activity_offline.py --csv all.csv --layout-root D:/data/output --sample 1,2

  # 一键模式：从文件夹直接提取并核对
  python auxiliary_scripts/verify_activity_offline.py --from-folders --layout-root D:/data/output
  python auxiliary_scripts/verify_activity_offline.py --from-folders --layout-root D:/data/output --sample 1,2,3
  python auxiliary_scripts/verify_activity_offline.py --from-folders --layout-root D:/data/output --dry-run

  # 只处理前 3 篇（快速测试，不必知道文章 ID）
  python auxiliary_scripts/verify_activity_offline.py --from-folders --layout-root D:/data/output --limit 3
        """,
    )
    parser.add_argument("--csv", default=None,
                        help="导出的 CSV 文件路径（必须含 article_id 列）。与 --from-folders 互斥。")
    parser.add_argument("--from-folders", action="store_true",
                        help="从 layout-root 子目录的 main_final_output_from_parse.json 自动构建 CSV 并核对")
    parser.add_argument("--layout-root", required=True, help="文章输出根目录（含 1/, 2/... 子目录）")
    parser.add_argument("--model", default="deepseek-v4-pro", help="高级 LLM 模型名 (默认: deepseek-v4-pro)")
    parser.add_argument("--output", default="verified_results", help="输出目录 (默认: verified_results)")
    parser.add_argument("--dry-run", action="store_true", help="仅打印将要处理的内容，不调 LLM")
    parser.add_argument("--sample", default="", help="只处理指定 sample（逗号分隔，如 1,2）")
    parser.add_argument("--limit", type=int, default=0,
                        help="最多处理的文章数量（0=不限制）。在 --sample 之后生效，取前 N 篇")
    args = parser.parse_args()

    # 校验互斥
    if args.from_folders and args.csv:
        print("❌ --from-folders 与 --csv 互斥，请二选一")
        sys.exit(1)
    if not args.from_folders and not args.csv:
        print("❌ 需要 --csv (传统模式) 或 --from-folders (一键模式)")
        sys.exit(1)

    layout_root = Path(args.layout_root).resolve()
    output_dir = Path(args.output).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    if not layout_root.is_dir():
        print(f"❌ layout-root 目录不存在: {layout_root}")
        sys.exit(1)

    # ── 数据来源分两路 ──
    if args.from_folders:
        print(f"📂 一键模式：从文件夹提取活性数据")
        print(f"   layout-root: {layout_root}")

        sample_set = None
        if args.sample:
            sample_set = set(s.strip() for s in args.sample.split(","))

        rows, headers = build_csv_from_json_folders(layout_root, sample_set)

        # 保存中间产物 CSV
        write_auto_generated_csv(output_dir, rows, headers)
    else:
        csv_path = Path(args.csv).resolve()
        if not csv_path.exists():
            print(f"❌ CSV 文件不存在: {csv_path}")
            sys.exit(1)

        print(f"📄 加载 CSV: {csv_path}")
        rows, headers = load_csv(csv_path)

    print(f"   共 {len(rows)} 行，{len(headers)} 列: {', '.join(headers[:10])}...")

    # 校验
    errors = validate_csv(headers, rows)
    if errors:
        print("❌ CSV 校验失败:")
        for e in errors:
            print(f"   - {e}")
        sys.exit(1)

    # 构建 article_id → type_route 映射
    article_type_map = build_article_type_map(rows, headers, layout_root, from_folders=args.from_folders)
    type_counts: dict[str, int] = {}
    for tr in article_type_map.values():
        type_counts[tr] = type_counts.get(tr, 0) + 1
    print(f"   文章类型分布: {', '.join(f'{k}({v})' for k, v in sorted(type_counts.items()))}")

    # 构建 claims
    claims, all_skipped_rows = build_claims(rows, headers)
    print(
        f"   有效 claims: {len(claims)} 条, "
        f"NO_IN_SCOPE_ACTIVITY: {len(all_skipped_rows)} 条 (已跳过手动条目)"
    )

    # 按 article_id 分组
    by_article: dict[str, list[Claim]] = {}
    for c in claims:
        by_article.setdefault(c.article_id, []).append(c)

    # 构建跳过行按文章分组（用于 write_verified_csv）
    skipped_by_article: dict[str, set[int]] = {}
    for idx in all_skipped_rows:
        row = rows[idx]
        aid = row.get("article_id", "").strip()
        if not aid:
            for h in headers:
                if h.lower() == "article_id":
                    aid = row.get(h, "").strip()
                    break
        if aid:
            skipped_by_article.setdefault(aid, set()).add(idx)

    # 保留只有结构、没有本体内活性 claim 的文章，使其范围状态也能进入审计输出。
    article_ids = sorted(set(by_article) | set(skipped_by_article))

    # 过滤 sample（传统模式才需要，一键模式已在 build 阶段处理）
    if not args.from_folders and args.sample:
        filter_set = set(s.strip() for s in args.sample.split(","))
        article_ids = [a for a in article_ids if a in filter_set]
        if not article_ids:
            print(f"❌ 没有匹配的 sample: {args.sample}")
            sys.exit(1)

    # --limit: 最多处理 N 篇（在 sample 过滤之后生效）
    total_available = len(article_ids)
    if args.limit and args.limit > 0 and len(article_ids) > args.limit:
        article_ids = article_ids[: args.limit]
        print(f"   ⏭ --limit {args.limit}: 从 {total_available} 篇中取前 {args.limit} 篇处理")

    print(f"\n📚 共 {len(article_ids)} 篇文章需要核对:")
    for aid in article_ids:
        n_skip = len(skipped_by_article.get(aid, set()))
        skip_str = f", {n_skip} 条 NO_IN_SCOPE_ACTIVITY" if n_skip else ""
        tr = article_type_map.get(aid, "unknown")
        schema_label = TYPE_SCHEMA_MAP.get(tr, TYPE_SCHEMA_MAP["unknown"])["label"]
        print(f"   {aid}: {len(by_article.get(aid, []))} 条 claims ({schema_label}){skip_str}")
    print()

    # 初始化引擎
    log_file = output_dir / "verification_log.jsonl"
    engine = VerificationEngine(
        model=args.model,
        dry_run=args.dry_run,
        log_file=log_file,
    )

    # 逐篇核对
    all_summaries: list[ArticleSummary] = []
    all_missing: list[MissingActivity] = []

    for idx, aid in enumerate(article_ids, start=1):
        article_claims = by_article.get(aid, [])
        type_route = article_type_map.get(aid, "unknown")

        t0 = time.time()
        print(f"\n{'─'*50}")
        print(f"[{idx}/{len(article_ids)}] 开始核对: {aid}  ({len(article_claims)} 条 claims, type={type_route})")

        results, missing, summary = engine.verify_article(
            aid, article_claims, layout_root, type_route=type_route,
        )

        # 记录本体范围状态；不加入 claim-level accuracy 分母。
        skips_for_article = skipped_by_article.get(aid, set())
        summary.no_in_scope_activity = len(skips_for_article)
        summary.skip = len(skips_for_article)

        # 写回该 article 的 CSV 行（dry-run 也写，方便预览列结构）
        if results or skips_for_article:
            write_verified_csv(output_dir, aid, rows, headers, results, skips_for_article)

        all_summaries.append(summary)
        all_missing.extend(missing)

        elapsed = time.time() - t0
        print(f"[{idx}/{len(article_ids)}] ✅ {aid} 完成 ({elapsed:.1f}s)  "
              f"correct={summary.correct} incorrect={summary.incorrect} "
              f"uncertain={summary.uncertain} out_of_scope={summary.out_of_scope} "
              f"no_in_scope_activity={summary.no_in_scope_activity} "
              f"missing_candidates={summary.missing}")

    # 写汇总
    write_summary_csv(output_dir, all_summaries)
    if not args.dry_run and all_missing:
        write_missing_csv(output_dir, all_missing)

    # 总统计
    correct = sum(s.correct for s in all_summaries)
    incorrect = sum(s.incorrect for s in all_summaries)
    uncertain = sum(s.uncertain for s in all_summaries)
    out_of_scope = sum(s.out_of_scope for s in all_summaries)
    no_in_scope_activity = sum(s.no_in_scope_activity for s in all_summaries)
    submitted = sum(s.total for s in all_summaries)
    evaluable = correct + incorrect + uncertain

    print(f"\n{'='*60}")
    print(f"核对完成！")
    print(f"  文章数:   {len(all_summaries)}")
    print(f"  提交核对: {submitted}")
    print(f"  可评价:   {evaluable}")
    print(f"  CORRECT:  {correct} ({correct/evaluable*100:.1f}%)" if evaluable > 0 else "  CORRECT:  0")
    print(f"  INCORRECT:{incorrect} ({incorrect/evaluable*100:.1f}%)" if evaluable > 0 else "  INCORRECT:0")
    print(f"  UNCERTAIN:{uncertain} ({uncertain/evaluable*100:.1f}%)" if evaluable > 0 else "  UNCERTAIN:0")
    print(f"  OUT_OF_SCOPE:          {out_of_scope}")
    print(f"  NO_IN_SCOPE_ACTIVITY:  {no_in_scope_activity}")
    print(f"  缺失候选（待人工确认）: {len(all_missing)}")
    print(f"  输出目录: {output_dir}")
    print(f"{'='*60}")


if __name__ == "__main__":
    main()
