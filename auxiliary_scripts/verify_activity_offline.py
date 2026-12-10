#!/usr/bin/env python3
"""Verify extracted activities against cached article text using an LLM.

Legacy mode reads a prepared CSV with article_id (--csv). One-step mode builds CSV from main_final_output_from_parse.json under article directories (--from-folders). These options are mutually exclusive. Each claim is checked against parse_layout_output.json; missing activities are also identified.

Arguments:
  --layout-root: article-directory root, required in both modes.
  --model: model name, default deepseek-v4-pro.
  --output: output directory, default verified_results.
  --dry-run: validate inputs without LLM calls.
  --sample: comma-separated sample IDs.
  --limit N: maximum articles after sample filtering; zero means unlimited.

Outputs: auto_generated_merged.csv in one-step mode; summary.csv; {article_id}_verified.csv with original rows and verification columns; missing_all.csv; verification_log.jsonl.

Legacy preparation: export each article from final_output_viewer.html, merge the CSVs and add article_id. Preserve id, compound_id, name, smiles, target, metric, extracted_value, value, unit, page, source and is_manual.

Examples:
  python auxiliary_scripts/verify_activity_offline.py --csv all_export.csv --layout-root D:/data/articles --dry-run
  python auxiliary_scripts/verify_activity_offline.py --csv all_export.csv --layout-root D:/data/articles --sample in1,in2,in3 --output verified_results
  python auxiliary_scripts/verify_activity_offline.py --csv all_export.csv --layout-root D:/data/articles --output verified_results
  python auxiliary_scripts/verify_activity_offline.py --from-folders --layout-root D:/data/articles --output verified_results
  python auxiliary_scripts/verify_activity_offline.py --from-folders --layout-root D:/data/articles --sample 1,2,3 --output verified_results
  python auxiliary_scripts/verify_activity_offline.py --from-folders --layout-root D:/data/articles --dry-run"""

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

# Fix Unicode output under Windows GBK console encoding.
if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from openai import OpenAI

from medchem_scout.config.settings import settings

# Type route -> extraction schema mapping
# Each type_route maps to a list of relevant columns and a summary of extraction rules.
# Tell the verification LLM which fields and extraction criteria apply to this article type.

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


# Prompt templates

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

# Data models

@dataclass
class Claim:
    """One activity claim requiring verification."""
    row_index: int          # Original zero-based CSV row index
    article_id: str
    compound_id: str
    target: str
    metric: str
    extracted_value: str
    # Retain the original CSV row for writing back.
    original_row: dict[str, str] = field(default_factory=dict)


@dataclass
class VerificationResult:
    """One verification result."""
    verdict: str            # CORRECT / INCORRECT / UNCERTAIN / OUT_OF_SCOPE
    row_index: int
    article_id: str
    evidence: str = ""      # LLM verdict rationale: source location and quoted value


@dataclass
class MissingActivity:
    """A missing activity identified by the LLM, including type-specific dynamic fields."""
    compound_id: str = ""
    compound_name: str = ""           # Added: compound name
    target: str = ""
    metric: str = ""
    value: str = ""
    page: int = 0
    location: str = ""
    article_id: str = ""
    type_route: str = "unknown"       # Added: article type route
    extra: dict[str, str] = field(default_factory=dict)  # Added: type-specific dynamic fields


@dataclass
class ArticleSummary:
    """Verification statistics for one article."""
    article_id: str
    total: int = 0          # Number of claims submitted for verification, excluding empty rows without activity
    correct: int = 0
    incorrect: int = 0
    uncertain: int = 0
    out_of_scope: int = 0
    no_in_scope_activity: int = 0
    skip: int = 0           # Backward-compatible alias equal to no_in_scope_activity
    missing: int = 0
    error: str = ""

    @property
    def total_evaluable(self) -> int:
        """Return the claim-level accuracy denominator.
OUT_OF_SCOPE and NO_IN_SCOPE_ACTIVITY are not evaluable claims within the frozen ontology and are excluded."""
        return self.correct + self.incorrect + self.uncertain


# Layout loader

class LayoutLoader:
    """Load parse_layout_output.json and page_scope.json."""

    def __init__(self, layout_root: Path):
        self.layout_root = Path(layout_root)

    def find_parse_layout(self, article_id: str) -> Optional[Path]:
        """Find parse_layout_output.json for an article."""
        article_dir = self.layout_root / article_id
        if not article_dir.is_dir():
            return None
        # Prefer main_parse_layout_output.json.
        candidates = [
            article_dir / "main_parse_layout_output.json",
            article_dir / f"{article_id}_parse_layout_output.json",
        ]
        for c in candidates:
            if c.exists():
                return c
        # Fuzzy match
        for f in sorted(article_dir.glob("*_parse_layout_output.json")):
            return f
        return None

    def find_page_scope(self, article_id: str) -> Optional[dict]:
        """Find page_scope.json for an article and return activity_scope."""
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
        """Return (layout_blocks, activity_scope)."""
        layout_path = self.find_parse_layout(article_id)
        if not layout_path:
            return [], None

        data = json.loads(layout_path.read_text(encoding="utf-8"))
        blocks = data.get("layout_blocks", [])
        activity_scope = self.find_page_scope(article_id)
        return blocks, activity_scope

    @staticmethod
    def get_scoped_pages(activity_scope: Optional[dict]) -> set[int]:
        """Determine the effective page range from activity_scope."""
        if activity_scope and "expanded_pages" in activity_scope:
            pages = activity_scope["expanded_pages"]
            if pages:
                return set(pages)
        if activity_scope and "start_page" in activity_scope and "end_page" in activity_scope:
            start = max(1, int(activity_scope.get("expanded_start_page", activity_scope["start_page"])))
            end = int(activity_scope.get("expanded_end_page", activity_scope["end_page"]))
            return set(range(start, end + 1))
        return set()  # An empty set imposes no restriction.


# Prompt builder

class PromptBuilder:

    MAX_SOURCE_CHARS = 100_000  # Maximum source-text characters
    MAX_TABLES_DIGEST_CHARS = 30_000  # Maximum table-enhancement characters

    # HTML table parsing regex, consistent with ActivityExtractorAgent
    TABLE_ROW_RE = re.compile(r"<tr\b[^>]*>.*?</tr>", re.IGNORECASE | re.DOTALL)
    TABLE_CELL_RE = re.compile(r"<t[dh]\b[^>]*>(.*?)</t[dh]>", re.IGNORECASE | re.DOTALL)

    def build_source_text(
        self, blocks: list[dict], activity_scope: Optional[dict] = None
    ) -> str:
        """Concatenate source text from layout_blocks, filtering pages by activity_scope."""
        scoped_pages = LayoutLoader.get_scoped_pages(activity_scope)

        # Group by page.
        pages: dict[int, list[str]] = {}
        for b in blocks:
            pi = b.get("page_index", 0)
            text = b.get("text", "")
            if text:
                if scoped_pages and pi not in scoped_pages:
                    continue
                pages.setdefault(pi, []).append(text)

        # Concatenate sections.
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
        """Extract structured content from tables on activity pages for prompt enhancement.
Consistent with ActivityExtractorAgent._build_tables_digest, always convert HTML to CSV with transposition detection and wrap it in [TABLE_START]/[TABLE_END]. This avoids raw HTML and image noise.
A table block can contain an image path, text markers, a caption, HTML table markup and a complex_table marker."""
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

            # Remove OCR noise: image paths and equation_inline markers, as in main-text processing.
            clean = re.sub(r"\bimages?/\S+\.(?:jpg|png|jpeg|webp)\b", "", text, flags=re.IGNORECASE)
            clean = re.sub(r"\bequation_inline\b", "", clean, flags=re.IGNORECASE)

            # Extract headings and descriptions by removing HTML tables, complex/simple_table markers and text markers.
            title = clean
            title = re.sub(r"<table>.*?</table>", "", title, flags=re.DOTALL)
            title = re.sub(r"\s*complex_table\s*\d+\s*$", "", title)
            title = re.sub(r"\s*simple_table\s*\d+\s*$", "", title)
            title = re.sub(r"(?i)\btext\b", " ", title)
            title = re.sub(r"\s+", " ", title).strip()

            # Always convert HTML to CSV, consistent with _build_full_document_text.
            table_content = ""
            table_start = clean.lower().find("<table")
            table_end = clean.lower().rfind("</table>")
            if table_start >= 0 and table_end > table_start:
                html_part = clean[table_start:table_end + len("</table>")]
                rows = self._html_table_to_rows(html_part)
                if len(rows) > 1:
                    csv_text = self._rows_to_csv(rows)
                    # Detect and transpose tables whose compounds are columns rather than rows.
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

    # HTML-to-CSV table helpers ported from ActivityExtractorAgent

    def _html_table_to_rows(self, text: str) -> list[list[str]]:
        """Parse an HTML table into a two-dimensional list."""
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
        """Remove HTML tags, unescape entities and collapse whitespace."""
        text = re.sub(r"<[^>]+>", " ", str(value or ""))
        text = html_lib.unescape(text)
        text = re.sub(r"\s+", " ", text).strip()
        return text

    @staticmethod
    def _rows_to_csv(rows: list[list[str]]) -> str:
        """Convert a two-dimensional list to comma-separated CSV with automatic quoting."""
        buf = StringIO()
        writer = csv.writer(buf)
        for row in rows:
            writer.writerow(["" if cell is None else str(cell) for cell in row])
        return buf.getvalue().strip()

    @staticmethod
    def _normalize_transposed_csv(csv_text: str) -> str:
        """Detect tables with compound column headers and convert them to one row per compound, matching ActivityExtractorAgent._normalize_transposed_csv."""
        lines = csv_text.replace("\r", "").strip().split("\n")
        if len(lines) < 2:
            return csv_text

        reader = csv.reader(StringIO(csv_text))
        all_rows = list(reader)
        if len(all_rows) < 2:
            return csv_text

        # Collect paragraphs beginning with Compound.
        sections: list[list[list[str]]] = []
        current: list[list[str]] = []
        header_found = False

        for row in all_rows:
            first_cell = (row[0].strip().lower() if row else "")
            if first_cell == "compound":
                if current and header_found:
                    sections.append(current)
                elif current and not header_found:
                    return csv_text  # Return non-transposed tables unchanged.
                current = [row]
                header_found = True
            elif header_found:
                current.append(row)

        if current and header_found:
            sections.append(current)

        if not sections:
            return csv_text

        # Check that column headers contain compound IDs such as 6m, 4a or 12b.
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

        # Transpose each compound column into a row containing metric=value entries.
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
        """Build the complete user prompt with the type-specific extraction schema and enhanced table summaries."""
        # Get the schema for the corresponding type.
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


# JSON parser

def parse_llm_json(raw: str) -> Optional[dict]:
    """Extract JSON from the raw LLM response."""
    raw = raw.strip()
    if not raw:
        return None

    # Parse directly.
    try:
        obj = json.loads(raw)
        if isinstance(obj, dict):
            return obj
    except Exception:
        pass

    # Extract a JSON code block.
    m = re.search(r"```(?:json)?\s*(\{.*?\})\s*```", raw, re.DOTALL)
    if m:
        try:
            return json.loads(m.group(1))
        except Exception:
            pass

    # Extract the outermost braces.
    first = raw.find("{")
    last = raw.rfind("}")
    if first >= 0 and last > first:
        try:
            return json.loads(raw[first:last + 1])
        except Exception:
            pass

    return None


# Verification engine

# Known ignored keys that are not type-specific activity fields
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
        self.loader = LayoutLoader(Path("."))  # Reset when run is called.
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
        """Verify all claims for one article."""
        summary = ArticleSummary(article_id=article_id, total=len(claims))
        results: list[VerificationResult] = []
        missing: list[MissingActivity] = []

        # Load source text.
        self.loader = LayoutLoader(layout_root)
        blocks, activity_scope = self.loader.load_layout_blocks(article_id)
        if not blocks:
            summary.error = "no_parse_layout"
            for c in claims:
                results.append(VerificationResult("UNCERTAIN", c.row_index, article_id))
                summary.uncertain += 1
            return results, missing, summary

        # Build source text and table summaries.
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

        # Call the LLM.
        user_prompt = self.prompt_builder.build_user_prompt(
            source_text, claims, type_route, tables_digest=tables_digest,
        )
        schema_info = TYPE_SCHEMA_MAP.get(type_route, TYPE_SCHEMA_MAP["unknown"])["label"]
        print(f"  [{article_id}] 发送 {len(claims)} 条 claims, type={type_route}({schema_info}), source={len(source_text)} chars, tables={table_count} ({scope_info}) ...")

        llm_response = self._call_llm_with_retry(user_prompt, article_id, source_text, claims)
        parsed = parse_llm_json(llm_response)

        if not parsed:
            # Mark all claims UNCERTAIN if JSON parsing fails.
            print(f"  [{article_id}] ⚠ JSON 解析失败，全部标为 UNCERTAIN")
            for c in claims:
                results.append(VerificationResult("UNCERTAIN", c.row_index, article_id))
                summary.uncertain += 1
            summary.error = "json_parse_failed"
            return results, missing, summary

        # Parse verdicts, supporting evidence objects with v/e keys and legacy plain strings.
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

        # Collect statistics.
        for r in results:
            if r.verdict == "CORRECT":
                summary.correct += 1
            elif r.verdict == "INCORRECT":
                summary.incorrect += 1
            elif r.verdict == "OUT_OF_SCOPE":
                summary.out_of_scope += 1
            else:
                summary.uncertain += 1

        # Parse missing records, including dynamic fields.
        missing_raw = parsed.get("missing", [])
        if isinstance(missing_raw, list):
            for m in missing_raw:
                if isinstance(m, dict):
                    # Base fields
                    compound_id = str(m.get("compound_id", ""))
                    compound_name = str(m.get("compound_name", ""))
                    target = str(m.get("target", ""))
                    metric = str(m.get("metric", ""))
                    value = str(m.get("value", ""))
                    pg = int(m.get("page", 0))
                    loc = str(m.get("location", ""))

                    # Treat all other keys returned by the LLM as type-specific dynamic fields.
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
        """Call the LLM with at most one retry."""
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


# CSV utilities

REQUIRED_COLUMNS = {
    "compound_id",
    "target",
    "metric",
    "extracted_value",
}
OPTIONAL_COLUMNS_FOR_VERIFICATION = {"article_id"}

# Keep column order consistent with HTML export, including type_route.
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
    """Extract the unit from extracted_value.
Examples: 0.94 +/- 0.02 uM -> uM; 12 nM -> nM; >10 uM -> uM; <0.002 -> empty."""
    ev = extracted_value.strip()
    if not ev:
        return ""
    # Remove an optional leading comparator and numeric value, including possible +/- uncertainty; the remainder is the unit.
    # Match an optional comparator, number, optional +/- number, and remainder.
    m = re.match(r"\s*(?:[<>]=?\s*)?[\d.]+\s*(?:[±]\s*[\d.]+\s*)?(.*)", ev)
    if m:
        return m.group(1).strip()
    return ev


def _extract_type_route(data: dict) -> str:
    """Read type_route from main_final_output_from_parse.json.
Lookup order: route_decision.type_route, article_type, then unknown."""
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
    """Build CSV from main_final_output_from_parse.json in layout_root subdirectories.
Expected layout: layout_root/<article>/main_final_output_from_parse.json and main_parse_layout_output.json."""
    if not layout_root.is_dir():
        print(f"❌ layout-root 目录不存在: {layout_root}")
        sys.exit(1)

    rows: list[dict] = []
    row_counter = 0

    # Collect all valid subdirectories.
    subdirs = sorted(
        [d for d in layout_root.iterdir() if d.is_dir()],
        key=lambda d: d.name,
    )

    # Filter using the --sample allowlist.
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
                # Emit one row for compounds without activity, consistent with HTML export.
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
    """Load CSV and return (rows, headers)."""
    text = csv_path.read_text(encoding="utf-8-sig")
    reader = csv.DictReader(StringIO(text))
    headers = reader.fieldnames or []
    rows = list(reader)
    return rows, headers


def validate_csv(headers: list[str], rows: list[dict]) -> list[str]:
    """Validate required CSV columns."""
    header_set = set(h.lower() for h in headers)
    errors = []

    for col in REQUIRED_COLUMNS:
        if col not in header_set:
            # Fuzzy match
            matched = [h for h in headers if col in h.lower()]
            if not matched:
                errors.append(f"缺少列: {col}")

    if "article_id" not in header_set:
        errors.append("缺少列: article_id（请在 CSV 中添加此列，标明每条词条所属的文章目录名）")

    return errors


def build_claims(rows: list[dict], headers: list[str]) -> tuple[list[Claim], set[int]]:
    """Build claims from CSV, skipping manual entries and marking rows with no in-scope activity.
Return (active_claims, no_in_scope_activity_row_indices). A row is empty when target, metric and extracted_value are all blank or whitespace."""
    header_lower = [h.lower() for h in headers]
    claims: list[Claim] = []
    skipped: set[int] = set()

    for idx, row in enumerate(rows):
        # Skip manual entries.
        is_manual = row.get("is_manual", "").strip()
        if is_manual == "是":
            continue

        # Map column names case-insensitively.
        get_val = lambda key: row.get(key, "") or row.get(
            next((h for h in headers if h.lower() == key.lower()), ""), ""
        )

        article_id = get_val("article_id").strip()
        if not article_id:
            continue

        target = get_val("target").strip()
        metric = get_val("metric").strip()
        extracted_value = get_val("extracted_value").strip()

        # When all three in-scope activity fields are empty, mark NO_IN_SCOPE_ACTIVITY without calling the LLM.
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
    """Save automatically generated merged CSV for provenance auditing."""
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
    """Write CSV with verification columns, one file per article."""
    if skipped_rows is None:
        skipped_rows = set()

    out_path = output_dir / f"{article_id}_verified.csv"
    new_headers = list(headers) + ["_verification", "_evidence"]

    # Merge LLM verification results with rows locally classified as having no in-scope activity.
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
    """Write missing activities, including compound_name, type_route and type-specific dynamic fields."""
    if not all_missing:
        return

    # Collect all extra keys in order of occurrence.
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
    """Write summary statistics."""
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

    # Append a summary row.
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


# Article-to-type_route lookup helpers

def build_article_type_map(
    rows: list[dict],
    headers: list[str],
    layout_root: Path,
    from_folders: bool = False,
) -> dict[str, str]:
    """Build article_id -> type_route. Prefer the CSV column, then main_final_output_from_parse.json in --from-folders mode, then unknown."""
    type_map: dict[str, str] = {}

    # Method 1: read the CSV type_route column.
    has_type_route_col = any(h.lower() == "type_route" for h in headers)
    if has_type_route_col:
        for row in rows:
            aid = row.get("article_id", "").strip()
            tr = row.get("type_route", "").strip()
            if aid and tr:
                type_map[aid] = tr

    # Method 2: in --from-folders mode, fall back to JSON when CSV lacks type_route.
    if from_folders:
        layout_root = Path(layout_root)
        for subdir in sorted(d for d in layout_root.iterdir() if d.is_dir()):
            aid = subdir.name
            if aid in type_map and type_map[aid] and type_map[aid] != "unknown":
                continue  # Prefer the existing CSV value.
            json_path = subdir / "main_final_output_from_parse.json"
            if json_path.exists():
                try:
                    data = json.loads(json_path.read_text(encoding="utf-8"))
                    tr = _extract_type_route(data)
                    type_map[aid] = tr
                except Exception:
                    pass

    # Supply defaults for article IDs without a mapping.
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
  # Standard mode: run from CSV
  python auxiliary_scripts/verify_activity_offline.py --csv all.csv --layout-root D:/data/output --dry-run
  python auxiliary_scripts/verify_activity_offline.py --csv all.csv --layout-root D:/data/output --sample 1,2

  # One-step mode: extract and verify directly from a folder
  python auxiliary_scripts/verify_activity_offline.py --from-folders --layout-root D:/data/output
  python auxiliary_scripts/verify_activity_offline.py --from-folders --layout-root D:/data/output --sample 1,2,3
  python auxiliary_scripts/verify_activity_offline.py --from-folders --layout-root D:/data/output --dry-run

  # Process only the first three articles (quick test; no article IDs needed)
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

    # Validate mutually exclusive arguments.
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

    # Two input-source routes
    if args.from_folders:
        print(f"📂 一键模式：从文件夹提取活性数据")
        print(f"   layout-root: {layout_root}")

        sample_set = None
        if args.sample:
            sample_set = set(s.strip() for s in args.sample.split(","))

        rows, headers = build_csv_from_json_folders(layout_root, sample_set)

        # Save intermediate CSV output.
        write_auto_generated_csv(output_dir, rows, headers)
    else:
        csv_path = Path(args.csv).resolve()
        if not csv_path.exists():
            print(f"❌ CSV 文件不存在: {csv_path}")
            sys.exit(1)

        print(f"📄 加载 CSV: {csv_path}")
        rows, headers = load_csv(csv_path)

    print(f"   共 {len(rows)} 行，{len(headers)} 列: {', '.join(headers[:10])}...")

    # Validate.
    errors = validate_csv(headers, rows)
    if errors:
        print("❌ CSV 校验失败:")
        for e in errors:
            print(f"   - {e}")
        sys.exit(1)

    # Build the article_id -> type_route mapping.
    article_type_map = build_article_type_map(rows, headers, layout_root, from_folders=args.from_folders)
    type_counts: dict[str, int] = {}
    for tr in article_type_map.values():
        type_counts[tr] = type_counts.get(tr, 0) + 1
    print(f"   文章类型分布: {', '.join(f'{k}({v})' for k, v in sorted(type_counts.items()))}")

    # Build claims.
    claims, all_skipped_rows = build_claims(rows, headers)
    print(
        f"   有效 claims: {len(claims)} 条, "
        f"NO_IN_SCOPE_ACTIVITY: {len(all_skipped_rows)} 条 (已跳过手动条目)"
    )

    # Group by article_id.
    by_article: dict[str, list[Claim]] = {}
    for c in claims:
        by_article.setdefault(c.article_id, []).append(c)

    # Group skipped rows by article for write_verified_csv.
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

    # Keep structure-only articles without in-scope activity claims so their scope status remains auditable.
    article_ids = sorted(set(by_article) | set(skipped_by_article))

    # Filter samples in legacy mode; the one-step mode already filters during build.
    if not args.from_folders and args.sample:
        filter_set = set(s.strip() for s in args.sample.split(","))
        article_ids = [a for a in article_ids if a in filter_set]
        if not article_ids:
            print(f"❌ 没有匹配的 sample: {args.sample}")
            sys.exit(1)

    # --limit processes at most N articles after sample filtering.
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

    # Initialize the engine.
    log_file = output_dir / "verification_log.jsonl"
    engine = VerificationEngine(
        model=args.model,
        dry_run=args.dry_run,
        log_file=log_file,
    )

    # Verify each article.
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

        # Record ontology-scope status without adding it to the claim-level accuracy denominator.
        skips_for_article = skipped_by_article.get(aid, set())
        summary.no_in_scope_activity = len(skips_for_article)
        summary.skip = len(skips_for_article)

        # Write this article's CSV rows, including dry runs so the column layout can be previewed.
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

    # Write the summary.
    write_summary_csv(output_dir, all_summaries)
    if not args.dry_run and all_missing:
        write_missing_csv(output_dir, all_missing)

    # Overall statistics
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
