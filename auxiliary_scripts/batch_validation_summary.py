"""Summarize formula and m/z validation across output directories.
Recursively find final_structure_resolution_from_parse.json, count validation categories, and produce a terminal table plus an interactive HTML dashboard.

Usage:
  python auxiliary_scripts/batch_validation_summary.py folder1 folder2 -o summary.html
  python auxiliary_scripts/batch_validation_summary.py runs/* -o summary.html"""
from __future__ import annotations

import argparse
import json
import sys
from collections import OrderedDict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

# File matching patterns
JSON_PATTERNS = [
    "final_structure_resolution_from_parse.json",
    "final_structure_resolution.json",
    "structure_resolution_output.json",
    "final_structure_resolution_iupac.json",
]


def find_structure_json(folder: Path) -> Optional[Path]:
    """Recursively find structure-resolution JSON files in a directory."""
    folder = folder.resolve()
    if not folder.is_dir():
        return None

    # Exact match
    for pat in JSON_PATTERNS:
        candidate = folder / pat
        if candidate.is_file():
            return candidate

    # Search the steps/ subdirectory.
    steps = folder / "steps"
    if steps.is_dir():
        for pat in JSON_PATTERNS:
            candidate = steps / pat
            if candidate.is_file():
                return candidate

    # Search recursively, up to three levels.
    for f in folder.rglob("*.json"):
        name = f.name.lower()
        if any(pat.lower() in name for pat in JSON_PATTERNS):
            # Exclude main_final_output.
            if "main_final_output" in name:
                continue
            return f

    return None


# Validation classification logic
CATEGORY_LABELS = OrderedDict([
    ("dual_pass", "双通过"),
    ("formula_only", "仅Formula"),
    ("mz_only", "仅m/z"),
    ("neither_pass", "均未通过"),
    ("info_insufficient", "信息不足"),
])

CATEGORY_COLORS = {
    "dual_pass": "#22c55e",
    "formula_only": "#3b82f6",
    "mz_only": "#f59e0b",
    "neither_pass": "#ef4444",
    "info_insufficient": "#6b7280",
}


def _has_val(v: dict) -> bool:
    return bool(v) and ("formula_match" in v or "mz_pass" in v)


def classify_record(rec: dict) -> str:
    """Extract formula_match / mz_pass from a compound record and classify it."""
    val: dict = {}
    final = rec.get("final", {}) if isinstance(rec, dict) else {}

    # Path 1: final.validation
    fv = final.get("validation")
    if isinstance(fv, dict) and _has_val(fv):
        val = fv

    # Path 2: candidates (object)
    if not _has_val(val):
        cands = rec.get("candidates", {})
        if isinstance(cands, dict) and not isinstance(cands, list):
            for route in ("text_route", "ocr_route"):
                cv = cands.get(route, {})
                if isinstance(cv, dict) and _has_val(cv):
                    val = cv
                    break

    # Path 3: candidates (list)
    if not _has_val(val):
        carr = rec.get("candidates", [])
        if isinstance(carr, list):
            for c in carr:
                cv = c.get("validation") if isinstance(c, dict) else {}
                if isinstance(cv, dict) and _has_val(cv):
                    val = cv
                    break

    # Path 4: compound.validation
    if not _has_val(val):
        comp = rec.get("compound", {})
        if isinstance(comp, dict):
            cv = comp.get("validation", {})
            if isinstance(cv, dict) and _has_val(cv):
                val = cv

    # Path 5: record-level validation
    if not _has_val(val):
        rv = rec.get("validation", {})
        if isinstance(rv, dict) and _has_val(rv):
            val = rv

    fm = val.get("formula_match")
    mzp = val.get("mz_pass")
    fm = True if fm is True else (False if fm is False else None)
    mzp = True if mzp is True else (False if mzp is False else None)

    if fm is True and mzp is True:
        return "dual_pass"
    if fm is True and mzp is False:
        return "formula_only"
    if fm is False and mzp is True:
        return "mz_only"
    if fm is False and mzp is False:
        return "neither_pass"
    if fm is True and mzp is None:
        return "formula_only"
    if fm is None and mzp is True:
        return "mz_only"
    return "info_insufficient"


# Summary statistics
@dataclass
class FolderStats:
    folder_name: str
    json_file: str = ""
    total: int = 0
    counts: dict[str, int] = field(default_factory=lambda: {
        "dual_pass": 0, "formula_only": 0, "mz_only": 0,
        "neither_pass": 0, "info_insufficient": 0,
    })
    error: str = ""


def analyze_folder(folder: Path) -> FolderStats:
    """Analyze structure-resolution JSON in one directory."""
    fname = folder.name or str(folder)
    stats = FolderStats(folder_name=fname)

    json_path = find_structure_json(folder)
    if json_path is None:
        stats.error = "未找到结构解析 JSON"
        return stats

    stats.json_file = json_path.name
    try:
        with json_path.open("r", encoding="utf-8") as f:
            data = json.load(f)
    except (json.JSONDecodeError, OSError) as e:
        stats.error = f"JSON 解析失败: {e}"
        return stats

    records = []
    if isinstance(data, dict):
        records = data.get("records", []) or data.get("compounds", [])
    elif isinstance(data, list):
        records = data

    if not isinstance(records, list):
        stats.error = "JSON 中未找到 records 数组"
        return stats

    for rec in records:
        if not isinstance(rec, dict):
            continue
        cat = classify_record(rec)
        stats.counts[cat] += 1

    stats.total = sum(stats.counts.values())
    return stats


# Terminal table output
def print_terminal_table(all_stats: list[FolderStats]):
    """Print an aligned terminal table."""
    header = ["文件夹", "文件", "总数", "双通过", "仅Formula", "仅m/z", "均未通过", "信息不足", "备注"]
    rows = [header]

    for s in all_stats:
        rows.append([
            s.folder_name[:30],
            s.json_file or "—",
            str(s.total),
            str(s.counts["dual_pass"]),
            str(s.counts["formula_only"]),
            str(s.counts["mz_only"]),
            str(s.counts["neither_pass"]),
            str(s.counts["info_insufficient"]),
            s.error or "",
        ])

    # Totals row
    if len(all_stats) > 1:
        total_row = [
            "合计",
            "",
            str(sum(s.total for s in all_stats)),
            str(sum(s.counts["dual_pass"] for s in all_stats)),
            str(sum(s.counts["formula_only"] for s in all_stats)),
            str(sum(s.counts["mz_only"] for s in all_stats)),
            str(sum(s.counts["neither_pass"] for s in all_stats)),
            str(sum(s.counts["info_insufficient"] for s in all_stats)),
            "",
        ]
        rows.append(total_row)

    # Calculate column widths.
    col_widths = [max(len(str(row[i])) for row in rows) for i in range(len(header))]
    sep = "+" + "+".join("-" * (w + 2) for w in col_widths) + "+"

    # Print the table.
    print(sep)
    for i, row in enumerate(rows):
        print("| " + " | ".join(str(row[j]).ljust(col_widths[j]) for j in range(len(header))) + " |")
        if i == 0 or (i == len(rows) - 2 and len(all_stats) > 1):
            print(sep)
    print(sep)
    print(f"\n共 {len(all_stats)} 个文件夹，{sum(s.total for s in all_stats)} 个化合物")


# HTML dashboard
def generate_html_report(all_stats: list[FolderStats], output_path: Path):
    """Generate an interactive HTML dashboard."""
    # Prepare data.
    series: list[dict] = []
    grand = {k: 0 for k in CATEGORY_LABELS}
    grand_total = 0
    for s in all_stats:
        grand_total += s.total
        for k in CATEGORY_LABELS:
            grand[k] += s.counts[k]
        series.append({
            "name": s.folder_name,
            "file": s.json_file,
            "total": s.total,
            "counts": dict(s.counts),
            "error": s.error,
        })

    json_data = json.dumps({"series": series, "grand": grand, "grandTotal": grand_total}, ensure_ascii=False)

    html = f"""<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>多文件夹校验汇总</title>
<style>
:root {{
  --bg: #0f172a; --card-bg: #1e293b; --border: #334155;
  --text: #e2e8f0; --muted: #94a3b8; --accent: #38bdf8;
}}
* {{ box-sizing: border-box; margin: 0; padding: 0; }}
body {{ font-family: 'Segoe UI', system-ui, sans-serif; background: var(--bg); color: var(--text); min-height: 100vh; font-size: 14px; line-height: 1.5; padding: 24px; }}
.header {{ margin-bottom: 24px; }}
.header h1 {{ font-size: 20px; font-weight: 700; }}
.header p {{ color: var(--muted); font-size: 12px; margin-top: 4px; }}

/* Overview cards */
.overview {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(150px, 1fr)); gap: 10px; margin-bottom: 24px; }}
.ov-card {{ background: var(--card-bg); border: 1px solid var(--border); border-radius: 10px; padding: 14px 16px; text-align: center; }}
.ov-card .num {{ font-size: 28px; font-weight: 800; }}
.ov-card .lbl {{ font-size: 11px; color: var(--muted); margin-top: 2px; }}

/* Summary table */
.table-wrap {{ overflow-x: auto; margin-bottom: 24px; }}
table {{ width: 100%; border-collapse: collapse; background: var(--card-bg); border-radius: 10px; overflow: hidden; border: 1px solid var(--border); }}
th, td {{ padding: 10px 14px; text-align: left; font-size: 13px; white-space: nowrap; }}
th {{ background: rgba(51,65,85,0.5); font-weight: 600; font-size: 11px; color: var(--muted); text-transform: uppercase; letter-spacing: .5px; }}
td {{ border-top: 1px solid var(--border); }}
tr:hover td {{ background: rgba(56,189,248,0.05); }}
tr.total-row td {{ font-weight: 700; border-top: 2px solid var(--accent); }}
td.num {{ text-align: right; font-variant-numeric: tabular-nums; font-weight: 600; }}
td.error {{ color: #ef4444; font-size: 11px; }}
.dot {{ display: inline-block; width: 8px; height: 8px; border-radius: 50%; margin-right: 4px; }}
.cat-tag {{ display: inline-flex; align-items: center; gap: 3px; font-size: 11px; }}

/* Stacked bar chart */
.chart-wrap {{ margin-bottom: 24px; }}
.chart-wrap h2 {{ font-size: 15px; margin-bottom: 12px; }}
.chart-row {{ display: flex; align-items: center; gap: 8px; margin-bottom: 6px; }}
.chart-label {{ width: 160px; flex-shrink: 0; font-size: 12px; color: var(--muted); overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }}
.chart-label span {{ color: var(--text); }}
.chart-bar-wrap {{ flex: 1; height: 22px; border-radius: 4px; overflow: hidden; display: flex; background: rgba(0,0,0,0.3); min-width: 60px; }}
.chart-seg {{ height: 100%; transition: width .3s; position: relative; cursor: default; }}
.chart-seg:hover {{ filter: brightness(1.3); }}
.chart-count {{ width: 40px; flex-shrink: 0; font-size: 12px; text-align: right; font-weight: 600; }}

/* Legend */
.legend {{ display: flex; gap: 16px; flex-wrap: wrap; margin-bottom: 16px; }}
.legend-item {{ display: flex; align-items: center; gap: 4px; font-size: 11px; color: var(--muted); }}
.legend-item .dot {{ width: 10px; height: 10px; }}

.footer {{ text-align: center; color: var(--muted); font-size: 10px; margin-top: 32px; padding-top: 16px; border-top: 1px solid var(--border); }}
</style>
</head>
<body>
<div class="header">
  <h1>📊 Formula + m/z 校验批量汇总</h1>
  <p id="metaLine"></p>
</div>

<div class="overview" id="overview"></div>

<div class="legend">
  <div class="legend-item"><span class="dot" style="background:#22c55e"></span>双通过</div>
  <div class="legend-item"><span class="dot" style="background:#3b82f6"></span>仅Formula</div>
  <div class="legend-item"><span class="dot" style="background:#f59e0b"></span>仅m/z</div>
  <div class="legend-item"><span class="dot" style="background:#ef4444"></span>均未通过</div>
  <div class="legend-item"><span class="dot" style="background:#6b7280"></span>信息不足</div>
</div>

<div class="chart-wrap">
  <h2>各文件夹校验分布（堆叠柱状图）</h2>
  <div id="chart"></div>
</div>

<h2 style="font-size:15px;margin-bottom:12px">详细表格</h2>
<div class="table-wrap">
  <table>
    <thead><tr><th>文件夹</th><th>JSON文件</th><th>总数</th><th>双通过</th><th>仅Formula</th><th>仅m/z</th><th>均未通过</th><th>信息不足</th><th>备注</th></tr></thead>
    <tbody id="tbody"></tbody>
  </table>
</div>

<div class="footer">由 batch_validation_summary.py 自动生成</div>

<script>
const DATA = {json_data};

const COLORS = {json.dumps(CATEGORY_COLORS)};
const CATS = {json.dumps(list(CATEGORY_LABELS.keys()))};
const LABELS = {json.dumps(dict(CATEGORY_LABELS))};

(function() {{
  const d = DATA;
  const series = d.series;
  document.getElementById("metaLine").textContent =
    `${{series.length}} 个文件夹，合计 ${{d.grandTotal}} 个化合物`;

  // Overview
  const ov = document.getElementById("overview");
  let ovCards = `<div class="ov-card"><div class="num">${{d.grandTotal}}</div><div class="lbl">化合物总数</div></div>`;
  for (const cat of CATS) {{
    ovCards += `<div class="ov-card"><div class="num" style="color:${{COLORS[cat]}}">${{d.grand[cat]}}</div><div class="lbl">${{LABELS[cat]}}</div></div>`;
  }}
  ov.innerHTML = ovCards;

  // Chart
  const chart = document.getElementById("chart");
  const maxTotal = Math.max(1, ...series.map(s => s.total));
  let chartHTML = "";
  for (const s of series) {{
    chartHTML += `<div class="chart-row">
      <div class="chart-label" title="${{s.name}}"><span>${{s.name}}</span></div>
      <div class="chart-bar-wrap">`;
    if (s.total === 0) {{
      chartHTML += `<div class="chart-seg" style="width:100%;background:#334155"></div>`;
    }} else {{
      for (const cat of CATS) {{
        const pct = (s.counts[cat] / maxTotal * 100).toFixed(1);
        if (s.counts[cat] > 0) {{
          chartHTML += `<div class="chart-seg" style="width:${{pct}}%;background:${{COLORS[cat]}}" title="${{LABELS[cat]}}: ${{s.counts[cat]}}"></div>`;
        }}
      }}
    }}
    chartHTML += `</div>
      <div class="chart-count">${{s.total}}</div>
    </div>`;
  }}
  chart.innerHTML = chartHTML;

  // Table
  const tbody = document.getElementById("tbody");
  let rows = "";
  for (const s of series) {{
    rows += `<tr>
      <td>${{s.name}}</td>
      <td style="font-size:11px;color:var(--muted)">${{s.file||"—"}}</td>
      <td class="num">${{s.total}}</td>
      <td class="num" style="color:${{COLORS.dual_pass}}">${{s.counts.dual_pass}}</td>
      <td class="num" style="color:${{COLORS.formula_only}}">${{s.counts.formula_only}}</td>
      <td class="num" style="color:${{COLORS.mz_only}}">${{s.counts.mz_only}}</td>
      <td class="num" style="color:${{COLORS.neither_pass}}">${{s.counts.neither_pass}}</td>
      <td class="num" style="color:${{COLORS.info_insufficient}}">${{s.counts.info_insufficient}}</td>
      <td class="error">${{s.error||""}}</td>
    </tr>`;
  }}
  // Totals row
  if (series.length > 1) {{
    rows += `<tr class="total-row">
      <td><b>合计</b></td>
      <td></td>
      <td class="num">${{d.grandTotal}}</td>
      <td class="num">${{d.grand.dual_pass}}</td>
      <td class="num">${{d.grand.formula_only}}</td>
      <td class="num">${{d.grand.mz_only}}</td>
      <td class="num">${{d.grand.neither_pass}}</td>
      <td class="num">${{d.grand.info_insufficient}}</td>
      <td></td>
    </tr>`;
  }}
  tbody.innerHTML = rows;
}})();
</script>
</body>
</html>"""

    output_path.write_text(html, encoding="utf-8")
    print(f"\nHTML 报告已生成: {output_path}")


# Entry point
def is_run_folder(path: Path) -> bool:
    """Detect run directories containing runs/, steps/ or structure JSON files."""
    if (path / "steps").is_dir():
        return True
    if (path / "runs").is_dir():
        return True
    for pat in JSON_PATTERNS:
        if (path / pat).is_file():
            return True
    # Inspect one directory level recursively.
    for child in path.iterdir():
        if child.is_dir():
            for pat in JSON_PATTERNS:
                if (child / pat).is_file():
                    return True
            if (child / "steps").is_dir():
                return True
    return False


def expand_folders(paths: list[Path]) -> list[Path]:
    """Expand a directory into its children when it is not itself a run directory."""
    result: list[Path] = []
    for p in paths:
        if not p.exists():
            print(f"⚠ 跳过不存在的路径: {p}", file=sys.stderr)
            continue
        if p.is_file():
            print(f"⚠ 跳过非文件夹路径: {p}", file=sys.stderr)
            continue

        if is_run_folder(p):
            result.append(p)
        else:
            # Expand child directories when this is not a run directory.
            subs = sorted(
                [d for d in p.iterdir() if d.is_dir() and not d.name.startswith(".")],
                key=lambda d: _natural_key(d.name),
            )
            if subs:
                print(f"📁 {p.name}/ 不是运行文件夹，自动展开 {len(subs)} 个子目录")
                for sub in subs:
                    if is_run_folder(sub):
                        result.append(sub)
                    else:
                        # Inspect one further level: children may contain timestamped runs/ directories.
                        grand_subs = sorted(
                            [d for d in sub.iterdir() if d.is_dir() and not d.name.startswith(".")],
                            key=lambda d: _natural_key(d.name),
                        )
                        found = False
                        for gs in grand_subs:
                            if is_run_folder(gs):
                                result.append(gs)
                                found = True
                        if not found:
                            # Add the child directory directly; analyze_folder searches JSON recursively.
                            result.append(sub)
            else:
                result.append(p)
    return result


def _natural_key(s: str) -> list:
    """Natural sorting: 2 precedes 10."""
    import re
    return [int(c) if c.isdigit() else c.lower() for c in re.split(r"(\d+)", s)]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="批量统计多个运行文件夹的 Formula+m/z 校验分布",
    )
    parser.add_argument(
        "folders", nargs="+",
        help="运行输出文件夹路径（支持父目录自动展开子文件夹）",
    )
    parser.add_argument(
        "-o", "--output", default="validation_summary.html",
        help="HTML 报告输出路径 (默认: validation_summary.html)",
    )
    parser.add_argument(
        "-n", "--no-expand", action="store_true",
        help="禁用自动展开，严格按传入路径处理",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()

    # Collect and expand directories.
    raw_paths = [Path(f) for f in args.folders]
    if args.no_expand:
        expanded = [p for p in raw_paths if p.exists() and p.is_dir()]
    else:
        expanded = expand_folders(raw_paths)

    if not expanded:
        print("错误: 没有有效的文件夹可分析", file=sys.stderr)
        return 1

    all_stats: list[FolderStats] = []
    for folder in expanded:
        print(f"分析: {folder}")
        stats = analyze_folder(folder)
        all_stats.append(stats)

    if not all_stats:
        print("错误: 没有有效的文件夹可分析", file=sys.stderr)
        return 1

    print_terminal_table(all_stats)
    generate_html_report(all_stats, Path(args.output))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
