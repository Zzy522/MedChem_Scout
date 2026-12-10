#!/usr/bin/env python3
"""Batch-backfill recruiting_protein / cell_type into main_final_output_from_parse.json.

Read degrader table responses from runs/*/steps/full_llm_logs.jsonl and match compound_id to compounds[].activities[]. Use this to recover fields omitted by older extraction code without rerunning extraction.

Usage:
  # Scan all article directories.
  python auxiliary_scripts/backfill_recruiting_protein.py --root D:/Work/YJS/Agent/Test_pdf/JMC10_output
  # Process one article.
  python auxiliary_scripts/backfill_recruiting_protein.py --root D:/Work/YJS/Agent/Test_pdf/JMC10_output --sample 9
  # Preview without writing.
  python auxiliary_scripts/backfill_recruiting_protein.py --root ... --dry-run"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

# Use UTF-8 on the Windows console to avoid GBK encoding errors for emoji.
if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")


def find_latest_run(runs_dir: Path) -> Path | None:
    """Find the latest run under runs/, sorting timestamp-based directory names."""
    if not runs_dir.is_dir():
        return None
    run_dirs = sorted(
        [d for d in runs_dir.iterdir() if d.is_dir() and not d.name.startswith("_")],
        key=lambda d: d.name,
        reverse=True,
    )
    return run_dirs[0] if run_dirs else None


def extract_degrader_mapping(jsonl_path: Path) -> dict[str, dict[str, str]]:
    """Read compound_id -> recruiting_protein/cell_type mappings from degrader responses in full_llm_logs.jsonl.
Only process schemas containing recruiting_protein. Return a dictionary such as {compound_id: {recruiting_protein: CRBN, cell_type: HEK293T}}."""
    mapping: dict[str, dict[str, str]] = {}
    if not jsonl_path.exists():
        return mapping

    with jsonl_path.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            try:
                entry = json.loads(line)
            except json.JSONDecodeError:
                continue

            parsed = entry.get("parsed_json") or {}
            if not isinstance(parsed, dict):
                continue

            columns = parsed.get("columns")
            rows = parsed.get("rows")
            if not columns or not rows or not isinstance(columns, list):
                continue

            col_lower = [str(c).strip().lower() for c in columns]
            if "recruiting_protein" not in col_lower:
                continue

            col_idx = {name: i for i, name in enumerate(col_lower)}
            rp_idx = col_idx.get("recruiting_protein")
            ct_idx = col_idx.get("cell_type")
            cid_idx = col_idx.get("compound_id")
            cname_idx = col_idx.get("compound_name")

            for row in rows:
                if not isinstance(row, list):
                    continue
                compound_id = ""
                if cid_idx is not None and cid_idx < len(row):
                    compound_id = str(row[cid_idx] or "").strip()
                if not compound_id and cname_idx is not None and cname_idx < len(row):
                    compound_id = str(row[cname_idx] or "").strip()
                if not compound_id:
                    continue

                recruiting = ""
                if rp_idx is not None and rp_idx < len(row):
                    recruiting = str(row[rp_idx] or "").strip()
                cell_type = ""
                if ct_idx is not None and ct_idx < len(row):
                    cell_type = str(row[ct_idx] or "").strip()

                if recruiting or cell_type:
                    existing = mapping.get(compound_id, {})
                    if recruiting:
                        existing["recruiting_protein"] = recruiting
                    if cell_type:
                        existing["cell_type"] = cell_type
                    mapping[compound_id] = existing

    return mapping


def backfill_article(article_dir: Path, dry_run: bool = False) -> dict:
    """Backfill recruiting_protein / cell_type for one article and return statistics."""
    stats: dict = {
        "article_id": article_dir.name,
        "degrader": False,
        "compounds_total": 0,
        "activities_backfilled": 0,
        "skipped": False,
        "reason": "",
    }

    json_path = article_dir / "main_final_output_from_parse.json"
    if not json_path.exists():
        stats["skipped"] = True
        stats["reason"] = "无 main_final_output_from_parse.json"
        return stats

    try:
        data = json.loads(json_path.read_text(encoding="utf-8"))
    except Exception as e:
        stats["skipped"] = True
        stats["reason"] = f"JSON 解析失败: {e}"
        return stats

    type_route = ""
    route_decision = data.get("route_decision", {})
    if isinstance(route_decision, dict):
        type_route = route_decision.get("type_route", "") or ""
    if not type_route:
        type_route = data.get("article_type", "") or ""

    if type_route != "degrader":
        stats["skipped"] = True
        stats["reason"] = f"type_route={type_route}（非 degrader）"
        return stats

    stats["degrader"] = True

    runs_dir = article_dir / "runs"
    latest_run = find_latest_run(runs_dir)
    if latest_run is None:
        stats["skipped"] = True
        stats["reason"] = "无 runs/ 目录"
        return stats

    jsonl_path = latest_run / "steps" / "full_llm_logs.jsonl"
    mapping = extract_degrader_mapping(jsonl_path)
    if not mapping:
        stats["skipped"] = True
        stats["reason"] = f"jsonl 中未找到 degrader 表格数据"
        return stats

    compounds = data.get("compounds", [])
    stats["compounds_total"] = len(compounds)

    for compound in compounds:
        if not isinstance(compound, dict):
            continue
        cid = str(compound.get("compound_id", "") or "").strip()
        cname = str(compound.get("compound_name", "") or "").strip()
        meta = mapping.get(cid) or mapping.get(cname)
        if not meta:
            continue

        rp = meta.get("recruiting_protein", "")
        ct = meta.get("cell_type", "")

        # Backfill each activity record.
        activities = compound.get("activities", [])
        for act in activities:
            if not isinstance(act, dict):
                continue
            if rp and not act.get("recruiting_protein"):
                act["recruiting_protein"] = rp
                stats["activities_backfilled"] += 1
            if ct and not act.get("cell_type"):
                act["cell_type"] = ct

        # Also retain metadata on the compound, including compounds without activities.
        if rp and not compound.get("recruiting_protein"):
            compound["recruiting_protein"] = rp
        if ct and not compound.get("cell_type"):
            compound["cell_type"] = ct

    if not dry_run and stats["activities_backfilled"] > 0:
        json_path.write_text(
            json.dumps(data, ensure_ascii=False, indent=2),
            encoding="utf-8",
        )

    stats["mapping_count"] = len(mapping)
    return stats


def main():
    parser = argparse.ArgumentParser(
        description="批量回填 recruiting_protein / cell_type（从 LLM 日志回填到已生成的 JSON）"
    )
    parser.add_argument("--root", required=True, help="文章根目录（含数字子目录）")
    parser.add_argument("--sample", help="只处理指定文章目录名（如 9）")
    parser.add_argument("--dry-run", action="store_true", help="预览不写入")
    args = parser.parse_args()

    root = Path(args.root)
    if not root.is_dir():
        print(f"❌ 根目录不存在: {root}")
        sys.exit(1)

    if args.sample:
        subdirs = [root / args.sample]
        if not subdirs[0].is_dir():
            print(f"❌ 文章目录不存在: {subdirs[0]}")
            sys.exit(1)
    else:
        subdirs = sorted(
            [d for d in root.iterdir() if d.is_dir()],
            key=lambda d: d.name,
        )

    print(f"\n{'='*60}")
    print(f"批量回填 recruiting_protein / cell_type")
    print(f"根目录: {root}")
    print(f"文章数: {len(subdirs)}")
    print(f"模式: {'预览 (dry-run)' if args.dry_run else '写入'}")
    print(f"{'='*60}\n")

    total_backfilled = 0
    degrader_count = 0
    for subdir in subdirs:
        stats = backfill_article(subdir, dry_run=args.dry_run)
        if stats["skipped"]:
            print(f"  ⚠ [{stats['article_id']}] 跳过: {stats['reason']}")
            continue
        if stats["degrader"]:
            degrader_count += 1
        status = "✅" if stats["activities_backfilled"] > 0 else "—"
        print(
            f"  {status} [{stats['article_id']}] degrader, "
            f"化合物={stats['compounds_total']}, "
            f"映射={stats.get('mapping_count', 0)}, "
            f"回填活性={stats['activities_backfilled']}"
        )
        total_backfilled += stats["activities_backfilled"]

    print(f"\n{'='*60}")
    print(f"完成: {degrader_count} 篇 degrader 文章, 共回填 {total_backfilled} 条 activity")
    if args.dry_run:
        print("（预览模式，未写入文件）")
    print(f"{'='*60}\n")


if __name__ == "__main__":
    main()
