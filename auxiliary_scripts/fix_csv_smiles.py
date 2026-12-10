#!/usr/bin/env python
"""Rerun only CSV SMILES reconciliation against existing outputs.

Use after CSV encoding failures, corrections or additions; for standalone binding audits; or for batch repairs with optional CP-D/E checkpoint updates. This script reuses the current pipeline reconciliation policy.

Usage:
  # Preview one file.
  python auxiliary_scripts/fix_csv_smiles.py --input runs/xxx/final_output_from_parse.json --dry-run
  # Update in place with an automatic .bak backup.
  python auxiliary_scripts/fix_csv_smiles.py --input runs/xxx/final_output_from_parse.json --in-place
  # Write a new file.
  python auxiliary_scripts/fix_csv_smiles.py --input runs/xxx/final_output_from_parse.json -o fixed.json
  # Enable LLM fallback and checkpoint updates.
  python auxiliary_scripts/fix_csv_smiles.py -i final_output.json -o fixed.json --llm
  # Batch discovery of *_final_output_from_parse*.json with mirrored output.
  python auxiliary_scripts/fix_csv_smiles.py --input D:/data/batch --output D:/data/fixed --llm
  # Explicit CSV directory.
  python auxiliary_scripts/fix_csv_smiles.py -i final_output.json --sample-dir D:/data/article
  # Explicit ablation directory.
  python auxiliary_scripts/fix_csv_smiles.py -i final_output.json -o fixed.json --ablation-dir D:/data/article/steps/ablation_checkpoints
  # Disable checkpoint updates.
  python auxiliary_scripts/fix_csv_smiles.py -i final_output.json -o fixed.json --no-update-ablation"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

# Reuse the main pipeline CSV functions to ensure identical behavior.
from scripts.run_full_from_parse import (
    find_and_load_csv_smiles,
    apply_csv_smiles_overrides,
    _compact_final_output,
)


# Constants
FINAL_OUTPUT_GLOB = "*_final_output_from_parse*.json"
ABLATION_CP_TO_UPDATE = ("CP-D_csv_after", "CP-E_backfill_after")
ABLATION_SEARCH_MAX_PARENTS = 3

# Argument parsing


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="热修复：仅重新执行 CSV SMILES 权威绑定步骤",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
示例:
  python auxiliary_scripts/fix_csv_smiles.py --input runs/xxx/final_output_from_parse.json --dry-run
  python auxiliary_scripts/fix_csv_smiles.py --input runs/xxx/final_output_from_parse.json --in-place
  python auxiliary_scripts/fix_csv_smiles.py -i final_output.json -o fixed.json --llm
  python auxiliary_scripts/fix_csv_smiles.py --input D:/Test/JMC20_output --output D:/Test/JMC20_output --llm
        """,
    )
    parser.add_argument(
        "--input", "-i",
        required=True,
        help="已有的 final_output_from_parse.json 路径，或包含多个此类文件的目录（批量模式）",
    )
    parser.add_argument(
        "--output", "-o",
        default="",
        help="输出路径/目录（批量模式下为输出目录）",
    )
    parser.add_argument(
        "--in-place",
        action="store_true",
        help="原地覆盖输入文件（自动备份为 .bak），批量模式下禁用",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="预览模式：打印匹配摘要，不写任何文件",
    )
    parser.add_argument(
        "--sample-dir",
        default="",
        help="CSV 文件所在目录（默认从 JSON 的 source_pdf 字段推断）",
    )
    parser.add_argument(
        "--llm",
        action="store_true",
        help="启用 LLM 兜底识别 CSV 列（规则失败时调用 DeepSeek）",
    )
    parser.add_argument(
        "--update-ablation",
        action="store_true",
        default=True,
        help="自动更新消融实验 ablation_checkpoints 中的 CP-D/E 快照（默认开启）",
    )
    parser.add_argument(
        "--no-update-ablation",
        action="store_false",
        dest="update_ablation",
        help="禁用消融 checkpoint 更新",
    )
    parser.add_argument(
        "--ablation-dir",
        default="",
        help="手动指定 ablation_checkpoints 目录路径",
    )
    return parser.parse_args()


# File discovery


def discover_input_files(input_path: Path) -> list[Path]:
    """Find input JSON files: return a single supplied file or recursively scan a directory for *_final_output_from_parse*.json."""
    if input_path.is_file():
        return [input_path]
    if input_path.is_dir():
        files = sorted(input_path.rglob(FINAL_OUTPUT_GLOB))
        if not files:
            print(f"⚠ 在目录 {input_path} 中未找到匹配 '{FINAL_OUTPUT_GLOB}' 的文件")
        return files
    raise FileNotFoundError(f"输入路径不存在: {input_path}")


# JSON loading


def load_payload(input_path: Path) -> dict[str, Any]:
    """Load an existing final_output JSON file."""
    if not input_path.exists():
        raise FileNotFoundError(f"输入文件不存在: {input_path}")

    with open(input_path, "r", encoding="utf-8") as f:
        payload = json.load(f)

    if not isinstance(payload, dict):
        raise ValueError(f"输入文件不是有效的 JSON 对象: {input_path}")

    compounds = payload.get("compounds")
    if not isinstance(compounds, list):
        print(f"  ⚠ 'compounds' 字段不存在或非列表 (type={type(compounds).__name__})，"
              f"将视为空列表")
        payload["compounds"] = []

    return payload


# Directory inference


def resolve_sample_dir(payload: dict[str, Any], cli_sample_dir: str) -> Path | None:
    """Infer the directory containing CSV files."""
    if cli_sample_dir:
        d = Path(cli_sample_dir).resolve()
        if not d.is_dir():
            raise NotADirectoryError(f"指定的 --sample-dir 不存在: {d}")
        return d

    # Infer from source_pdf.
    source_pdf = payload.get("source_pdf", "")
    if source_pdf:
        sample_dir = Path(source_pdf).resolve().parent
        if sample_dir.is_dir():
            return sample_dir
        print(f"  ⚠ source_pdf 所指目录不存在: {sample_dir}")

    print("  ❌ 无法推断 sample_dir。请使用 --sample-dir 手动指定。")
    return None


def resolve_sample_dir_for_batch(
    input_path: Path, cli_sample_dir: str, payload: dict[str, Any] | None = None
) -> Path | None:
    """Infer sample_dir in batch mode, preferring payload.source_pdf and then the input file's parent."""
    if cli_sample_dir:
        d = Path(cli_sample_dir).resolve()
        return d if d.is_dir() else None

    # Infer from the payload.
    if payload:
        result = resolve_sample_dir(payload, "")
        if result:
            return result

    # Fallback to the input file's parent, a common batch layout.
    candidate = input_path.parent
    if any(candidate.glob("*.csv")):
        return candidate

    return None


def find_ablation_dir(input_path: Path, cli_ablation_dir: str) -> Path | None:
    """Locate ablation_checkpoints in priority order:
1. Explicit --ablation-dir.
2. input_parent/ablation_checkpoints/.
3. input_parent/steps/ablation_checkpoints/.
4. Ancestor search for **/steps/ablation_checkpoints/."""
    if cli_ablation_dir:
        d = Path(cli_ablation_dir).resolve()
        if d.is_dir():
            return d
        print(f"  ⚠ --ablation-dir 指定目录不存在: {d}")
        return None

    parent = input_path.parent

    # Strategies 1-2: sibling directories.
    for sub in ("ablation_checkpoints", "steps/ablation_checkpoints"):
        candidate = parent / sub
        if candidate.is_dir():
            return candidate

    # Strategy 3: search ancestors for **/steps/ablation_checkpoints/.
    for ancestor in input_path.parents[:ABLATION_SEARCH_MAX_PARENTS]:
        for steps_dir in ancestor.glob("**/steps/ablation_checkpoints"):
            if steps_dir.is_dir():
                return steps_dir

    return None


# LLM client


def build_llm_client() -> Any | None:
    """Create an LLM client only when --llm is enabled."""
    try:
        from medchem_scout.config.settings import Settings
        from medchem_scout.clients.llm_client import QwenLLMClient

        settings = Settings()
        if settings.dashscope_api_key:
            return QwenLLMClient(settings)
    except Exception as exc:
        print(f"  ⚠ 无法初始化 LLM 客户端: {exc}")
    return None


# Update ablation checkpoints.


def update_ablation_checkpoints(
    ablation_dir: Path,
    csv_bindings: dict[str, str],
    dry_run: bool = False,
) -> dict[str, int]:
    """Apply the same CSV reconciliation to CP-D/E files in ablation_checkpoints.
Return {checkpoint_name: overridden_count}; -1 indicates an update failure."""
    results: dict[str, int] = {}

    for cp_name in ABLATION_CP_TO_UPDATE:
        cp_path = ablation_dir / f"{cp_name}.json"
        if not cp_path.exists():
            continue

        try:
            cp_payload = load_payload(cp_path)
            compounds = cp_payload.get("compounds", [])
            if not compounds:
                results[cp_name] = 0
                continue

            updated, cp_diag = apply_csv_smiles_overrides(
                [dict(c) if isinstance(c, dict) else c for c in compounds],
                csv_bindings,
            )

            overridden = cp_diag.get("overridden", 0)
            if overridden > 0 or not dry_run:
                with_smiles = sum(1 for c in updated if str(c.get("smiles", "") or "").strip())
                total = len(updated)
                cp_payload["compounds"] = updated
                cp_payload["summary"] = {
                    "total_compounds": total,
                    "with_smiles": with_smiles,
                    "smiles_rate": round(with_smiles / max(total, 1), 4),
                }

                if not dry_run:
                    backup = cp_path.with_suffix(cp_path.suffix + ".bak")
                    shutil.copy2(cp_path, backup)
                    cp_path.write_text(
                        json.dumps(cp_payload, ensure_ascii=False, indent=2),
                        encoding="utf-8",
                    )

            results[cp_name] = overridden

        except Exception as exc:
            print(f"  ⚠ 更新消融 checkpoint {cp_name} 失败: {exc}")
            results[cp_name] = -1

    return results


# Summary output


def summarize_diff(
    before: list[dict[str, Any]],
    after: list[dict[str, Any]],
    diag: dict[str, Any],
    label: str = "CSV SMILES 覆盖",
) -> None:
    """Print a before/after summary of CSV processing."""
    overridden = diag.get("overridden", 0)

    print(f"\n  {'─' * 56}")
    print(f"  📊 {label}")
    print(f"  {'─' * 56}")
    print(f"    CSV 条目数:        {diag.get('csv_entries', 0)}")
    print(f"    检查化合物数:      {diag.get('compounds_checked', len(before))}")
    print(f"    覆盖/修正数:       {overridden}")

    if overridden > 0:
        print(f"\n    变更明细:")
        print(f"    {'Compound ID':<24} {'SMILES (旧)':<40} {'SMILES (新)':<40}")
        print(f"    {'-'*24} {'-'*40} {'-'*40}")
        shown = 0
        for b, a in zip(before, after):
            if not isinstance(b, dict) or not isinstance(a, dict):
                continue
            b_smi = str(b.get("smiles", "") or "").strip()
            a_smi = str(a.get("smiles", "") or "").strip()
            if b_smi != a_smi:
                cid = str(a.get("compound_id", "") or "")[:22]
                b_short = b_smi[:38] + ".." if len(b_smi) > 40 else b_smi
                a_short = a_smi[:38] + ".." if len(a_smi) > 40 else a_smi
                status = "新增" if not b_smi else "覆盖"
                print(f"    [{status}] {cid:<20} {b_short:<40} {a_short:<40}")
                shown += 1
                if shown >= 30:
                    remaining = overridden - shown
                    if remaining > 0:
                        print(f"    ... 还有 {remaining} 条变更未显示")
                    break
    else:
        print(f"\n    ✅ 无需变更（CSV 绑定与现有 SMILES 一致或无绑定可匹配）")


# Single-file processing


def process_one_file(
    input_path: Path,
    output_path: Path | None,
    args: argparse.Namespace,
    llm_client: Any | None,
    file_index: int = 0,
    total_files: int = 1,
) -> int:
    """Process one final_output JSON file. Return overridden_count; zero means no change or failure."""
    prefix = f"[{file_index}/{total_files}]" if total_files > 1 else ""

    payload = load_payload(input_path)

    # Infer the CSV directory.
    sample_dir = resolve_sample_dir(payload, args.sample_dir)
    if sample_dir is None and total_files > 1:
        # In batch mode, fall back to inference from the input file's parent.
        sample_dir = resolve_sample_dir_for_batch(input_path, args.sample_dir, payload)
    if sample_dir is None:
        return 0

    print(f"\n{prefix} 📁 {input_path.name}")
    print(f"    CSV 目录:  {sample_dir}")
    print(f"    化合物数:  {len(payload.get('compounds', []))}")

    # Scan CSV files.
    compounds_before = [dict(c) if isinstance(c, dict) else c
                        for c in payload.get("compounds", [])]

    csv_bindings = find_and_load_csv_smiles(
        sample_dir,
        llm_client=llm_client,
        debug_output=sample_dir / "csv_smiles_raw_bindings.json" if not args.dry_run else None,
    )

    if not csv_bindings:
        print(f"    ⚠ 未找到有效的 CSV Compound→SMILES 绑定")
        payload["csv_smiles_diagnostics"] = {
            "stage": "csv_smiles_override",
            "note": "fix_csv_smiles: no CSV bindings found",
            "sample_dir": str(sample_dir.resolve()),
        }
        if not args.dry_run:
            _do_save(payload, input_path, output_path, args, prefix)
        return 0

    print(f"    ✅ 从 CSV 提取到 {len(csv_bindings)} 条绑定")

    # Apply overrides.
    updated_compounds, csv_diag = apply_csv_smiles_overrides(compounds_before, csv_bindings)
    _compact_final_output(updated_compounds)
    payload["compounds"] = updated_compounds
    payload["csv_smiles_diagnostics"] = csv_diag

    overridden = csv_diag.get("overridden", 0)
    summarize_diff(compounds_before, updated_compounds, csv_diag)

    # Save the main output.
    if not args.dry_run:
        _do_save(payload, input_path, output_path, args, prefix)

    # Update ablation checkpoints.
    if args.update_ablation and csv_bindings:
        ablation_dir = find_ablation_dir(input_path, args.ablation_dir)
        if ablation_dir:
            print(f"\n    🔬 消融 Checkpoint 目录: {ablation_dir}")
            cp_results = update_ablation_checkpoints(ablation_dir, csv_bindings, dry_run=args.dry_run)
            for cp_name, count in cp_results.items():
                if count > 0:
                    print(f"      ✅ {cp_name}: {count} 条 SMILES 已更新")
                elif count == 0:
                    print(f"      ✅ {cp_name}: 无需更新")
                else:
                    print(f"      ❌ {cp_name}: 更新失败")
        elif overridden > 0:
            print(f"\n    ⚠ 未找到 ablation_checkpoints/ 目录，跳过消融更新")
            print(f"      (可使用 --ablation-dir 手动指定)")

    return overridden


def _do_save(
    payload: dict[str, Any],
    input_path: Path,
    output_path: Path | None,
    args: argparse.Namespace,
    prefix: str = "",
) -> None:
    """Save the output file."""
    if output_path:
        final_output = output_path
    elif args.in_place:
        backup = input_path.with_suffix(input_path.suffix + ".bak")
        if not backup.exists():
            shutil.copy2(input_path, backup)
            print(f"{prefix} 📦 备份: {backup.name}")
        final_output = input_path
    else:
        print(f"{prefix} ❌ 请指定 --output 或 --in-place")
        sys.exit(1)

    final_output.parent.mkdir(parents=True, exist_ok=True)
    final_output.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(f"{prefix} ✅ 已写入: {final_output}")


# Main entry point


def main() -> int:
    args = parse_args()

    input_path = Path(args.input).resolve()
    files = discover_input_files(input_path)

    if not files:
        print("❌ 未找到任何需要处理的文件")
        return 1

    is_batch = len(files) > 1 or input_path.is_dir()
    total = len(files)

    # Validate batch-mode arguments.
    if is_batch and args.in_place:
        print("❌ 批量模式下不支持 --in-place，请使用 --output 指定输出目录")
        return 1

    # Resolve outputs.
    output_root: Path | None = None
    if args.output:
        output_root = Path(args.output).resolve()
        if is_batch:
            output_root.mkdir(parents=True, exist_ok=True)

    # Create the LLM client once.
    llm_client = build_llm_client() if args.llm else None
    if args.llm and llm_client is None:
        print("⚠ 未检测到有效的 LLM 配置，将仅使用规则匹配")

    if is_batch:
        print(f"🔍 批量模式: 发现 {total} 个文件")
        if output_root:
            print(f"📂 输出目录: {output_root}")

    # Process inputs.
    total_overridden = 0
    total_processed = 0

    for i, file_path in enumerate(files, 1):
        # Determine the output path.
        if is_batch and output_root:
            rel = file_path.parent.relative_to(input_path) if input_path.is_dir() else Path(".")
            out_dir = output_root / rel
            out_dir.mkdir(parents=True, exist_ok=True)
            output_path = out_dir / "final_output_fixed.json"
        elif args.output:
            output_path = Path(args.output).resolve()
        else:
            output_path = None

        overridden = process_one_file(
            input_path=file_path,
            output_path=output_path,
            args=args,
            llm_client=llm_client,
            file_index=i,
            total_files=total,
        )
        if overridden > 0:
            total_overridden += overridden
        total_processed += 1

    # Summary
    print(f"\n{'=' * 60}")
    print(f"🎯 处理完成: {total_processed} 个文件, 共覆盖 {total_overridden} 条 SMILES")
    if args.dry_run:
        print(f"🔍 [DRY-RUN] 未写入任何文件。去掉 --dry-run 执行实际修复。")
    print(f"{'=' * 60}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
