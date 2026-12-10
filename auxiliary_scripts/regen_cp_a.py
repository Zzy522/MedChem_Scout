#!/usr/bin/env python
"""Rebuild CP-A snapshots from existing OPSIN files without rerunning the pipeline.
Find steps directories containing ablation_checkpoints, read sibling input.txt / output.txt / unresolved_reasons.json / pubchem_hit.json, and call the corrected _snapshot_cp_a_opsin_only(). Replace CP-A_opsin_only.json with an automatic .bak backup.
Usage:
  python auxiliary_scripts/regen_cp_a.py D:/Work/YJS/Agent/Test_pdf/JMC20_output
  python auxiliary_scripts/regen_cp_a.py D:/Work/YJS/Agent/Test_pdf/JMC20_output --dry-run"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.run_staged_structure_resolution import _snapshot_cp_a_opsin_only


def find_steps_dirs(root: Path) -> list[Path]:
    """Recursively find steps directories containing ablation_checkpoints/."""
    return sorted(p.parent for p in root.rglob("ablation_checkpoints") if p.is_dir())


def regen_one(steps_dir: Path, dry_run: bool) -> bool:
    """Rebuild CP-A for one steps directory; return whether required files were found."""
    needed = ["input.txt", "unresolved_reasons.json", "pubchem_hit.json"]
    missing = [f for f in needed if not (steps_dir / f).exists()]
    # output.txt may be absent after OPSIN failure; _snapshot handles this and does not require the file.

    cp_path = steps_dir / "ablation_checkpoints" / "CP-A_opsin_only.json"
    if not cp_path.exists():
        print(f"  ⚠ {steps_dir}: 无现有 CP-A，跳过")
        return False

    if missing:
        print(f"  ⚠ {steps_dir}: 缺少 {missing}，跳过")
        return False

    # Back up the original CP-A.
    if not dry_run:
        backup = cp_path.with_suffix(cp_path.suffix + ".bak")
        if not backup.exists():
            shutil.copy2(cp_path, backup)

    # Read the original CP-A with_smiles value for comparison.
    try:
        old = json.loads(cp_path.read_text(encoding="utf-8"))
        old_with = old.get("summary", {}).get("with_smiles", "?")
    except Exception:
        old_with = "?"

    # Rebuild using the corrected function.
    _snapshot_cp_a_opsin_only(
        input_txt=steps_dir / "input.txt",
        output_txt=steps_dir / "output.txt",
        unresolved_records=json.loads(
            (steps_dir / "unresolved_reasons.json").read_text(encoding="utf-8")
        ).get("records", []),
        pubchem_hit_path=steps_dir / "pubchem_hit.json",
        output_dir=steps_dir,
    )

    # Read and compare the new CP-A.
    try:
        new = json.loads(cp_path.read_text(encoding="utf-8"))
        new_with = new.get("summary", {}).get("with_smiles", "?")
    except Exception:
        new_with = "?"

    tag = "[DRY-RUN] " if dry_run else ""
    print(f"  {tag}✅ {steps_dir.relative_to(steps_dir.anchor)}: "
          f"with_smiles {old_with} → {new_with}")
    return True


def main() -> int:
    parser = argparse.ArgumentParser(description="免重跑重建 CP-A 快照")
    parser.add_argument("root", help="输出根目录（如 JMC20_output）")
    parser.add_argument("--dry-run", action="store_true", help="预览不写文件")
    args = parser.parse_args()

    root = Path(args.root).resolve()
    if not root.is_dir():
        print(f"❌ 目录不存在: {root}")
        return 1

    steps_dirs = find_steps_dirs(root)
    print(f"🔍 发现 {len(steps_dirs)} 个 ablation_checkpoints 目录\n")

    count = 0
    for sd in steps_dirs:
        if regen_one(sd, args.dry_run):
            count += 1

    print(f"\n{'='*50}")
    print(f"🎯 重建完成: {count}/{len(steps_dirs)} 个目录")
    if args.dry_run:
        print("🔍 [DRY-RUN] 未写入文件，去掉 --dry-run 执行实际重建")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""
# Preview first
python auxiliary_scripts/regen_cp_a.py D:\Work\YJS\Agent\Test_pdf\JMC20_output --dry-run

# Execute after checking the preview
python auxiliary_scripts/regen_cp_a.py D:\Work\YJS\Agent\Test_pdf\JMC20_output

# Repeat for JMC10/30/40
python auxiliary_scripts/regen_cp_a.py D:\Work\YJS\Agent\Test_pdf\JMC10_output
python auxiliary_scripts/regen_cp_a.py D:\Work\YJS\Agent\Test_pdf\JMC30_output
python auxiliary_scripts/regen_cp_a.py D:\Work\YJS\Agent\Test_pdf\JMC40_output

"""