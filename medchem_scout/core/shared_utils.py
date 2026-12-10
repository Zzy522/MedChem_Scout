"""Shared utility functions used across multiple modules in the MedChem Agent project."""

from __future__ import annotations

import shutil
from pathlib import Path
from typing import Any


ASSET_DIR_NAMES = ("paddle_assets", "images", "imgs")


def _dedupe(items: list[str]) -> list[str]:
    """Deduplicate strings while retaining insertion order."""
    seen: set[str] = set()
    out: list[str] = []
    for item in items:
        if item in seen:
            continue
        seen.add(item)
        out.append(item)
    return out


def _copy_tree_files(src: Path, dst: Path) -> int:
    """Copy all files recursively to the destination and return the file count."""
    copied = 0
    if not src.exists() or not src.is_dir():
        return copied
    for item in src.rglob("*"):
        if not item.is_file():
            continue
        rel = item.relative_to(src)
        target = dst / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(item, target)
        copied += 1
    return copied


def sync_parse_assets(source_run_dir: Path, target_run_dir: Path) -> dict[str, Any]:
    """Copy parsing assets, including paddle_assets/images/imgs, from source_run_dir to target_run_dir and return diagnostics."""
    diagnostics: dict[str, Any] = {
        "source_run_dir": str(source_run_dir),
        "target_run_dir": str(target_run_dir),
        "status": "",
        "copied_dirs": [],
        "copied_files": 0,
        "warnings": [],
    }

    if source_run_dir.resolve() == target_run_dir.resolve():
        diagnostics["status"] = "same_run_dir"
        return diagnostics

    copied_dirs: list[str] = []
    copied_files = 0
    for name in ASSET_DIR_NAMES:
        src = source_run_dir / name
        if not src.exists() or not src.is_dir():
            continue
        dst = target_run_dir / name
        copied = _copy_tree_files(src=src, dst=dst)
        if copied > 0:
            copied_dirs.append(name)
            copied_files += copied

    diagnostics["copied_dirs"] = copied_dirs
    diagnostics["copied_files"] = copied_files
    diagnostics["status"] = "copied" if copied_dirs else "no_assets_found"
    if not copied_dirs:
        diagnostics["warnings"].append("from_parse_assets_not_found")
    return diagnostics
