"""Export three CSV views from main_final_output_from_parse.json without LLM calls.
compounds_smiles.csv: one compound/SMILES row per compound.
compounds_activity.csv: one row per activity.
compounds_merged.csv: activity rows with SMILES, including empty rows for compounds without activity.
Usage:
  python auxiliary_scripts/export_compounds_csv.py --input-root <batch-output-root> --output-dir <export-directory>
  python auxiliary_scripts/export_compounds_csv.py --input-root <...> --output-dir <...> --only smiles"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

SMILES_FIELDS = [
    "sample_id", "compound_id", "compound_name", "smiles",
    "smiles_source", "verification_status", "iupac_source", "activity_count",
]
ACTIVITY_FIELDS = [
    "sample_id", "compound_id", "compound_name",
    "target", "metric_name", "extracted_value", "unit", "page_index",
    "recruiting_protein", "cell_type", "notes",
]
MERGED_FIELDS = [
    "sample_id", "compound_id", "compound_name",
    "smiles", "smiles_source", "verification_status", "iupac_source",
    "target", "metric_name", "extracted_value", "unit", "page_index",
    "recruiting_protein", "cell_type", "notes",
]


def _clean(v: Any) -> str:
    return str(v).strip() if v is not None else ""


def load_samples(input_root: Path) -> list[tuple[str, Path]]:
    """Return (sample_id, final_json_path) pairs from a batch root or a single sample directory."""
    direct = input_root / "main_final_output_from_parse.json"
    if direct.exists():
        return [(input_root.name, direct)]
    samples: list[tuple[str, Path]] = []
    for d in sorted(p for p in input_root.iterdir() if p.is_dir()):
        fj = d / "main_final_output_from_parse.json"
        if fj.exists():
            samples.append((d.name, fj))
        else:
            print(f"[skip] {d.name}: 无 main_final_output_from_parse.json")
    return samples


def _activity_row(sample_id: str, comp: dict[str, Any], act: dict[str, Any]) -> dict[str, str]:
    metric = _clean(act.get("metric_name")) or _clean(act.get("header"))
    value = _clean(act.get("extracted_value")) or _clean(act.get("value"))
    page = act.get("page_index")
    return {
        "sample_id": sample_id,
        "compound_id": _clean(comp.get("compound_id")),
        "compound_name": _clean(comp.get("compound_name")),
        "target": _clean(act.get("target")),
        "metric_name": metric,
        "extracted_value": value,
        "unit": _clean(act.get("unit")),
        "page_index": "" if page is None else str(page),
        "recruiting_protein": _clean(act.get("recruiting_protein")),
        "cell_type": _clean(act.get("cell_type")),
        "notes": _clean(act.get("notes")),
    }


def export_sample(sample_id: str, final_json: Path) -> tuple[list, list, list]:
    data = json.loads(final_json.read_text(encoding="utf-8"))
    compounds = data.get("compounds", []) or []

    smiles_rows: list[dict[str, str]] = []
    activity_rows: list[dict[str, str]] = []
    merged_rows: list[dict[str, str]] = []

    for comp in compounds:
        if not isinstance(comp, dict):
            continue
        verification = comp.get("verification") or {}
        if not isinstance(verification, dict):
            verification = {}
        activities = comp.get("activities") or []

        base = {
            "sample_id": sample_id,
            "compound_id": _clean(comp.get("compound_id")),
            "compound_name": _clean(comp.get("compound_name")),
            "smiles": _clean(comp.get("smiles")),
            "smiles_source": _clean(verification.get("method")),
            "verification_status": _clean(verification.get("status")),
            "iupac_source": _clean(comp.get("iupac_source")),
        }
        smiles_rows.append({**base, "activity_count": len(activities)})

        if activities:
            for act in activities:
                if not isinstance(act, dict):
                    continue
                arow = _activity_row(sample_id, comp, act)
                activity_rows.append(arow)
                merged_rows.append({**base, **arow})
        else:
            # Keep one merged row with empty activity fields for compounds without activity, preserving SMILES coverage.
            empty_act = {k: "" for k in ACTIVITY_FIELDS if k not in base}
            merged_rows.append({**base, **empty_act})

    return smiles_rows, activity_rows, merged_rows


def write_csv(rows: list[dict], fields: list[str], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows({k: r.get(k, "") for k in fields} for r in rows)
    print(f"[ok] {path.name}: {len(rows)} 行")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="从 final 输出导出 化合物-SMILES / 化合物-活性 / 三联合并 CSV（离线，无 LLM）")
    parser.add_argument("--input-root", required=True, help="批量输出根目录（或单样本目录）")
    parser.add_argument("--output-dir", required=True, help="CSV 输出目录")
    parser.add_argument("--only", choices=["smiles", "activity", "merged"], default="",
                        help="只导出指定的一类（默认三类全部导出）")
    args = parser.parse_args()

    input_root = Path(args.input_root).resolve()
    if not input_root.is_dir():
        print(f"目录不存在: {input_root}")
        return 1

    samples = load_samples(input_root)
    if not samples:
        print(f"未找到任何 main_final_output_from_parse.json: {input_root}")
        return 1

    all_smiles: list[dict[str, str]] = []
    all_activity: list[dict[str, str]] = []
    all_merged: list[dict[str, str]] = []
    for sample_id, fj in samples:
        s, a, m = export_sample(sample_id, fj)
        all_smiles.extend(s)
        all_activity.extend(a)
        all_merged.extend(m)
        print(f"[done] {sample_id}: {len(s)} 化合物, {len(a)} 条活性")

    out_dir = Path(args.output_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f"\n共 {len(samples)} 个样本 -> {out_dir}")

    if args.only in ("", "smiles"):
        write_csv(all_smiles, SMILES_FIELDS, out_dir / "compounds_smiles.csv")
    if args.only in ("", "activity"):
        write_csv(all_activity, ACTIVITY_FIELDS, out_dir / "compounds_activity.csv")
    if args.only in ("", "merged"):
        write_csv(all_merged, MERGED_FIELDS, out_dir / "compounds_merged.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
