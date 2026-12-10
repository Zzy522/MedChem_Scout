from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path
from typing import Any


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Export merged structure+activity summary CSV with activity_only preservation.",
    )
    parser.add_argument("--structure-json", required=True, help="Structure JSON, usually steps/final_structure_resolution.json")
    parser.add_argument("--activity-json", required=True, help="Activity JSON, usually runs/<id>/final_output.json")
    parser.add_argument("--output-csv", required=True, help="Output merged CSV path")
    parser.add_argument("--stats-json", default="", help="Optional output stats JSON path")
    parser.add_argument("--include-structure-only", action="store_true", help="Also emit structure rows without activities")
    return parser.parse_args()


def load_json(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as f:
        return json.load(f)


def _clean(value: Any) -> str:
    return str(value if value is not None else "").strip()


def _norm_key(value: Any) -> str:
    text = _clean(value).lower()
    text = " ".join(text.split())
    return text


def _norm_key_fuzzy(value: Any) -> str:
    """Like _norm_key, with optional PDF font-encoding repair of e to hyphen between numeric groups.
Requires ENABLE_PDF_CMAP_FIX=true. Limit each numeric group to 1-3 digits to avoid changing valid identifiers."""
    text = _norm_key(value)
    if not text:
        return text
    try:
        from medchem_scout.config.settings import Settings
        if not Settings().enable_pdf_cmap_fix:
            return text
    except Exception:
        return text
    # Pattern: digits with optional letters, e, then digits with optional letters; e.g. 4e15 -> 4-15 and 12ae7 -> 12a-7.
    # Limit each numeric group to three digits to avoid changing longer scientific notation or valid IDs.
    m = re.match(r'^(\d{1,3}[a-z]?)e(\d{1,3}[a-z]?)$', text)
    if m:
        return f"{m.group(1)}-{m.group(2)}"
    return text


def _is_empty_like(value: Any) -> bool:
    return _norm_key(value) in {"", "na", "n/a", "none", "null", "unknown"}


def _structure_rows_from_records(records: list[dict[str, Any]]) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for rec in records:
        if not isinstance(rec, dict):
            continue
        final = rec.get("final", {}) if isinstance(rec.get("final"), dict) else {}
        out.append(
            {
                "compound_id": _clean(rec.get("compound_id")),
                "compound_name": _clean(rec.get("compound_name")),
                "iupac_name": _clean(rec.get("iupac_name")),
                "iupac_source": _clean(rec.get("iupac_source")),
                "formula": _clean(rec.get("formula")),
                "mz_name": _clean(rec.get("mz_name")),
                "mz": rec.get("mz", ""),
                "adduct": _clean(rec.get("adduct")),
                "selected_smiles": _clean(final.get("selected_smiles")),
                "smiles_source": _clean(final.get("smiles_source")),
                "reliability": _clean(final.get("reliability")),
                "status": _clean(rec.get("status")),
            }
        )
    return out


def _structure_rows_from_compounds(compounds: list[dict[str, Any]]) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for comp in compounds:
        if not isinstance(comp, dict):
            continue
        verification = comp.get("verification", {}) if isinstance(comp.get("verification"), dict) else {}
        out.append(
            {
                "compound_id": _clean(comp.get("compound_id")),
                "compound_name": _clean(comp.get("compound_name")),
                "iupac_name": _clean(comp.get("iupac_name")),
                "iupac_source": _clean(comp.get("iupac_source")),
                "formula": _clean(comp.get("formula")),
                "mz_name": _clean(comp.get("mz_name")),
                "mz": comp.get("mz", ""),
                "adduct": _clean(comp.get("adduct")),
                "selected_smiles": _clean(comp.get("smiles")),
                "smiles_source": _clean(verification.get("method")),
                "reliability": _clean(verification.get("status")),
                "status": _clean(comp.get("remarks")),
            }
        )
    return out


def load_structure_rows(payload: Any) -> list[dict[str, Any]]:
    if isinstance(payload, dict):
        records = payload.get("records", [])
        if isinstance(records, list):
            return _structure_rows_from_records(records)
        compounds = payload.get("compounds", [])
        if isinstance(compounds, list):
            return _structure_rows_from_compounds(compounds)
    if isinstance(payload, list):
        return _structure_rows_from_records([x for x in payload if isinstance(x, dict)])
    return []


def _activity_row_from_item(item: dict[str, Any], parent_id: str = "", parent_name: str = "") -> dict[str, Any]:
    compound_id = _clean(item.get("compound_id"))
    compound_name = _clean(item.get("compound_name"))

    if not compound_id:
        parent_norm = _norm_key(parent_id)
        if parent_norm and not parent_norm.startswith("name::") and parent_norm != "unassigned":
            compound_id = _clean(parent_id)

    if not compound_name:
        if parent_name:
            compound_name = _clean(parent_name)
        elif _norm_key(parent_id).startswith("name::"):
            compound_name = _clean(parent_id.split("::", 1)[1])

    metric_name = _clean(item.get("metric_name")) or _clean(item.get("header"))
    context = _clean(item.get("context"))
    return {
        "compound_id": compound_id,
        "compound_name": compound_name,
        "target": _clean(item.get("target")),
        "metric_name": metric_name,
        "value": item.get("value", ""),
        "unit": _clean(item.get("unit")),
        "context": context,
        "page_index": item.get("page_index", ""),
    }


def load_activity_rows(payload: Any) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []

    if isinstance(payload, dict):
        compounds = payload.get("compounds", [])
        if isinstance(compounds, list):
            for comp in compounds:
                if not isinstance(comp, dict):
                    continue
                parent_id = _clean(comp.get("compound_id"))
                parent_name = _clean(comp.get("compound_name"))
                activities = comp.get("activities", [])
                if not isinstance(activities, list):
                    continue
                for item in activities:
                    if not isinstance(item, dict):
                        continue
                    out.append(_activity_row_from_item(item, parent_id=parent_id, parent_name=parent_name))

        direct = payload.get("activity_records", [])
        if isinstance(direct, list):
            for item in direct:
                if not isinstance(item, dict):
                    continue
                out.append(_activity_row_from_item(item))

        records = payload.get("records", [])
        if isinstance(records, list):
            for item in records:
                if not isinstance(item, dict):
                    continue
                out.append(_activity_row_from_item(item))

    elif isinstance(payload, list):
        for item in payload:
            if not isinstance(item, dict):
                continue
            out.append(_activity_row_from_item(item))

    return out


def merge_rows(
    structures: list[dict[str, Any]],
    activities: list[dict[str, Any]],
    include_structure_only: bool,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    by_id: dict[str, tuple[int, dict[str, Any]]] = {}
    by_name: dict[str, tuple[int, dict[str, Any]]] = {}

    for idx, struct in enumerate(structures):
        sid = _norm_key(struct.get("compound_id"))
        sname = _norm_key(struct.get("compound_name"))
        if sid and not _is_empty_like(sid) and sid not in by_id:
            by_id[sid] = (idx, struct)
        if sname and not _is_empty_like(sname) and sname not in by_name:
            by_name[sname] = (idx, struct)

    merged: list[dict[str, Any]] = []
    matched_structure_indexes: set[int] = set()
    stats = {
        "structure_count": len(structures),
        "activity_count": len(activities),
        "id_match": 0,
        "id_to_name_match": 0,
        "name_match": 0,
        "activity_only": 0,
        "structure_only": 0,
    }

    for act in activities:
        cid_key = _norm_key(act.get("compound_id"))
        cname_key = _norm_key(act.get("compound_name"))

        matched_index: int | None = None
        struct_row: dict[str, Any] | None = None
        match_status = "activity_only"
        matched_field = ""
        matched_key = ""

        if cid_key and cid_key in by_id:
            matched_index, struct_row = by_id[cid_key]
            match_status = "id_match"
            matched_field = "compound_id"
            matched_key = _clean(act.get("compound_id"))
            stats["id_match"] += 1
        elif cid_key and cid_key in by_name:
            matched_index, struct_row = by_name[cid_key]
            match_status = "id_to_name_match"
            matched_field = "structure_compound_name"
            matched_key = _clean(act.get("compound_id"))
            stats["id_to_name_match"] += 1
        elif cname_key and cname_key in by_name:
            matched_index, struct_row = by_name[cname_key]
            match_status = "name_match"
            matched_field = "compound_name"
            matched_key = _clean(act.get("compound_name"))
            stats["name_match"] += 1
        else:
            # Fallback: repair PDF font-encoding artifacts such as 4e15 -> 4-15, then retry matching.
            matched_fuzzy = False
            if cid_key:
                cid_fuzzy = _norm_key_fuzzy(act.get("compound_id"))
                if cid_fuzzy and cid_fuzzy != cid_key:
                    if cid_fuzzy in by_id:
                        matched_index, struct_row = by_id[cid_fuzzy]
                        match_status = "id_match_fuzzy"
                        matched_field = "compound_id"
                        matched_key = _clean(act.get("compound_id"))
                        stats["id_match"] += 1
                        matched_fuzzy = True
                    elif cid_fuzzy in by_name:
                        matched_index, struct_row = by_name[cid_fuzzy]
                        match_status = "id_to_name_match_fuzzy"
                        matched_field = "structure_compound_name"
                        matched_key = _clean(act.get("compound_id"))
                        stats["id_to_name_match"] += 1
                        matched_fuzzy = True
            if not matched_fuzzy:
                stats["activity_only"] += 1

        if matched_index is not None:
            matched_structure_indexes.add(matched_index)

        struct = struct_row or {}
        merged.append(
            {
                "match_status": match_status,
                "matched_field": matched_field,
                "matched_key": matched_key,
                "activity_compound_id": _clean(act.get("compound_id")),
                "activity_compound_name": _clean(act.get("compound_name")),
                "activity_target": _clean(act.get("target")),
                "activity_metric_name": _clean(act.get("metric_name")),
                "activity_value": act.get("value", ""),
                "activity_unit": _clean(act.get("unit")),
                "activity_context": _clean(act.get("context")),
                "activity_page_index": act.get("page_index", ""),
                "structure_compound_id": _clean(struct.get("compound_id")),
                "structure_compound_name": _clean(struct.get("compound_name")),
                "structure_iupac_name": _clean(struct.get("iupac_name")),
                "structure_iupac_source": _clean(struct.get("iupac_source")),
                "structure_formula": _clean(struct.get("formula")),
                "structure_mz_name": _clean(struct.get("mz_name")),
                "structure_mz": struct.get("mz", ""),
                "structure_adduct": _clean(struct.get("adduct")),
                "structure_selected_smiles": _clean(struct.get("selected_smiles")),
                "structure_smiles_source": _clean(struct.get("smiles_source")),
                "structure_reliability": _clean(struct.get("reliability")),
                "structure_status": _clean(struct.get("status")),
            }
        )

    if include_structure_only:
        for idx, struct in enumerate(structures):
            if idx in matched_structure_indexes:
                continue
            stats["structure_only"] += 1
            merged.append(
                {
                    "match_status": "structure_only",
                    "matched_field": "",
                    "matched_key": "",
                    "activity_compound_id": "",
                    "activity_compound_name": "",
                    "activity_target": "",
                    "activity_metric_name": "",
                    "activity_value": "",
                    "activity_unit": "",
                    "activity_context": "",
                    "activity_page_index": "",
                    "structure_compound_id": _clean(struct.get("compound_id")),
                    "structure_compound_name": _clean(struct.get("compound_name")),
                    "structure_iupac_name": _clean(struct.get("iupac_name")),
                    "structure_iupac_source": _clean(struct.get("iupac_source")),
                    "structure_formula": _clean(struct.get("formula")),
                    "structure_mz_name": _clean(struct.get("mz_name")),
                    "structure_mz": struct.get("mz", ""),
                    "structure_adduct": _clean(struct.get("adduct")),
                    "structure_selected_smiles": _clean(struct.get("selected_smiles")),
                    "structure_smiles_source": _clean(struct.get("smiles_source")),
                    "structure_reliability": _clean(struct.get("reliability")),
                    "structure_status": _clean(struct.get("status")),
                }
            )

    return merged, stats


def write_csv(rows: list[dict[str, Any]], path: Path) -> None:
    fieldnames = [
        "match_status",
        "matched_field",
        "matched_key",
        "activity_compound_id",
        "activity_compound_name",
        "activity_target",
        "activity_metric_name",
        "activity_value",
        "activity_unit",
        "activity_context",
        "activity_page_index",
        "structure_compound_id",
        "structure_compound_name",
        "structure_iupac_name",
        "structure_iupac_source",
        "structure_formula",
        "structure_mz_name",
        "structure_mz",
        "structure_adduct",
        "structure_selected_smiles",
        "structure_smiles_source",
        "structure_reliability",
        "structure_status",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fieldnames})


def main() -> int:
    args = parse_args()

    structure_payload = load_json(Path(args.structure_json))
    activity_payload = load_json(Path(args.activity_json))

    structures = load_structure_rows(structure_payload)
    activities = load_activity_rows(activity_payload)
    merged_rows, stats = merge_rows(
        structures=structures,
        activities=activities,
        include_structure_only=bool(args.include_structure_only),
    )

    output_csv = Path(args.output_csv)
    write_csv(merged_rows, output_csv)

    summary = {
        "structure_json": str(Path(args.structure_json)),
        "activity_json": str(Path(args.activity_json)),
        "output_csv": str(output_csv),
        "row_count": len(merged_rows),
        "stats": stats,
    }

    if args.stats_json:
        stats_path = Path(args.stats_json)
        stats_path.parent.mkdir(parents=True, exist_ok=True)
        stats_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
        summary["stats_json"] = str(stats_path)

    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
