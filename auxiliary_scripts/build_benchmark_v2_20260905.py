"""Build a versioned, auditable Benchmark v2 from author adjudications.

No source file is overwritten.  The v1 activity Gold, prediction packages and
structure Gold remain frozen; all corrected artifacts are written below
outputs/benchmark_v2_20260905.
"""
from __future__ import annotations

import csv
import hashlib
import json
import shutil
from collections import Counter
from pathlib import Path

from rdkit import Chem


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/benchmark_v2_20260905"
ACTIVITY_GOLD_V1 = ROOT / "outputs/GOLD_60"
MANIFEST_V1 = ROOT / "outputs/activity_review_packages_v1/split_manifest.csv"
STRUCTURE_GOLD_V1 = ROOT / "outputs/benchmark_gold_clarification_20260905/SMILES_GOLD_supplemented_working.csv"
JMC_INHIBITOR_ROOT = Path(r"D:\Work\YJS\Agent\Test_pdf\All_in_output\boosttable\JMCInhibitor\export")


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def canonical(smiles: str, isomeric: bool) -> str:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid adjudicated SMILES: {smiles}")
    return Chem.MolToSmiles(mol, isomericSmiles=isomeric)


def build_activity_gold() -> tuple[list[dict[str, object]], dict[str, Path]]:
    out_root = OUT / "GOLD_60"
    audit: list[dict[str, object]] = []
    paths: dict[str, Path] = {}
    for source in sorted(ACTIVITY_GOLD_V1.rglob("*.csv")):
        rows = read_csv(source)
        fields = list(rows[0]) if rows else []
        article_uid = source.name.split("_gold")[0]
        before = len(rows)
        if article_uid == "JMC_AGONIST_22":
            removed = [row for row in rows if row.get("compound_id") in {"8", "9"}]
            assert len(removed) == 4
            rows = [row for row in rows if row.get("compound_id") not in {"8", "9"}]
            for row in removed:
                audit.append({
                    "article_uid": article_uid,
                    "action": "EXCLUDE_NON_PRIMARY_COMPOUND",
                    "compound_id": row.get("compound_id", ""),
                    "metric": row.get("metric", ""),
                    "target": row.get("target", ""),
                    "reason": "Author adjudication: compounds 8 and 9 are not primary compounds for this paper benchmark.",
                })
        if article_uid == "JMC_DEGRADER_29":
            manifest = next(row for row in read_csv(MANIFEST_V1) if row["article_uid"] == article_uid)
            predicted = read_csv(ROOT / manifest["activity_csv"])
            relations = [row for row in predicted if row["metric_name"].upper() == "TARGET_ONLY"]
            assert len(relations) == 101
            assert len({row["compound_id"] for row in relations}) == 101
            existing = {(row["compound_id"], row["metric"].lower(), row["target"]) for row in rows}
            for rel in relations:
                key = (rel["compound_id"], "target_only", rel["target"])
                assert key not in existing
                new_row = {field: "" for field in fields}
                new_row.update({
                    "article_id": article_uid,
                    "compound_id": rel["compound_id"],
                    "compound_name": rel["compound_name"],
                    "target": rel["target"],
                    "metric": "TARGET_ONLY",
                    "assay_context": rel.get("notes", ""),
                    "cell_type": rel.get("cell_type", ""),
                    "recruiting_protein": rel.get("recruiting_protein", ""),
                    "page_index": rel.get("page_index", ""),
                    "source_kind": "AUTHOR_ADJUDICATED_RELATION_ONLY",
                    "source_status": "CONFIRMED_TARGET_RELATION_ONLY",
                    "source_evidence": (
                        "Paper reports single-point degradation for this compound. "
                        "No prompt-required DC50/Dmax value is asserted; only the compound-ENL relation is scored."
                    ),
                    "source_location": rel.get("page_index", ""),
                })
                rows.append(new_row)
                audit.append({
                    "article_uid": article_uid,
                    "action": "ADD_TARGET_ONLY_GOLD",
                    "compound_id": rel["compound_id"],
                    "metric": "TARGET_ONLY",
                    "target": rel["target"],
                    "reason": "Author source check: target relation correct; source contains only single-point degradation, not DC50/Dmax.",
                })
        target = out_root / source.relative_to(ACTIVITY_GOLD_V1)
        write_csv(target, rows, fields)
        assert len(rows) == before + (101 if article_uid == "JMC_DEGRADER_29" else -4 if article_uid == "JMC_AGONIST_22" else 0)
        paths[article_uid] = target
    write_csv(
        OUT / "audit/activity_gold_changes.csv",
        audit,
        ["article_uid", "action", "compound_id", "metric", "target", "reason"],
    )
    return audit, paths


def build_jmc34_prediction() -> tuple[Path, int]:
    source = JMC_INHIBITOR_ROOT / "compounds_activity.csv"
    all_rows = read_csv(source)
    selected = [(line, row) for line, row in enumerate(all_rows, 2) if row["sample_id"] == "34"]
    assert len(selected) == 41
    fields = [
        "article_uid", "source_row_number", "source_row_sha256", "identifier_status",
        "precheck_verdict", "sample_id", "compound_id", "compound_name", "target",
        "metric_name", "extracted_value", "unit", "page_index", "recruiting_protein",
        "cell_type", "notes",
    ]
    packaged: list[dict[str, object]] = []
    for line, raw in selected:
        stable = json.dumps(raw, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
        packaged.append({
            "article_uid": "JMC_INHIBITOR_34",
            "source_row_number": line,
            "source_row_sha256": hashlib.sha256(stable.encode("utf-8")).hexdigest(),
            "identifier_status": "ASSIGNED" if raw.get("compound_id") or raw.get("compound_name") else "UNASSIGNED",
            "precheck_verdict": "",
            **raw,
        })
    target = OUT / "predictions/JMC_INHIBITOR_34_agent_activity.csv"
    write_csv(target, packaged, fields)
    return target, len(packaged)


def build_manifest(jmc34_prediction: Path, activity_gold_paths: dict[str, Path]) -> Path:
    rows = read_csv(MANIFEST_V1)
    fields = list(rows[0])
    source = JMC_INHIBITOR_ROOT / "compounds_activity.csv"
    for row in rows:
        if row["article_uid"] == "JMC_INHIBITOR_34":
            row.update({
                "package_status": "READY_AUTHOR_CHECKED_RERUN",
                "prediction_rows": "41",
                "source_csv": str(source),
                "source_csv_sha256": sha256(source),
                "activity_csv": str(jmc34_prediction.relative_to(ROOT)).replace("\\", "/"),
                "activity_csv_sha256": sha256(jmc34_prediction),
            })
    assert len(rows) == 60
    assert sum(int(row["prediction_rows"]) for row in rows) == 3581
    target = OUT / "activity_split_manifest_v2.csv"
    write_csv(target, rows, fields)
    return target


def build_semantic_decisions() -> Path:
    source = ROOT / "docs/activity_benchmark/activity_gold_semantic_decisions_20260905.json"
    decisions = json.loads(source.read_text(encoding="utf-8"))
    pred = read_csv(OUT / "predictions/JMC_INHIBITOR_34_agent_activity.csv")
    gold = read_csv(OUT / "GOLD_60/JMC/JMC_INHIBITOR_34_gold.csv")
    gold_key = {(row["compound_id"], row["metric"].lower()): idx for idx, row in enumerate(gold, 2)}
    assert len(gold_key) == len(gold) == 41
    additions = []
    for p_idx, row in enumerate(pred, 2):
        key = (row["compound_id"], row["metric_name"].lower())
        assert key in gold_key, key
        additions.append({
            "pred_uid": f"JMC_INHIBITOR_34:P:{p_idx}",
            "gold_uid": f"JMC_INHIBITOR_34:G:{gold_key[key]}",
            "verdict": "CORRECT",
            "has_error": False,
            "has_missing": False,
            "reason": "AUTHOR_CONFIRMED_JMC34_RERUN: compound, endpoint and activity content were manually checked as correct.",
        })
    decisions["pairs"].extend(additions)
    decisions["review_scope"] += "; JMC_INHIBITOR_34 rerun rows were author-confirmed against the paper"
    target = OUT / "activity_semantic_decisions_v2.json"
    target.write_text(json.dumps(decisions, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return target


def blank_structure_row(fields: list[str]) -> dict[str, str]:
    return {field: "" for field in fields}


def build_structure_gold() -> tuple[Path, list[dict[str, object]]]:
    rows = read_csv(STRUCTURE_GOLD_V1)
    fields = list(rows[0])
    source = JMC_INHIBITOR_ROOT / "compounds_smiles.csv"
    source_rows = read_csv(source)
    additions: list[dict[str, object]] = []

    jmc34 = [row for row in source_rows if row["sample_id"] == "34"]
    assert len(jmc34) == 40
    assert len({(row["compound_id"], canonical(row["smiles"], True)) for row in jmc34}) == 40
    assert not any(row["dataset"] == "JMCInhibitor" and row["sample_id"] == "34" for row in rows)
    for source_line, item in [(idx, row) for idx, row in enumerate(source_rows, 2) if row["sample_id"] == "34"]:
        out = blank_structure_row(fields)
        out.update({
            "dataset": "JMCInhibitor", "journal": "JMC", "article_type": "Inhibitor",
            "sample_id": "34", "compound_id": item["compound_id"], "compound_name": item["compound_name"],
            "smiles": item["smiles"], "compound_id_original": item["compound_id"],
            "smiles_original": item["smiles"], "canonical_isomeric_smiles": canonical(item["smiles"], True),
            "canonical_connectivity_smiles": canonical(item["smiles"], False),
            "gold_structure_status": "rdkit_valid", "dedup_source_row_count": "1",
            "source_gold_file": str(source), "source_row_numbers": str(source_line),
            "supplement_provenance": "AUTHOR_CONFIRMED_RERUN", "independent_verification_status": "AUTHOR_CONFIRMED_CORRECT",
            "supplement_source_file": str(source), "supplement_source_csv_row": str(source_line),
            "supplement_source_sha256": sha256(source), "original_smiles_source": item["smiles_source"],
            "original_verification_status": item["verification_status"], "original_iupac_source": item["iupac_source"],
        })
        rows.append(out)
        additions.append({"article_uid": "JMC_INHIBITOR_34", "compound_id": item["compound_id"], "smiles": item["smiles"], "action": "ADD_AUTHOR_CHECKED_STRUCTURE"})

    bt2f = "O=C(O)c1sc2cc(Cl)ccc2c1F"
    assert not any(row["dataset"] == "JMCInhibitor" and row["sample_id"] == "31" and (row["compound_id"] == "BT2F" or row["compound_name"] == "BT2F") for row in rows)
    out = blank_structure_row(fields)
    out.update({
        "dataset": "JMCInhibitor", "journal": "JMC", "article_type": "Inhibitor",
        "sample_id": "31", "compound_id": "BT2F", "compound_name": "BT2F", "smiles": bt2f,
        "compound_id_original": "BT2F", "smiles_original": bt2f,
        "canonical_isomeric_smiles": canonical(bt2f, True),
        "canonical_connectivity_smiles": canonical(bt2f, False),
        "gold_structure_status": "rdkit_valid", "dedup_source_row_count": "1",
        "source_gold_file": "Author adjudication supplied in Codex task on 2026-09-05",
        "source_row_numbers": "", "supplement_provenance": "AUTHOR_PROVIDED_STRUCTURE",
        "independent_verification_status": "AUTHOR_PROVIDED_STRUCTURE",
        "original_smiles_source": "AUTHOR_GOLD_CORRECTION",
    })
    rows.append(out)
    additions.append({"article_uid": "JMC_INHIBITOR_31", "compound_id": "BT2F", "smiles": bt2f, "action": "ADD_AUTHOR_PROVIDED_STRUCTURE"})

    target = OUT / "structure_gold/SMILES_GOLD_v2.csv"
    write_csv(target, rows, fields)
    write_csv(OUT / "audit/structure_gold_changes.csv", additions, ["article_uid", "compound_id", "smiles", "action"])
    assert len(rows) == 2432
    return target, additions


def write_version_record(activity_audit, gold_paths, manifest, decisions, structure_gold, structure_audit):
    record = {
        "version": "benchmark_v2_20260905",
        "principle": "Versioned corrections; v1 source artifacts are not overwritten.",
        "activity_gold_files": len(gold_paths),
        "activity_gold_rows": sum(len(read_csv(path)) for path in gold_paths.values()),
        "activity_gold_changes": Counter(row["action"] for row in activity_audit),
        "activity_prediction_rows": sum(int(row["prediction_rows"]) for row in read_csv(manifest)),
        "structure_gold_rows": len(read_csv(structure_gold)),
        "structure_gold_additions": Counter(row["action"] for row in structure_audit),
        "files": {
            "manifest": {"path": str(manifest.relative_to(ROOT)), "sha256": sha256(manifest)},
            "semantic_decisions": {"path": str(decisions.relative_to(ROOT)), "sha256": sha256(decisions)},
            "structure_gold": {"path": str(structure_gold.relative_to(ROOT)), "sha256": sha256(structure_gold)},
        },
    }
    target = OUT / "BENCHMARK_VERSION.json"
    target.write_text(json.dumps(record, ensure_ascii=False, indent=2, default=dict) + "\n", encoding="utf-8")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    activity_audit, gold_paths = build_activity_gold()
    jmc34_prediction, _ = build_jmc34_prediction()
    manifest = build_manifest(jmc34_prediction, gold_paths)
    decisions = build_semantic_decisions()
    structure_gold, structure_audit = build_structure_gold()
    write_version_record(activity_audit, gold_paths, manifest, decisions, structure_gold, structure_audit)
    print(f"Built {OUT}")


if __name__ == "__main__":
    main()
