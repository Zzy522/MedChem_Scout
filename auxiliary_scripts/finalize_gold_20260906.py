"""Create the final publication Gold package without overwriting earlier evidence."""
from __future__ import annotations

import csv
import hashlib
import json
import shutil
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "outputs/benchmark_v2_20260905"
OUT = ROOT / "outputs/GOLD_FINAL_60"


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    activity_out = OUT / "activity"
    activity_out.mkdir(parents=True, exist_ok=True)
    activity_manifest = []
    for source in sorted((SOURCE / "GOLD_60").rglob("*.csv")):
        target = activity_out / source.parent.name / source.name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)
        rows = read_csv(target)
        activity_manifest.append({
            "gold_type": "activity", "file": str(target.relative_to(ROOT)).replace("\\", "/"),
            "rows": len(rows), "sha256": sha(target), "status": "FINAL",
        })

    structure_source = SOURCE / "structure_gold/SMILES_GOLD_v2.csv"
    rows = read_csv(structure_source)
    fields = list(rows[0])
    removed = []
    kept = []
    for row in rows:
        labels = " | ".join([
            row.get("compound_id", ""), row.get("compound_name", ""),
            row.get("duplicate_compound_ids", ""), row.get("duplicate_compound_names", ""),
        ])
        is_conflicting_danuglipron = (
            row.get("dataset") == "JMCAgonist"
            and row.get("sample_id") == "23"
            and "Danuglipron" in labels
        )
        if is_conflicting_danuglipron:
            removed.append(row)
        else:
            kept.append(row)
    assert len(removed) == 2
    assert len(kept) == 2430
    structure_target = OUT / "structure/SMILES_GOLD_FINAL.csv"
    write_csv(structure_target, kept, fields)

    exclusion_fields = [
        "dataset", "journal", "article_type", "sample_id", "compound_id", "compound_name",
        "smiles", "canonical_isomeric_smiles", "source_gold_file", "source_row_numbers",
        "final_exclusion_reason",
    ]
    exclusions = []
    for row in removed:
        exclusions.append({
            **row,
            "final_exclusion_reason": (
                "EXCLUDED_AMBIGUOUS_STRUCTURE_GOLD: same-paper Danuglipron identity had two "
                "connectivity-distinct Gold structures; user-directed removal on 2026-09-06."
            ),
        })
    write_csv(OUT / "audit/final_structure_exclusions.csv", exclusions, exclusion_fields)

    manifest = activity_manifest + [{
        "gold_type": "structure", "file": str(structure_target.relative_to(ROOT)).replace("\\", "/"),
        "rows": len(kept), "sha256": sha(structure_target), "status": "FINAL",
    }]
    write_csv(OUT / "GOLD_MANIFEST.csv", manifest, ["gold_type", "file", "rows", "sha256", "status"])
    metadata = {
        "version": "GOLD_FINAL_60_20260906",
        "activity_articles": 60,
        "activity_rows": sum(int(row["rows"]) for row in activity_manifest),
        "structure_rows": len(kept),
        "policy": {
            "uncovered_target_only": "AUXILIARY_UNSCORED; excluded from TP/FP/FN, not asserted independently correct",
            "JMC_INHIBITOR_34": "Included in primary analysis as same-batch rerun with unchanged prompts and rules, per author adjudication",
            "Danuglipron_JMC_AGONIST_23": "Both connectivity-conflicting structure Gold rows excluded",
        },
    }
    (OUT / "GOLD_VERSION.json").write_text(json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (OUT / "README.md").write_text(
        "# GOLD_FINAL_60\n\n"
        "Final versioned Gold package for the 60-paper benchmark. Activity Gold is in `activity/`; "
        "structure Gold is `structure/SMILES_GOLD_FINAL.csv`. `GOLD_MANIFEST.csv` records row counts "
        "and SHA-256 hashes. Danuglipron structure exclusions remain visible in the audit directory.\n",
        encoding="utf-8",
    )
    print(json.dumps(metadata, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
