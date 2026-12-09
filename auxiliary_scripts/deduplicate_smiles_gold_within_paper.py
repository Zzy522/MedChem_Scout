from __future__ import annotations

import argparse
import csv
import json
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from rdkit import Chem, RDLogger


RDLogger.DisableLog("rdApp.error")


GROUPS: tuple[tuple[str, str, str, str], ...] = (
    ("EJMCAgonist", "EJMC", "Agonist", "compounds_merged-ejmcag-SMILES-GOLD.csv"),
    ("EJMCDegrader", "EJMC", "Degrader", "compounds_mergede-ejmcde-SMILES-GOLD.csv"),
    ("EJMCInhibitor", "EJMC", "Inhibitor", "compounds_merged-ejmcin-SMILES-GOLD.csv"),
    ("JMCAgonist", "JMC", "Agonist", "compounds_merged-jmcag-SMILES-GOLD.csv"),
    ("JMCDegrader", "JMC", "Degrader", "compounds_merged-jmcde-SMILES-GOLD.csv"),
    ("JMCInhibitor", "JMC", "Inhibitor", "compounds_merged-jmcin-SMILES-GOLD.csv"),
)

MISSING_NOTE_COLUMN = "SMILES缺失备注"
NON_MOLECULAR_MARKERS = {"NO-SMILES", "NO SMILES", "NON-MOLECULAR", "NON MOLECULAR"}
UNLINKABLE_IDS = {"", "UNASSIGNED", "UNKNOWN", "N/A", "NA", "NONE", "NULL"}


@dataclass(frozen=True)
class StructureKey:
    status: str
    canonical_isomeric: str
    canonical_connectivity: str
    dedup_token: str


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Deduplicate SMILES Gold records within each paper using stereo-sensitive "
            "RDKit canonical structures. Structures are never deduplicated across papers."
        )
    )
    parser.add_argument(
        "--input-root",
        type=Path,
        default=Path(r"D:\Work\YJS\Agent\Test_pdf\All_in_output\boosttable"),
    )
    parser.add_argument(
        "--output-root",
        type=Path,
        default=Path("outputs/cp_gold/deduplicated"),
    )
    return parser.parse_args()


def clean(value: Any) -> str:
    return str(value or "").strip()


def unique_ordered(values: list[str]) -> list[str]:
    seen: set[str] = set()
    output: list[str] = []
    for value in values:
        if value not in seen:
            seen.add(value)
            output.append(value)
    return output


def structure_key(row: dict[str, str]) -> StructureKey:
    raw = clean(row.get("smiles"))
    upper = raw.upper()
    compound_id = clean(row.get("compound_id"))
    compound_name = clean(row.get("compound_name"))

    if not raw:
        token = f"MISSING::{compound_id}::{compound_name}"
        return StructureKey("missing_gold_smiles", "", "", token)
    if upper in NON_MOLECULAR_MARKERS:
        token = f"NON_MOLECULAR::{compound_id}::{compound_name}::{upper}"
        return StructureKey("non_molecular_excluded", "", "", token)

    try:
        mol = Chem.MolFromSmiles(raw)
    except Exception:
        mol = None
    if mol is None:
        token = f"INVALID::{compound_id}::{compound_name}::{raw}"
        return StructureKey("invalid_gold_smiles", "", "", token)

    canonical_isomeric = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    canonical_connectivity = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False)
    return StructureKey(
        "rdkit_valid",
        canonical_isomeric,
        canonical_connectivity,
        f"STRUCTURE::{canonical_isomeric}",
    )


def normalize_gold_row(row: dict[str, str], dataset: str) -> dict[str, str]:
    normalized = dict(row)
    original_id = clean(row.get("compound_id"))
    original_smiles = clean(row.get("smiles"))
    corrections: list[str] = []

    normalized_id = original_id
    if dataset == "EJMCAgonist" and clean(row.get("sample_id")) == "3":
        match = re.fullmatch(r"4月(\d+)日", original_id)
        if match:
            normalized_id = f"4-{int(match.group(1))}"
            corrections.append("excel_date_compound_id_normalized")

    normalized_smiles = original_smiles
    if dataset == "EJMCDegrader" and clean(row.get("sample_id")) == "1":
        compound_id = normalized_id
        if compound_id == "dAurAB2" and "[(CH2)11]" in normalized_smiles:
            normalized_smiles = normalized_smiles.replace(
                "[C](=O)[(CH2)11][NH]C(=O)",
                "C(=O)CCCCCCCCCCCNC(=O)",
            )
            corrections.append("expanded_11_methylene_shorthand")
        if compound_id == "dAurAB2" and "C3=BrC=NC4" in normalized_smiles:
            normalized_smiles = normalized_smiles.replace(
                "C3=BrC=NC4",
                "C3=C(Br)C=NC4",
            )
            corrections.append("normalized_brominated_ring_smiles_syntax")
        if compound_id == "dAurAB5" and "[(CH2)5]" in normalized_smiles:
            normalized_smiles = normalized_smiles.replace(
                "[NH][(CH2)5][C](=O)",
                "NCCCCCC(=O)",
            )
            corrections.append("expanded_5_methylene_shorthand")

    missing_note = clean(normalized.get(MISSING_NOTE_COLUMN))
    legacy_iupac_error = clean(normalized.get("a：IUPAC错误"))
    if not missing_note and legacy_iupac_error:
        normalized[MISSING_NOTE_COLUMN] = "B1"
        corrections.append("legacy_iupac_error_mapped_to_B1")

    normalized["compound_id_original"] = original_id
    normalized["smiles_original"] = original_smiles
    normalized["compound_id"] = normalized_id
    normalized["smiles"] = normalized_smiles
    normalized["gold_correction_applied"] = " | ".join(corrections)
    return normalized


def representative_index(members: list[dict[str, Any]]) -> int:
    for idx, item in enumerate(members):
        compound_id = clean(item["row"].get("compound_id"))
        if compound_id.upper() not in UNLINKABLE_IDS:
            return idx
    return 0


def read_gold_file(
    path: Path,
    dataset: str,
    journal: str,
    article_type: str,
) -> tuple[list[str], list[dict[str, Any]]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        headers = list(reader.fieldnames or [])
        rows: list[dict[str, Any]] = []
        for source_row_number, raw in enumerate(reader, start=2):
            row = {header: clean(raw.get(header)) for header in headers}
            row = normalize_gold_row(row, dataset)
            key = structure_key(row)
            rows.append(
                {
                    "dataset": dataset,
                    "journal": journal,
                    "article_type": article_type,
                    "source_gold_file": str(path.resolve()),
                    "source_row_number": source_row_number,
                    "row": row,
                    "structure": key,
                }
            )
    return headers, rows


def deduplicate_group(
    headers: list[str],
    rows: list[dict[str, Any]],
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    grouped: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for item in rows:
        sample_id = clean(item["row"].get("sample_id"))
        grouped[(sample_id, item["structure"].dedup_token)].append(item)

    output_rows: list[dict[str, str]] = []
    audit_rows: list[dict[str, str]] = []
    for (_, _), members in grouped.items():
        representative = members[representative_index(members)]
        structure: StructureKey = representative["structure"]
        row = dict(representative["row"])

        compound_ids = unique_ordered(
            [clean(item["row"].get("compound_id")) for item in members]
        )
        compound_names = unique_ordered(
            [clean(item["row"].get("compound_name")) for item in members]
        )
        missing_notes = unique_ordered(
            [clean(item["row"].get(MISSING_NOTE_COLUMN)) for item in members]
        )
        nonblank_notes = [value for value in missing_notes if value]
        source_rows = [str(item["source_row_number"]) for item in members]

        row.update(
            {
                "dataset": representative["dataset"],
                "journal": representative["journal"],
                "article_type": representative["article_type"],
                "canonical_isomeric_smiles": structure.canonical_isomeric,
                "canonical_connectivity_smiles": structure.canonical_connectivity,
                "gold_structure_status": structure.status,
                "dedup_source_row_count": str(len(members)),
                "duplicate_compound_ids": " | ".join(compound_ids),
                "duplicate_compound_names": " | ".join(compound_names),
                "duplicate_missing_notes": " | ".join(nonblank_notes),
                "dedup_note_conflict": str(len(nonblank_notes) > 1),
                "source_gold_file": representative["source_gold_file"],
                "source_row_numbers": " | ".join(source_rows),
            }
        )
        output_rows.append(row)

        if len(members) > 1:
            for item in members:
                audit_rows.append(
                    {
                        "dataset": item["dataset"],
                        "journal": item["journal"],
                        "article_type": item["article_type"],
                        "sample_id": clean(item["row"].get("sample_id")),
                        "source_row_number": str(item["source_row_number"]),
                        "compound_id": clean(item["row"].get("compound_id")),
                        "compound_name": clean(item["row"].get("compound_name")),
                        "smiles": clean(item["row"].get("smiles")),
                        "canonical_isomeric_smiles": structure.canonical_isomeric,
                        "gold_structure_status": structure.status,
                        "representative_source_row": str(representative["source_row_number"]),
                        "kept_as_representative": str(
                            item["source_row_number"] == representative["source_row_number"]
                        ),
                        "dedup_group_size": str(len(members)),
                        "source_gold_file": item["source_gold_file"],
                    }
                )

    output_rows.sort(
        key=lambda row: (
            row["dataset"],
            clean(row.get("sample_id")),
            int(clean(row.get("source_row_numbers")).split(" | ")[0]),
        )
    )
    return output_rows, audit_rows


def write_csv(path: Path, headers: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=headers, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    args = parse_args()
    args.output_root.mkdir(parents=True, exist_ok=True)

    metadata_headers = ["dataset", "journal", "article_type"]
    derived_headers = [
        "compound_id_original",
        "smiles_original",
        "gold_correction_applied",
        "canonical_isomeric_smiles",
        "canonical_connectivity_smiles",
        "gold_structure_status",
        "dedup_source_row_count",
        "duplicate_compound_ids",
        "duplicate_compound_names",
        "duplicate_missing_notes",
        "dedup_note_conflict",
        "source_gold_file",
        "source_row_numbers",
    ]
    audit_headers = [
        "dataset",
        "journal",
        "article_type",
        "sample_id",
        "source_row_number",
        "compound_id",
        "compound_name",
        "smiles",
        "canonical_isomeric_smiles",
        "gold_structure_status",
        "representative_source_row",
        "kept_as_representative",
        "dedup_group_size",
        "source_gold_file",
    ]

    combined_rows: list[dict[str, str]] = []
    combined_audit: list[dict[str, str]] = []
    summary: list[dict[str, Any]] = []
    all_source_headers: list[str] = []

    for dataset, journal, article_type, filename in GROUPS:
        path = args.input_root / dataset / "export" / filename
        if not path.exists():
            raise FileNotFoundError(path)
        headers, source_rows = read_gold_file(path, dataset, journal, article_type)
        for header in headers:
            if header not in all_source_headers:
                all_source_headers.append(header)
        deduped, audit = deduplicate_group(headers, source_rows)
        combined_rows.extend(deduped)
        combined_audit.extend(audit)

        group_headers = metadata_headers + headers + derived_headers
        group_path = args.output_root / "groups" / f"{dataset}_SMILES_GOLD_within_paper_dedup.csv"
        write_csv(group_path, group_headers, deduped)

        status_counts: dict[str, int] = defaultdict(int)
        for row in deduped:
            status_counts[row["gold_structure_status"]] += 1
        summary.append(
            {
                "dataset": dataset,
                "journal": journal,
                "article_type": article_type,
                "source_rows": len(source_rows),
                "deduplicated_rows": len(deduped),
                "removed_within_paper_duplicates": len(source_rows) - len(deduped),
                "paper_count": len({clean(item["row"].get("sample_id")) for item in source_rows}),
                "rdkit_valid": status_counts["rdkit_valid"],
                "non_molecular_excluded": status_counts["non_molecular_excluded"],
                "invalid_gold_smiles": status_counts["invalid_gold_smiles"],
                "missing_gold_smiles": status_counts["missing_gold_smiles"],
                "dedup_groups_with_note_conflict": sum(
                    clean(row.get("dedup_note_conflict")).lower() == "true" for row in deduped
                ),
            }
        )

    combined_headers = metadata_headers + all_source_headers + derived_headers
    combined_path = args.output_root / "SMILES_GOLD_within_paper_deduplicated.csv"
    write_csv(combined_path, combined_headers, combined_rows)
    write_csv(args.output_root / "deduplication_audit.csv", audit_headers, combined_audit)

    summary_headers = [
        "dataset",
        "journal",
        "article_type",
        "source_rows",
        "deduplicated_rows",
        "removed_within_paper_duplicates",
        "paper_count",
        "rdkit_valid",
        "non_molecular_excluded",
        "invalid_gold_smiles",
        "missing_gold_smiles",
        "dedup_groups_with_note_conflict",
    ]
    write_csv(args.output_root / "deduplication_summary.csv", summary_headers, summary)

    valid_rows = [
        row for row in combined_rows if row["gold_structure_status"] == "rdkit_valid"
    ]
    within_paper_keys = [
        (row["dataset"], clean(row.get("sample_id")), row["canonical_isomeric_smiles"])
        for row in valid_rows
    ]
    if len(within_paper_keys) != len(set(within_paper_keys)):
        raise AssertionError("Stereo-sensitive structures remain duplicated within a paper")

    cross_paper_members: dict[tuple[str, str], set[str]] = defaultdict(set)
    stereo_family_members: dict[tuple[str, str, str], set[str]] = defaultdict(set)
    for row in valid_rows:
        cross_paper_members[(row["dataset"], row["canonical_isomeric_smiles"])].add(
            clean(row.get("sample_id"))
        )
        stereo_family_members[
            (
                row["dataset"],
                clean(row.get("sample_id")),
                row["canonical_connectivity_smiles"],
            )
        ].add(row["canonical_isomeric_smiles"])

    shared_across_papers = [members for members in cross_paper_members.values() if len(members) > 1]
    stereoisomer_families = [
        members for members in stereo_family_members.values() if len(members) > 1
    ]

    run_summary = {
        "deduplication_scope": "within dataset and sample_id only",
        "structure_equivalence": "RDKit canonical isomeric SMILES",
        "stereochemistry_sensitive": True,
        "cross_paper_deduplication": False,
        "source_rows": sum(int(row["source_rows"]) for row in summary),
        "deduplicated_rows": sum(int(row["deduplicated_rows"]) for row in summary),
        "removed_within_paper_duplicates": sum(
            int(row["removed_within_paper_duplicates"]) for row in summary
        ),
        "cross_paper_shared_structure_families_preserved": len(shared_across_papers),
        "cross_paper_shared_structure_rows_preserved": sum(
            len(members) for members in shared_across_papers
        ),
        "within_paper_stereoisomer_families_preserved": len(stereoisomer_families),
        "within_paper_stereoisomer_rows_preserved": sum(
            len(members) for members in stereoisomer_families
        ),
        "groups": summary,
    }
    (args.output_root / "run_summary.json").write_text(
        json.dumps(run_summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(run_summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
