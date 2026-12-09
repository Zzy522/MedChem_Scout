from __future__ import annotations

import argparse
import hashlib
import json
import math
import random
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

import numpy as np
import pandas as pd
import rdkit
from rdkit import Chem, RDLogger
from scipy import stats


RDLogger.DisableLog("rdApp.error")


GROUPS: tuple[tuple[str, str, str], ...] = (
    ("EJMCAgonist", "EJMC", "Agonist"),
    ("EJMCDegrader", "EJMC", "Degrader"),
    ("EJMCInhibitor", "EJMC", "Inhibitor"),
    ("JMCAgonist", "JMC", "Agonist"),
    ("JMCDegrader", "JMC", "Degrader"),
    ("JMCInhibitor", "JMC", "Inhibitor"),
)

STAGES: tuple[str, ...] = ("A", "B", "C", "D", "E")
STAGE_FILES: dict[str, str] = {
    "A": "CP-A_opsin_only.json",
    "B": "CP-B_opsin_plus_repair.json",
    "C": "CP-C_merged.json",
    "D": "CP-D_csv_after.json",
    "E": "CP-E_backfill_after.json",
}
TRANSITIONS: tuple[tuple[str, str], ...] = (
    ("A", "B"),
    ("B", "C"),
    ("C", "D"),
    ("D", "E"),
)

LOGICAL_EMPTY: set[tuple[str, str, str]] = {
    ("EJMCDegrader", "5", "A"),
    ("EJMCDegrader", "5", "B"),
}

CARRY_FORWARD: dict[tuple[str, str], tuple[str, ...]] = {
    ("JMCInhibitor", "34"): ("C", "D", "E"),
}


@dataclass(frozen=True)
class CanonicalSmiles:
    raw: str
    valid: bool
    isomeric: str
    connectivity: str


@dataclass
class StageData:
    stage: str
    file_path: str
    snapshot_status: str
    imputed_from_stage: str
    payload_summary_total: int | None
    payload_summary_with_smiles: int | None
    raw_records: list[dict[str, Any]]
    entities: dict[str, dict[str, Any]]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Compute no-Gold CP-A--E structure-resolution metrics from checkpoint snapshots only."
        )
    )
    parser.add_argument("input_root", type=Path)
    parser.add_argument("--output-root", type=Path, default=Path("outputs/cp_no_gold"))
    parser.add_argument("--bootstrap-iterations", type=int, default=5000)
    parser.add_argument("--seed", type=int, default=20260830)
    return parser.parse_args()


def safe_div(numerator: float | int, denominator: float | int) -> float:
    if not denominator:
        return math.nan
    return float(numerator) / float(denominator)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def canonicalize_smiles(raw: str) -> CanonicalSmiles:
    smiles = str(raw or "").strip()
    if not smiles:
        return CanonicalSmiles(raw="", valid=False, isomeric="", connectivity="")
    try:
        mol = Chem.MolFromSmiles(smiles)
    except Exception:
        mol = None
    if mol is None:
        return CanonicalSmiles(raw=smiles, valid=False, isomeric="", connectivity="")
    try:
        isomeric = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        connectivity = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False)
    except Exception:
        return CanonicalSmiles(raw=smiles, valid=False, isomeric="", connectivity="")
    return CanonicalSmiles(
        raw=smiles,
        valid=True,
        isomeric=isomeric,
        connectivity=connectivity,
    )


MISSING_IDENTITY_TOKENS: set[str] = {
    "",
    "NA",
    "N/A",
    "NONE",
    "NULL",
    "UNASSIGNED",
    "UNKNOWN",
}


def clean_identity(value: Any) -> str:
    label = " ".join(str(value or "").strip().split())
    if label.upper() in MISSING_IDENTITY_TOKENS:
        return ""
    return label


def entity_key(record: dict[str, Any], row_index: int) -> tuple[str | None, str]:
    compound_id = clean_identity(record.get("compound_id", ""))
    compound_name = clean_identity(record.get("compound_name", ""))
    # CP-A/B may carry a compound label only as compound_name, while CP-C upgrades
    # exactly the same label into compound_id.  Use one label namespace so that this
    # bookkeeping change is not misclassified as an entity loss plus a new entity.
    if compound_id:
        return f"LABEL::{compound_id}", "compound_id"
    if compound_name:
        return f"LABEL::{compound_name}", "compound_name_fallback"
    # An OPSIN result without either an ID or a name cannot be linked to a compound
    # record.  It remains visible in raw/unlinked metrics but is not a compound entity.
    return None, "unlinked_no_identity"


def build_entities(records: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    grouped: dict[str, list[tuple[int, dict[str, Any], str]]] = defaultdict(list)
    for idx, raw in enumerate(records):
        record = raw if isinstance(raw, dict) else {}
        key, key_source = entity_key(record, idx)
        if key is None:
            continue
        grouped[key].append((idx, record, key_source))

    entities: dict[str, dict[str, Any]] = {}
    for key, members in grouped.items():
        smiles_results = [
            canonicalize_smiles(str(record.get("smiles", "") or ""))
            for _, record, _ in members
            if str(record.get("smiles", "") or "").strip()
        ]
        raw_smiles = sorted({item.raw for item in smiles_results if item.raw})
        valid_smiles = [item for item in smiles_results if item.valid]
        iso_set = sorted({item.isomeric for item in valid_smiles if item.isomeric})
        conn_set = sorted({item.connectivity for item in valid_smiles if item.connectivity})
        compound_ids = sorted(
            {
                str(record.get("compound_id", "") or "").strip()
                for _, record, _ in members
                if str(record.get("compound_id", "") or "").strip()
            }
        )
        compound_names = sorted(
            {
                str(record.get("compound_name", "") or "").strip()
                for _, record, _ in members
                if str(record.get("compound_name", "") or "").strip()
            }
        )
        entities[key] = {
            "entity_key": key,
            "key_source": members[0][2],
            "raw_row_count": len(members),
            "compound_ids": compound_ids,
            "compound_names": compound_names,
            "raw_smiles_set": raw_smiles,
            "canonical_isomeric_set": iso_set,
            "canonical_connectivity_set": conn_set,
            "has_smiles": bool(raw_smiles),
            "has_rdkit_valid": bool(valid_smiles),
            "has_any_invalid_smiles": any(not item.valid for item in smiles_results),
            "invalid_only": bool(raw_smiles) and not bool(valid_smiles),
            "isomeric_conflict": len(iso_set) > 1,
            "connectivity_conflict": len(conn_set) > 1,
            "raw_smiles_count": len(raw_smiles),
            "valid_isomeric_count": len(iso_set),
            "valid_connectivity_count": len(conn_set),
        }
    return entities


def raw_linkage_counts(records: list[dict[str, Any]]) -> dict[str, int]:
    linked = 0
    linked_with_smiles = 0
    unlinked = 0
    unlinked_with_smiles = 0
    for idx, raw in enumerate(records):
        record = raw if isinstance(raw, dict) else {}
        key, _ = entity_key(record, idx)
        has_smiles = bool(str(record.get("smiles", "") or "").strip())
        if key is None:
            unlinked += 1
            unlinked_with_smiles += int(has_smiles)
        else:
            linked += 1
            linked_with_smiles += int(has_smiles)
    return {
        "linked_raw_record_count": linked,
        "linked_raw_with_smiles": linked_with_smiles,
        "unlinked_raw_record_count": unlinked,
        "unlinked_raw_with_smiles": unlinked_with_smiles,
    }


def load_stage_file(stage: str, path: Path, status: str = "observed") -> StageData:
    payload = json.loads(path.read_text(encoding="utf-8"))
    records_raw = payload.get("compounds", [])
    records = records_raw if isinstance(records_raw, list) else []
    summary = payload.get("summary", {}) if isinstance(payload.get("summary"), dict) else {}
    return StageData(
        stage=stage,
        file_path=str(path.resolve()),
        snapshot_status=status,
        imputed_from_stage="",
        payload_summary_total=to_optional_int(summary.get("total_compounds")),
        payload_summary_with_smiles=to_optional_int(summary.get("with_smiles")),
        raw_records=[row if isinstance(row, dict) else {} for row in records],
        entities=build_entities([row if isinstance(row, dict) else {} for row in records]),
    )


def empty_stage(stage: str, status: str) -> StageData:
    return StageData(
        stage=stage,
        file_path="",
        snapshot_status=status,
        imputed_from_stage="",
        payload_summary_total=0,
        payload_summary_with_smiles=0,
        raw_records=[],
        entities={},
    )


def copied_stage(stage: str, source: StageData) -> StageData:
    records = [dict(row) for row in source.raw_records]
    return StageData(
        stage=stage,
        file_path="",
        snapshot_status="imputed_carry_forward",
        imputed_from_stage=source.stage,
        payload_summary_total=len(records),
        payload_summary_with_smiles=sum(
            1 for row in records if str(row.get("smiles", "") or "").strip()
        ),
        raw_records=records,
        entities=build_entities(records),
    )


def to_optional_int(value: Any) -> int | None:
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def locate_stage_files(sample_dir: Path) -> dict[str, list[Path]]:
    return {
        stage: sorted(sample_dir.rglob(filename), key=lambda path: (path.stat().st_mtime, str(path)))
        for stage, filename in STAGE_FILES.items()
    }


def discover_samples(input_root: Path) -> list[dict[str, Any]]:
    samples: list[dict[str, Any]] = []
    for dataset, journal, article_type in GROUPS:
        group_dir = input_root / dataset
        if not group_dir.exists():
            raise FileNotFoundError(f"Missing dataset directory: {group_dir}")
        sample_dirs = sorted(
            [path for path in group_dir.iterdir() if path.is_dir() and path.name.lower() != "export"],
            key=lambda path: numeric_sort_key(path.name),
        )
        for sample_dir in sample_dirs:
            samples.append(
                {
                    "dataset": dataset,
                    "journal": journal,
                    "article_type": article_type,
                    "sample_id": sample_dir.name,
                    "sample_dir": sample_dir,
                    "stage_files": locate_stage_files(sample_dir),
                }
            )
    return samples


def numeric_sort_key(value: str) -> tuple[int, int | str]:
    try:
        return 0, int(value)
    except ValueError:
        return 1, value


def load_observed_stages(sample: dict[str, Any]) -> tuple[dict[str, StageData], list[dict[str, Any]]]:
    stages: dict[str, StageData] = {}
    inventory: list[dict[str, Any]] = []
    dataset = str(sample["dataset"])
    sample_id = str(sample["sample_id"])
    for stage in STAGES:
        paths = list(sample["stage_files"].get(stage, []))
        if paths:
            selected = paths[-1]
            data = load_stage_file(stage, selected)
            stages[stage] = data
            parse_error = ""
            file_hash = sha256_file(selected)
        elif (dataset, sample_id, stage) in LOGICAL_EMPTY:
            data = empty_stage(stage, "logical_empty_no_iupac")
            stages[stage] = data
            selected = None
            parse_error = ""
            file_hash = ""
        else:
            data = None
            selected = None
            parse_error = "missing_checkpoint"
            file_hash = ""

        computed_total = len(data.raw_records) if data else math.nan
        computed_with_smiles = (
            sum(1 for row in data.raw_records if str(row.get("smiles", "") or "").strip())
            if data
            else math.nan
        )
        inventory.append(
            {
                "dataset": dataset,
                "journal": sample["journal"],
                "article_type": sample["article_type"],
                "sample_id": sample_id,
                "checkpoint": stage,
                "candidate_file_count": len(paths),
                "selected_file": str(selected.resolve()) if selected else "",
                "file_sha256": file_hash,
                "snapshot_status": data.snapshot_status if data else "missing_checkpoint",
                "payload_summary_total": data.payload_summary_total if data else math.nan,
                "payload_summary_with_smiles": (
                    data.payload_summary_with_smiles if data else math.nan
                ),
                "computed_raw_total": computed_total,
                "computed_raw_with_smiles": computed_with_smiles,
                "summary_total_matches": (
                    bool(data.payload_summary_total == computed_total)
                    if data and data.payload_summary_total is not None
                    else math.nan
                ),
                "summary_with_smiles_matches": (
                    bool(data.payload_summary_with_smiles == computed_with_smiles)
                    if data and data.payload_summary_with_smiles is not None
                    else math.nan
                ),
                "parse_error": parse_error,
            }
        )
    return stages, inventory


def stage_native_metrics(
    sample: dict[str, Any], stage: StageData
) -> dict[str, Any]:
    entities = list(stage.entities.values())
    linkage = raw_linkage_counts(stage.raw_records)
    raw_with_smiles = sum(
        1 for row in stage.raw_records if str(row.get("smiles", "") or "").strip()
    )
    unique_entities = len(entities)
    with_smiles = sum(bool(entity["has_smiles"]) for entity in entities)
    valid = sum(bool(entity["has_rdkit_valid"]) for entity in entities)
    invalid_only = sum(bool(entity["invalid_only"]) for entity in entities)
    return {
        "dataset": sample["dataset"],
        "journal": sample["journal"],
        "article_type": sample["article_type"],
        "sample_id": sample["sample_id"],
        "checkpoint": stage.stage,
        "snapshot_status": stage.snapshot_status,
        "raw_record_count": len(stage.raw_records),
        "raw_with_smiles": raw_with_smiles,
        "raw_without_smiles": len(stage.raw_records) - raw_with_smiles,
        "raw_smiles_rate": safe_div(raw_with_smiles, len(stage.raw_records)),
        **linkage,
        "unique_entity_count": unique_entities,
        "duplicate_record_count": linkage["linked_raw_record_count"] - unique_entities,
        "duplicate_collapse_rate": safe_div(
            linkage["linked_raw_record_count"] - unique_entities,
            linkage["linked_raw_record_count"],
        ),
        "entities_with_smiles": with_smiles,
        "entities_without_smiles": unique_entities - with_smiles,
        "rdkit_valid_entities": valid,
        "rdkit_invalid_only_entities": invalid_only,
        "entities_with_any_invalid_smiles": sum(
            bool(entity["has_any_invalid_smiles"]) for entity in entities
        ),
        "native_entity_smiles_rate": safe_div(with_smiles, unique_entities),
        "conditional_rdkit_validity": safe_div(valid, with_smiles),
        "isomeric_conflict_entities": sum(
            bool(entity["isomeric_conflict"]) for entity in entities
        ),
        "connectivity_conflict_entities": sum(
            bool(entity["connectivity_conflict"]) for entity in entities
        ),
    }


def compare_entities(before: dict[str, Any], after: dict[str, Any]) -> dict[str, Any]:
    before_present = before is not None
    after_present = after is not None
    before_has = bool(before and before["has_smiles"])
    after_has = bool(after and after["has_smiles"])
    before_valid = bool(before and before["has_rdkit_valid"])
    after_valid = bool(after and after["has_rdkit_valid"])
    before_conflict = bool(before and (before["isomeric_conflict"] or before["connectivity_conflict"]))
    after_conflict = bool(after and (after["isomeric_conflict"] or after["connectivity_conflict"]))

    isomeric_equivalent = False
    connectivity_equivalent = False
    stereo_only_change = False
    transition_class = ""

    if not before_has and not after_has:
        transition_class = "missing_to_missing"
    elif not before_has and after_has:
        transition_class = "missing_to_structure"
    elif before_has and not after_has:
        transition_class = "structure_to_missing"
    elif before_conflict or after_conflict:
        transition_class = "structure_to_structure_ambiguous_conflict"
    elif before_valid and after_valid:
        before_iso = set(before["canonical_isomeric_set"])
        after_iso = set(after["canonical_isomeric_set"])
        before_conn = set(before["canonical_connectivity_set"])
        after_conn = set(after["canonical_connectivity_set"])
        isomeric_equivalent = bool(before_iso and before_iso == after_iso)
        connectivity_equivalent = bool(before_conn and before_conn == after_conn)
        stereo_only_change = connectivity_equivalent and not isomeric_equivalent
        if isomeric_equivalent:
            transition_class = "structure_equivalent_isomeric"
        elif connectivity_equivalent:
            transition_class = "structure_equivalent_connectivity_stereo_changed"
        else:
            transition_class = "structure_connectivity_changed"
    elif not before_valid and after_valid:
        transition_class = "invalid_to_valid"
    elif before_valid and not after_valid:
        transition_class = "valid_to_invalid"
    else:
        transition_class = "invalid_to_invalid"

    return {
        "entry_before": before_present,
        "entry_after": after_present,
        "before_has_smiles": before_has,
        "after_has_smiles": after_has,
        "before_rdkit_valid": before_valid,
        "after_rdkit_valid": after_valid,
        "isomeric_equivalent": isomeric_equivalent,
        "connectivity_equivalent": connectivity_equivalent,
        "stereo_only_change": stereo_only_change,
        "transition_class": transition_class,
    }


def fixed_universe_rows(
    sample: dict[str, Any],
    stages: dict[str, StageData],
    scenario: str,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    universe = sorted({key for stage in stages.values() for key in stage.entities})
    universe_size = len(universe)
    entity_rows: list[dict[str, Any]] = []
    stage_rows: list[dict[str, Any]] = []
    transition_rows: list[dict[str, Any]] = []
    transition_detail: list[dict[str, Any]] = []

    for key in universe:
        row: dict[str, Any] = {
            "scenario": scenario,
            "dataset": sample["dataset"],
            "journal": sample["journal"],
            "article_type": sample["article_type"],
            "sample_id": sample["sample_id"],
            "entity_key": key,
        }
        first_observed = ""
        first_structure = ""
        for stage_name in STAGES:
            entity = stages[stage_name].entities.get(key)
            if entity and not first_observed:
                first_observed = stage_name
            if entity and entity["has_smiles"] and not first_structure:
                first_structure = stage_name
            row[f"entry_present_{stage_name}"] = bool(entity)
            row[f"compound_ids_{stage_name}"] = " | ".join(entity["compound_ids"]) if entity else ""
            row[f"compound_names_{stage_name}"] = " | ".join(entity["compound_names"]) if entity else ""
            row[f"smiles_{stage_name}"] = " | ".join(entity["raw_smiles_set"]) if entity else ""
            row[f"canonical_isomeric_{stage_name}"] = (
                " | ".join(entity["canonical_isomeric_set"]) if entity else ""
            )
            row[f"canonical_connectivity_{stage_name}"] = (
                " | ".join(entity["canonical_connectivity_set"]) if entity else ""
            )
            row[f"has_smiles_{stage_name}"] = bool(entity and entity["has_smiles"])
            row[f"rdkit_valid_{stage_name}"] = bool(entity and entity["has_rdkit_valid"])
            row[f"duplicate_rows_{stage_name}"] = (
                int(entity["raw_row_count"] - 1) if entity else 0
            )
            row[f"isomeric_conflict_{stage_name}"] = bool(entity and entity["isomeric_conflict"])
            row[f"connectivity_conflict_{stage_name}"] = bool(
                entity and entity["connectivity_conflict"]
            )
        row["first_observed_stage"] = first_observed
        row["first_structure_stage"] = first_structure
        entity_rows.append(row)

    for stage_name in STAGES:
        stage = stages[stage_name]
        entities = list(stage.entities.values())
        with_smiles = sum(bool(entity["has_smiles"]) for entity in entities)
        valid = sum(bool(entity["has_rdkit_valid"]) for entity in entities)
        raw_with_smiles = sum(
            1 for row in stage.raw_records if str(row.get("smiles", "") or "").strip()
        )
        linkage = raw_linkage_counts(stage.raw_records)
        stage_rows.append(
            {
                "scenario": scenario,
                "dataset": sample["dataset"],
                "journal": sample["journal"],
                "article_type": sample["article_type"],
                "sample_id": sample["sample_id"],
                "checkpoint": stage_name,
                "snapshot_status": stage.snapshot_status,
                "imputed_from_stage": stage.imputed_from_stage,
                "fixed_universe_size": universe_size,
                "raw_record_count": len(stage.raw_records),
                "raw_with_smiles": raw_with_smiles,
                "raw_smiles_rate": safe_div(raw_with_smiles, len(stage.raw_records)),
                **linkage,
                "unique_entity_count": len(entities),
                "entity_entry_coverage_fixed": safe_div(len(entities), universe_size),
                "duplicate_record_count": (
                    linkage["linked_raw_record_count"] - len(entities)
                ),
                "duplicate_collapse_rate": safe_div(
                    linkage["linked_raw_record_count"] - len(entities),
                    linkage["linked_raw_record_count"],
                ),
                "entities_with_smiles": with_smiles,
                "entities_without_smiles_in_stage": len(entities) - with_smiles,
                "entities_without_smiles_fixed": universe_size - with_smiles,
                "structure_coverage_fixed": safe_div(with_smiles, universe_size),
                "rdkit_valid_entities": valid,
                "rdkit_invalid_only_entities": sum(
                    bool(entity["invalid_only"]) for entity in entities
                ),
                "rdkit_valid_yield_fixed": safe_div(valid, universe_size),
                "conditional_rdkit_validity": safe_div(valid, with_smiles),
                "isomeric_conflict_entities": sum(
                    bool(entity["isomeric_conflict"]) for entity in entities
                ),
                "connectivity_conflict_entities": sum(
                    bool(entity["connectivity_conflict"]) for entity in entities
                ),
            }
        )

    for before_name, after_name in TRANSITIONS:
        detail_for_transition: list[dict[str, Any]] = []
        for key in universe:
            before = stages[before_name].entities.get(key)
            after = stages[after_name].entities.get(key)
            comparison = compare_entities(before, after)
            detail = {
                "scenario": scenario,
                "dataset": sample["dataset"],
                "journal": sample["journal"],
                "article_type": sample["article_type"],
                "sample_id": sample["sample_id"],
                "entity_key": key,
                "transition": f"{before_name}->{after_name}",
                "before_smiles": " | ".join(before["raw_smiles_set"]) if before else "",
                "after_smiles": " | ".join(after["raw_smiles_set"]) if after else "",
                **comparison,
            }
            detail_for_transition.append(detail)
            transition_detail.append(detail)

        counts = defaultdict(int)
        for detail in detail_for_transition:
            counts[detail["transition_class"]] += 1
        missing_before = sum(not bool(detail["before_has_smiles"]) for detail in detail_for_transition)
        structures_before = sum(bool(detail["before_has_smiles"]) for detail in detail_for_transition)
        structures_after = sum(bool(detail["after_has_smiles"]) for detail in detail_for_transition)
        gross_gain = counts["missing_to_structure"]
        loss = counts["structure_to_missing"]
        both_structured = sum(
            bool(detail["before_has_smiles"] and detail["after_has_smiles"])
            for detail in detail_for_transition
        )
        iso_equiv = counts["structure_equivalent_isomeric"]
        connectivity_equiv = iso_equiv + counts[
            "structure_equivalent_connectivity_stereo_changed"
        ]
        changed_connectivity = counts["structure_connectivity_changed"]
        ambiguous = counts["structure_to_structure_ambiguous_conflict"]
        transition_rows.append(
            {
                "scenario": scenario,
                "dataset": sample["dataset"],
                "journal": sample["journal"],
                "article_type": sample["article_type"],
                "sample_id": sample["sample_id"],
                "transition": f"{before_name}->{after_name}",
                "fixed_universe_size": universe_size,
                "entries_before": len(stages[before_name].entities),
                "entries_after": len(stages[after_name].entities),
                "entry_first_appeared": sum(
                    not detail["entry_before"] and detail["entry_after"]
                    for detail in detail_for_transition
                ),
                "entry_disappeared": sum(
                    detail["entry_before"] and not detail["entry_after"]
                    for detail in detail_for_transition
                ),
                "missing_before": missing_before,
                "structures_before": structures_before,
                "structures_after": structures_after,
                "gross_structure_gain": gross_gain,
                "structure_loss": loss,
                "net_structure_gain": gross_gain - loss,
                "net_gain_rate_fixed": safe_div(gross_gain - loss, universe_size),
                "fill_rate": safe_div(gross_gain, missing_before),
                "isomeric_equivalent": iso_equiv,
                "connectivity_equivalent": connectivity_equiv,
                "stereo_only_changed": counts[
                    "structure_equivalent_connectivity_stereo_changed"
                ],
                "connectivity_changed": changed_connectivity,
                "ambiguous_conflict": ambiguous,
                "invalid_to_valid": counts["invalid_to_valid"],
                "valid_to_invalid": counts["valid_to_invalid"],
                "invalid_to_invalid": counts["invalid_to_invalid"],
                "both_structured": both_structured,
                "isomeric_retention_rate": safe_div(iso_equiv, structures_before),
                "connectivity_retention_rate": safe_div(
                    connectivity_equiv, structures_before
                ),
                "connectivity_change_rate": safe_div(
                    changed_connectivity, both_structured
                ),
            }
        )

    return entity_rows, stage_rows, transition_rows, transition_detail


def bootstrap_mean_ci(values: Iterable[float], iterations: int, seed: int) -> tuple[float, float]:
    clean = np.array([value for value in values if not pd.isna(value)], dtype=float)
    if clean.size == 0:
        return math.nan, math.nan
    if clean.size == 1:
        return float(clean[0]), float(clean[0])
    rng = np.random.default_rng(seed)
    draws = rng.choice(clean, size=(iterations, clean.size), replace=True)
    means = draws.mean(axis=1)
    return float(np.quantile(means, 0.025)), float(np.quantile(means, 0.975))


def aggregation_memberships(row: pd.Series) -> list[tuple[str, str]]:
    return [
        ("group", str(row["dataset"])),
        ("journal", str(row["journal"])),
        ("article_type", str(row["article_type"])),
        ("overall", "All"),
    ]


def aggregate_checkpoint_metrics(
    frame: pd.DataFrame, iterations: int, seed: int
) -> pd.DataFrame:
    expanded: list[dict[str, Any]] = []
    for _, row in frame.iterrows():
        for level, key in aggregation_memberships(row):
            payload = row.to_dict()
            payload["aggregation_level"] = level
            payload["aggregation_key"] = key
            expanded.append(payload)
    data = pd.DataFrame(expanded)
    output: list[dict[str, Any]] = []
    group_columns = ["scenario", "aggregation_level", "aggregation_key", "checkpoint"]
    for index, subset in data.groupby(group_columns, dropna=False):
        coverage = subset["structure_coverage_fixed"].dropna().astype(float)
        valid_yield = subset["rdkit_valid_yield_fixed"].dropna().astype(float)
        conditional = subset["conditional_rdkit_validity"].dropna().astype(float)
        ci_low, ci_high = bootstrap_mean_ci(coverage, iterations, seed + len(output))
        output.append(
            {
                "scenario": index[0],
                "aggregation_level": index[1],
                "aggregation_key": index[2],
                "checkpoint": index[3],
                "n_papers": int(subset.groupby(["dataset", "sample_id"]).ngroups),
                "raw_record_count_sum": int(subset["raw_record_count"].sum()),
                "unique_entity_count_sum": int(subset["unique_entity_count"].sum()),
                "fixed_universe_size_sum": int(subset["fixed_universe_size"].sum()),
                "entities_with_smiles_sum": int(subset["entities_with_smiles"].sum()),
                "rdkit_valid_entities_sum": int(subset["rdkit_valid_entities"].sum()),
                "duplicate_record_count_sum": int(subset["duplicate_record_count"].sum()),
                "micro_structure_coverage": safe_div(
                    subset["entities_with_smiles"].sum(), subset["fixed_universe_size"].sum()
                ),
                "micro_rdkit_valid_yield": safe_div(
                    subset["rdkit_valid_entities"].sum(), subset["fixed_universe_size"].sum()
                ),
                "macro_coverage_mean": coverage.mean() if len(coverage) else math.nan,
                "macro_coverage_sd": coverage.std(ddof=1) if len(coverage) > 1 else math.nan,
                "macro_coverage_median": coverage.median() if len(coverage) else math.nan,
                "macro_coverage_q1": coverage.quantile(0.25) if len(coverage) else math.nan,
                "macro_coverage_q3": coverage.quantile(0.75) if len(coverage) else math.nan,
                "macro_coverage_min": coverage.min() if len(coverage) else math.nan,
                "macro_coverage_max": coverage.max() if len(coverage) else math.nan,
                "macro_coverage_mean_ci_low": ci_low,
                "macro_coverage_mean_ci_high": ci_high,
                "macro_rdkit_valid_yield_mean": valid_yield.mean() if len(valid_yield) else math.nan,
                "macro_rdkit_valid_yield_median": valid_yield.median() if len(valid_yield) else math.nan,
                "macro_conditional_validity_mean": conditional.mean() if len(conditional) else math.nan,
                "macro_conditional_validity_median": conditional.median() if len(conditional) else math.nan,
            }
        )
    return pd.DataFrame(output)


def aggregate_transition_metrics(
    frame: pd.DataFrame, iterations: int, seed: int
) -> pd.DataFrame:
    expanded: list[dict[str, Any]] = []
    for _, row in frame.iterrows():
        for level, key in aggregation_memberships(row):
            payload = row.to_dict()
            payload["aggregation_level"] = level
            payload["aggregation_key"] = key
            expanded.append(payload)
    data = pd.DataFrame(expanded)
    output: list[dict[str, Any]] = []
    group_columns = ["scenario", "aggregation_level", "aggregation_key", "transition"]
    for index, subset in data.groupby(group_columns, dropna=False):
        net_rates = subset["net_gain_rate_fixed"].dropna().astype(float)
        fill_rates = subset["fill_rate"].dropna().astype(float)
        ci_low, ci_high = bootstrap_mean_ci(net_rates, iterations, seed + len(output) + 10000)
        net_gain_values = subset["net_structure_gain"].astype(float)
        output.append(
            {
                "scenario": index[0],
                "aggregation_level": index[1],
                "aggregation_key": index[2],
                "transition": index[3],
                "n_papers": int(subset.groupby(["dataset", "sample_id"]).ngroups),
                "fixed_universe_size_sum": int(subset["fixed_universe_size"].sum()),
                "gross_structure_gain_sum": int(subset["gross_structure_gain"].sum()),
                "structure_loss_sum": int(subset["structure_loss"].sum()),
                "net_structure_gain_sum": int(subset["net_structure_gain"].sum()),
                "entry_first_appeared_sum": int(subset["entry_first_appeared"].sum()),
                "entry_disappeared_sum": int(subset["entry_disappeared"].sum()),
                "isomeric_equivalent_sum": int(subset["isomeric_equivalent"].sum()),
                "connectivity_equivalent_sum": int(subset["connectivity_equivalent"].sum()),
                "stereo_only_changed_sum": int(subset["stereo_only_changed"].sum()),
                "connectivity_changed_sum": int(subset["connectivity_changed"].sum()),
                "ambiguous_conflict_sum": int(subset["ambiguous_conflict"].sum()),
                "invalid_to_valid_sum": int(subset["invalid_to_valid"].sum()),
                "valid_to_invalid_sum": int(subset["valid_to_invalid"].sum()),
                "micro_net_gain_rate": safe_div(
                    subset["net_structure_gain"].sum(), subset["fixed_universe_size"].sum()
                ),
                "micro_fill_rate": safe_div(
                    subset["gross_structure_gain"].sum(), subset["missing_before"].sum()
                ),
                "micro_isomeric_retention_rate": safe_div(
                    subset["isomeric_equivalent"].sum(), subset["structures_before"].sum()
                ),
                "micro_connectivity_retention_rate": safe_div(
                    subset["connectivity_equivalent"].sum(), subset["structures_before"].sum()
                ),
                "macro_net_gain_rate_mean": net_rates.mean() if len(net_rates) else math.nan,
                "macro_net_gain_rate_median": net_rates.median() if len(net_rates) else math.nan,
                "macro_net_gain_rate_q1": net_rates.quantile(0.25) if len(net_rates) else math.nan,
                "macro_net_gain_rate_q3": net_rates.quantile(0.75) if len(net_rates) else math.nan,
                "macro_net_gain_rate_mean_ci_low": ci_low,
                "macro_net_gain_rate_mean_ci_high": ci_high,
                "macro_fill_rate_mean": fill_rates.mean() if len(fill_rates) else math.nan,
                "macro_fill_rate_median": fill_rates.median() if len(fill_rates) else math.nan,
                "papers_positive_net_gain": int((net_gain_values > 0).sum()),
                "papers_zero_net_gain": int((net_gain_values == 0).sum()),
                "papers_negative_net_gain": int((net_gain_values < 0).sum()),
                "positive_paper_rate": safe_div(
                    (net_gain_values > 0).sum(), len(net_gain_values)
                ),
            }
        )
    return pd.DataFrame(output)


def cliffs_delta(values_a: Iterable[float], values_b: Iterable[float]) -> float:
    a = [float(value) for value in values_a if not pd.isna(value)]
    b = [float(value) for value in values_b if not pd.isna(value)]
    if not a or not b:
        return math.nan
    greater = 0
    lower = 0
    for left in a:
        for right in b:
            if left > right:
                greater += 1
            elif left < right:
                lower += 1
    return (greater - lower) / (len(a) * len(b))


def holm_adjust(pvalues: list[float]) -> list[float]:
    result = [math.nan] * len(pvalues)
    valid = [(idx, p) for idx, p in enumerate(pvalues) if not pd.isna(p)]
    valid.sort(key=lambda item: item[1])
    running = 0.0
    total = len(valid)
    for rank, (idx, pvalue) in enumerate(valid):
        adjusted = min(1.0, (total - rank) * pvalue)
        running = max(running, adjusted)
        result[idx] = running
    return result


def journal_comparisons(
    checkpoint_frame: pd.DataFrame, transition_frame: pd.DataFrame
) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    checkpoint_metrics = (
        "structure_coverage_fixed",
        "rdkit_valid_yield_fixed",
        "conditional_rdkit_validity",
        "duplicate_collapse_rate",
    )
    transition_metrics = (
        "net_gain_rate_fixed",
        "fill_rate",
        "isomeric_retention_rate",
        "connectivity_retention_rate",
        "connectivity_change_rate",
    )
    for scenario in sorted(checkpoint_frame["scenario"].unique()):
        for article_type in ("Agonist", "Degrader", "Inhibitor"):
            for checkpoint in STAGES:
                subset = checkpoint_frame[
                    (checkpoint_frame["scenario"] == scenario)
                    & (checkpoint_frame["article_type"] == article_type)
                    & (checkpoint_frame["checkpoint"] == checkpoint)
                ]
                for metric in checkpoint_metrics:
                    rows.append(
                        comparison_row(
                            scenario,
                            article_type,
                            "checkpoint",
                            checkpoint,
                            metric,
                            subset[subset["journal"] == "EJMC"][metric],
                            subset[subset["journal"] == "JMC"][metric],
                            "EJMC",
                            "JMC",
                        )
                    )
            for transition in ("A->B", "B->C", "C->D", "D->E"):
                subset = transition_frame[
                    (transition_frame["scenario"] == scenario)
                    & (transition_frame["article_type"] == article_type)
                    & (transition_frame["transition"] == transition)
                ]
                for metric in transition_metrics:
                    rows.append(
                        comparison_row(
                            scenario,
                            article_type,
                            "transition",
                            transition,
                            metric,
                            subset[subset["journal"] == "EJMC"][metric],
                            subset[subset["journal"] == "JMC"][metric],
                            "EJMC",
                            "JMC",
                        )
                    )
    frame = pd.DataFrame(rows)
    if not frame.empty:
        frame["holm_adjusted_p"] = holm_adjust(frame["mann_whitney_p"].tolist())
    return frame


def comparison_row(
    scenario: str,
    stratum: str,
    analysis_kind: str,
    checkpoint_or_transition: str,
    metric: str,
    values_a: Iterable[float],
    values_b: Iterable[float],
    label_a: str,
    label_b: str,
) -> dict[str, Any]:
    a = pd.Series(list(values_a), dtype=float).dropna()
    b = pd.Series(list(values_b), dtype=float).dropna()
    if len(a) and len(b):
        test = stats.mannwhitneyu(a, b, alternative="two-sided")
        pvalue = float(test.pvalue)
    else:
        pvalue = math.nan
    median_a = a.median() if len(a) else math.nan
    median_b = b.median() if len(b) else math.nan
    return {
        "scenario": scenario,
        "stratum": stratum,
        "analysis_kind": analysis_kind,
        "checkpoint_or_transition": checkpoint_or_transition,
        "metric": metric,
        "group_a": label_a,
        "group_b": label_b,
        "n_a": len(a),
        "n_b": len(b),
        "median_a": median_a,
        "median_b": median_b,
        "median_difference_a_minus_b": median_a - median_b,
        "cliffs_delta_a_vs_b": cliffs_delta(a, b),
        "mann_whitney_p": pvalue,
    }


def type_comparisons(
    checkpoint_frame: pd.DataFrame, transition_frame: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    omnibus_rows: list[dict[str, Any]] = []
    pair_rows: list[dict[str, Any]] = []
    checkpoint_metrics = (
        "structure_coverage_fixed",
        "rdkit_valid_yield_fixed",
        "conditional_rdkit_validity",
        "duplicate_collapse_rate",
    )
    transition_metrics = (
        "net_gain_rate_fixed",
        "fill_rate",
        "isomeric_retention_rate",
        "connectivity_retention_rate",
        "connectivity_change_rate",
    )
    type_pairs = (("Agonist", "Degrader"), ("Agonist", "Inhibitor"), ("Degrader", "Inhibitor"))
    for scenario in sorted(checkpoint_frame["scenario"].unique()):
        for journal in ("EJMC", "JMC"):
            specifications: list[tuple[str, str, str, pd.DataFrame]] = []
            for checkpoint in STAGES:
                subset = checkpoint_frame[
                    (checkpoint_frame["scenario"] == scenario)
                    & (checkpoint_frame["journal"] == journal)
                    & (checkpoint_frame["checkpoint"] == checkpoint)
                ]
                for metric in checkpoint_metrics:
                    specifications.append(("checkpoint", checkpoint, metric, subset))
            for transition in ("A->B", "B->C", "C->D", "D->E"):
                subset = transition_frame[
                    (transition_frame["scenario"] == scenario)
                    & (transition_frame["journal"] == journal)
                    & (transition_frame["transition"] == transition)
                ]
                for metric in transition_metrics:
                    specifications.append(("transition", transition, metric, subset))

            for analysis_kind, stage_label, metric, subset in specifications:
                arrays = [
                    subset[subset["article_type"] == article_type][metric].dropna().astype(float)
                    for article_type in ("Agonist", "Degrader", "Inhibitor")
                ]
                if all(len(array) for array in arrays):
                    combined = np.concatenate([array.to_numpy(dtype=float) for array in arrays])
                    if combined.size and np.all(combined == combined[0]):
                        h_stat = 0.0
                        pvalue = 1.0
                    else:
                        test = stats.kruskal(*arrays)
                        h_stat = float(test.statistic)
                        pvalue = float(test.pvalue)
                    n_total = sum(len(array) for array in arrays)
                    epsilon_sq = max(0.0, (h_stat - 3 + 1) / (n_total - 3)) if n_total > 3 else math.nan
                else:
                    h_stat = pvalue = epsilon_sq = math.nan
                omnibus_rows.append(
                    {
                        "scenario": scenario,
                        "journal": journal,
                        "analysis_kind": analysis_kind,
                        "checkpoint_or_transition": stage_label,
                        "metric": metric,
                        "n_agonist": len(arrays[0]),
                        "n_degrader": len(arrays[1]),
                        "n_inhibitor": len(arrays[2]),
                        "median_agonist": arrays[0].median() if len(arrays[0]) else math.nan,
                        "median_degrader": arrays[1].median() if len(arrays[1]) else math.nan,
                        "median_inhibitor": arrays[2].median() if len(arrays[2]) else math.nan,
                        "kruskal_h": h_stat,
                        "kruskal_p": pvalue,
                        "epsilon_squared": epsilon_sq,
                    }
                )
                for left, right in type_pairs:
                    pair_rows.append(
                        comparison_row(
                            scenario,
                            journal,
                            analysis_kind,
                            stage_label,
                            metric,
                            subset[subset["article_type"] == left][metric],
                            subset[subset["article_type"] == right][metric],
                            left,
                            right,
                        )
                    )
    omnibus = pd.DataFrame(omnibus_rows)
    pairs = pd.DataFrame(pair_rows)
    if not omnibus.empty:
        omnibus["holm_adjusted_p"] = holm_adjust(omnibus["kruskal_p"].tolist())
    if not pairs.empty:
        pairs["holm_adjusted_p"] = holm_adjust(pairs["mann_whitney_p"].tolist())
    return omnibus, pairs


def first_structure_summary(entity_frame: pd.DataFrame) -> pd.DataFrame:
    data = entity_frame.copy()
    data["first_structure_stage"] = data["first_structure_stage"].replace("", "Unresolved")
    rows: list[dict[str, Any]] = []
    for scenario in sorted(data["scenario"].unique()):
        scenario_data = data[data["scenario"] == scenario]
        for level in ("group", "journal", "article_type", "overall"):
            if level == "group":
                keys = scenario_data["dataset"].unique()
                column = "dataset"
            elif level == "journal":
                keys = scenario_data["journal"].unique()
                column = "journal"
            elif level == "article_type":
                keys = scenario_data["article_type"].unique()
                column = "article_type"
            else:
                keys = ["All"]
                column = ""
            for key in keys:
                subset = scenario_data if level == "overall" else scenario_data[scenario_data[column] == key]
                total = len(subset)
                for first_stage in (*STAGES, "Unresolved"):
                    count = int((subset["first_structure_stage"] == first_stage).sum())
                    rows.append(
                        {
                            "scenario": scenario,
                            "aggregation_level": level,
                            "aggregation_key": key,
                            "first_structure_stage": first_stage,
                            "entity_count": count,
                            "entity_share": safe_div(count, total),
                            "total_entities": total,
                        }
                    )
    return pd.DataFrame(rows)


def build_denominator_audit(
    checkpoint_frame: pd.DataFrame, transition_frame: pd.DataFrame
) -> pd.DataFrame:
    checkpoint_lookup = checkpoint_frame.set_index(
        ["scenario", "dataset", "sample_id", "checkpoint"]
    )
    rows: list[dict[str, Any]] = []
    for _, transition in transition_frame.iterrows():
        before_name, after_name = str(transition["transition"]).split("->", maxsplit=1)
        key_before = (
            transition["scenario"],
            transition["dataset"],
            transition["sample_id"],
            before_name,
        )
        key_after = (
            transition["scenario"],
            transition["dataset"],
            transition["sample_id"],
            after_name,
        )
        before = checkpoint_lookup.loc[key_before]
        after = checkpoint_lookup.loc[key_after]
        raw_delta = int(after["raw_record_count"] - before["raw_record_count"])
        entity_delta = int(after["unique_entity_count"] - before["unique_entity_count"])
        duplicate_delta = int(
            after["duplicate_record_count"] - before["duplicate_record_count"]
        )
        rows.append(
            {
                "scenario": transition["scenario"],
                "dataset": transition["dataset"],
                "journal": transition["journal"],
                "article_type": transition["article_type"],
                "sample_id": transition["sample_id"],
                "transition": transition["transition"],
                "fixed_universe_size": transition["fixed_universe_size"],
                "raw_records_before": int(before["raw_record_count"]),
                "raw_records_after": int(after["raw_record_count"]),
                "raw_record_delta": raw_delta,
                "linked_raw_records_before": int(before["linked_raw_record_count"]),
                "linked_raw_records_after": int(after["linked_raw_record_count"]),
                "linked_raw_record_delta": int(
                    after["linked_raw_record_count"]
                    - before["linked_raw_record_count"]
                ),
                "unlinked_raw_records_before": int(before["unlinked_raw_record_count"]),
                "unlinked_raw_records_after": int(after["unlinked_raw_record_count"]),
                "unlinked_raw_record_delta": int(
                    after["unlinked_raw_record_count"]
                    - before["unlinked_raw_record_count"]
                ),
                "unlinked_raw_with_smiles_before": int(
                    before["unlinked_raw_with_smiles"]
                ),
                "unlinked_raw_with_smiles_after": int(
                    after["unlinked_raw_with_smiles"]
                ),
                "unique_entities_before": int(before["unique_entity_count"]),
                "unique_entities_after": int(after["unique_entity_count"]),
                "unique_entity_delta": entity_delta,
                "duplicate_records_before": int(before["duplicate_record_count"]),
                "duplicate_records_after": int(after["duplicate_record_count"]),
                "duplicate_record_delta": duplicate_delta,
                "entries_first_appeared": int(transition["entry_first_appeared"]),
                "entries_disappeared": int(transition["entry_disappeared"]),
                "entity_balance_check": int(
                    transition["entry_first_appeared"] - transition["entry_disappeared"]
                ),
                "entity_balance_matches_delta": bool(
                    entity_delta
                    == transition["entry_first_appeared"]
                    - transition["entry_disappeared"]
                ),
                "gross_structure_gain": int(transition["gross_structure_gain"]),
                "structure_loss": int(transition["structure_loss"]),
                "net_structure_gain": int(transition["net_structure_gain"]),
            }
        )
    return pd.DataFrame(rows)


def build_a_to_e_summaries(
    checkpoint_frame: pd.DataFrame, iterations: int, seed: int
) -> tuple[pd.DataFrame, pd.DataFrame]:
    index_columns = ["scenario", "dataset", "journal", "article_type", "sample_id"]
    selected = checkpoint_frame[
        checkpoint_frame["checkpoint"].isin(["A", "E"])
    ].copy()
    values = selected.pivot(
        index=index_columns,
        columns="checkpoint",
        values=[
            "fixed_universe_size",
            "entities_with_smiles",
            "rdkit_valid_entities",
            "structure_coverage_fixed",
            "rdkit_valid_yield_fixed",
        ],
    )
    values.columns = [f"{metric}_{stage}" for metric, stage in values.columns]
    values = values.reset_index()
    values["structure_gain_A_to_E"] = (
        values["entities_with_smiles_E"] - values["entities_with_smiles_A"]
    )
    values["coverage_gain_A_to_E"] = (
        values["structure_coverage_fixed_E"] - values["structure_coverage_fixed_A"]
    )
    values["rdkit_valid_gain_A_to_E"] = (
        values["rdkit_valid_entities_E"] - values["rdkit_valid_entities_A"]
    )
    values["rdkit_valid_yield_gain_A_to_E"] = (
        values["rdkit_valid_yield_fixed_E"] - values["rdkit_valid_yield_fixed_A"]
    )

    expanded: list[dict[str, Any]] = []
    for _, row in values.iterrows():
        for level, key in aggregation_memberships(row):
            payload = row.to_dict()
            payload["aggregation_level"] = level
            payload["aggregation_key"] = key
            expanded.append(payload)
    expanded_frame = pd.DataFrame(expanded)
    summaries: list[dict[str, Any]] = []
    for index, subset in expanded_frame.groupby(
        ["scenario", "aggregation_level", "aggregation_key"], dropna=False
    ):
        gains = subset["coverage_gain_A_to_E"].dropna().astype(float)
        ci_low, ci_high = bootstrap_mean_ci(gains, iterations, seed + len(summaries) + 20000)
        universe_total = subset["fixed_universe_size_A"].sum()
        structure_gain_total = subset["structure_gain_A_to_E"].sum()
        summaries.append(
            {
                "scenario": index[0],
                "aggregation_level": index[1],
                "aggregation_key": index[2],
                "n_papers": int(subset.groupby(["dataset", "sample_id"]).ngroups),
                "fixed_universe_size_sum": int(universe_total),
                "structures_A_sum": int(subset["entities_with_smiles_A"].sum()),
                "structures_E_sum": int(subset["entities_with_smiles_E"].sum()),
                "structure_gain_A_to_E_sum": int(structure_gain_total),
                "micro_coverage_gain_A_to_E": safe_div(
                    structure_gain_total, universe_total
                ),
                "macro_coverage_gain_mean": gains.mean() if len(gains) else math.nan,
                "macro_coverage_gain_median": gains.median() if len(gains) else math.nan,
                "macro_coverage_gain_q1": gains.quantile(0.25) if len(gains) else math.nan,
                "macro_coverage_gain_q3": gains.quantile(0.75) if len(gains) else math.nan,
                "macro_coverage_gain_mean_ci_low": ci_low,
                "macro_coverage_gain_mean_ci_high": ci_high,
                "papers_positive_gain": int((gains > 0).sum()),
                "papers_zero_gain": int((gains == 0).sum()),
                "papers_negative_gain": int((gains < 0).sum()),
            }
        )
    return values, pd.DataFrame(summaries)


def write_frame(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, encoding="utf-8-sig")


def write_group_outputs(
    output_root: Path,
    inventory: pd.DataFrame,
    native: pd.DataFrame,
    entity_frame: pd.DataFrame,
    checkpoint_frame: pd.DataFrame,
    transition_frame: pd.DataFrame,
    transition_detail: pd.DataFrame,
    checkpoint_summary: pd.DataFrame,
    transition_summary: pd.DataFrame,
) -> None:
    for dataset, _, _ in GROUPS:
        group_dir = output_root / "groups" / dataset
        write_frame(inventory[inventory["dataset"] == dataset], group_dir / "snapshot_inventory.csv")
        write_frame(native[native["dataset"] == dataset], group_dir / "snapshot_native_metrics.csv")
        write_frame(entity_frame[entity_frame["dataset"] == dataset], group_dir / "entity_ledger.csv")
        write_frame(
            checkpoint_frame[checkpoint_frame["dataset"] == dataset],
            group_dir / "paper_checkpoint_metrics.csv",
        )
        write_frame(
            transition_frame[transition_frame["dataset"] == dataset],
            group_dir / "paper_transition_metrics.csv",
        )
        write_frame(
            transition_detail[transition_detail["dataset"] == dataset],
            group_dir / "entity_transition_detail.csv",
        )
        write_frame(
            checkpoint_summary[
                (checkpoint_summary["aggregation_level"] == "group")
                & (checkpoint_summary["aggregation_key"] == dataset)
            ],
            group_dir / "group_checkpoint_summary.csv",
        )
        write_frame(
            transition_summary[
                (transition_summary["aggregation_level"] == "group")
                & (transition_summary["aggregation_key"] == dataset)
            ],
            group_dir / "group_transition_summary.csv",
        )


def build_readme(
    output_root: Path,
    input_root: Path,
    inventory: pd.DataFrame,
    checkpoint_summary: pd.DataFrame,
) -> None:
    primary = checkpoint_summary[
        (checkpoint_summary["scenario"] == "primary_complete_case")
        & (checkpoint_summary["aggregation_level"] == "overall")
    ]
    sample_counts = (
        primary[["checkpoint", "n_papers"]]
        .drop_duplicates()
        .sort_values("checkpoint")
        .to_dict(orient="records")
    )
    missing = inventory[inventory["snapshot_status"] == "missing_checkpoint"]
    text = f"""# CP-A--E no-Gold snapshot analysis

## Scope

- Input root: `{input_root.resolve()}`
- Gold labels: not used
- Manual `*-jmc*.csv` files: not used
- Final activity exports: not used
- External APIs: not used
- Structure parsing and canonicalization: local RDKit only

## Scenarios

- `primary_complete_case`: 59 papers with complete A--E observations. EJMCDegrader/5 A/B are valid logical empty snapshots. JMCInhibitor/34 is excluded from fixed-universe A--E metrics.
- `sensitivity_carry_forward`: 60 papers. JMCInhibitor/34 CP-B is carried forward unchanged to C/D/E and explicitly marked as imputed.

Primary paper counts by checkpoint: `{json.dumps(sample_counts, ensure_ascii=False)}`

## Missing observed checkpoints

`{missing[["dataset", "sample_id", "checkpoint"]].to_dict(orient="records")}`

## Interpretation boundary

The outputs quantify observed entity consolidation, structure availability, RDKit parseability, stage-to-stage fills, losses, retention, and structural disagreement. They do not estimate structure accuracy, precision, recall, true correction, or automatic-deposition safety.

Entity-level metrics require a linkable `compound_id` or `compound_name`. Identity-less OPSIN rows (including `NA`/`UNASSIGNED`) are retained in raw and unlinked-row audit columns but excluded from the compound-entity denominator. A label stored as `compound_name` in CP-A/B and upgraded to the identical `compound_id` in CP-C is treated as the same entity.
"""
    (output_root / "README.md").write_text(text, encoding="utf-8")


def main() -> int:
    args = parse_args()
    input_root = args.input_root.resolve()
    output_root = args.output_root.resolve()
    output_root.mkdir(parents=True, exist_ok=True)
    random.seed(args.seed)

    samples = discover_samples(input_root)
    inventory_rows: list[dict[str, Any]] = []
    native_rows: list[dict[str, Any]] = []
    primary_entity_rows: list[dict[str, Any]] = []
    primary_stage_rows: list[dict[str, Any]] = []
    primary_transition_rows: list[dict[str, Any]] = []
    primary_transition_detail: list[dict[str, Any]] = []
    sensitivity_entity_rows: list[dict[str, Any]] = []
    sensitivity_stage_rows: list[dict[str, Any]] = []
    sensitivity_transition_rows: list[dict[str, Any]] = []
    sensitivity_transition_detail: list[dict[str, Any]] = []

    for sample in samples:
        observed, inventory = load_observed_stages(sample)
        inventory_rows.extend(inventory)
        for stage in observed.values():
            native_rows.append(stage_native_metrics(sample, stage))

        if all(stage in observed for stage in STAGES):
            entity, stage_rows, transition, detail = fixed_universe_rows(
                sample, observed, "primary_complete_case"
            )
            primary_entity_rows.extend(entity)
            primary_stage_rows.extend(stage_rows)
            primary_transition_rows.extend(transition)
            primary_transition_detail.extend(detail)

        sensitivity = dict(observed)
        carry_stages = CARRY_FORWARD.get((sample["dataset"], sample["sample_id"]), ())
        if carry_stages and "B" in sensitivity:
            source = sensitivity["B"]
            for stage_name in carry_stages:
                if stage_name not in sensitivity:
                    sensitivity[stage_name] = copied_stage(stage_name, source)
                    source = sensitivity[stage_name]
        if all(stage in sensitivity for stage in STAGES):
            entity, stage_rows, transition, detail = fixed_universe_rows(
                sample, sensitivity, "sensitivity_carry_forward"
            )
            sensitivity_entity_rows.extend(entity)
            sensitivity_stage_rows.extend(stage_rows)
            sensitivity_transition_rows.extend(transition)
            sensitivity_transition_detail.extend(detail)

    inventory_frame = pd.DataFrame(inventory_rows)
    native_frame = pd.DataFrame(native_rows)
    entity_frame = pd.DataFrame(primary_entity_rows + sensitivity_entity_rows)
    checkpoint_frame = pd.DataFrame(primary_stage_rows + sensitivity_stage_rows)
    transition_frame = pd.DataFrame(primary_transition_rows + sensitivity_transition_rows)
    transition_detail_frame = pd.DataFrame(
        primary_transition_detail + sensitivity_transition_detail
    )

    checkpoint_summary = aggregate_checkpoint_metrics(
        checkpoint_frame, args.bootstrap_iterations, args.seed
    )
    transition_summary = aggregate_transition_metrics(
        transition_frame, args.bootstrap_iterations, args.seed
    )
    denominator_audit = build_denominator_audit(checkpoint_frame, transition_frame)
    paper_a_to_e, aggregate_a_to_e = build_a_to_e_summaries(
        checkpoint_frame, args.bootstrap_iterations, args.seed
    )
    journal_comparison = journal_comparisons(checkpoint_frame, transition_frame)
    type_omnibus, type_pairs = type_comparisons(checkpoint_frame, transition_frame)
    first_stage = first_structure_summary(entity_frame)

    write_frame(inventory_frame, output_root / "snapshot_inventory.csv")
    write_frame(native_frame, output_root / "snapshot_native_metrics.csv")
    write_frame(entity_frame, output_root / "entity_ledger.csv")
    write_frame(checkpoint_frame, output_root / "paper_checkpoint_metrics.csv")
    write_frame(transition_frame, output_root / "paper_transition_metrics.csv")
    write_frame(transition_detail_frame, output_root / "entity_transition_detail.csv")
    write_frame(denominator_audit, output_root / "denominator_audit.csv")
    write_frame(checkpoint_summary, output_root / "aggregate_checkpoint_summary.csv")
    write_frame(transition_summary, output_root / "aggregate_transition_summary.csv")
    write_frame(paper_a_to_e, output_root / "paper_A_to_E_summary.csv")
    write_frame(aggregate_a_to_e, output_root / "aggregate_A_to_E_summary.csv")
    write_frame(first_stage, output_root / "first_structure_stage_summary.csv")
    write_frame(journal_comparison, output_root / "journal_comparison_by_article_type.csv")
    write_frame(type_omnibus, output_root / "article_type_comparison_omnibus.csv")
    write_frame(type_pairs, output_root / "article_type_comparison_pairwise.csv")

    write_group_outputs(
        output_root,
        inventory_frame,
        native_frame,
        entity_frame,
        checkpoint_frame,
        transition_frame,
        transition_detail_frame,
        checkpoint_summary,
        transition_summary,
    )
    build_readme(output_root, input_root, inventory_frame, checkpoint_summary)

    run_summary = {
        "input_root": str(input_root),
        "output_root": str(output_root),
        "groups": [group[0] for group in GROUPS],
        "discovered_samples": len(samples),
        "primary_groups": int(
            checkpoint_frame[checkpoint_frame["scenario"] == "primary_complete_case"][
                "sample_id"
            ].groupby(
                checkpoint_frame[checkpoint_frame["scenario"] == "primary_complete_case"][
                    "dataset"
                ]
            ).ngroups
        ),
        "primary_papers": int(
            checkpoint_frame[checkpoint_frame["scenario"] == "primary_complete_case"]
            .groupby(["dataset", "sample_id"])
            .ngroups
        ),
        "sensitivity_papers": int(
            checkpoint_frame[checkpoint_frame["scenario"] == "sensitivity_carry_forward"]
            .groupby(["dataset", "sample_id"])
            .ngroups
        ),
        "inventory_missing_checkpoints": int(
            (inventory_frame["snapshot_status"] == "missing_checkpoint").sum()
        ),
        "logical_empty_checkpoints": int(
            (inventory_frame["snapshot_status"] == "logical_empty_no_iupac").sum()
        ),
        "rdkit_version": rdkit.__version__,
    }
    (output_root / "run_summary.json").write_text(
        json.dumps(run_summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(run_summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
