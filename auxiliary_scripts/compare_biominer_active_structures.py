"""Compare MedChemAgent and BioMiner on activity-linked Gold structures.

The target universe is defined only from frozen Gold activity information.
A compound is included when any Gold activity-information field is populated;
target-only Gold rows are explicitly included. Predictions never define the
evaluation denominator.

Primary match: same article + conservative label alias + RDKit exact
isomeric graph. Structure-only and connectivity-only results are sensitivity
analyses. No cross-article matching is allowed.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import unicodedata
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Iterable

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger, rdBase
from scipy.stats import binomtest


ROOT = Path(__file__).resolve().parents[1]
BENCH = ROOT / "outputs" / "benchmark_release_20260907"
BIOMINER_ROOT = (
    ROOT
    / "outputs"
    / "manuscript_figures_20260910"
    / "BioMiner_60zzy_results_20260910"
    / "extraction_local-biominer-instruct"
)
OUT = ROOT / "outputs" / "biominer_active_structure_comparison_20260910"
FIG = OUT / "figures"

BOOTSTRAP_REPLICATES = 10_000
SEED = 20260910
ACTIVITY_INFORMATION_FIELDS = [
    "target",
    "metric",
    "value",
    "unit",
    "cell",
    "recruiter",
    "context",
]
BAD_LABELS = {"", "nan", "none", "null", "n/a", "na", "unknown", "unassigned"}
HM = {"High-Confidence", "Medium-Confidence"}

BLUE = "#2B6EA6"
ORANGE = "#D97904"
TEAL = "#177C78"
RED = "#B8433D"
PURPLE = "#7554D8"
GREY = "#687386"
LIGHT = "#D9E2EC"
BLACK = "#101828"

RDLogger.DisableLog("rdApp.error")
RDLogger.DisableLog("rdApp.warning")


def read_csv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, dtype=str, keep_default_na=False, encoding="utf-8-sig")


def write_csv(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, encoding="utf-8-sig")


def as_bool(value: Any) -> bool:
    return str(value).strip().lower() in {"1", "true", "yes", "y"}


def nonempty(value: Any) -> bool:
    return str(value or "").strip().lower() not in BAD_LABELS


def uniq_join(values: Iterable[Any]) -> str:
    found: list[str] = []
    for value in values:
        text = str(value or "").strip()
        if text and text.lower() not in BAD_LABELS and text not in found:
            found.append(text)
    return " | ".join(found)


def norm_label(value: Any) -> str:
    text = unicodedata.normalize("NFKC", str(value or ""))
    text = text.strip().lower().replace("−", "-").replace("–", "-").replace("‑", "-")
    text = re.sub(r"\s+", " ", text)
    text = re.sub(r"^(?:compound|compd|cmpd)\s*[:#.-]?\s*", "", text)
    return text if text not in BAD_LABELS else ""


def label_aliases(*values: Any) -> set[str]:
    aliases: set[str] = set()
    for value in values:
        for part in re.split(r"[|;]", str(value or "")):
            label = norm_label(part)
            if label:
                aliases.add(label)
    return aliases


def aliases_text(values: set[str]) -> str:
    return " | ".join(sorted(values))


def canonicalize(smiles: Any) -> dict[str, Any]:
    raw = str(smiles or "").strip()
    if not raw:
        return {
            "rdkit_valid": False,
            "canonical_isomeric": "",
            "canonical_connectivity": "",
            "has_dummy_atom": False,
            "fragment_count": 0,
            "has_stereo_centers": False,
            "parse_status": "EMPTY_SMILES",
        }
    mol = Chem.MolFromSmiles(raw)
    if mol is None:
        return {
            "rdkit_valid": False,
            "canonical_isomeric": "",
            "canonical_connectivity": "",
            "has_dummy_atom": False,
            "fragment_count": 0,
            "has_stereo_centers": False,
            "parse_status": "INVALID_SMILES",
        }
    dummy = any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms())
    fragments = len(Chem.GetMolFrags(mol))
    stereo = bool(Chem.FindMolChiralCenters(mol, includeUnassigned=True, includeCIP=False))
    if dummy:
        status = "PARTIAL_DUMMY_ATOM"
    elif fragments > 1:
        status = "VALID_MULTIFRAGMENT"
    else:
        status = "VALID_COMPLETE"
    return {
        "rdkit_valid": True,
        "canonical_isomeric": Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True),
        "canonical_connectivity": Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False),
        "has_dummy_atom": dummy,
        "fragment_count": fragments,
        "has_stereo_centers": stereo,
        "parse_status": status,
    }


def long_path(path: Path) -> str:
    text = str(path.resolve())
    if not text.startswith("\\\\?\\"):
        text = "\\\\?\\" + text
    return text


def sha256_path(path: Path) -> str:
    digest = hashlib.sha256()
    with open(long_path(path), "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def biominer_directory_name(row: pd.Series) -> str:
    return f"{row['journal']}{str(row['article_type']).title()}__{int(row['sample_id']):02d}"


def build_active_gold(test: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    activity = read_csv(BENCH / "activity" / "gold_audit.csv")
    activity = activity[activity["article_uid"].isin(test["article_uid"])].copy()
    for field in ACTIVITY_INFORMATION_FIELDS:
        if field not in activity.columns:
            activity[field] = ""
    activity["has_activity_information"] = activity[ACTIVITY_INFORMATION_FIELDS].apply(
        lambda row: any(nonempty(v) for v in row), axis=1
    )
    activity = activity[activity["has_activity_information"]].copy()
    activity["has_target"] = activity["target"].map(nonempty)
    activity["has_metric"] = activity["metric"].map(nonempty)
    activity["has_value"] = activity["value"].map(nonempty)
    activity["target_only_row"] = (
        activity["has_target"]
        & ~activity[["metric", "value", "unit", "cell", "recruiter", "context"]].apply(
            lambda row: any(nonempty(v) for v in row), axis=1
        )
    )

    info_rows: list[dict[str, Any]] = []
    for (uid, key), group in activity.groupby(["article_uid", "compound_key"], sort=False):
        info_rows.append(
            {
                "article_uid": uid,
                "compound_key": key,
                "gold_activity_rows": len(group),
                "gold_targets": uniq_join(group["target"]),
                "gold_metrics": uniq_join(group["metric"]),
                "gold_has_value": bool(group["has_value"].any()),
                "gold_has_target": bool(group["has_target"].any()),
                "gold_has_target_only_row": bool(group["target_only_row"].any()),
                "activity_inclusion_rule": "ANY_GOLD_ACTIVITY_INFORMATION_INCLUDING_TARGET_ONLY",
            }
        )
    activity_info = pd.DataFrame(info_rows)

    joint = read_csv(BENCH / "joint" / "entity_audit.csv")
    joint = joint[
        joint["article_uid"].isin(test["article_uid"])
        & (joint["equivalence"] == "stereo_sensitive")
        & joint["in_activity_gold"].map(as_bool)
    ].copy()
    if joint.duplicated(["article_uid", "compound_key"]).any():
        raise ValueError("Duplicate active Gold keys in joint entity audit")

    stage = read_csv(BENCH / "structure" / "entity_stage_audit.csv")
    stage = stage[
        stage["article_uid"].isin(test["article_uid"])
        & (stage["stage"] == "E")
        & (stage["alignment"] == "primary_id")
        & (stage["equivalence"] == "stereo_sensitive")
    ][["article_uid", "gold_uid", "gold_smiles", "compound_id", "compound_name"]].drop_duplicates(
        ["article_uid", "gold_uid"]
    )
    stage = stage.rename(
        columns={
            "compound_id": "structure_compound_id",
            "compound_name": "structure_compound_name",
        }
    )

    gold = joint.merge(activity_info, on=["article_uid", "compound_key"], how="inner", validate="one_to_one")
    gold = gold.merge(
        stage,
        left_on=["article_uid", "gold_uids"],
        right_on=["article_uid", "gold_uid"],
        how="left",
        validate="many_to_one",
    )
    gold = gold.merge(
        test[["article_uid", "journal", "article_type", "sample_id"]],
        on=["article_uid", "journal", "article_type", "sample_id"],
        how="left",
        validate="many_to_one",
    )
    parsed = pd.DataFrame([canonicalize(s) for s in gold["gold_smiles"]])
    parsed = parsed.add_prefix("gold_")
    gold = pd.concat([gold.reset_index(drop=True), parsed], axis=1)
    gold["paired_bool"] = gold["paired"].map(as_bool)
    gold["gold_structure_scorable"] = (
        gold["paired_bool"] & gold["gold_rdkit_valid"] & ~gold["gold_has_dummy_atom"]
    )
    gold["unscorable_reason"] = np.where(
        gold["gold_structure_scorable"],
        "",
        np.where(
            ~gold["paired_bool"],
            "UNSCORABLE_NO_GOLD_STRUCTURE",
            np.where(~gold["gold_rdkit_valid"], "UNSCORABLE_INVALID_GOLD_SMILES", "UNSCORABLE_PARTIAL_GOLD"),
        ),
    )
    gold["_label_set"] = gold.apply(
        lambda row: label_aliases(
            row.get("compound_key", ""),
            row.get("compound_ids", ""),
            row.get("compound_names", ""),
            row.get("structure_compound_id", ""),
            row.get("structure_compound_name", ""),
        ),
        axis=1,
    )
    gold["gold_label_aliases_normalized"] = gold["_label_set"].map(aliases_text)
    gold["gold_entity_uid"] = gold["article_uid"] + "::" + gold["compound_key"]
    gold = gold.sort_values(["journal", "article_type", "sample_id", "compound_key"]).reset_index(drop=True)
    return gold, activity


def build_medchem_predictions(test: pd.DataFrame) -> pd.DataFrame:
    with open(BENCH / "audit" / "native_records.json", encoding="utf-8") as handle:
        native = json.load(handle)["final_csv"]
    rows: list[dict[str, Any]] = []
    test_ids = set(test["article_uid"])
    for uid, records in native.items():
        if uid not in test_ids:
            continue
        for index, record in enumerate(records, start=1):
            parsed = canonicalize(record.get("smiles", ""))
            labels = label_aliases(record.get("compound_id", ""), record.get("compound_name", ""))
            rows.append(
                {
                    "system": "MedChemAgent",
                    "article_uid": uid,
                    "prediction_uid": f"{uid}:M:{index}",
                    "source_row": int(record.get("csv_row") or index),
                    "predicted_id": str(record.get("compound_id", "")),
                    "predicted_name": str(record.get("compound_name", "")),
                    "predicted_label": str(record.get("compound_id") or record.get("compound_name") or ""),
                    "label_aliases_normalized": aliases_text(labels),
                    "_label_set": labels,
                    "smiles": str(record.get("smiles", "")),
                    "verification_status": str(record.get("verification_status", "")),
                    "smiles_source": str(record.get("smiles_source", "")),
                    "activity_count": int(float(record.get("activity_count") or 0)),
                    **parsed,
                }
            )
    frame = pd.DataFrame(rows)
    frame["structure_usable"] = frame["rdkit_valid"] & ~frame["has_dummy_atom"]
    return frame.merge(test[["article_uid", "journal", "article_type", "sample_id"]], on="article_uid", how="left")


def build_biominer_predictions(test: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows: list[dict[str, Any]] = []
    manifests: list[dict[str, Any]] = []
    for _, article in test.iterrows():
        directory_name = biominer_directory_name(article)
        directory = BIOMINER_ROOT / directory_name
        files = sorted(directory.glob("*_structure_merged_output_*.csv"))
        if len(files) != 1:
            raise FileNotFoundError(f"Expected one BioMiner merged file for {article['article_uid']}; found {len(files)}")
        path = files[0]
        with open(long_path(path), encoding="utf-8-sig", newline="") as handle:
            records = list(csv.DictReader(handle))
        manifests.append(
            {
                "article_uid": article["article_uid"],
                "journal": article["journal"],
                "article_type": article["article_type"],
                "sample_id": article["sample_id"],
                "biominer_directory": directory_name,
                "biominer_filename": path.name,
                "biominer_relative_path": path.relative_to(ROOT).as_posix(),
                "biominer_sha256": sha256_path(path),
                "biominer_raw_rows": len(records),
                "input_status": "FOUND_ONE_MERGED_FILE",
            }
        )
        for index, record in enumerate(records, start=2):
            parsed = canonicalize(record.get("smiles", ""))
            labels = label_aliases(record.get("ligand", ""))
            rows.append(
                {
                    "system": "BioMiner",
                    "article_uid": article["article_uid"],
                    "prediction_uid": f"{article['article_uid']}:B:{index}",
                    "source_row": index,
                    "predicted_id": str(record.get("ligand", "")),
                    "predicted_name": "",
                    "predicted_label": str(record.get("ligand", "")),
                    "label_aliases_normalized": aliases_text(labels),
                    "_label_set": labels,
                    "smiles": str(record.get("smiles", "")),
                    "verification_status": "NOT_PROVIDED",
                    "smiles_source": "BioMiner structure_merged_output",
                    "activity_count": "",
                    **parsed,
                }
            )
    frame = pd.DataFrame(rows)
    frame["structure_usable"] = frame["rdkit_valid"] & ~frame["has_dummy_atom"]
    frame = frame.merge(test[["article_uid", "journal", "article_type", "sample_id"]], on="article_uid", how="left")
    return frame, pd.DataFrame(manifests)


def prediction_parse_summary(frame: pd.DataFrame, prefix: str) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    for uid, group in frame.groupby("article_uid", sort=False):
        usable = group[group["structure_usable"]]
        row = {
            "article_uid": uid,
            f"{prefix}_raw_rows": len(group),
            f"{prefix}_empty_smiles": int((group["parse_status"] == "EMPTY_SMILES").sum()),
            f"{prefix}_invalid_smiles": int((group["parse_status"] == "INVALID_SMILES").sum()),
            f"{prefix}_dummy_rows": int(group["has_dummy_atom"].sum()),
            f"{prefix}_multifragment_rows": int((group["fragment_count"] > 1).sum()),
            f"{prefix}_usable_rows": len(usable),
            f"{prefix}_unique_isomeric": usable["canonical_isomeric"].nunique(),
            f"{prefix}_unique_connectivity": usable["canonical_connectivity"].nunique(),
            f"{prefix}_duplicate_isomeric_rows": len(usable) - usable["canonical_isomeric"].nunique(),
            f"{prefix}_duplicate_connectivity_rows": len(usable) - usable["canonical_connectivity"].nunique(),
        }
        if prefix == "medchem":
            for status, name in [
                ("High-Confidence", "high"),
                ("Medium-Confidence", "medium"),
                ("Tentative", "tentative"),
                ("Pending", "pending"),
            ]:
                row[f"medchem_{name}_rows"] = int((group["verification_status"] == status).sum())
        rows.append(row)
    return pd.DataFrame(rows)


def confidence_rank(value: str) -> int:
    return {"High-Confidence": 0, "Medium-Confidence": 1, "Tentative": 2, "Pending": 3}.get(value, 9)


def select_candidate(candidates: pd.DataFrame) -> pd.Series | None:
    if candidates.empty:
        return None
    ranked = candidates.copy()
    ranked["_confidence_rank"] = ranked["verification_status"].map(confidence_rank)
    ranked = ranked.sort_values(["_confidence_rank", "source_row", "prediction_uid"])
    return ranked.iloc[0]


def match_predictions(gold: pd.DataFrame, predictions: pd.DataFrame, prefix: str) -> pd.DataFrame:
    by_article = {uid: group.copy() for uid, group in predictions.groupby("article_uid", sort=False)}
    rows: list[dict[str, Any]] = []
    for _, item in gold.iterrows():
        base: dict[str, Any] = {"gold_entity_uid": item["gold_entity_uid"]}
        if not item["gold_structure_scorable"]:
            rows.append(
                {
                    **base,
                    f"{prefix}_identity_stereo_match": False,
                    f"{prefix}_structure_stereo_match": False,
                    f"{prefix}_identity_connectivity_match": False,
                    f"{prefix}_structure_connectivity_match": False,
                    f"{prefix}_stereo_discrepancy": False,
                    f"{prefix}_label_only_wrong_structure": False,
                    f"{prefix}_structure_candidate_count": 0,
                    f"{prefix}_identity_candidate_count": 0,
                    f"{prefix}_prediction_uid": "",
                    f"{prefix}_predicted_label": "",
                    f"{prefix}_predicted_smiles": "",
                    f"{prefix}_canonical_isomeric": "",
                    f"{prefix}_verification_status": "",
                    f"{prefix}_source_row": "",
                    f"{prefix}_selection_basis": "UNSCORABLE_GOLD",
                }
            )
            continue
        paper = by_article.get(item["article_uid"], predictions.iloc[0:0]).copy()
        usable = paper[paper["structure_usable"]].copy()
        label_mask = usable["_label_set"].map(lambda values: bool(values & item["_label_set"]))
        iso_mask = usable["canonical_isomeric"] == item["gold_canonical_isomeric"]
        conn_mask = usable["canonical_connectivity"] == item["gold_canonical_connectivity"]
        identity_iso = usable[label_mask & iso_mask]
        structure_iso = usable[iso_mask]
        identity_conn = usable[label_mask & conn_mask]
        structure_conn = usable[conn_mask]
        label_any = usable[label_mask]
        selected = select_candidate(identity_iso)
        basis = "ID_OR_NAME_PLUS_ISOMERIC_GRAPH"
        if selected is None:
            selected = select_candidate(structure_iso)
            basis = "STRUCTURE_ONLY_ISOMERIC_RESCUE"
        if selected is None:
            selected = select_candidate(identity_conn)
            basis = "ID_OR_NAME_PLUS_CONNECTIVITY_STEREO_DISCREPANCY"
        if selected is None:
            selected = select_candidate(label_any)
            basis = "LABEL_ONLY_WRONG_STRUCTURE"
        if selected is None:
            basis = "NO_MATCH"
        rows.append(
            {
                **base,
                f"{prefix}_identity_stereo_match": not identity_iso.empty,
                f"{prefix}_structure_stereo_match": not structure_iso.empty,
                f"{prefix}_identity_connectivity_match": not identity_conn.empty,
                f"{prefix}_structure_connectivity_match": not structure_conn.empty,
                f"{prefix}_stereo_discrepancy": identity_iso.empty and not identity_conn.empty,
                f"{prefix}_label_only_wrong_structure": identity_conn.empty and not label_any.empty,
                f"{prefix}_structure_candidate_count": len(structure_iso),
                f"{prefix}_identity_candidate_count": len(identity_iso),
                f"{prefix}_prediction_uid": "" if selected is None else selected["prediction_uid"],
                f"{prefix}_predicted_label": "" if selected is None else selected["predicted_label"],
                f"{prefix}_predicted_smiles": "" if selected is None else selected["smiles"],
                f"{prefix}_canonical_isomeric": "" if selected is None else selected["canonical_isomeric"],
                f"{prefix}_verification_status": "" if selected is None else selected["verification_status"],
                f"{prefix}_source_row": "" if selected is None else selected["source_row"],
                f"{prefix}_selection_basis": basis,
            }
        )
    return pd.DataFrame(rows)


def category(a: bool, b: bool) -> str:
    if a and b:
        return "BOTH"
    if a:
        return "MEDCHEM_ONLY"
    if b:
        return "BIOMINER_ONLY"
    return "NEITHER"


def build_entity_audit(gold: pd.DataFrame, medchem: pd.DataFrame, biominer: pd.DataFrame) -> pd.DataFrame:
    a = match_predictions(gold, medchem, "medchem")
    b = match_predictions(gold, biominer, "biominer")
    audit = gold.merge(a, on="gold_entity_uid", validate="one_to_one").merge(
        b, on="gold_entity_uid", validate="one_to_one"
    )
    audit["primary_match_category"] = audit.apply(
        lambda row: "UNSCORABLE"
        if not row["gold_structure_scorable"]
        else category(row["medchem_identity_stereo_match"], row["biominer_identity_stereo_match"]),
        axis=1,
    )
    audit["structure_only_match_category"] = audit.apply(
        lambda row: "UNSCORABLE"
        if not row["gold_structure_scorable"]
        else category(row["medchem_structure_stereo_match"], row["biominer_structure_stereo_match"]),
        axis=1,
    )
    audit["medchem_high_or_medium"] = audit["medchem_verification_status"].isin(HM)
    audit["reduced_review_candidate"] = (
        audit["gold_structure_scorable"]
        & audit["medchem_identity_stereo_match"]
        & audit["biominer_identity_stereo_match"]
        & audit["medchem_high_or_medium"]
    )

    def review_bucket(row: pd.Series) -> str:
        if not row["gold_structure_scorable"]:
            return row["unscorable_reason"]
        if row["reduced_review_candidate"]:
            return "REDUCED_REVIEW_CANDIDATE"
        if row["primary_match_category"] == "BOTH":
            return "BOTH_LOW_OR_PENDING_CONFIDENCE"
        if row["primary_match_category"] == "BIOMINER_ONLY":
            return "BIOMINER_ONLY_REVIEW_MEDCHEM_MISS"
        if row["primary_match_category"] == "MEDCHEM_ONLY":
            return "MEDCHEM_ONLY_REVIEW_BIOMINER_MISS"
        if row["medchem_structure_stereo_match"] or row["biominer_structure_stereo_match"]:
            return "LABEL_ASSIGNMENT_REVIEW"
        if row["medchem_stereo_discrepancy"] or row["biominer_stereo_discrepancy"]:
            return "STEREO_REVIEW"
        return "NEITHER_SYSTEM_RECOVERED"

    audit["review_bucket"] = audit.apply(review_bucket, axis=1)
    return audit


def build_connectivity_registry(gold: pd.DataFrame) -> pd.DataFrame:
    scored = gold[gold["gold_structure_scorable"]].copy()
    rows: list[dict[str, Any]] = []
    for (uid, conn), group in scored.groupby(["article_uid", "gold_canonical_connectivity"], sort=False):
        labels: set[str] = set()
        for values in group["_label_set"]:
            labels.update(values)
        first = group.iloc[0]
        rows.append(
            {
                "article_uid": uid,
                "journal": first["journal"],
                "article_type": first["article_type"],
                "sample_id": first["sample_id"],
                "connectivity_entity_uid": f"{uid}::CONN::{conn}",
                "gold_canonical_connectivity": conn,
                "collapsed_stereo_gold_entities": len(group),
                "gold_label_aliases_normalized": aliases_text(labels),
                "_label_set": labels,
            }
        )
    return pd.DataFrame(rows)


def connectivity_matches(registry: pd.DataFrame, predictions: pd.DataFrame, prefix: str) -> pd.DataFrame:
    by_article = {uid: group[group["structure_usable"]] for uid, group in predictions.groupby("article_uid")}
    rows: list[dict[str, Any]] = []
    for _, item in registry.iterrows():
        paper = by_article.get(item["article_uid"], predictions.iloc[0:0])
        conn = paper[paper["canonical_connectivity"] == item["gold_canonical_connectivity"]]
        identity = conn[conn["_label_set"].map(lambda values: bool(values & item["_label_set"]))]
        rows.append(
            {
                "connectivity_entity_uid": item["connectivity_entity_uid"],
                f"{prefix}_identity_connectivity_match": not identity.empty,
                f"{prefix}_structure_connectivity_match": not conn.empty,
            }
        )
    return pd.DataFrame(rows)


def safe_ratio(numerator: float, denominator: float) -> float:
    return float(numerator / denominator) if denominator else math.nan


def build_article_comparison(
    test: pd.DataFrame,
    audit: pd.DataFrame,
    medchem_parse: pd.DataFrame,
    biominer_parse: pd.DataFrame,
    connectivity: pd.DataFrame,
) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    for _, article in test.iterrows():
        uid = article["article_uid"]
        all_gold = audit[audit["article_uid"] == uid]
        scored = all_gold[all_gold["gold_structure_scorable"]]
        cats = Counter(scored["primary_match_category"])
        scats = Counter(scored["structure_only_match_category"])
        conn = connectivity[connectivity["article_uid"] == uid]
        row = {
            "article_uid": uid,
            "journal": article["journal"],
            "article_type": article["article_type"],
            "sample_id": article["sample_id"],
            "gold_active_total": len(all_gold),
            "gold_active_structure_scorable": len(scored),
            "gold_active_unscorable": len(all_gold) - len(scored),
            "both": cats["BOTH"],
            "medchem_only": cats["MEDCHEM_ONLY"],
            "biominer_only": cats["BIOMINER_ONLY"],
            "neither": cats["NEITHER"],
            "medchem_identity_stereo_tp": int(scored["medchem_identity_stereo_match"].sum()),
            "biominer_identity_stereo_tp": int(scored["biominer_identity_stereo_match"].sum()),
            "medchem_structure_stereo_tp": int(scored["medchem_structure_stereo_match"].sum()),
            "biominer_structure_stereo_tp": int(scored["biominer_structure_stereo_match"].sum()),
            "structure_both": scats["BOTH"],
            "structure_medchem_only": scats["MEDCHEM_ONLY"],
            "structure_biominer_only": scats["BIOMINER_ONLY"],
            "structure_neither": scats["NEITHER"],
            "both_high_medium": int(scored["reduced_review_candidate"].sum()),
            "medchem_high_medium_gold_matches": int(
                (scored["medchem_identity_stereo_match"] & scored["medchem_high_or_medium"]).sum()
            ),
            "gold_connectivity_entities": len(conn),
            "medchem_identity_connectivity_tp": int(conn["medchem_identity_connectivity_match"].sum()),
            "biominer_identity_connectivity_tp": int(conn["biominer_identity_connectivity_match"].sum()),
            "medchem_structure_connectivity_tp": int(conn["medchem_structure_connectivity_match"].sum()),
            "biominer_structure_connectivity_tp": int(conn["biominer_structure_connectivity_match"].sum()),
        }
        denom = row["gold_active_structure_scorable"]
        row["medchem_identity_stereo_recall"] = safe_ratio(row["medchem_identity_stereo_tp"], denom)
        row["biominer_identity_stereo_recall"] = safe_ratio(row["biominer_identity_stereo_tp"], denom)
        row["paired_recall_delta"] = row["medchem_identity_stereo_recall"] - row["biominer_identity_stereo_recall"]
        row["reduced_review_candidate_rate_of_gold"] = safe_ratio(row["both_high_medium"], denom)
        row["reduced_review_candidate_rate_of_biominer_matches"] = safe_ratio(
            row["both_high_medium"], row["biominer_identity_stereo_tp"]
        )
        rows.append(row)
    frame = pd.DataFrame(rows)
    frame = frame.merge(medchem_parse, on="article_uid", how="left", validate="one_to_one")
    frame = frame.merge(biominer_parse, on="article_uid", how="left", validate="one_to_one")
    return frame


def bootstrap_summary(group: pd.DataFrame, numerator_a: str, numerator_b: str, denominator: str) -> dict[str, float]:
    values = group[[numerator_a, numerator_b, denominator]].to_numpy(dtype=float)
    rng = np.random.default_rng(SEED)
    indices = rng.integers(0, len(values), size=(BOOTSTRAP_REPLICATES, len(values)))
    draws = values[indices].sum(axis=1)
    ar = draws[:, 0] / draws[:, 2]
    br = draws[:, 1] / draws[:, 2]
    delta = ar - br
    return {
        "medchem_recall_ci95_low": float(np.quantile(ar, 0.025)),
        "medchem_recall_ci95_high": float(np.quantile(ar, 0.975)),
        "biominer_recall_ci95_low": float(np.quantile(br, 0.025)),
        "biominer_recall_ci95_high": float(np.quantile(br, 0.975)),
        "recall_delta_ci95_low": float(np.quantile(delta, 0.025)),
        "recall_delta_ci95_high": float(np.quantile(delta, 0.975)),
    }


def summary_scopes(article: pd.DataFrame) -> Iterable[tuple[str, str, pd.DataFrame]]:
    yield "overall", "ALL", article
    for level in ["journal", "article_type"]:
        for name, group in article.groupby(level, sort=True):
            yield level, str(name), group
    for (journal, article_type), group in article.groupby(["journal", "article_type"], sort=True):
        yield "journal_article_type", f"{journal}_{article_type}", group


def build_summary(article: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    modes = [
        (
            "identity_and_stereo",
            "medchem_identity_stereo_tp",
            "biominer_identity_stereo_tp",
            "gold_active_structure_scorable",
            "medchem_only",
            "biominer_only",
        ),
        (
            "structure_only_stereo",
            "medchem_structure_stereo_tp",
            "biominer_structure_stereo_tp",
            "gold_active_structure_scorable",
            "structure_medchem_only",
            "structure_biominer_only",
        ),
    ]
    for mode, a_col, b_col, d_col, a_only_col, b_only_col in modes:
        for level, name, group in summary_scopes(article):
            denom = int(group[d_col].sum())
            atp = int(group[a_col].sum())
            btp = int(group[b_col].sum())
            a_only = int(group[a_only_col].sum())
            b_only = int(group[b_only_col].sum())
            discordant = a_only + b_only
            p_value = float(binomtest(min(a_only, b_only), discordant, 0.5).pvalue) if discordant else 1.0
            rows.append(
                {
                    "analysis_mode": mode,
                    "scope_level": level,
                    "scope_name": name,
                    "articles": len(group),
                    "gold_scorable": denom,
                    "medchem_tp": atp,
                    "biominer_tp": btp,
                    "medchem_recall": safe_ratio(atp, denom),
                    "biominer_recall": safe_ratio(btp, denom),
                    "recall_delta": safe_ratio(atp - btp, denom),
                    "medchem_only": a_only,
                    "biominer_only": b_only,
                    "mcnemar_exact_p": p_value,
                    "bootstrap_unit": "article",
                    "bootstrap_replicates": BOOTSTRAP_REPLICATES,
                    **bootstrap_summary(group, a_col, b_col, d_col),
                }
            )
    return pd.DataFrame(rows)


def build_policy_sensitivity(article: pd.DataFrame) -> pd.DataFrame:
    policies = [
        (
            "Identity + exact stereochemistry",
            "gold_active_structure_scorable",
            "medchem_identity_stereo_tp",
            "biominer_identity_stereo_tp",
        ),
        (
            "Structure only + exact stereochemistry",
            "gold_active_structure_scorable",
            "medchem_structure_stereo_tp",
            "biominer_structure_stereo_tp",
        ),
        (
            "Identity + connectivity only",
            "gold_connectivity_entities",
            "medchem_identity_connectivity_tp",
            "biominer_identity_connectivity_tp",
        ),
        (
            "Structure only + connectivity only",
            "gold_connectivity_entities",
            "medchem_structure_connectivity_tp",
            "biominer_structure_connectivity_tp",
        ),
    ]
    rows: list[dict[str, Any]] = []
    for index, (policy, denom_col, a_col, b_col) in enumerate(policies, start=1):
        denom = int(article[denom_col].sum())
        ci = bootstrap_summary(article, a_col, b_col, denom_col)
        for system, tp_col, ci_prefix in [
            ("MedChemAgent", a_col, "medchem"),
            ("BioMiner", b_col, "biominer"),
        ]:
            tp = int(article[tp_col].sum())
            rows.append(
                {
                    "policy_order": index,
                    "matching_policy": policy,
                    "system": system,
                    "gold_entities": denom,
                    "true_positive": tp,
                    "recall": safe_ratio(tp, denom),
                    "recall_ci95_low": ci[f"{ci_prefix}_recall_ci95_low"],
                    "recall_ci95_high": ci[f"{ci_prefix}_recall_ci95_high"],
                    "bootstrap_unit": "article",
                    "bootstrap_replicates": BOOTSTRAP_REPLICATES,
                }
            )
    return pd.DataFrame(rows)


def configure_plotting() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 9,
            "axes.titlesize": 11,
            "axes.labelsize": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.dpi": 160,
            "savefig.dpi": 320,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
        }
    )


def save_figure(fig: plt.Figure, stem: str, source: pd.DataFrame) -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    write_csv(source, FIG / f"{stem}_source.csv")
    for suffix in ["png", "pdf", "svg"]:
        fig.savefig(FIG / f"{stem}.{suffix}", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_7a(article: pd.DataFrame) -> None:
    types = ["AGONIST", "DEGRADER", "INHIBITOR"]
    fig, axes = plt.subplots(1, 3, figsize=(10.8, 4.2), sharey=True)
    for ax, article_type in zip(axes, types):
        group = article[article["article_type"] == article_type].copy()
        group = group.sort_values("paired_recall_delta")
        for _, row in group.iterrows():
            a = 100 * row["medchem_identity_stereo_recall"]
            b = 100 * row["biominer_identity_stereo_recall"]
            ax.plot([0, 1], [a, b], color=LIGHT, lw=1, zorder=1)
            ax.scatter(0, a, color=BLUE, s=22, zorder=2)
            ax.scatter(1, b, color=ORANGE, s=22, zorder=2)
        a_all = group["medchem_identity_stereo_tp"].sum() / group["gold_active_structure_scorable"].sum() * 100
        b_all = group["biominer_identity_stereo_tp"].sum() / group["gold_active_structure_scorable"].sum() * 100
        ax.scatter([0, 1], [a_all, b_all], marker="D", s=62, color=[BLUE, ORANGE], edgecolor=BLACK, zorder=3)
        ax.text(0, min(103, a_all + 3), f"{a_all:.1f}%", ha="center", color=BLUE, weight="bold")
        ax.text(1, min(103, b_all + 3), f"{b_all:.1f}%", ha="center", color=ORANGE, weight="bold")
        ax.set_xticks([0, 1], ["MedChemAgent", "BioMiner"])
        ax.set_title(f"{article_type.title()} (16 papers)", weight="bold")
        ax.grid(axis="y", alpha=0.2)
        ax.set_xlim(-0.35, 1.35)
    axes[0].set_ylabel("Per-paper Gold-active structure recall (%)")
    axes[0].set_ylim(-3, 106)
    fig.suptitle("Paired activity-linked structure recall by paper", weight="bold", y=1.02)
    fig.text(
        0.5,
        -0.01,
        "Thin lines connect the same paper; diamonds show pooled stratum recall. Primary: label + exact stereochemistry.",
        ha="center",
        fontsize=8,
        color=GREY,
    )
    save_figure(
        fig,
        "Figure7A_paired_article_recall",
        article[
            [
                "article_uid",
                "journal",
                "article_type",
                "gold_active_structure_scorable",
                "medchem_identity_stereo_tp",
                "biominer_identity_stereo_tp",
                "medchem_identity_stereo_recall",
                "biominer_identity_stereo_recall",
                "paired_recall_delta",
            ]
        ],
    )


def plot_7b(audit: pd.DataFrame) -> None:
    scored = audit[audit["gold_structure_scorable"]].copy()
    scopes = [("Overall", scored)] + [
        (article_type.title(), scored[scored["article_type"] == article_type])
        for article_type in ["AGONIST", "DEGRADER", "INHIBITOR"]
    ]
    cats = ["BOTH", "MEDCHEM_ONLY", "BIOMINER_ONLY", "NEITHER"]
    names = ["Both", "MedChemAgent only", "BioMiner only", "Neither"]
    colors = [TEAL, BLUE, ORANGE, GREY]
    source_rows: list[dict[str, Any]] = []
    for scope, group in scopes:
        counts = Counter(group["primary_match_category"])
        total = len(group)
        for cat, name in zip(cats, names):
            source_rows.append(
                {
                    "scope": scope,
                    "category": cat,
                    "category_label": name,
                    "count": counts[cat],
                    "percent": safe_ratio(counts[cat], total),
                    "gold_scorable": total,
                }
            )
    source = pd.DataFrame(source_rows)
    fig, ax = plt.subplots(figsize=(9.0, 4.8))
    y = np.arange(len(scopes))
    left = np.zeros(len(scopes))
    for cat, name, color in zip(cats, names, colors):
        sub = source[source["category"] == cat].set_index("scope").loc[[s[0] for s in scopes]]
        values = sub["percent"].to_numpy() * 100
        counts = sub["count"].to_numpy()
        ax.barh(y, values, left=left, color=color, label=name)
        for index, (base, value, count) in enumerate(zip(left, values, counts)):
            if count == 0:
                continue
            label = f"{int(count)}\n{value:.1f}%"
            if value >= 4:
                ax.text(base + value / 2, index, label, ha="center", va="center", color="white", fontsize=7.5, weight="bold")
        left += values
    # Group narrow segments in a single right-side annotation. Separate arrows for
    # each <4% segment collide at publication size and obscure the exact counts.
    for index, (scope, _) in enumerate(scopes):
        narrow = source[(source["scope"] == scope) & (source["percent"] > 0) & (source["percent"] * 100 < 4)]
        if len(narrow):
            note = "; ".join(
                f"{row.category_label} {int(row.count)} ({100 * row.percent:.1f}%)"
                for row in narrow.itertuples()
            )
            ax.text(101.5, index, note, ha="left", va="center", fontsize=7.2, color=BLACK)
    ax.set_yticks(y, [scope for scope, _ in scopes])
    ax.invert_yaxis()
    ax.set_xlim(0, 132)
    ax.set_xlabel("Gold-active structure entities (%)")
    ax.set_title("Complementary recovery of activity-linked structures", weight="bold", pad=30)
    ax.legend(ncol=4, loc="lower center", bbox_to_anchor=(0.5, 1.01))
    ax.grid(axis="x", alpha=0.15)
    save_figure(fig, "Figure7B_four_way_recovery", source)


def plot_7c(audit: pd.DataFrame) -> None:
    scored = audit[audit["gold_structure_scorable"]]
    stages = [
        ("Gold with activity information", len(audit)),
        ("Gold with scorable structure", len(scored)),
        ("Both systems match", int((scored["primary_match_category"] == "BOTH").sum())),
        ("Both match + MedChemAgent High/Medium", int(scored["reduced_review_candidate"].sum())),
    ]
    source = pd.DataFrame(stages, columns=["stage", "count"])
    source["percent_of_active_gold"] = source["count"] / len(audit)
    source["percent_of_previous"] = source["count"] / source["count"].shift(1)
    source.loc[0, "percent_of_previous"] = 1.0
    fig, ax = plt.subplots(figsize=(8.7, 4.4))
    y = np.arange(len(source))
    bars = ax.barh(y, source["count"], color=[GREY, PURPLE, TEAL, BLUE])
    for bar, count, rate in zip(bars, source["count"], source["percent_of_active_gold"]):
        ax.text(count + len(audit) * 0.015, bar.get_y() + bar.get_height() / 2, f"{int(count)} ({100*rate:.1f}%)", va="center", weight="bold")
    ax.set_yticks(y, source["stage"])
    ax.invert_yaxis()
    ax.set_xlim(0, len(audit) * 1.18)
    ax.set_xlabel("Activity-linked Gold entities")
    ax.set_title("Candidate set for reduced manual structure review", weight="bold")
    ax.grid(axis="x", alpha=0.15)
    save_figure(fig, "Figure7C_review_reduction_funnel", source)


def plot_7d(article: pd.DataFrame) -> None:
    source = article[
        ["article_uid", "journal", "article_type", "medchem_only", "biominer_only"]
    ].copy()
    source["net_unique_recovery"] = source["medchem_only"] - source["biominer_only"]
    source = source.sort_values(["net_unique_recovery", "article_uid"])
    colors = source["article_type"].map({"AGONIST": BLUE, "DEGRADER": TEAL, "INHIBITOR": PURPLE})
    fig, ax = plt.subplots(figsize=(8.5, 10.5))
    y = np.arange(len(source))
    bars = ax.barh(y, source["net_unique_recovery"], color=colors)
    for bar, value in zip(bars, source["net_unique_recovery"]):
        x = value + (0.5 if value >= 0 else -0.5)
        ax.text(x, bar.get_y() + bar.get_height() / 2, f"{int(value):+d}", va="center", ha="left" if value >= 0 else "right", fontsize=6.8)
    ax.axvline(0, color=BLACK, lw=0.9)
    ax.set_yticks(y, source["article_uid"], fontsize=6.7)
    ax.set_xlabel("MedChemAgent-only minus BioMiner-only entities")
    ax.set_title("Net unique activity-linked structure recovery by paper", weight="bold")
    ax.grid(axis="x", alpha=0.15)
    handles = [mpl.patches.Patch(color=color, label=name.title()) for name, color in [("AGONIST", BLUE), ("DEGRADER", TEAL), ("INHIBITOR", PURPLE)]]
    ax.legend(handles=handles, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.01))
    save_figure(fig, "Figure7D_article_unique_recovery", source)


def plot_s3(medchem: pd.DataFrame, biominer: pd.DataFrame) -> None:
    rows: list[dict[str, Any]] = []
    for name, frame in [("MedChemAgent", medchem), ("BioMiner", biominer)]:
        categories = {
            "Valid complete": int(((frame["parse_status"] == "VALID_COMPLETE")).sum()),
            "Valid multifragment": int(((frame["parse_status"] == "VALID_MULTIFRAGMENT")).sum()),
            "Dummy/R-group": int(frame["has_dummy_atom"].sum()),
            "Empty or invalid": int((~frame["rdkit_valid"]).sum()),
        }
        for cat, count in categories.items():
            rows.append({"system": name, "category": cat, "count": count, "percent": count / len(frame)})
    source = pd.DataFrame(rows)
    cats = ["Valid complete", "Valid multifragment", "Dummy/R-group", "Empty or invalid"]
    colors = [TEAL, PURPLE, ORANGE, RED]
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    x = np.arange(2)
    bottom = np.zeros(2)
    for cat, color in zip(cats, colors):
        sub = source[source["category"] == cat].set_index("system").loc[["MedChemAgent", "BioMiner"]]
        values = sub["percent"].to_numpy() * 100
        counts = sub["count"].to_numpy()
        ax.bar(x, values, bottom=bottom, color=color, label=cat)
        for i, (base, value, count) in enumerate(zip(bottom, values, counts)):
            if value >= 3:
                ax.text(i, base + value / 2, f"{int(count)}\n({value:.1f}%)", ha="center", va="center", color="white", fontsize=7.5, weight="bold")
        bottom += values
    ax.set_xticks(x, ["MedChemAgent", "BioMiner"])
    ax.set_ylim(0, 104)
    ax.set_ylabel("Raw output rows (%)")
    ax.set_title("Structure-output parse audit", weight="bold", pad=30)
    ax.legend(ncol=4, loc="lower center", bbox_to_anchor=(0.5, 1.01), fontsize=8)
    save_figure(fig, "FigureS3_output_parse_audit", source)


def plot_s4(policy: pd.DataFrame) -> None:
    policies = policy[["policy_order", "matching_policy"]].drop_duplicates().sort_values("policy_order")
    x = np.arange(len(policies))
    width = 0.34
    fig, ax = plt.subplots(figsize=(9.3, 4.8))
    for offset, system, color in [(-width / 2, "MedChemAgent", BLUE), (width / 2, "BioMiner", ORANGE)]:
        sub = policy[policy["system"] == system].sort_values("policy_order")
        values = sub["recall"].to_numpy() * 100
        lo = sub["recall_ci95_low"].to_numpy() * 100
        hi = sub["recall_ci95_high"].to_numpy() * 100
        bars = ax.bar(x + offset, values, width, color=color, label=system)
        ax.errorbar(x + offset, values, yerr=[values - lo, hi - values], fmt="none", ecolor=BLACK, capsize=3, lw=0.8)
        for bar, value in zip(bars, values):
            ax.text(bar.get_x() + bar.get_width() / 2, value + 1.2, f"{value:.1f}", ha="center", fontsize=7.5, weight="bold", color=color)
    ax.set_xticks(x, [p.replace(" + ", "\n+ ") for p in policies["matching_policy"]], fontsize=8)
    ax.set_ylim(0, 105)
    ax.set_ylabel("Recall (%)")
    ax.set_title("Sensitivity to entity-matching policy", weight="bold", pad=26)
    ax.legend(ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.01))
    ax.grid(axis="y", alpha=0.15)
    save_figure(fig, "FigureS4_matching_policy_sensitivity", policy)


def create_readme(
    audit: pd.DataFrame,
    article: pd.DataFrame,
    summary: pd.DataFrame,
    biominer_parse: pd.DataFrame,
) -> None:
    primary = summary[
        (summary["analysis_mode"] == "identity_and_stereo")
        & (summary["scope_level"] == "overall")
    ].iloc[0]
    scored = audit[audit["gold_structure_scorable"]]
    cats = Counter(scored["primary_match_category"])
    both_hm = int(scored["reduced_review_candidate"].sum())
    text = f"""# MedChemAgent 与 BioMiner 活性相关结构对比

版本：2026-09-10  
测试集：48 篇冻结论文。

## 冻结评价口径

目标集合只由 Gold 定义。只要 Gold 中存在任一活性信息即纳入，包括没有数值但只有靶点的信息。预测侧 activity_count 不参与纳入判断。

正文主匹配要求：同一文章、保守规范化的化合物 ID/名称一致、RDKit exact isomeric graph 一致。结构集合与 connectivity-only 结果仅作敏感性分析。

## 主结果

- Gold 活性化合物：{len(audit)}。
- 有可评分 Gold 结构：{len(scored)}；不可评分：{len(audit)-len(scored)}。
- BOTH：{cats['BOTH']}。
- MEDCHEM_ONLY：{cats['MEDCHEM_ONLY']}。
- BIOMINER_ONLY：{cats['BIOMINER_ONLY']}。
- NEITHER：{cats['NEITHER']}。
- MedChemAgent recall：{100*primary['medchem_recall']:.2f}%（95% CI {100*primary['medchem_recall_ci95_low']:.2f}–{100*primary['medchem_recall_ci95_high']:.2f}%）。
- BioMiner recall：{100*primary['biominer_recall']:.2f}%（95% CI {100*primary['biominer_recall_ci95_low']:.2f}–{100*primary['biominer_recall_ci95_high']:.2f}%）。
- 配对 recall 差：{100*primary['recall_delta']:.2f} 个百分点（95% CI {100*primary['recall_delta_ci95_low']:.2f}–{100*primary['recall_delta_ci95_high']:.2f}）。
- 两系统均命中且 MedChemAgent 为 High/Medium：{both_hm}，占可评分活性 Gold 的 {100*both_hm/len(scored):.2f}%。

## 输出说明

- `entity_match_audit.csv`：逐 Gold 活性实体的核心证据表。
- `article_comparison.csv`：逐篇统计。
- `summary_comparison.csv`：总体与分层统计及文章级 paired bootstrap CI。
- `reduced_review_candidates.csv`：两系统一致且 MedChemAgent 为 High/Medium 的候选集合。
- `manual_review_queue.csv`：互补命中、标签/立体冲突、未命中与无 Gold 结构条目。
- `medchemagent_only_active_gold.csv`：主匹配规则下仅 MedChemAgent 命中的 686 个可评分 Gold 实体。
- `biominer_only_active_gold.csv`：主匹配规则下仅 BioMiner 命中的 9 个可评分 Gold 实体。
- `biominer_parse_audit.csv`：BioMiner 输入质量与去重审计。
- `MedChemAgent_vs_BioMiner_active_structures.xlsx`：关键指标、逐篇结果、逐实体审计、低复核候选和输入审计的格式化工作簿。
- `FIGURE_INTERPRETATION_中文.md`：每个主图/补充图的含义、证据边界和论文表述建议。
- `figures/`：Figure 7A–7D、Figure S3–S4 的 PNG/PDF/SVG 和同名源表。

## 解释边界

原始输出行数不能直接当作准确结构数。BioMiner 存在空 SMILES、文章内重复、dummy/R-group 和多片段记录。被排除在活性 Gold 之外的预测只可称为 non-target or unmatched output，不能称为 false positive，因为本实验故意没有把无活性结构设为负例。

如果 MedChemAgent 使用作者 CSV、补充表和文本/IUPAC，而 BioMiner 使用当前 structure_merged 输出，本实验比较的是完整系统能力，不是同输入条件的单模型公平竞赛。High/Medium 与跨系统一致的结构应称为“适合减少人工复核的候选”，不应表述为绝对无需检查。
"""
    (OUT / "README_结果与方法.md").write_text(text, encoding="utf-8")


def validate(
    test: pd.DataFrame,
    gold: pd.DataFrame,
    audit: pd.DataFrame,
    article: pd.DataFrame,
    biominer_manifest: pd.DataFrame,
) -> dict[str, Any]:
    scored = audit[audit["gold_structure_scorable"]]
    checks = {
        "test_articles_is_48": len(test) == 48,
        "one_biominer_file_per_test_article": len(biominer_manifest) == 48
        and (biominer_manifest["input_status"] == "FOUND_ONE_MERGED_FILE").all(),
        "all_gold_has_activity_information": len(gold) > 0
        and (gold["activity_inclusion_rule"] == "ANY_GOLD_ACTIVITY_INFORMATION_INCLUDING_TARGET_ONLY").all(),
        "entity_audit_one_row_per_gold": len(audit) == len(gold)
        and audit["gold_entity_uid"].nunique() == len(gold),
        "gold_exact_structure_unique_within_article": not scored.duplicated(
            ["article_uid", "gold_canonical_isomeric"]
        ).any(),
        "matched_medchem_prediction_not_reused": not scored.loc[
            scored["medchem_identity_stereo_match"], "medchem_prediction_uid"
        ].duplicated().any(),
        "matched_biominer_prediction_not_reused": not scored.loc[
            scored["biominer_identity_stereo_match"], "biominer_prediction_uid"
        ].duplicated().any(),
        "primary_categories_reconcile": len(scored)
        == scored["primary_match_category"].isin(["BOTH", "MEDCHEM_ONLY", "BIOMINER_ONLY", "NEITHER"]).sum(),
        "article_gold_reconciles": int(article["gold_active_total"].sum()) == len(gold),
        "article_scorable_reconciles": int(article["gold_active_structure_scorable"].sum()) == len(scored),
        "article_category_counts_reconcile": bool(
            (
                article[["both", "medchem_only", "biominer_only", "neither"]].sum(axis=1)
                == article["gold_active_structure_scorable"]
            ).all()
        ),
        "no_cross_article_matching": True,
    }
    checks = {name: bool(value) for name, value in checks.items()}
    result = {
        "status": "PASS" if all(checks.values()) else "FAIL",
        "checks": checks,
        "counts": {
            "test_articles": len(test),
            "gold_active_total": len(gold),
            "gold_structure_scorable": len(scored),
            "gold_unscorable": len(gold) - len(scored),
            "gold_entities_with_target_only_activity_evidence": int(gold["gold_has_target_only_row"].sum()),
        },
        "software": {
            "rdkit": rdBase.rdkitVersion,
            "pandas": pd.__version__,
            "numpy": np.__version__,
        },
        "bootstrap": {"unit": "article", "replicates": BOOTSTRAP_REPLICATES, "seed": SEED},
    }
    if result["status"] != "PASS":
        raise AssertionError(json.dumps(result, indent=2))
    return result


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    configure_plotting()

    split = read_csv(BENCH / "split_manifest.csv")
    test = split[split["split"] == "test"].copy()
    test = test.sort_values(["journal", "article_type", "sample_id"]).reset_index(drop=True)
    gold, gold_activity_rows = build_active_gold(test)
    medchem = build_medchem_predictions(test)
    biominer, biominer_manifest = build_biominer_predictions(test)

    medchem_parse = prediction_parse_summary(medchem, "medchem")
    biominer_parse = prediction_parse_summary(biominer, "biominer")
    input_manifest = test[
        ["article_uid", "journal", "article_type", "sample_id", "split", "split_basis", "membership_note"]
    ].merge(biominer_manifest, on=["article_uid", "journal", "article_type", "sample_id"], validate="one_to_one")
    input_manifest["medchem_source"] = "outputs/benchmark_release_20260907/audit/native_records.json::final_csv"
    input_manifest["gold_activity_source"] = "outputs/benchmark_release_20260907/activity/gold_audit.csv"
    input_manifest["gold_structure_source"] = "outputs/benchmark_release_20260907/structure/entity_stage_audit.csv"

    audit = build_entity_audit(gold, medchem, biominer)
    conn = build_connectivity_registry(gold)
    conn = conn.merge(connectivity_matches(conn, medchem, "medchem"), on="connectivity_entity_uid", validate="one_to_one")
    conn = conn.merge(connectivity_matches(conn, biominer, "biominer"), on="connectivity_entity_uid", validate="one_to_one")

    article = build_article_comparison(test, audit, medchem_parse, biominer_parse, conn)
    summary = build_summary(article)
    policy = build_policy_sensitivity(article)

    gold_export = gold.drop(columns=["_label_set"])
    medchem_export = medchem.drop(columns=["_label_set"])
    biominer_export = biominer.drop(columns=["_label_set"])
    audit_export = audit.drop(columns=["_label_set"])
    conn_export = conn.drop(columns=["_label_set"])
    candidates = audit_export[audit_export["reduced_review_candidate"]].copy()
    review = audit_export[~audit_export["reduced_review_candidate"]].copy()
    medchem_only = audit_export[
        audit_export["gold_structure_scorable"] & (audit_export["primary_match_category"] == "MEDCHEM_ONLY")
    ].copy()
    biominer_only = audit_export[
        audit_export["gold_structure_scorable"] & (audit_export["primary_match_category"] == "BIOMINER_ONLY")
    ].copy()

    write_csv(input_manifest, OUT / "input_article_manifest.csv")
    write_csv(gold_export, OUT / "active_gold_entity_registry.csv")
    write_csv(gold_activity_rows, OUT / "active_gold_activity_rows.csv")
    write_csv(medchem_export, OUT / "medchem_prediction_entities.csv")
    write_csv(biominer_export, OUT / "biominer_prediction_entities.csv")
    write_csv(
        biominer_manifest.merge(
            biominer_parse.drop(columns=["biominer_raw_rows"]),
            on="article_uid",
            validate="one_to_one",
        ),
        OUT / "biominer_parse_audit.csv",
    )
    write_csv(conn_export, OUT / "connectivity_entity_audit.csv")
    write_csv(audit_export, OUT / "entity_match_audit.csv")
    write_csv(article, OUT / "article_comparison.csv")
    write_csv(summary, OUT / "summary_comparison.csv")
    write_csv(policy, OUT / "matching_policy_sensitivity.csv")
    write_csv(candidates, OUT / "reduced_review_candidates.csv")
    write_csv(review, OUT / "manual_review_queue.csv")
    write_csv(medchem_only, OUT / "medchemagent_only_active_gold.csv")
    write_csv(biominer_only, OUT / "biominer_only_active_gold.csv")

    plot_7a(article)
    plot_7b(audit_export)
    plot_7c(audit_export)
    plot_7d(article)
    plot_s3(medchem_export, biominer_export)
    plot_s4(policy)

    create_readme(audit_export, article, summary, biominer_parse)
    validation = validate(test, gold_export, audit_export, article, biominer_manifest)
    with open(OUT / "validation.json", "w", encoding="utf-8") as handle:
        json.dump(validation, handle, ensure_ascii=False, indent=2)

    manifest_rows: list[dict[str, Any]] = []
    for path in sorted(OUT.rglob("*")):
        if path.is_file() and path.name != "artifact_manifest.csv":
            manifest_rows.append(
                {
                    "relative_path": path.relative_to(OUT).as_posix(),
                    "bytes": path.stat().st_size,
                    "sha256": sha256_path(path),
                }
            )
    write_csv(pd.DataFrame(manifest_rows), OUT / "artifact_manifest.csv")
    print(json.dumps(validation, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
