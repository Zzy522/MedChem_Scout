"""Build a versioned structure Gold correcting the author-identified EJMCDegrader/6 rows.

The previous package is retained. Activity Gold is copied byte-for-byte. This
script never edits the source annotation CSV outside the repository.
"""
from __future__ import annotations

import csv
import hashlib
import json
import shutil
from collections import defaultdict
from pathlib import Path

from rdkit import Chem, rdBase


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "outputs/GOLD_FINAL_60"
OUT = ROOT / "outputs/GOLD_FINAL_60_v2"
DATASET = "EJMCDegrader"
SAMPLE = "6"
ERROR_IDS = {"2", "4", "6", "7", "8", "9", "12"}
OMISSION_IDS = {"10", "11", "13"}
CORRECTION_COLUMN = "Tentative校核 如果错误则标注正确SMILES"
NOTE_COLUMN = "SMILES缺失备注"


def read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write(path: Path, rows: list[dict[str, str]], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = fields or list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="raise")
        writer.writeheader(); writer.writerows(rows)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def canonical(smiles: str, isomeric: bool) -> str:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid author-corrected SMILES: {smiles}")
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=isomeric)


def main() -> None:
    source_review = SOURCE / "review/compounds_merged_all_annotated.csv"
    review = read(source_review)
    corrections: dict[str, str] = {}
    for row in review:
        if row.get("dataset") != DATASET or str(row.get("sample_id")) != SAMPLE:
            continue
        cid = row.get("compound_id", "").strip()
        proposed = row.get(CORRECTION_COLUMN, "").strip()
        if cid in ERROR_IDS and proposed:
            if cid in corrections and corrections[cid] != proposed:
                raise AssertionError(f"Conflicting corrections for {cid}")
            corrections[cid] = proposed
    assert set(corrections) == ERROR_IDS, (set(corrections), ERROR_IDS)

    old_path = SOURCE / "structure/SMILES_GOLD_FINAL.csv"
    old = read(old_path); fields = list(old[0])
    if "supplement_provenance" not in fields:
        fields.append("supplement_provenance")
    changes=[]; new=[]
    touched=set()
    for line,row in enumerate(old,start=2):
        item=dict(row)
        if item.get("dataset")==DATASET and str(item.get("sample_id"))==SAMPLE:
            cid=item.get("compound_id","").strip()
            if cid in ERROR_IDS:
                before=item.get("smiles",""); after=corrections[cid]
                assert canonical(before,True)!=canonical(after,True)
                assert canonical(before,False)!=canonical(after,False)
                item["smiles"]=after
                item["canonical_isomeric_smiles"]=canonical(after,True)
                item["canonical_connectivity_smiles"]=canonical(after,False)
                provenance="AUTHOR_CORRECTION_COLUMN_OVERRIDE_20260907"
                item["supplement_provenance"]=" | ".join(x for x in [item.get("supplement_provenance",""),provenance] if x)
                changes.append({"dataset":DATASET,"sample_id":SAMPLE,"compound_id":cid,
                    "change_type":"WRONG_STRUCTURE_GOLD_CORRECTED","old_gold_smiles":before,"new_gold_smiles":after,
                    "old_note":item.get(NOTE_COLUMN,""),"new_note":item.get(NOTE_COLUMN,""),
                    "author_instruction":"2,4,6,7,8,9,12 are extraction errors","source_gold_csv_row":line})
                touched.add(cid)
            elif cid in OMISSION_IDS:
                before=item.get(NOTE_COLUMN,"")
                item[NOTE_COLUMN]="D"
                provenance="AUTHOR_NOTE_ADJUDICATION_20260907"
                item["supplement_provenance"]=" | ".join(x for x in [item.get("supplement_provenance",""),provenance] if x)
                changes.append({"dataset":DATASET,"sample_id":SAMPLE,"compound_id":cid,
                    "change_type":"MISSING_CAUSE_B1_TO_D","old_gold_smiles":item.get("smiles","") ,"new_gold_smiles":item.get("smiles",""),
                    "old_note":before,"new_note":"D","author_instruction":"10,11,13 are extraction omissions","source_gold_csv_row":line})
                touched.add(cid)
        new.append(item)
    assert touched==ERROR_IDS|OMISSION_IDS,touched

    # The previous Gold was deduplicated by same-paper isomeric structure. A
    # correction must not silently create a new within-paper duplicate.
    seen=defaultdict(dict)
    for row in new:
        if row.get("gold_structure_status")!="rdkit_valid":continue
        key=(row.get("dataset"),row.get("sample_id"));can=canonical(row["smiles"],True)
        if can in seen[key]:
            raise AssertionError(f"Correction introduced same-paper duplicate: {key}, {row.get('compound_id')}, {seen[key][can]}")
        seen[key][can]=row.get("compound_id")

    # Copy immutable supporting materials into a new package. Do not overwrite
    # the previous package used by the superseded 20260906 analysis.
    (OUT/"activity").mkdir(parents=True,exist_ok=True)
    for p in (SOURCE/"activity").rglob("*.csv"):
        target=OUT/p.relative_to(SOURCE);target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,target)
    for rel in ["audit/final_structure_exclusions.csv"]:
        p=SOURCE/rel;target=OUT/rel;target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,target)

    # Keep the original extracted SMILES in the review table, but expose the
    # adjudicated Gold value explicitly. This prevents the versioned package
    # from continuing to display the obsolete B1 labels for 10/11/13, while
    # preserving a traceable distinction between model output and Gold.
    review_v2=[]
    review_fields=list(review[0]) + ["effective_gold_smiles", "effective_gold_note", "gold_v2_action"]
    for row in review:
        item=dict(row)
        item["effective_gold_smiles"]=item.get("smiles","")
        item["effective_gold_note"]=item.get(NOTE_COLUMN,"")
        item["gold_v2_action"]=""
        if item.get("dataset")==DATASET and str(item.get("sample_id"))==SAMPLE:
            cid=item.get("compound_id","").strip()
            if cid in ERROR_IDS:
                item["effective_gold_smiles"]=corrections[cid]
                item["gold_v2_action"]="PREDICTION_WRONG_USE_AUTHOR_CORRECTION_AS_GOLD"
            elif cid in OMISSION_IDS:
                item[NOTE_COLUMN]="D"
                item["effective_gold_note"]="D"
                item["gold_v2_action"]="PREDICTION_MISSING_COUNT_AS_D"
        review_v2.append(item)
    write(OUT/"review/compounds_merged_all_annotated.csv",review_v2,review_fields)
    write(OUT/"structure/SMILES_GOLD_FINAL.csv",new,fields)
    write(OUT/"audit/structure_gold_corrections_20260907.csv",changes)

    manifest=[]
    for p in sorted((OUT/"activity").rglob("*.csv")):
        manifest.append({"gold_type":"activity","file":str(p.relative_to(ROOT)).replace("\\","/"),"rows":len(read(p)),"sha256":sha(p),"status":"FINAL_V2"})
    p=OUT/"structure/SMILES_GOLD_FINAL.csv"
    manifest.append({"gold_type":"structure","file":str(p.relative_to(ROOT)).replace("\\","/"),"rows":len(new),"sha256":sha(p),"status":"FINAL_V2"})
    write(OUT/"GOLD_MANIFEST.csv",manifest)
    metadata={"version":"GOLD_FINAL_60_v2_20260907","supersedes":"GOLD_FINAL_60_20260906",
        "rdkit_version":rdBase.rdkitVersion,"activity_rows":sum(r["rows"] for r in manifest if r["gold_type"]=="activity"),
        "structure_rows":len(new),"corrections":{"EJMC_DEGRADER_06_wrong_structures":sorted(ERROR_IDS),
        "EJMC_DEGRADER_06_omissions":sorted(OMISSION_IDS),"changed_structure_gold":len(ERROR_IDS),"changed_notes":len(OMISSION_IDS)},
        "source_annotation_sha256":sha(source_review),"previous_structure_gold_sha256":sha(old_path),
        "policy":"Author-corrected SMILES column has precedence for the seven explicitly adjudicated errors; D is retained as an evaluated omission in P1/P2/P3."}
    (OUT/"GOLD_VERSION.json").write_text(json.dumps(metadata,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    (OUT/"README.md").write_text("# GOLD_FINAL_60_v2\n\nVersioned correction of EJMC_DEGRADER_06. See audit/structure_gold_corrections_20260907.csv. The previous Gold package is retained and superseded.\n",encoding="utf-8")
    print(json.dumps(metadata,ensure_ascii=False,indent=2))


if __name__=="__main__":main()
