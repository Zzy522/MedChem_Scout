"""Collect pre-existing source-paper folders by the requested DOI list.

Run without --copy to inspect. The operation reads the frozen article tables and
source manifests, then copies whole paper directories into a new output folder.
"""

import argparse
import csv
import hashlib
import json
import shutil
from collections import defaultdict
from datetime import datetime
from pathlib import Path


DOIS = """10.1021/acsomega.2c00125
10.1021/acs.jmedchem.0c01313
10.1021/acsptsci.4c00061
10.1021/acs.jmedchem.4c01787
10.1021/acs.jmedchem.2c00523
10.1021/acs.jmedchem.4c02813
10.1016/j.bioorg.2021.105505
10.1016/j.bioorg.2022.105923
10.1016/j.bmc.2024.117699
10.1016/j.ejmech.2021.113425
10.1016/j.ejmech.2025.117893
10.1016/j.ejmech.2022.114194
10.1002/cbic.202300351
10.1002/cmdc.202500929
10.1002/cmdc.201700731
10.1002/cmdc.201700270
10.1002/anie.202424118
10.1002/anie.3518516
10.1007/s00018-025-05925-0
10.1007/s10557-021-07282-z
10.1007/s00018-023-04881-x
10.1007/s11164-024-05431-1
10.1007/s11696-023-03157-9""".splitlines()

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "runs/general_validation/all_papers/deliverables"
MIGRATION = ROOT / "outputs/literature_migration_20261020/verified_package/MedChem_ScoutV2_literature/migration/history"
DEST = ROOT / "outputs/doi_downloads_before_20261025"
CUTOFF = datetime(2026, 10, 25).timestamp()


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def canonical(doi):
    return doi.strip().removeprefix("https://doi.org/").casefold()


def files_in(directory):
    return sorted(p for p in directory.rglob("*") if p.is_file())


def collect():
    matched = defaultdict(list)
    for target in ("nlrp3", "gspt1"):
        with (BASE / target / "articles.csv").open(encoding="utf-8-sig", newline="") as stream:
            articles = {row["article_id"]: row for row in csv.DictReader(stream)}
        source_manifest = json.loads((MIGRATION / target / "input_manifest.json").read_text(encoding="utf-8-sig"))
        assert set(articles).issubset({entry["article_id"] for entry in source_manifest})
        for entry in source_manifest:
            article = articles.get(entry["article_id"])
            if article is None:
                continue
            doi = canonical(article["doi"])
            if doi not in DOIS:
                continue
            source_main = Path(entry["main"])
            source_dir = source_main.parent
            expected_root = source_dir.parents[0]
            assert expected_root.name == f"{target.upper()}_paper"
            assert source_dir.name == entry["name"] == article["name"]
            assert source_main.is_file()
            main_record = next(f for f in entry["files"] if f["role"] == "main" and f["path"] == str(source_main))
            assert digest(source_main) == main_record["hash"], f"Changed source paper: {source_main}"
            stat = source_main.stat()
            assert stat.st_ctime < CUTOFF and stat.st_mtime < CUTOFF, f"Paper not present before cutoff: {source_main}"
            source_files = files_in(source_dir)
            assert source_files and all(p.stat().st_ctime < CUTOFF for p in source_files), f"Later file in {source_dir}"
            assert not any(p.is_symlink() for p in source_dir.rglob("*")), f"Symlink in {source_dir}"
            matched[doi].append({
                "target": target.upper(), "original_number": article["name"],
                "title": article["title"], "source_folder": str(source_dir),
                "destination_folder": f"{target.upper()}_{article['name']}",
                "main_file": source_main.name,
                "main_created": datetime.fromtimestamp(stat.st_ctime).isoformat(timespec="seconds"),
                "main_modified": datetime.fromtimestamp(stat.st_mtime).isoformat(timespec="seconds"),
                "source_files": len(source_files),
                "source_bytes": sum(p.stat().st_size for p in source_files),
            })
    return matched


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--copy", action="store_true")
    args = parser.parse_args()
    matched = collect()
    records = [dict(doi=doi, **item) for doi in DOIS for item in matched.get(doi, ())]
    missing = [doi for doi in DOIS if doi not in matched]
    result = {
        "requested_dois": len(DOIS), "matched_dois": len(DOIS) - len(missing),
        "matched_folders": len(records), "missing_dois": missing,
        "file_count": sum(item["source_files"] for item in records),
        "total_bytes": sum(item["source_bytes"] for item in records),
        "records": records,
    }
    if args.copy:
        if DEST.exists():
            raise FileExistsError(f"Destination already exists: {DEST}")
        DEST.mkdir(parents=True)
        for item in records:
            source = Path(item["source_folder"])
            copied = DEST / item["destination_folder"]
            shutil.copytree(source, copied)
            source_files = files_in(source)
            copied_files = files_in(copied)
            assert [p.relative_to(source) for p in source_files] == [p.relative_to(copied) for p in copied_files]
            for original, duplicate in zip(source_files, copied_files):
                assert digest(original) == digest(duplicate), f"Copy verification failed: {duplicate}"
        with (DEST / "folder_index.csv").open("w", encoding="utf-8-sig", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=["doi", "target", "original_number", "title", "destination_folder", "source_folder", "main_file", "main_created", "main_modified", "source_files", "source_bytes"])
            writer.writeheader()
            writer.writerows(records)
        (DEST / "collection_report.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
        (DEST / "README.txt").write_text(
            "按用户提供的 DOI 收集原文章文件夹。每个 NLRP3_编号 / GSPT1_编号 是原文件夹的完整复制。\n"
            "判断今天之前已下载：正文文件及该文件夹中全部文件的本地创建时间早于 2026-10-25 00:00（本机时间）。\n"
            "正文哈希与旧输入清单一致，复制后逐文件 SHA-256 校验。创建时间不能独立证明实际下载日期。\n"
            f"未在已提取库及对应原文目录定位的 DOI：{', '.join(missing) or '无'}\n",
            encoding="utf-8",
        )
    print(json.dumps({key: value for key, value in result.items() if key != "records"}, ensure_ascii=False, indent=2))
    for item in records:
        print(f"{item['doi']}\t{item['destination_folder']}\t{item['source_files']} files\t{item['main_created']}")


if __name__ == "__main__":
    main()
