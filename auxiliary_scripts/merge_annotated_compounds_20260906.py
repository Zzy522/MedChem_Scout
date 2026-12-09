"""Merge the six manually annotated compounds_merged-*.csv tables losslessly."""
from __future__ import annotations

import csv
import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SOURCE_ROOT = Path(r"D:\Work\YJS\Agent\Test_pdf\All_in_output\boosttable")
OUTPUT = ROOT / "outputs/GOLD_FINAL_60/review/compounds_merged_all_annotated.csv"

SOURCES = [
    ("EJMCAgonist", "EJMC", "AGONIST", "compounds_merged-ejmcag.csv"),
    ("EJMCDegrader", "EJMC", "DEGRADER", "compounds_mergede-ejmcde.csv"),
    ("EJMCInhibitor", "EJMC", "INHIBITOR", "compounds_merged-ejmcin.csv"),
    ("JMCAgonist", "JMC", "AGONIST", "compounds_merged-jmcag.csv"),
    ("JMCDegrader", "JMC", "DEGRADER", "compounds_merged-jmcde.csv"),
    ("JMCInhibitor", "JMC", "INHIBITOR", "compounds_merged-jmcin.csv"),
]

PROVENANCE = [
    "dataset", "journal", "article_type", "article_uid", "source_file",
    "source_file_sha256", "source_csv_row",
]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def normalized_headers(raw: list[str]) -> list[str]:
    result = []
    unnamed = 0
    seen: dict[str, int] = {}
    for value in raw:
        name = value.strip()
        if not name:
            unnamed += 1
            name = f"unnamed_column_{unnamed}"
        seen[name] = seen.get(name, 0) + 1
        if seen[name] > 1:
            name = f"{name}__duplicate_{seen[name]}"
        result.append(name)
    return result


def article_uid(journal: str, article_type: str, sample_id: str) -> str:
    value = str(sample_id or "").strip()
    try:
        return f"{journal}_{article_type}_{int(float(value)):02d}"
    except ValueError:
        return f"{journal}_{article_type}_UNASSIGNED"


def main() -> None:
    source_payloads = []
    union_fields: list[str] = []
    expected_rows = 0
    for dataset, journal, article_type, filename in SOURCES:
        path = SOURCE_ROOT / dataset / "export" / filename
        if not path.exists():
            raise FileNotFoundError(path)
        with path.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.reader(handle)
            raw_headers = next(reader)
            headers = normalized_headers(raw_headers)
            values = list(reader)
        for row_number, row in enumerate(values, 2):
            if len(row) != len(headers):
                raise ValueError(f"Column mismatch at {path}:{row_number}: {len(row)} != {len(headers)}")
        for field in headers:
            if field not in union_fields and field not in PROVENANCE:
                union_fields.append(field)
        expected_rows += len(values)
        source_payloads.append((dataset, journal, article_type, path, headers, values))

    output_fields = PROVENANCE + union_fields
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    written = 0
    source_counts: dict[str, int] = {}
    with OUTPUT.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=output_fields, extrasaction="raise")
        writer.writeheader()
        for dataset, journal, article_type, path, headers, values in source_payloads:
            digest = sha256(path)
            source_counts[dataset] = len(values)
            for row_number, values_row in enumerate(values, 2):
                raw = dict(zip(headers, values_row))
                sample_id = raw.get("sample_id", "")
                writer.writerow({
                    "dataset": dataset,
                    "journal": journal,
                    "article_type": article_type,
                    "article_uid": article_uid(journal, article_type, sample_id),
                    "source_file": str(path),
                    "source_file_sha256": digest,
                    "source_csv_row": row_number,
                    **raw,
                })
                written += 1

    if written != expected_rows:
        raise AssertionError(f"Row conservation failed: {written} != {expected_rows}")
    print({"output": str(OUTPUT), "rows": written, "source_counts": source_counts, "columns": len(output_fields)})


if __name__ == "__main__":
    main()
