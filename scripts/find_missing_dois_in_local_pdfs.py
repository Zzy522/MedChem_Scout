"""Search locally saved PDFs for the two requested DOIs absent from the project index."""

import json
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from pypdf import PdfReader


ROOTS = [Path(r"D:\Work\YJS\毕业工作汇总\靶点文献"), Path(r"C:\Users\lenovo\Downloads")]
DOIS = ["10.1007/s00018-025-05925-0", "10.1007/s10557-021-07282-z"]
EXCLUDED = "doi_downloads_before_20261025"


def check(path):
    try:
        reader = PdfReader(path, strict=False)
        if reader.is_encrypted:
            return None
        pages = min(2, len(reader.pages))
        text = " ".join(reader.pages[i].extract_text() or "" for i in range(pages))
        text = re.sub(r"\s+", "", text).casefold()
        matches = [doi for doi in DOIS if doi in text]
        return {"path": str(path), "dois": matches} if matches else None
    except Exception:
        return None


def main():
    import logging

    logging.getLogger("pypdf").setLevel(logging.ERROR)
    pdfs = []
    for root in ROOTS:
        if not root.exists():
            continue
        result = subprocess.run(["rg", "--files", str(root), "-g", "*.pdf"], capture_output=True, text=True, encoding="utf-8", errors="replace")
        pdfs.extend(Path(line) for line in result.stdout.splitlines() if EXCLUDED not in line)
    pdfs = sorted(set(pdfs))
    matches = []
    with ThreadPoolExecutor(max_workers=8) as pool:
        for future in as_completed([pool.submit(check, path) for path in pdfs]):
            match = future.result()
            if match:
                matches.append(match)
    print(json.dumps({"pdfs_checked": len(pdfs), "first_two_pages_matches": matches}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
