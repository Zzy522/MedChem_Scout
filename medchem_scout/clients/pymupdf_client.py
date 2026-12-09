from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from medchem_scout.config.settings import Settings
from medchem_scout.core.schemas import BBox, DocumentBlock


DEFAULT_MAX_STITCH_BLOCKS = 6
DEFAULT_MAX_STITCH_CHARS = 4000
TEXT_BLOCK_TYPE = 0

PAGE_ARTIFACT_LINES = {
    "Journal of Medicinal Chemistry",
    "pubs.acs.org/jmc",
    "Article",
    "Read Online",
    "ACCESS",
    "Metrics & More",
    "Article Recommendations",
}


def _normalize_text(text: str) -> str:
    normalized = text.replace("\r\n", "\n").replace("\r", "\n")
    lines = [line.rstrip() for line in normalized.split("\n")]
    return "\n".join(lines).strip()


def _block_id(page_no: int, block_no: int | None, index: int) -> str:
    if block_no is None:
        return f"p{page_no:03d}_i{index:04d}"
    return f"p{page_no:03d}_b{block_no:04d}"


def _join_text(left: str, right: str) -> str:
    if not left:
        return right.strip()
    if not right:
        return left.strip()
    return f"{left.rstrip()}\n{right.strip()}".strip()


def _is_incomplete(text: str) -> bool:
    trimmed = text.strip()
    if not trimmed:
        return False
    last = trimmed[-1]
    if last in ".?!":
        return False
    if last in ",;:([{/":
        return True
    if trimmed.endswith(("-", "–", "—", "−", "/")):
        return True
    if trimmed.count("(") > trimmed.count(")"):
        return True
    if trimmed.count("[") > trimmed.count("]"):
        return True
    if trimmed.count("{") > trimmed.count("}"):
        return True
    return False


def _strip_page_artifacts(text: str) -> str:
    cleaned_lines: list[str] = []
    last_blank = False
    for raw_line in text.splitlines():
        line = raw_line.rstrip()
        stripped = line.strip()
        if not stripped:
            if cleaned_lines and not last_blank:
                cleaned_lines.append("")
            last_blank = True
            continue
        if stripped in PAGE_ARTIFACT_LINES:
            continue
        if stripped.startswith("https://doi.org"):
            continue
        if stripped.isdigit() and len(stripped) <= 4:
            continue
        cleaned_lines.append(line)
        last_blank = False
    return "\n".join(cleaned_lines).strip()


def extract_pdf_text_blocks(
    pdf_path: Path,
    output_dir: Path | None = None,
    settings: Settings | None = None,
) -> tuple[list[DocumentBlock], dict[str, Any]]:
    try:
        import fitz  # PyMuPDF
    except Exception as exc:  # pragma: no cover - dependency/import guard
        raise RuntimeError("PyMuPDF is required for direct PDF text extraction") from exc

    if not pdf_path.exists():
        raise FileNotFoundError(f"PDF not found: {pdf_path}")

    max_stitch_blocks = max(
        int(getattr(settings, "page_stitch_max_blocks", DEFAULT_MAX_STITCH_BLOCKS) or DEFAULT_MAX_STITCH_BLOCKS),
        1,
    )
    max_stitch_chars = max(
        int(getattr(settings, "page_stitch_max_chars", DEFAULT_MAX_STITCH_CHARS) or DEFAULT_MAX_STITCH_CHARS),
        1,
    )

    page_dump_dir: Path | None = None
    if output_dir is not None:
        page_dump_dir = Path(output_dir)
        page_dump_dir.mkdir(parents=True, exist_ok=True)

    doc = fitz.open(str(pdf_path))
    blocks: list[DocumentBlock] = []
    page_stats: list[dict[str, Any]] = []
    page_stats_map: dict[int, dict[str, Any]] = {}
    page_blocks: dict[int, list[dict[str, Any]]] = {}
    try:
        for page_index in range(doc.page_count):
            page = doc.load_page(page_index)
            page_no = page_index + 1
            raw_blocks = page.get_text("blocks") or []
            cleaned_blocks: list[dict[str, Any]] = []
            for idx, raw in enumerate(raw_blocks):
                if not raw or len(raw) < 5:
                    continue
                x0, y0, x1, y1 = raw[0], raw[1], raw[2], raw[3]
                text = raw[4] if isinstance(raw[4], str) else ""
                block_no = raw[5] if len(raw) > 5 else None
                block_type = raw[6] if len(raw) > 6 else TEXT_BLOCK_TYPE
                try:
                    block_type_int = int(block_type)
                except (TypeError, ValueError):
                    block_type_int = TEXT_BLOCK_TYPE
                if block_type_int != TEXT_BLOCK_TYPE:
                    continue
                normalized = _strip_page_artifacts(_normalize_text(text))
                if not normalized:
                    continue
                block_no_int: int | None = None
                if isinstance(block_no, (int, float)):
                    block_no_int = int(block_no)
                block_id = _block_id(page_no, block_no_int, idx)
                cleaned_blocks.append(
                    {
                        "block_id": block_id,
                        "page_index": page_no,
                        "block_no": block_no_int,
                        "text": normalized,
                        "bbox": BBox(
                            x0=float(x0),
                            y0=float(y0),
                            x1=float(x1),
                            y1=float(y1),
                            page=page_no,
                        ),
                        "x0": float(x0),
                        "y0": float(y0),
                    }
                )
            cleaned_blocks.sort(key=lambda item: (item["y0"], item["x0"]))
            page_blocks[page_no] = cleaned_blocks
            page_text = "\n\n".join(item["text"] for item in cleaned_blocks)
            page_text = _strip_page_artifacts(page_text)
            stripped = page_text.strip()
            page_file: str | None = None
            if page_dump_dir is not None:
                page_file_path = page_dump_dir / f"page_{page_no:03d}.txt"
                page_file_path.write_text(page_text, encoding="utf-8")
                page_file = str(page_file_path)
            page_stat = {
                "page_index": page_no,
                "char_count": len(stripped),
                "has_text": bool(stripped),
                "block_count": len(cleaned_blocks),
                "output_blocks": 0,
                "page_file": page_file,
            }
            page_stats.append(page_stat)
            page_stats_map[page_no] = page_stat
        consumed_by_page: dict[int, set[str]] = {
            page_no: set() for page_no in page_blocks
        }
        for page_no in range(1, doc.page_count + 1):
            for record in page_blocks.get(page_no, []):
                if record["block_id"] in consumed_by_page.get(page_no, set()):
                    continue
                stitched_text = record["text"]
                source_blocks = [record]
                stitched_pages = {page_no}
                if _is_incomplete(stitched_text) and len(stitched_text) < max_stitch_chars:
                    next_page = page_no + 1
                    if next_page in page_blocks:
                        for next_record in page_blocks[next_page]:
                            if next_record["block_id"] in consumed_by_page[next_page]:
                                continue
                            stitched_text = _join_text(stitched_text, next_record["text"])
                            source_blocks.append(next_record)
                            consumed_by_page[next_page].add(next_record["block_id"])
                            stitched_pages.add(next_page)
                            if len(stitched_text) >= max_stitch_chars:
                                break
                            if len(source_blocks) >= max_stitch_blocks:
                                break
                            if not _is_incomplete(stitched_text):
                                break
                source_blocks_payload = []
                for item in source_blocks:
                    bbox = item["bbox"]
                    source_blocks_payload.append(
                        {
                            "page_index": item["page_index"],
                            "block_id": item["block_id"],
                            "block_no": item["block_no"],
                            "bbox": {
                                "x0": bbox.x0,
                                "y0": bbox.y0,
                                "x1": bbox.x1,
                                "y1": bbox.y1,
                                "page": bbox.page,
                            },
                        }
                    )
                block_type = "pymupdf_stitch" if len(stitched_pages) > 1 else "pymupdf_block"
                blocks.append(
                    DocumentBlock(
                        page_index=page_no,
                        block_type=block_type,
                        text=stitched_text,
                        bbox=record["bbox"],
                        source_backend="pymupdf",
                        raw_payload={
                            "source_pdf": str(pdf_path),
                            "page_index": page_no,
                            "char_count": len(stitched_text),
                            "source_blocks": source_blocks_payload,
                            "stitched_pages": sorted(stitched_pages),
                        },
                    )
                )
                if page_no in page_stats_map:
                    page_stats_map[page_no]["output_blocks"] += 1
    finally:
        doc.close()

    extracted_pages = sum(1 for item in page_stats if item.get("has_text"))
    diagnostics = {
        "source_pdf": str(pdf_path),
        "page_count": len(page_stats),
        "extracted_pages": extracted_pages,
        "extracted_blocks": len(blocks),
        "empty_pages": sum(1 for item in page_stats if not item.get("has_text")),
        "output_dir": str(page_dump_dir) if page_dump_dir is not None else "",
        "page_stats": page_stats,
    }
    if page_dump_dir is not None:
        manifest_path = page_dump_dir / "manifest.json"
        manifest_path.write_text(json.dumps(diagnostics, ensure_ascii=False, indent=2), encoding="utf-8")
        diagnostics["manifest_path"] = str(manifest_path)
    return blocks, diagnostics