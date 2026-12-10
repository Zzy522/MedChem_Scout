from __future__ import annotations

import json
import os
import re
import time
from pathlib import Path
from typing import Any, Callable

import requests

from medchem_scout.config.settings import Settings
from medchem_scout.core.schemas import DocumentBlock, ParsedDocument


# Split PaddleVL Markdown into typed blocks.
# Split full-page PaddleOCR-VL Markdown into titles, abstracts, paragraphs and tables,
# matching MinerU block granularity for downstream classifiers and extractors.
_HEADING_RE = re.compile(r"^(#{1,6})\s+", re.MULTILINE)
_TABLE_SEP_RE = re.compile(r"^\s*\|[-\s|:]+\|\s*$", re.MULTILINE)


def _split_markdown_to_blocks(
    markdown: str, page_index: int, is_first_page: bool = False
) -> list[DocumentBlock]:
    """Split one Markdown page into typed DocumentBlock objects."""
    blocks: list[DocumentBlock] = []
    if not markdown.strip():
        return blocks

    # Split on headings with two or more # characters; preserve table blocks intact.
    sections: list[dict[str, Any]] = []
    pos = 0
    for m in _HEADING_RE.finditer(markdown):
        level = len(m.group(1))  # Number of # characters
        if pos < m.start():
            between = markdown[pos : m.start()].strip()
            if between:
                sections.append({"level": None, "heading": "", "body": between})
        heading_line_end = markdown.index("\n", m.start()) if "\n" in markdown[m.start():] else len(markdown)
        heading_text = markdown[m.start() + level + 1 : heading_line_end].strip()
        sections.append({"level": level, "heading": heading_text, "body": ""})
        pos = heading_line_end + 1
    if pos < len(markdown):
        tail = markdown[pos:].strip()
        if tail:
            sections.append({"level": None, "heading": "", "body": tail})

    # Use the whole page as a paragraph if no heading is found.
    if not sections:
        sections = [{"level": None, "heading": "", "body": markdown.strip()}]

    # Collect body text for merging into the heading later.
    for i, sec in enumerate(sections):
        if sec["level"] is not None and i + 1 < len(sections) and sections[i + 1]["level"] is None:
            sec["body"] = sections[i + 1]["body"]
            sections[i + 1]["body"] = ""

    # Generate typed blocks.
    first_title_seen = False
    for sec in sections:
        text = sec["heading"]
        if sec["body"]:
            text = f"{text}\n\n{sec['body']}" if text else sec["body"]
        if not text.strip():
            continue

        level = sec.get("level")
        block_type = _determine_block_type(
            heading=sec.get("heading", ""),
            body=sec.get("body", ""),
            level=level,
            is_first_page=is_first_page and not first_title_seen,
        )
        if level == 1:
            first_title_seen = True

        # Extract a separate table block when the body contains a table.
        table_parts = _TABLE_SEP_RE.split(text)
        if len(table_parts) >= 3:  # At least one table: header, separator and data rows.
            # Simple strategy: treat the entire segment as a table.
            block_type = "table"

        blocks.append(
            DocumentBlock(
                page_index=page_index,
                block_type=block_type,
                text=text.strip(),
                source_backend="paddleocr_vl",
            )
        )

    return blocks


def _determine_block_type(
    heading: str, body: str, level: int | None, is_first_page: bool = False
) -> str:
    """Infer block type from heading text and level."""
    heading_lower = heading.lower().strip()

    # The first single-# heading on page one is the paper title.
    if is_first_page and level == 1:
        return "title"

    # Abstract
    if heading_lower in ("abstract", "summary") or heading_lower.startswith("abstract"):
        return "abstract"

    # Table of contents
    if heading_lower in ("contents", "table of contents"):
        return "toc"

    if level is not None:
        return "section_header"

    # Plain text without a heading becomes a paragraph.
    if heading_lower:
        return "paragraph"
    return "paragraph"


from medchem_scout.core.checkpoints import atomic_json, read_json, file_hash, digest


class PaddleOCRVLClient:
    def __init__(self, settings: Settings, should_abort: Callable[[], bool] | None = None, progress_hook=None, resume_jobs=False):
        self.settings = settings
        self.should_abort = should_abort
        self.progress_hook = progress_hook
        self.resume_jobs = resume_jobs

    def parse_pdf(
        self,
        pdf_path: Path,
        run_dir: Path,
        should_abort: Callable[[], bool] | None = None,
    ) -> ParsedDocument:
        if not self.settings.paddle_token:
            raise RuntimeError("PaddleOCR token is missing. Please set PaddleORC_TOKEN_API_KEY.")

        headers = {"Authorization": f"bearer {self.settings.paddle_token}"}
        payload_optional = {
            "useDocOrientationClassify": False,
            "useDocUnwarping": False,
            "useChartRecognition": True,
            "useLayoutDetection": False,
            "relevelTitles": True,
        }

        run_dir.mkdir(parents=True, exist_ok=True)
        job_file = run_dir / 'remote_job.json'
        source_sig = digest([file_hash(pdf_path) if pdf_path.exists() else str(pdf_path), [self.settings.paddle_job_url, self.settings.paddle_model]])
        saved = read_json(job_file, {}) if self.resume_jobs else {}
        if saved.get('signature') == source_sig and saved.get('job_id'):
            job_id = saved['job_id']
            if self.progress_hook:
                self.progress_hook({'state': 'resuming', 'detail': '继续已有远端解析任务'})
        else:
            if str(pdf_path).startswith("http"):
                headers["Content-Type"] = "application/json"
                payload = {
                    "fileUrl": str(pdf_path),
                    "model": self.settings.paddle_model,
                    "optionalPayload": payload_optional,
                }
                submit = requests.post(self.settings.paddle_job_url, headers=headers, json=payload, timeout=120)
            else:
                if not pdf_path.exists():
                    raise FileNotFoundError(f"PDF not found: {pdf_path}")
                data = {
                    "model": self.settings.paddle_model,
                    "optionalPayload": json.dumps(payload_optional),
                }
                with pdf_path.open("rb") as fh:
                    files = {"file": fh}
                    submit = requests.post(self.settings.paddle_job_url, headers=headers, data=data, files=files, timeout=120)

            submit.raise_for_status()
            body = submit.json()
            job_id = body.get("data", {}).get("jobId")
            if not job_id:
                raise RuntimeError(f"PaddleOCR job submit failed: {body}")
            if self.resume_jobs:
                atomic_json(job_file, {'signature': source_sig, 'job_id': job_id})

        status_url = f"{self.settings.paddle_job_url}/{job_id}"
        started = time.time()
        final_payload: dict[str, Any] | None = None
        if should_abort is None:
            should_abort = self.should_abort

        while True:
            if should_abort and should_abort():
                raise InterruptedError("PaddleOCR parse interrupted by user")
            response = requests.get(status_url, headers=headers, timeout=120)
            if response.status_code in (404, 410) and self.resume_jobs:
                atomic_json(job_file, {})
            response.raise_for_status()
            payload = response.json()
            state = payload.get("data", {}).get("state")
            if self.progress_hook:
                self.progress_hook({'state': state, 'detail': 'OCR任务轮询中'})
            if state == "done":
                final_payload = payload
                break
            if state == "failed":
                atomic_json(run_dir / 'remote_job.json', {})
                msg = payload.get("data", {}).get("errorMsg", "unknown")
                raise RuntimeError(f"PaddleOCR job failed: {msg}")
            if time.time() - started > self.settings.paddle_timeout_seconds:
                raise TimeoutError("PaddleOCR polling timeout")
            time.sleep(self.settings.paddle_poll_interval_seconds)

        json_url = final_payload.get("data", {}).get("resultUrl", {}).get("jsonUrl")
        if not json_url:
            raise RuntimeError(f"PaddleOCR missing jsonUrl: {final_payload}")

        result_response = requests.get(json_url, timeout=180)
        result_response.raise_for_status()

        assets_dir = run_dir / "paddle_assets"
        assets_dir.mkdir(parents=True, exist_ok=True)

        blocks: list[DocumentBlock] = []
        page_count = 0
        for line in result_response.text.strip().split("\n"):
            if not line.strip():
                continue
            line_payload = json.loads(line)
            results = line_payload.get("result", {}).get("layoutParsingResults", [])
            for page_item in results:
                page_count += 1
                markdown = page_item.get("markdown", {}).get("text", "")

                # Split full-page Markdown into typed blocks consistent with the MinerU route.
                is_first_page = (page_count == 1)
                page_blocks = _split_markdown_to_blocks(markdown, page_index=page_count, is_first_page=is_first_page)
                if page_blocks:
                    blocks.extend(page_blocks)
                else:
                    # Fallback: retain the entire page as one block when no structured content is available.
                    blocks.append(
                        DocumentBlock(
                            page_index=page_count,
                            block_type="paragraph",
                            text=markdown,
                            source_backend="paddleocr_vl",
                            raw_payload={"type": "page_markdown"},
                        )
                    )

                md_images = page_item.get("markdown", {}).get("images", {})
                for rel_path, img_url in md_images.items():
                    local_path = assets_dir / rel_path
                    local_path.parent.mkdir(parents=True, exist_ok=True)
                    try:
                        img_bytes = requests.get(img_url, timeout=120).content
                        local_path.write_bytes(img_bytes)
                    except Exception:
                        pass

        warnings: list[str] = []
        if page_count == 0:
            warnings.append("PaddleOCR returned no pages")

        return ParsedDocument(
            parser_backend="paddleocr_vl",
            pages=page_count,
            blocks=blocks,
            raw_payload={
                "job_id": job_id,
                "json_url": json_url,
                "source": str(pdf_path),
                "cwd": os.getcwd(),
                "source_run_dir": str(run_dir),
                "asset_dirs": ["paddle_assets"],
                "asset_root": str(assets_dir),
                "asset_roots": {
                    "paddle_assets": str(assets_dir),
                },
            },
            warnings=warnings,
        )
