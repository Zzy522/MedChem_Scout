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


# ── PaddleVL markdown → typed block 拆分 ──
# 将 PaddleOCR-VL 的整页 markdown 拆分为标题/摘要/段落/表格等带类型 block，
# 与 MinerU 路由保持一致的 block 粒度，方便后续 classifier / extractor 使用。
_HEADING_RE = re.compile(r"^(#{1,6})\s+", re.MULTILINE)
_TABLE_SEP_RE = re.compile(r"^\s*\|[-\s|:]+\|\s*$", re.MULTILINE)


def _split_markdown_to_blocks(
    markdown: str, page_index: int, is_first_page: bool = False
) -> list[DocumentBlock]:
    """将一页 markdown 拆分为带类型的 DocumentBlock 列表。"""
    blocks: list[DocumentBlock] = []
    if not markdown.strip():
        return blocks

    # 按 ##+ 标题拆分为片段；table 块保持完整
    sections: list[dict[str, Any]] = []
    pos = 0
    for m in _HEADING_RE.finditer(markdown):
        level = len(m.group(1))  # # 的数量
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

    # 如果没有找到标题，整页作为段落
    if not sections:
        sections = [{"level": None, "heading": "", "body": markdown.strip()}]

    # 收集 body 文本，后续合并到 heading 中
    for i, sec in enumerate(sections):
        if sec["level"] is not None and i + 1 < len(sections) and sections[i + 1]["level"] is None:
            sec["body"] = sections[i + 1]["body"]
            sections[i + 1]["body"] = ""

    # 生成 typed blocks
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

        # 如果 body 中包含表格，拆出独立的 table block
        table_parts = _TABLE_SEP_RE.split(text)
        if len(table_parts) >= 3:  # 至少一个表格（表头 + 分隔行 + 数据行）
            # 简单策略：整段作为 table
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
    """根据标题内容和层级推断 block 类型。"""
    heading_lower = heading.lower().strip()

    # 第一页的第一个 # 标题 = paper title
    if is_first_page and level == 1:
        return "title"

    # Abstract
    if heading_lower in ("abstract", "summary") or heading_lower.startswith("abstract"):
        return "abstract"

    # Table of contents / 目录
    if heading_lower in ("contents", "table of contents"):
        return "toc"

    if level is not None:
        return "section_header"

    # 无标题的纯文本 → paragraph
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

                # 将整页 markdown 拆分为带类型的 block（与 MinerU 路由保持一致）
                is_first_page = (page_count == 1)
                page_blocks = _split_markdown_to_blocks(markdown, page_index=page_count, is_first_page=is_first_page)
                if page_blocks:
                    blocks.extend(page_blocks)
                else:
                    # fallback：无结构化内容时保留整页作为一个 block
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
