from __future__ import annotations

import io
import json
import time
import zipfile
from pathlib import Path
from typing import Any, Callable

import requests

from medchem_scout.config.settings import Settings
from medchem_scout.core.checkpoints import atomic_json, read_json, file_hash, digest
from medchem_scout.core.schemas import DocumentBlock, ParsedDocument
from medchem_scout.core.text_normalization import inline_math


class MinerUClient:
    def __init__(
        self,
        settings: Settings,
        quiet: bool = False,
        should_abort: Callable[[], bool] | None = None,
        progress_hook: Callable[[dict], None] | None = None,
        resume_jobs: bool = False,
    ):
        self.settings = settings
        self.quiet = quiet
        self.should_abort = should_abort
        self.progress_hook = progress_hook
        self.resume_jobs = resume_jobs
        self.session = requests.Session()
        self.session.trust_env = not settings.bypass_system_proxy

    def parse_pdf(
        self,
        pdf_path: Path,
        run_dir: Path,
        should_abort: Callable[[], bool] | None = None,
    ) -> ParsedDocument:
        if should_abort is None:
            should_abort = self.should_abort
        try:
            return self._parse_batch_upload(
                pdf_path=pdf_path, run_dir=run_dir, should_abort=should_abort
            )
        finally:
            self.session.close()

    def _parse_batch_upload(
        self,
        pdf_path: Path,
        run_dir: Path,
        should_abort: Callable[[], bool] | None = None,
    ) -> ParsedDocument:
        if not self.settings.mineru_api_key:
            raise RuntimeError("MinerU API key is missing. Please set MinerU_API_KEY.")
        if not pdf_path.exists():
            raise FileNotFoundError(f"PDF not found: {pdf_path}")

        headers = {
            "Content-Type": "application/json",
            "Authorization": f"Bearer {self.settings.mineru_api_key}",
        }

        request_payload = {
            "files": [{"name": pdf_path.name, "data_id": pdf_path.stem}],
            "model_version": self.settings.mineru_model_version,
        }
        run_dir.mkdir(parents=True, exist_ok=True)
        job_file = run_dir / 'remote_job.json'
        source_sig = digest([file_hash(pdf_path) if pdf_path.exists() else str(pdf_path), [self.settings.mineru_upload_url, self.settings.mineru_model_version]])
        saved = read_json(job_file, {}) if self.resume_jobs else {}
        if saved.get('signature') == source_sig and saved.get('batch_id'):
            batch_id = saved['batch_id']
            if self.progress_hook:
                self.progress_hook({'state': 'resuming', 'detail': '继续已有远端解析任务'})
        else:
            create_resp = self.session.post(self.settings.mineru_upload_url, headers=headers, json=request_payload, timeout=120)
            create_resp.raise_for_status()

            create_body = create_resp.json()
            if create_body.get("code") != 0:
                raise RuntimeError(f"MinerU upload-url apply failed: {create_body}")

            batch_id = create_body.get("data", {}).get("batch_id", "")
            file_urls = create_body.get("data", {}).get("file_urls", [])
            if not batch_id or not file_urls:
                raise RuntimeError(f"MinerU response missing batch_id/file_urls: {create_body}")

            with pdf_path.open("rb") as fh:
                upload_resp = self.session.put(file_urls[0], data=fh, timeout=300)
            if upload_resp.status_code not in (200, 201):
                raise RuntimeError(f"MinerU upload failed: {upload_resp.status_code}")
            if self.resume_jobs:
                atomic_json(job_file, {'signature': source_sig, 'batch_id': batch_id})

        status_url = self.settings.mineru_status_url_template.format(batch_id=batch_id)
        started = time.time()
        final_payload: dict[str, Any] | None = None
        last_state = ""
        poll_count = 0
        while True:
            if should_abort and should_abort():
                raise InterruptedError("MinerU parse interrupted by user")
            poll_resp = self.session.get(status_url, headers=headers, timeout=120)
            if poll_resp.status_code == 404:
                if self.resume_jobs:
                    atomic_json(job_file, {})
                return ParsedDocument(
                    parser_backend="mineru",
                    pages=0,
                    blocks=[],
                    raw_payload={"batch_id": batch_id, "status_url": status_url},
                    warnings=[
                        "MinerU status endpoint returned 404. Please verify MINERU_STATUS_URL_TEMPLATE.",
                    ],
                )
            poll_resp.raise_for_status()
            payload = poll_resp.json()
            poll_count += 1

            state, state_details = self._extract_state(payload)
            if state != last_state:
                elapsed = round(time.time() - started, 1)
                if not self.quiet:
                    print(f"[MinerU] state={state or '<empty>'} | polls={poll_count} | elapsed={elapsed}s")
                    if state_details:
                        print(f"[MinerU] detail={state_details}")
                last_state = state

            snapshot_path = run_dir / "mineru_status_last.json"
            atomic_json(snapshot_path, payload)
            if self.progress_hook:
                self.progress_hook({'state': state, 'detail': f'已轮询 {poll_count} 次'})

            if state in {"done", "success", "finished"}:
                final_payload = payload
                break
            if state in {"failed", "error"}:
                atomic_json(run_dir / 'remote_job.json', {})
                raise RuntimeError(f"MinerU parse failed: {payload}")
            if time.time() - started > self.settings.mineru_timeout_seconds:
                raise TimeoutError("MinerU polling timeout")
            time.sleep(self.settings.mineru_poll_interval_seconds)

        blocks = self._collect_blocks(final_payload)
        zip_url = self._extract_full_zip_url(final_payload)
        if zip_url:
            zip_blocks, extracted_assets = self._collect_blocks_from_full_zip(zip_url=zip_url, run_dir=run_dir)
            if extracted_assets:
                if not self.quiet:
                    print(f"[MinerU] extracted assets from full zip: {extracted_assets}")
            if not blocks and zip_blocks:
                blocks = zip_blocks

        pages = len({b.page_index for b in blocks})
        warnings: list[str] = []
        if not blocks:
            warnings.append("MinerU returned no parse blocks. Check endpoint payload format.")

        asset_dirs: list[str] = []
        for name in ("images", "imgs"):
            if (run_dir / name).exists():
                asset_dirs.append(name)

        asset_roots = {name: str(run_dir / name) for name in asset_dirs}

        output_path = run_dir / "mineru_raw.json"
        output_path.write_text(json.dumps(final_payload, ensure_ascii=False, indent=2), encoding="utf-8")

        return ParsedDocument(
            parser_backend="mineru",
            pages=pages,
            blocks=blocks,
            raw_payload={
                "batch_id": batch_id,
                "status_url": status_url,
                "raw_path": str(output_path),
                "source_run_dir": str(run_dir),
                "asset_dirs": asset_dirs,
                "asset_roots": asset_roots,
            },
            warnings=warnings,
        )

    def _extract_state(self, payload: dict[str, Any]) -> tuple[str, str]:
        # v4 API may return state at data.state OR data.extract_result[*].state.
        data = payload.get("data", {}) if isinstance(payload, dict) else {}
        top_state = str(data.get("state", payload.get("state", "")) or "").strip().lower()
        if top_state:
            return top_state, "from data.state"

        extract_results = data.get("extract_result", []) if isinstance(data, dict) else []
        states: list[str] = []
        if isinstance(extract_results, list):
            for item in extract_results:
                if not isinstance(item, dict):
                    continue
                s = str(item.get("state", "") or "").strip().lower()
                if s:
                    states.append(s)

        if not states:
            return "", "no state in payload"

        uniq = sorted(set(states))
        if all(s in {"done", "success", "finished"} for s in uniq):
            return "done", f"from extract_result states={uniq}"
        if any(s in {"failed", "error"} for s in uniq):
            return "failed", f"from extract_result states={uniq}"
        return uniq[0], f"from extract_result states={uniq}"

    def _collect_blocks(self, payload: dict[str, Any]) -> list[DocumentBlock]:
        blocks: list[DocumentBlock] = []

        def walk(obj: Any, page_hint: int = 1) -> None:
            if isinstance(obj, dict):
                page_idx = int(obj['page_idx']) + 1 if 'page_idx' in obj else int(obj.get('page', page_hint) or page_hint)
                typ = obj.get("type")
                txt = obj.get("text")
                if isinstance(txt, list):
                    txt = " ".join(str(v) for v in txt)
                if typ and txt:
                    blocks.append(
                        DocumentBlock(
                            page_index=max(page_idx, 1),
                            block_type=str(typ),
                            text=str(txt),
                            source_backend="mineru",
                            raw_payload={k: v for k, v in obj.items() if k in {"bbox", "type", "page_idx"}},
                        )
                    )
                for v in obj.values():
                    walk(v, page_idx)
            elif isinstance(obj, list):
                for item in obj:
                    walk(item, page_hint)

        walk(payload)
        return blocks

    def _extract_full_zip_url(self, payload: dict[str, Any]) -> str:
        data = payload.get("data", {}) if isinstance(payload, dict) else {}
        if isinstance(data, dict):
            url = str(data.get("full_zip_url", "") or "").strip()
            if url:
                return url
        extract_results = data.get("extract_result", []) if isinstance(data, dict) else []
        if not isinstance(extract_results, list):
            return ""

        for item in extract_results:
            if not isinstance(item, dict):
                continue
            url = str(item.get("full_zip_url", "") or "").strip()
            if url:
                return url
        return ""

    def _collect_blocks_from_full_zip(self, zip_url: str, run_dir: Path) -> tuple[list[DocumentBlock], int]:
        try:
            resp = self.session.get(zip_url, timeout=300)
            resp.raise_for_status()
            zf = zipfile.ZipFile(io.BytesIO(resp.content))
        except Exception as exc:
            if not self.quiet:
                print(f"[MinerU] failed to download/parse full_zip_url: {exc}")
            return [], 0

        zip_path = run_dir / "mineru_full.zip"
        try:
            zip_path.write_bytes(resp.content)
        except Exception:
            pass

        names = set(zf.namelist())
        extracted_assets = self._extract_assets_from_zip(zf=zf, run_dir=run_dir)

        content_path = ""
        for name in sorted(names):
            if name.endswith("content_list_v2.json"):
                content_path = name
                break
        if not content_path:
            for name in sorted(names):
                if name.endswith("content_list.json"):
                    content_path = name
                    break
        if not content_path:
            return [], extracted_assets

        try:
            content_list = json.loads(zf.read(content_path).decode("utf-8", errors="ignore"))
        except Exception as exc:
            if not self.quiet:
                print(f"[MinerU] failed to parse content_list_v2.json: {exc}")
            return [], extracted_assets

        return self.blocks_from_content_list(content_list), extracted_assets

    def blocks_from_cached_zip(self,path: Path) -> list[DocumentBlock]:
        with zipfile.ZipFile(path) as archive:
            names=sorted(archive.namelist())
            content=next((n for n in names if n.endswith('content_list_v2.json')),None)
            if content is None:content=next((n for n in names if n.endswith('content_list.json')),None)
            if content is None:raise ValueError('MinerU archive has no content list')
            return self.blocks_from_content_list(json.loads(archive.read(content)))

    def blocks_from_content_list(self,content_list) -> list[DocumentBlock]:
        blocks: list[DocumentBlock] = []
        if isinstance(content_list, dict):
            if isinstance(content_list.get("content_list"), list):
                content_list = content_list.get("content_list")
            elif isinstance(content_list.get("pages"), list):
                content_list = content_list.get("pages")

        if not isinstance(content_list, list):
            return []

        for page_idx, page_items in enumerate(content_list, start=1):
            if isinstance(page_items,dict):
                item=page_items
                text=self._flatten_text(item.get('text') or item.get('table_body') or item.get('content'))
                if text.strip():
                    blocks.append(DocumentBlock(page_index=int(item.get('page_idx',page_idx-1))+1,
                        block_type=str(item.get('type','paragraph')),text=text,source_backend='mineru',raw_payload={k:v for k,v in item.items() if k in {'bbox','type','page_idx'}}))
                continue
            if not isinstance(page_items, list):
                continue
            for item in page_items:
                if not isinstance(item, dict):
                    continue
                block_type = str(item.get("type", "markdown") or "markdown")
                text = self._flatten_text(item.get("content"))
                if not text.strip():
                    continue
                raw_payload = {k: v for k, v in item.items() if k in {"bbox", "type"}}
                blocks.append(
                    DocumentBlock(
                        page_index=page_idx,
                        block_type=block_type,
                        text=text,
                        source_backend="mineru",
                        raw_payload=raw_payload,
                    )
                )

        return blocks

    def _extract_assets_from_zip(self, zf: zipfile.ZipFile, run_dir: Path) -> int:
        extracted = 0
        for name in zf.namelist():
            if not name or name.endswith("/"):
                continue
            # Keep MinerU asset relative paths such as images/*.jpg for downstream OCR lookup.
            if not (name.startswith("images/") or name.startswith("imgs/")):
                continue
            target = (run_dir / name).resolve()
            if '\\' in name or ':' in name or not target.is_relative_to(run_dir.resolve()):
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            try:
                target.write_bytes(zf.read(name))
                extracted += 1
            except Exception:
                continue
        return extracted

    def _flatten_text(self, obj: Any) -> str:
        if obj is None:
            return ""
        if isinstance(obj, str):
            return obj
        if isinstance(obj, (int, float, bool)):
            return str(obj)
        if isinstance(obj, list):
            parts = [self._flatten_text(x) for x in obj]
            if all(isinstance(x,dict) and x.get('type') in {'text','equation_inline'} for x in obj):
                return ' '.join(p for p in parts if p.strip())
            return "\n".join(p for p in parts if p.strip())
        if isinstance(obj, dict):
            if obj.get('type')=='equation_inline':return inline_math(obj.get('content',''))
            # Never include type/level/bbox/image paths as article prose.
            keys=[k for k in obj if k in {'text','content','table_body','html','list_items'} or k.endswith(('_content','_caption','_footnote'))]
            parts = [self._flatten_text(obj[k]) for k in keys]
            return "\n".join(p for p in parts if p.strip())
        return str(obj)
