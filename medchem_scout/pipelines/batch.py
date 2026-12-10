from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Callable

PROJECT_ROOT = Path(__file__).resolve().parents[2]

from medchem_scout.clients.pymupdf_client import extract_pdf_text_blocks
from medchem_scout.config.settings import Settings
from medchem_scout.core.schemas import DocumentBlock
from medchem_scout.graph.workflow import run_pipeline

# SI detection keywords for filenames
SI_KEYWORDS = (
    "si", "supp", "supporting", "esm", "moesm",
    "_sm_", "_sm.", "-sm_", "-sm.", "suppl", "_af_",
    "supplementary", "supporting_info", "support_info",
    "mmc",  # Elsevier/Springer Manuscript Material Component (SI Word document)
)
WORD_EXTENSIONS = {".doc", ".docx"}
MAIN_KEYWORDS = ("main", "article", "manuscript")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Batch process sample folders with artifact-first workflow: "
            "stage A parse_only, stage B downstream from parse artifacts."
        )
    )
    parser.add_argument("input_root", help="Root folder where each immediate subfolder is a sample")
    parser.add_argument(
        "--output-root",
        default="",
        help="Batch output root (default: MedChem_Scout/batch_outputs)",
    )
    parser.add_argument(
        "--backend",
        default="mineru",
        choices=["paddleocr_vl", "mineru"],
        help="Parser backend for stage A parse_only",
    )
    parser.add_argument(
        "--stage",
        default="all",
        choices=["parse_only", "downstream_only", "all"],
        help="Execution stage",
    )
    parser.add_argument(
        "--downstream-mode",
        default="full",
        choices=["full", "activity_only"],
        help="Downstream mode for stage B",
    )
    parser.add_argument(
        "--si-mode",
        default="text_only",
        choices=["text_only", "full_ocr"],
        help=(
            "SI processing mode: text_only = PyMuPDF text stream only (no OCR), "
            "full_ocr = treat SI same as main document with full OCR pipeline"
        ),
    )
    parser.add_argument("--max-workers", type=int, default=4, help="Max parallel workers")
    parser.add_argument("--quiet", action="store_true", help="Only show progress lines, suppress [STEP] and [MinerU] details")
    parser.add_argument("--skip-pubchem", action="store_true", help="Skip PubChem HTTP queries; use OPSIN directly for IUPAC->SMILES conversion")
    parser.add_argument(
        "--ablation-mode",
        action="store_true",
        help="Enable ablation checkpoint export (CP-A through CP-E) for module contribution analysis",
    )
    parser.add_argument(
        "--opsin-jar-path",
        default="opsin-cli-2.9.0-jar-with-dependencies.jar",
        help="Path to OPSIN Java JAR for IUPAC→SMILES batch conversion",
    )
    parser.add_argument(
        "--structure-llm-concurrency",
        type=int,
        default=5,
        help="IUPAC 提取并发 worker 数（每页/文本块并行调用 LLM 的数量）",
    )
    parser.add_argument(
        "--table-boost",
        dest="table_boost",
        action="store_true",
        default=True,
        help="启用表格强化：在活性提取 prompt 末尾追加所有表格的结构化摘要，提高表格数据提取完整性（默认开启）",
    )
    parser.add_argument(
        "--no-table-boost",
        dest="table_boost",
        action="store_false",
        help="禁用表格强化",
    )
    return parser.parse_args()


def _is_si_pdf(path: Path) -> bool:
    name = path.name.lower()
    # Remove the extension before matching to avoid interference from .pdf.
    stem = Path(name).stem.lower() if "." in name else name
    return any(token in stem for token in SI_KEYWORDS)


def _is_main_pdf(path: Path) -> bool:
    name = path.name.lower()
    stem = Path(name).stem.lower() if "." in name else name
    return any(token in stem for token in MAIN_KEYWORDS)




def _detect_main_and_si(pdf_paths: list[Path]) -> tuple[Path | None, list[Path]]:
    if not pdf_paths:
        return None, []

    sorted_paths = sorted(pdf_paths, key=lambda p: str(p).lower())
    si_paths = [p for p in sorted_paths if _is_si_pdf(p)]
    non_si = [p for p in sorted_paths if p not in si_paths]

    explicit_main = [p for p in non_si if _is_main_pdf(p)]
    if explicit_main:
        main_pdf = sorted(explicit_main, key=lambda p: (-p.stat().st_size, str(p).lower()))[0]
    elif non_si:
        main_pdf = sorted(non_si, key=lambda p: (-p.stat().st_size, str(p).lower()))[0]
    else:
        # All files look like SI; choose the largest as main fallback.
        main_pdf = sorted(si_paths, key=lambda p: (-p.stat().st_size, str(p).lower()))[0]

    remaining = [p for p in sorted_paths if p != main_pdf]
    merged_si: list[Path] = []
    seen: set[str] = set()
    for path in si_paths + remaining:
        key = str(path.resolve()).lower()
        if key in seen or path == main_pdf:
            continue
        seen.add(key)
        merged_si.append(path)

    return main_pdf, merged_si


def _sample_dirs(input_root: Path) -> list[Path]:
    return sorted([p for p in input_root.iterdir() if p.is_dir()], key=lambda p: p.name.lower())


def _build_jobs_for_sample(sample_dir: Path, output_root: Path) -> list[dict[str, Any]]:
    """Scan sample directories for PDF and Word documents and build jobs.
PDFs may be main or SI, based on filename keywords. Treat .doc/.docx as SI and extract text in text_only mode."""
    pdfs = [p for p in sample_dir.rglob("*.pdf") if p.is_file()]
    word_docs: list[Path] = []
    for pattern in ("*.doc", "*.docx"):
        word_docs.extend([p for p in sample_dir.rglob(pattern) if p.is_file()])
    # Deduplicate files in case more than one pattern matches.
    word_docs = list(dict.fromkeys(word_docs))

    main_pdf, si_pdfs = _detect_main_and_si(pdfs)

    sample_out = output_root / sample_dir.name
    jobs: list[dict[str, Any]] = []

    # SI doc_key list; Plan A waits for SI IUPAC extraction before a shared OPSIN pass in the main full pipeline.
    si_doc_keys: list[str] = [f"si_{idx:02d}" for idx in range(1, len(si_pdfs) + 1)]
    for wi in range(len(word_docs)):
        si_doc_keys.append(f"si_{len(si_pdfs) + wi + 1:02d}")

    if main_pdf is not None:
        jobs.append(
            {
                "sample_id": sample_dir.name,
                "doc_key": "main",
                "source_pdf": main_pdf,
                "sample_out": sample_out,
                "is_si": False,
                "source_format": "pdf",
                "si_doc_keys": si_doc_keys,
            }
        )

    # PDF supporting-information documents
    for idx, si_pdf in enumerate(si_pdfs, start=1):
        jobs.append(
            {
                "sample_id": sample_dir.name,
                "doc_key": f"si_{idx:02d}",
                "source_pdf": si_pdf,
                "sample_out": sample_out,
                "is_si": True,
                "source_format": "pdf",
            }
        )

    # Treat all Word documents (.doc/.docx) as SI.
    for word_doc in word_docs:
        idx = len(si_pdfs) + len([j for j in jobs if j.get("source_format") == "word"]) + 1
        jobs.append(
            {
                "sample_id": sample_dir.name,
                "doc_key": f"si_{idx:02d}",
                "source_pdf": word_doc,
                "sample_out": sample_out,
                "is_si": True,
                "source_format": "word",
            }
        )

    return jobs


def _write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")


def _read_json(path: Path) -> dict[str, Any]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError(f"JSON root must be object: {path}")
    return payload


# ──────────────────────────────────────────────────────────
# Extract SI IUPAC names from plain text using PyMuPDF / Word text, without OCR.
# ──────────────────────────────────────────────────────────

def _extract_docx_text_via_xml(word_path: Path) -> tuple[list[DocumentBlock], str]:
    """OOXML fallback: unzip .docx and read word/document.xml, text boxes, headers and footers.
The high-level python-docx paragraph/table API can miss w:txbxContent and drawing text. Visit every w:p recursively and concatenate w:t nodes to recover SI compound tables in Elsevier/Springer mmc text boxes.
Uses only standard-library zipfile and xml.etree; returns (blocks, method_or_error)."""
    import zipfile
    import xml.etree.ElementTree as ET

    # Match by local name, ignoring XML namespaces, to support the standard namespace
    # http://schemas.openxmlformats.org/wordprocessingml/2006/main and the alternate namespace
    # http://purl.oclc.org/ooxml/wordprocessingml/main used by some Word 2013+ documents;
    # python-docx and parsers hardcoding the standard namespace can miss these documents.
    def _local(tag: str) -> str:
        return tag.rsplit("}", 1)[-1] if "}" in tag else tag

    blocks: list[DocumentBlock] = []

    try:
        zf = zipfile.ZipFile(str(word_path))
    except (zipfile.BadZipFile, FileNotFoundError, OSError) as exc:
        return [], f"xml_fallback_open_failed: {exc}"

    with zf:
        names = zf.namelist()
        # Main document plus headers and footers, such as word/header1.xml and word/footer1.xml.
        parts: list[str] = []
        for name in names:
            if name == "word/document.xml" or re.match(r"^word/(header|footer)\d*\.xml$", name):
                parts.append(name)
        if "word/document.xml" not in parts:
            return [], "xml_fallback_no_document_xml"

        for part_name in parts:
            try:
                xml_bytes = zf.read(part_name)
            except KeyError:
                continue
            try:
                root = ET.fromstring(xml_bytes)
            except ET.ParseError:
                continue
            # Visit every w:p, including paragraphs inside w:txbxContent text boxes, using recursive root.iter.
            # Match local names to support both namespace variants.
            pi = 0
            for elem in root.iter():
                if _local(elem.tag) != "p":
                    continue
                texts = [t.text or "" for t in elem.iter() if _local(t.tag) == "t"]
                para_text = "".join(texts).strip()
                if para_text:
                    blocks.append(DocumentBlock(
                        block_id=f"si_xml_{part_name.replace('/', '_')}_p{pi}",
                        page_index=1,
                        block_type="text",
                        text=para_text,
                    ))
                pi += 1

    if not blocks:
        return [], "xml_fallback_empty"
    return blocks, "word_docx_xml_fallback"


def _extract_si_text_for_word(
    word_path: Path,
    sample_out: Path,
    doc_key: str,
) -> tuple[list[DocumentBlock], dict[str, Any]]:
    """Extract Word text into DocumentBlock objects.
For .docx, prefer python-docx paragraphs and tables, preserving table layout. If it fails or yields no blocks, parse OOXML directly, including text boxes and drawings. For .doc, convert to plain text with LibreOffice.
All blocks use page_index=1 because Word documents have no fixed physical pagination here."""
    ext = word_path.suffix.lower()
    blocks: list[DocumentBlock] = []
    method = ""
    _docx_error: str = ""

    if ext == ".docx":
        try:
            from docx import Document as DocxDocument
        except ImportError:
            _docx_error = "python-docx not installed"
        else:
            try:
                doc = DocxDocument(str(word_path))
            except Exception as exc:
                _docx_error = f"python-docx open failed: {exc}"
            else:
                for i, para in enumerate(doc.paragraphs):
                    text = (para.text or "").strip()
                    if text:
                        blocks.append(DocumentBlock(
                            block_id=f"si_word_p{i}",
                            page_index=1,
                            block_type="text",
                            text=text,
                        ))
                # Extract table text; SI compound names, IUPAC names and structure information are mostly in tables.
                for ti, table in enumerate(doc.tables):
                    for ri, row in enumerate(table.rows):
                        row_texts: list[str] = []
                        for cell in row.cells:
                            cell_text = " ".join(
                                (p.text or "").strip()
                                for p in cell.paragraphs
                                if (p.text or "").strip()
                            )
                            if cell_text:
                                row_texts.append(cell_text)
                        if row_texts:
                            blocks.append(DocumentBlock(
                                block_id=f"si_word_t{ti}_r{ri}",
                                page_index=1,
                                block_type="table",
                                text="\t".join(row_texts),
                            ))
                method = "word_docx_text_blocks"

        # XML fallback when python-docx cannot open the file or yields zero blocks because text is in text boxes.
        if not blocks:
            xml_blocks, xml_method = _extract_docx_text_via_xml(word_path)
            if xml_blocks:
                if _docx_error:
                    print(f"[{doc_key}] text-extract | python-docx failed ({_docx_error}), XML fallback got {len(xml_blocks)} blocks", file=sys.stderr)
                else:
                    print(f"[{doc_key}] text-extract | python-docx got 0 blocks (content in text boxes?), XML fallback got {len(xml_blocks)} blocks", file=sys.stderr)
                blocks = xml_blocks
                method = xml_method
            elif _docx_error:
                # If both python-docx and XML parsing fail, report the actual cause.
                cache_payload = {
                    "source_doc": str(word_path.resolve()),
                    "doc_key": doc_key,
                    "block_count": 0,
                    "total_chars": 0,
                    "total_pages": 0,
                    "method": "word_docx_text_blocks",
                    "source_format": ext,
                    "error": f"python-docx: {_docx_error}; xml_fallback: {xml_method}",
                }
                return [], cache_payload

    elif ext == ".doc":
        import tempfile
        try:
            with tempfile.TemporaryDirectory() as tmpdir:
                tmp = Path(tmpdir)
                _ = subprocess.run(
                    [
                        "libreoffice", "--headless", "--convert-to", "txt:Text",
                        "--outdir", str(tmp), str(word_path),
                    ],
                    check=True,
                    timeout=120,
                    capture_output=True,
                    text=True,
                )
                txt_files = list(tmp.glob("*.txt"))
                if not txt_files:
                    raise FileNotFoundError(
                        f"LibreOffice conversion produced no .txt output for {word_path.name}"
                    )
                text = txt_files[0].read_text(encoding="utf-8", errors="replace")
                paragraphs = re.split(r'\n\s*\n', text)
                for i, p in enumerate(paragraphs):
                    p = p.strip()
                    if p:
                        blocks.append(DocumentBlock(
                            block_id=f"si_word_p{i}",
                            page_index=1,
                            block_type="text",
                            text=p,
                        ))
                method = "word_doc_libreoffice_text_blocks"
        except FileNotFoundError:
            raise RuntimeError(
                "LibreOffice is required to extract text from .doc files. "
                "Please install LibreOffice or convert .doc to .docx first. "
                f"File: {word_path}"
            )
        except subprocess.TimeoutExpired:
            raise RuntimeError(
                f"LibreOffice timed out converting {word_path.name}. "
                "The file may be too large or corrupted."
            )
        except subprocess.CalledProcessError as exc:
            stderr = (exc.stderr or "").strip()
            raise RuntimeError(
                f"LibreOffice failed to convert {word_path.name}: {stderr or exc}"
            )
    else:
        raise ValueError(f"Unsupported Word format: {ext}")

    total_chars = sum(len(b.text or "") for b in blocks)

    text_cache_path = sample_out / f"{doc_key}_si_text_stream.json"
    cache_payload = {
        "source_doc": str(word_path.resolve()),
        "doc_key": doc_key,
        "block_count": len(blocks),
        "total_chars": total_chars,
        "total_pages": 1,
        "method": method,
        "source_format": ext,
    }
    text_cache_path.parent.mkdir(parents=True, exist_ok=True)
    text_cache_path.write_text(
        json.dumps(cache_payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    return blocks, cache_payload


def _extract_si_text_for_iupac(
    si_pdf_path: Path,
    sample_out: Path,
    doc_key: str,
    settings: Settings | None = None,
) -> tuple[list[DocumentBlock], dict[str, Any]]:
    """Extract SI text for IUPAC extraction.
PDFs use PyMuPDF blocks with cross-page concatenation; .doc/.docx use python-docx or LibreOffice. Return (blocks, cache_payload)."""
    # Word document routing
    ext = si_pdf_path.suffix.lower()
    if ext in WORD_EXTENSIONS:
        return _extract_si_text_for_word(
            word_path=si_pdf_path,
            sample_out=sample_out,
            doc_key=doc_key,
        )

    # PDF routing using existing logic
    _settings = settings or Settings()
    try:
        blocks, diagnostics = extract_pdf_text_blocks(
            si_pdf_path,
            output_dir=sample_out / f"{doc_key}_pymupdf_pages",
            settings=_settings,
        )
    except Exception as exc:
        cache_payload = {
            "source_pdf": str(si_pdf_path.resolve()),
            "doc_key": doc_key,
            "block_count": 0,
            "total_chars": 0,
            "total_pages": 0,
            "method": "pymupdf_text_blocks_stitched",
            "error": str(exc),
        }
        return [], cache_payload

    total_chars = sum(len(b.text or "") for b in blocks)
    total_pages = diagnostics.get("page_count", 0)

    # Write the SI text-stream cache.
    text_cache_path = sample_out / f"{doc_key}_si_text_stream.json"
    cache_payload = {
        "source_pdf": str(si_pdf_path.resolve()),
        "doc_key": doc_key,
        "diagnostics": diagnostics,
        "block_count": len(blocks),
        "total_chars": total_chars,
        "total_pages": total_pages,
        "method": "pymupdf_text_blocks_stitched",
    }
    _write_json(text_cache_path, cache_payload)
    return blocks, cache_payload


def _run_parse_job(
    job: dict[str, Any],
    backend: str,
    si_mode: str = "text_only",
    quiet: bool = False,
    should_abort: Callable[[], bool] | None = None,
) -> dict[str, Any]:
    start = time.perf_counter()
    sample_out = Path(job["sample_out"])
    sample_out.mkdir(parents=True, exist_ok=True)

    # SI text_only mode, mandatory for Word documents: skip OCR parsing and cache the text stream directly.
    is_word_si = job.get("source_format") == "word"
    if bool(job.get("is_si", False)) and (si_mode == "text_only" or is_word_si):
        source_pdf = Path(job["source_pdf"])
        _extract_si_text_for_iupac(  # Ignore the returned (blocks, cache) during the parse stage.
            si_pdf_path=source_pdf,
            sample_out=sample_out,
            doc_key=job["doc_key"],
        )
        duration_ms = round((time.perf_counter() - start) * 1000.0, 3)
        return {
            "stage": "parse_only",
            "sample_id": job["sample_id"],
            "doc_key": job["doc_key"],
            "source_pdf": str(source_pdf.resolve()),
            "parse_json": "",  # No OCR parsing output.
            "activity_json": "",
            "final_json": "",
            "llm_log_paths": [],
            "status": "ok",
            "error": "",
            "duration_ms": duration_ms,
            "run_dir": "",
            "note": "si_word_text_only_skipped_ocr" if is_word_si else "si_text_only_skipped_ocr",
        }

    run_result = run_pipeline(
        pdf_path=str(job["source_pdf"]),
        backend=backend,
        output_root=str(sample_out / "runs"),
        mode="parse_only",
        quiet=quiet,
        should_abort=should_abort,
    )

    run_dir = Path(str(run_result.get("run_dir", ""))).resolve()
    source_parse = run_dir / "steps" / "02_parse_layout_output.json"
    if not source_parse.exists():
        raise FileNotFoundError(f"parse output missing: {source_parse}")

    parse_json = sample_out / f"{job['doc_key']}_parse_layout_output.json"
    shutil.copy2(source_parse, parse_json)

    parse_meta = {
        "sample_id": job["sample_id"],
        "doc_key": job["doc_key"],
        "source_pdf": str(Path(job["source_pdf"]).resolve()),
        "run_id": str(run_result.get("run_id", "")),
        "run_dir": str(run_dir),
        "source_parse_json": str(source_parse),
        "parse_json": str(parse_json),
        "backend": backend,
    }
    meta_path = sample_out / f"{job['doc_key']}_parse_meta.json"
    _write_json(meta_path, parse_meta)

    duration_ms = round((time.perf_counter() - start) * 1000.0, 3)
    return {
        "stage": "parse_only",
        "sample_id": job["sample_id"],
        "doc_key": job["doc_key"],
        "source_pdf": str(Path(job["source_pdf"]).resolve()),
        "parse_json": str(parse_json),
        "activity_json": "",
        "final_json": "",
        "llm_log_paths": [],
        "status": "ok",
        "error": "",
        "duration_ms": duration_ms,
        "run_dir": str(run_dir),
    }


def _run_cmd(
    cmd: list[str],
    should_abort: Callable[[], bool] | None = None,
) -> subprocess.CompletedProcess[str]:
    from medchem_scout.config.settings import settings

    timeout = settings.subprocess_timeout_seconds
    try:
        proc = subprocess.Popen(
            cmd,
            cwd=str(PROJECT_ROOT),
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
    except OSError as exc:
        return subprocess.CompletedProcess(
            args=cmd, returncode=127, stdout="", stderr=f"failed to start: {exc}"
        )

    deadline = time.monotonic() + timeout
    try:
        while True:
            if should_abort and should_abort():
                # On interruption, kill the subprocess immediately so shutdown cannot block.
                proc.kill()
                proc.wait()
                raise InterruptedError("batch shutdown: subprocess killed")
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                proc.kill()
                proc.wait()
                raise subprocess.TimeoutExpired(cmd=cmd, timeout=timeout)
            try:
                proc.wait(timeout=min(0.5, remaining))
                break
            except subprocess.TimeoutExpired:
                continue
    except subprocess.TimeoutExpired as exc:
        # Return a nonzero code after timeout, compatible with existing caller returncode checks.
        partial_stderr = (exc.stderr or "") + (
            f"\n[TIMEOUT] process killed after {settings.subprocess_timeout_seconds}s"
        )
        return subprocess.CompletedProcess(
            args=cmd,
            returncode=124,
            stdout=exc.stdout or "",
            stderr=partial_stderr,
        )

    stdout, stderr = proc.communicate()
    return subprocess.CompletedProcess(
        args=cmd, returncode=proc.returncode or 0, stdout=stdout or "", stderr=stderr or ""
    )


def _read_llm_log_path(output_json: Path) -> str:
    if not output_json.exists():
        return ""
    try:
        payload = _read_json(output_json)
    except Exception:
        return ""
    return str(payload.get("llm_log_path", "") or "")


def _run_downstream_job(
    job: dict[str, Any],
    parse_json: Path,
    run_dir: Path,
    backend_override: str,
    downstream_mode: str,
    si_mode: str = "text_only",
    quiet: bool = False,
    skip_pubchem: bool = False,
    ablation_mode: bool = False,
    opsin_jar_path: str = "opsin-cli-2.9.0-jar-with-dependencies.jar",
    table_boost: bool = True,
    si_wait_timeout: float = 3600.0,
    structure_llm_concurrency: int = 5,
    should_abort: Callable[[], bool] | None = None,
) -> dict[str, Any]:
    start = time.perf_counter()
    sample_out = Path(job["sample_out"])
    sample_out.mkdir(parents=True, exist_ok=True)
    is_si = bool(job.get("is_si", False))

    activity_json = sample_out / f"{job['doc_key']}_activity_from_parse_output.json"
    final_json = sample_out / f"{job['doc_key']}_final_output_from_parse.json"
    si_iupac_json = sample_out / f"{job['doc_key']}_si_iupac_from_text.json"
    llm_log_paths: list[str] = []

    # SI text-only route, mandatory for Word: text blocks -> IUPAC extraction -> staged resolution -> SMILES.
    is_word_si = job.get("source_format") == "word"
    if is_si and (si_mode == "text_only" or is_word_si):
        print(f"[{job['doc_key']}] start | sample={job['sample_id']} mode=si_text_only src={Path(job['source_pdf']).name}", file=sys.stderr)
        source_pdf = Path(job["source_pdf"])
        document_blocks, si_cache = _extract_si_text_for_iupac(
            si_pdf_path=source_pdf,
            sample_out=sample_out,
            doc_key=job["doc_key"],
        )
        total_chars = si_cache.get("total_chars", 0)
        _t_method = si_cache.get("method", "?")
        print(f"[{job['doc_key']}] text-extract | blocks={len(document_blocks)} chars={total_chars} method={_t_method} (elapsed {time.perf_counter()-start:.0f}s)", file=sys.stderr)

        if not document_blocks:
            _t_err = si_cache.get("error", "") or "no extractable text"
            duration_ms = round((time.perf_counter() - start) * 1000.0, 3)
            print(f"[{job['doc_key']}] failed | text-extract empty: {_t_err} (elapsed {time.perf_counter()-start:.0f}s)", file=sys.stderr)
            return {
                "stage": "downstream_only",
                "sample_id": job["sample_id"],
                "doc_key": job["doc_key"],
                "source_pdf": str(source_pdf.resolve()),
                "parse_json": "",
                "activity_json": "",
                "final_json": "",
                "si_iupac_json": str(si_iupac_json),
                "si_staged_structure_json": "",
                "llm_log_paths": [],
                "status": "failed",
                "error": f"SI text extraction returned empty ({_t_method}): {_t_err}",
                "duration_ms": duration_ms,
                "run_dir": "",
                "si_text_chars": 0,
                "si_compound_count": 0,
            }

        # 1. Extract IUPAC names; resume skips LLM calls when si_iupac_json already exists.
        # The SI steps directory stores page_index, page_scope, filtered_blocks and other intermediate files.
        si_steps_dir_for_scope = str(sample_out / "runs" / f"{job['doc_key']}_si_steps")
        if _validate_json_structure(si_iupac_json, ["records"]):
            # Cache hit: skip SI IUPAC extraction.
            print(f"[{job['doc_key']}] iupac-extract | cache-hit, skip LLM", file=sys.stderr)
            try:
                si_records = json.loads(si_iupac_json.read_text(encoding="utf-8"))
            except (json.JSONDecodeError, UnicodeDecodeError, OSError):
                si_records = {"records": [], "warnings": ["cached si_iupac_json unreadable"]}
        else:
            print(f"[{job['doc_key']}] iupac-extract | start (blocks={len(document_blocks)}, elapsed {time.perf_counter()-start:.0f}s)", file=sys.stderr)
            try:
                si_records = _run_si_iupac_extraction(
                    blocks=document_blocks,
                    llm_client=None,
                    doc_key=job["doc_key"],
                    si_steps_dir=si_steps_dir_for_scope,
                )
            except Exception as exc:
                si_records = {"records": [], "warnings": [f"SI IUPAC extraction failed: {exc}"]}
            _rec_n = len(si_records.get("records", [])) if isinstance(si_records.get("records", []), list) else 0
            print(f"[{job['doc_key']}] iupac-extract | done records={_rec_n} (elapsed {time.perf_counter()-start:.0f}s)", file=sys.stderr)

            si_iupac_json.write_text(
                json.dumps(si_records, ensure_ascii=False, indent=2), encoding="utf-8"
            )

        # 2. Plan A no longer runs staged OPSIN/repair independently for SI;
        # the main full subprocess processes all IUPAC records together via --si-iupac-json.
        si_staged_json = sample_out / f"{job['doc_key']}_si_staged_structure.json"
        si_compound_count = len(si_records.get("records", [])) if isinstance(si_records.get("records", []), list) else 0

        duration_ms = round((time.perf_counter() - start) * 1000.0, 3)
        return {
            "stage": "downstream_only",
            "sample_id": job["sample_id"],
            "doc_key": job["doc_key"],
            "source_pdf": str(source_pdf.resolve()),
            "parse_json": "",
            "activity_json": "",
            "final_json": "",
            "si_iupac_json": str(si_iupac_json),
            "si_staged_structure_json": "",
            "llm_log_paths": llm_log_paths,
            "status": "ok",
            "error": "",
            "duration_ms": duration_ms,
            "run_dir": "",
            "si_text_chars": total_chars,
            "si_iupac_records": len(si_records.get("records", [])),
            "si_compound_count": si_compound_count,
        }

    # Run the full pipeline for main documents or SI full_ocr mode.
    def with_backend_arg(base_cmd: list[str]) -> list[str]:
        if backend_override:
            return base_cmd + ["--backend", backend_override]
        return base_cmd

    if downstream_mode in {"activity_only"}:
        cmd = with_backend_arg(
            [
                sys.executable, "-m", "medchem_scout.pipelines.activity_from_parse",
                str(parse_json),
                "--output",
                str(activity_json),
            ]
        )
        proc = _run_cmd(cmd, should_abort=should_abort)
        if proc.returncode != 0:
            raise RuntimeError(f"activity_only failed: {proc.stderr.strip() or proc.stdout.strip()}")
        llm_path = _read_llm_log_path(activity_json)
        if llm_path:
            llm_log_paths.append(llm_path)

    if downstream_mode in {"full"}:
        cmd = with_backend_arg(
            [
                sys.executable, "-m", "medchem_scout.pipelines.full_from_parse",
                str(parse_json),
                "--output",
                str(final_json),
                "--run-dir",
                str(run_dir),
                "--disable-structure-ocr",
            ]
        )
        if opsin_jar_path:
            cmd.extend(["--opsin-jar-path", opsin_jar_path])
        # Plan A passes SI IUPAC paths to the subprocess, which waits at the pre-OPSIN merge point.
        # The main subprocess can start immediately and run page_scope/classification/activity/IUPAC in parallel with SI;
        # it waits for SI IUPAC files only at the pre-OPSIN merge point, using --si-wait-timeout.
        # With max_workers=1, main() sets si_wait_timeout=0 to avoid deadlock.
        si_doc_keys = job.get("si_doc_keys") or []
        for si_doc_key in si_doc_keys:
            si_iupac_path = sample_out / f"{si_doc_key}_si_iupac_from_text.json"
            cmd.extend(["--si-iupac-json", str(si_iupac_path)])
        if si_doc_keys:
            cmd.extend(["--si-wait-timeout", str(si_wait_timeout)])
        if skip_pubchem:
            cmd.append("--skip-pubchem")
        if ablation_mode:
            cmd.append("--ablation-mode")
        if not table_boost:
            cmd.append("--no-table-boost")
        cmd.extend(["--structure-llm-concurrency", str(structure_llm_concurrency)])
        _si_wait_desc = f"si_wait={si_wait_timeout:.0f}s si={si_doc_keys}" if si_doc_keys else "no-si"
        print(f"[{job['doc_key']}] full-start | sample={job['sample_id']} {_si_wait_desc} (elapsed {time.perf_counter()-start:.0f}s)", file=sys.stderr)
        _full_start = time.perf_counter()
        proc = _run_cmd(cmd, should_abort=should_abort)
        print(f"[{job['doc_key']}] full-done | rc={proc.returncode} ({time.perf_counter()-_full_start:.0f}s)", file=sys.stderr)
        if proc.returncode != 0:
            raise RuntimeError(f"full failed: {proc.stderr.strip() or proc.stdout.strip()}")
        llm_path = _read_llm_log_path(final_json)
        if llm_path:
            llm_log_paths.append(llm_path)

    duration_ms = round((time.perf_counter() - start) * 1000.0, 3)
    return {
        "stage": "downstream_only",
        "sample_id": job["sample_id"],
        "doc_key": job["doc_key"],
        "source_pdf": str(Path(job["source_pdf"]).resolve()),
        "parse_json": str(parse_json),
        "activity_json": str(activity_json) if activity_json.exists() else "",
        "final_json": str(final_json) if final_json.exists() else "",
        "si_iupac_json": "",
        "llm_log_paths": llm_log_paths,
        "status": "ok",
        "error": "",
        "duration_ms": duration_ms,
        "run_dir": str(run_dir),
    }


# ──────────────────────────────────────────────────────────
# Pipeline mode: sequential parse -> downstream within each document, with documents processed in parallel.
# ──────────────────────────────────────────────────────────

def _run_full_job(
    job: dict[str, Any],
    backend: str,
    downstream_mode: str,
    si_mode: str = "text_only",
    quiet: bool = False,
    skip_pubchem: bool = False,
    ablation_mode: bool = False,
    opsin_jar_path: str = "opsin-cli-2.9.0-jar-with-dependencies.jar",
    table_boost: bool = True,
    si_wait_timeout: float = 3600.0,
    structure_llm_concurrency: int = 5,
    should_abort: Callable[[], bool] | None = None,
) -> dict[str, Any]:
    """Pipeline mode processes parse -> downstream sequentially for one document.
With --stage all, each worker starts downstream immediately after parsing, overlapping other documents to maximize I/O utilization."""
    full_start = time.perf_counter()
    sample_id = job["sample_id"]
    doc_key = job["doc_key"]
    source_pdf = str(Path(job["source_pdf"]).resolve())

    # Step 1: parse; skip if already completed when resuming.
    parse_start = time.perf_counter()
    is_si_text_only = bool(job.get("is_si", False)) and (si_mode == "text_only" or job.get("source_format") == "word")

    # Check whether parsing is complete.
    _skip_parse = False
    if is_si_text_only:
        _si_text = Path(job["sample_out"]) / f"{doc_key}_si_text_stream.json"
        if _validate_json_structure(_si_text, ["block_count"]):
            _skip_parse = True
    else:
        _parse_json_existing = Path(job["sample_out"]) / f"{doc_key}_parse_layout_output.json"
        if _validate_json_structure(_parse_json_existing, ["layout_blocks"]):
            _skip_parse = True

    if _skip_parse:
        # Parsing is complete: skip OCR and restore parsing metadata.
        parse_duration_ms = 0.0
        if is_si_text_only:
            parse_result = {
                "stage": "parse_only",
                "sample_id": sample_id,
                "doc_key": doc_key,
                "source_pdf": source_pdf,
                "parse_json": "",
                "activity_json": "",
                "final_json": "",
                "llm_log_paths": [],
                "status": "ok",
                "error": "",
                "duration_ms": 0.0,
                "run_dir": "",
                "note": "parse_skipped_cached",
            }
        else:
            _parse_json_path, _run_dir_path = _load_existing_parse_meta(job)
            parse_result = {
                "stage": "parse_only",
                "sample_id": sample_id,
                "doc_key": doc_key,
                "source_pdf": source_pdf,
                "parse_json": str(_parse_json_path) if _parse_json_path else "",
                "activity_json": "",
                "final_json": "",
                "llm_log_paths": [],
                "status": "ok",
                "error": "",
                "duration_ms": 0.0,
                "run_dir": str(_run_dir_path) if _run_dir_path else "",
                "note": "parse_skipped_cached",
            }
    else:
        try:
            parse_result = _run_parse_job(
                job=job, backend=backend, si_mode=si_mode, quiet=quiet, should_abort=should_abort
            )
        except Exception as exc:
            duration_ms = round((time.perf_counter() - full_start) * 1000.0, 3)
            return {
                "stage": "full_pipeline",
                "sample_id": sample_id,
                "doc_key": doc_key,
                "source_pdf": source_pdf,
                "parse_json": "",
                "activity_json": "",
                "final_json": "",
                "si_iupac_json": "",
                "si_staged_structure_json": "",
                "llm_log_paths": [],
                "status": "failed",
                "error": f"parse: {exc}",
                "duration_ms": duration_ms,
                "parse_duration_ms": duration_ms,
                "parse_status": "failed",
                "downstream_status": "skipped",
                "downstream_duration_ms": 0.0,
                "run_dir": "",
            }
        parse_duration_ms = round((time.perf_counter() - parse_start) * 1000.0, 3)
    parse_ok = parse_result.get("status") == "ok"

    if not parse_ok:
        duration_ms = round((time.perf_counter() - full_start) * 1000.0, 3)
        return {
            "stage": "full_pipeline",
            "sample_id": sample_id,
            "doc_key": doc_key,
            "source_pdf": source_pdf,
            "parse_json": "",
            "activity_json": "",
            "final_json": "",
            "si_iupac_json": "",
            "si_staged_structure_json": "",
            "llm_log_paths": [],
            "status": "failed",
            "error": parse_result.get("error", "parse failed"),
            "duration_ms": duration_ms,
            "parse_duration_ms": parse_duration_ms,
            "parse_status": "failed",
            "downstream_status": "skipped",
            "downstream_duration_ms": 0.0,
            "run_dir": "",
        }

    # ── Step 2: Downstream ──
    # SI text_only has no OCR parse_json; use source_pdf directly.
    parse_json_str = parse_result.get("parse_json", "")
    if parse_json_str:
        parse_json_path = Path(parse_json_str)
    else:
        parse_json_path = Path(job["source_pdf"]).with_suffix(".pdf")

    run_dir_str = parse_result.get("run_dir", "")
    if run_dir_str:
        run_dir_path = Path(run_dir_str)
    else:
        run_dir_path = Path(job["sample_out"]) / "runs"

    downstream_start = time.perf_counter()
    try:
        downstream_result = _run_downstream_job(
            job=job,
            parse_json=parse_json_path,
            run_dir=run_dir_path,
            backend_override=backend,
            downstream_mode=downstream_mode,
            si_mode=si_mode,
            quiet=quiet,
            skip_pubchem=skip_pubchem,
            ablation_mode=ablation_mode,
            opsin_jar_path=opsin_jar_path,
            table_boost=table_boost,
            si_wait_timeout=si_wait_timeout,
            structure_llm_concurrency=structure_llm_concurrency,
            should_abort=should_abort,
        )
    except Exception as exc:
        downstream_duration_ms = round((time.perf_counter() - downstream_start) * 1000.0, 3)
        duration_ms = round((time.perf_counter() - full_start) * 1000.0, 3)
        return {
            "stage": "full_pipeline",
            "sample_id": sample_id,
            "doc_key": doc_key,
            "source_pdf": source_pdf,
            "parse_json": parse_result.get("parse_json", ""),
            "activity_json": "",
            "final_json": "",
            "si_iupac_json": "",
            "si_staged_structure_json": "",
            "llm_log_paths": [],
            "status": "failed",
            "error": f"downstream: {exc}",
            "duration_ms": duration_ms,
            "parse_duration_ms": parse_duration_ms,
            "parse_status": "ok",
            "downstream_status": "failed",
            "downstream_duration_ms": downstream_duration_ms,
            "run_dir": parse_result.get("run_dir", ""),
        }
    downstream_duration_ms = round((time.perf_counter() - downstream_start) * 1000.0, 3)

    downstream_ok = downstream_result.get("status") == "ok"
    duration_ms = round((time.perf_counter() - full_start) * 1000.0, 3)

    # Merge parsing and downstream metadata into the result.
    combined = dict(downstream_result)
    combined.update({
        "stage": "full_pipeline",
        "parse_json": parse_result.get("parse_json", ""),
        "run_dir": parse_result.get("run_dir", ""),
        "parse_duration_ms": parse_duration_ms,
        "parse_status": "ok",
        "downstream_status": "ok" if downstream_ok else "failed",
        "downstream_duration_ms": downstream_duration_ms,
        "duration_ms": duration_ms,
        "status": "ok" if downstream_ok else "failed",
    })
    return combined


def _run_si_iupac_extraction(
    blocks: list[DocumentBlock],
    llm_client: Any = None,
    doc_key: str = "",
    si_steps_dir: str = "",
) -> dict[str, Any]:
    """Extract IUPAC names from SI text blocks using the LLM.
Use PyMuPDF text directly without OCR. First run PAGE_SCOPE_AGENT to find IUPAC pages, then filter blocks by page before extraction."""
    from medchem_scout.clients.llm_client import QwenLLMClient
    from medchem_scout.core.prompt_loader import PromptLoader
    from medchem_scout.agents.iupac_extractor_agent import IUPACExtractorAgent
    from medchem_scout.agents.page_scope_agent import PageScopeAgent
    from medchem_scout.pipelines.full_from_parse import build_page_index, should_skip_extraction

    settings = Settings()
    if llm_client is None:
        if not settings.dashscope_api_key:
            return {"records": [], "warnings": ["SI IUPAC: no API key configured"]}
        llm_client = QwenLLMClient(settings)

    prompt_file = PROJECT_ROOT / "medchem_scout" / "prompts" / "extraction_prompts.yaml"
    prompt_loader = PromptLoader(prompt_file)

    # 1. SI page_index and page_scope identify IUPAC pages.
    si_page_idx = build_page_index(list(blocks), max_excerpt_chars=800)
    si_scope_agent = PageScopeAgent(
        llm_client=llm_client if settings.page_scope_enabled else None,
        prompt_loader=prompt_loader,
        settings=settings,
    )
    si_scope_result = si_scope_agent.run(
        pages=si_page_idx.get("pages", []),
        total_pages=int(si_page_idx.get("total_pages", 0) or 0),
    )

    # Persist SI page_scope results for auditing.
    if si_steps_dir:
        si_steps_path = Path(si_steps_dir)
        si_steps_path.mkdir(parents=True, exist_ok=True)
        (si_steps_path / "si_page_index.json").write_text(
            json.dumps(si_page_idx, ensure_ascii=False, indent=2), encoding="utf-8"
        )
        (si_steps_path / "si_page_scope.json").write_text(
            json.dumps(si_scope_result, ensure_ascii=False, indent=2), encoding="utf-8"
        )

    _si_total = int(si_page_idx.get("total_pages", 0) or 0)
    si_iupac_pgs = set(si_scope_result.get("iupac_scope", {}).get("expanded_pages", []) or [])
    if not si_iupac_pgs:
        # Apply the same confidence-gating fallback as the main text.
        si_iupac_skip = should_skip_extraction(
            si_scope_result.get("iupac_scope", {}),
            threshold=settings.page_scope_confidence_threshold,
        )
        if si_iupac_skip:
            print(f"[SI-scope] {doc_key}: page_scope identified no IUPAC pages (total {_si_total} pages), skipping IUPAC extraction", file=sys.stderr)
            si_iupac_pgs = set()
        else:
            # Use one-based pages, consistent with the main-text/H1 fix, to retain the final SI page.
            si_iupac_pgs = set(range(1, _si_total + 1)) if _si_total > 0 else set()
            print(f"[SI-scope] {doc_key}: low confidence, fallback to all {_si_total} pages", file=sys.stderr)
    else:
        print(f"[SI-scope] {doc_key}: page_scope identified IUPAC pages {sorted(si_iupac_pgs)} (of {_si_total})", file=sys.stderr)

    # 2. Filter SI blocks to IUPAC pages.
    si_iupac_blocks = [b for b in blocks if (b.page_index or 0) in si_iupac_pgs]
    if not si_iupac_blocks:
        print(f"[SI-scope] {doc_key}: no blocks on identified IUPAC pages, skipping", file=sys.stderr)
        return {"records": [], "warnings": [f"SI page_scope found no IUPAC pages (total SI pages={_si_total})"]}

    # Set LLM logging context.
    llm_client.set_log_context({
        "script": "run_batch_from_folder",
        "stage": "si_iupac_text_only",
        "source": "pymupdf_text_blocks_stitched",
        "doc_key": doc_key,
    })

    _iupac_start = time.perf_counter()
    print(f"[{doc_key}] iupac-llm | start blocks={len(si_iupac_blocks)} pages={sorted(si_iupac_pgs)}", file=sys.stderr)
    agent = IUPACExtractorAgent(llm_client=llm_client, prompt_loader=prompt_loader)
    result = agent.run(
        blocks=si_iupac_blocks,
        max_sections=24,
        max_section_chars=8000,
        llm_concurrency=5,
    )
    _iupac_rec_n = len(result.get("records", [])) if isinstance(result.get("records", []), list) else 0
    print(f"[{doc_key}] iupac-llm | done records={_iupac_rec_n} ({time.perf_counter()-_iupac_start:.0f}s)", file=sys.stderr)
    result.setdefault("warnings", []).append(
        f"si_page_scope: extracted from SI pages {sorted(si_iupac_pgs)}"
    )
    return result


def _write_manifest_line(manifest_path: Path, payload: dict[str, Any]) -> None:
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    with manifest_path.open("a", encoding="utf-8") as fp:
        fp.write(json.dumps(payload, ensure_ascii=False) + "\n")


def _load_existing_parse_meta(job: dict[str, Any]) -> tuple[Path | None, Path | None]:
    sample_out = Path(job["sample_out"])
    parse_json = sample_out / f"{job['doc_key']}_parse_layout_output.json"
    if not parse_json.exists():
        return None, None

    meta_path = sample_out / f"{job['doc_key']}_parse_meta.json"
    if meta_path.exists():
        try:
            meta = _read_json(meta_path)
            run_dir = Path(str(meta.get("run_dir", "") or "")).resolve()
            if run_dir.exists():
                return parse_json, run_dir
        except Exception:
            pass

    # If parse_meta.run_dir is absent, use the actual run_id directory under sample_out/runs,
    # not parse_json.parent.parent: that is output_root and would share steps across samples.
    runs_dir = sample_out / "runs"
    if runs_dir.is_dir():
        run_id_dirs = [
            d for d in runs_dir.iterdir()
            if d.is_dir() and not d.name.startswith("_") and d.name != "steps"
        ]
        if run_id_dirs:
            # Select the most recent run directory.
            fallback_run_dir = max(run_id_dirs, key=lambda p: p.stat().st_mtime)
            return parse_json, fallback_run_dir
    fallback_run_dir = runs_dir
    return parse_json, fallback_run_dir


# ──────────────────────────────────────────────────────────
# Integrity checks and residual-output cleanup for resuming
# ──────────────────────────────────────────────────────────

def _validate_json_structure(path: Path, required_keys: list[str]) -> bool:
    """Check that JSON exists, parses and contains required top-level keys.
This is minimal structural validation, not deep content verification."""
    if not path.exists() or not path.is_file():
        return False
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, UnicodeDecodeError):
        return False
    if not isinstance(payload, dict):
        return False
    return all(key in payload for key in required_keys)


def _check_doc_completeness(
    job: dict[str, Any],
    stage: str,
    downstream_mode: str,
    si_mode: str,
) -> str:
    """Check whether one document's artifacts are complete.
Return complete for structurally valid complete outputs, incomplete for partial/corrupt outputs needing recovery, or missing when no outputs exist."""
    sample_out = Path(job["sample_out"])
    doc_key = job["doc_key"]
    is_si = bool(job.get("is_si", False))
    is_word_si = job.get("source_format") == "word"

    has_any_output = any(
        f.name.startswith(f"{doc_key}_") for f in sample_out.iterdir()
    ) if sample_out.exists() else False

    if not has_any_output:
        return "missing"

    # parse_only: check parsing artifacts only.
    if stage == "parse_only":
        if is_si and (si_mode == "text_only" or is_word_si):
            si_text = sample_out / f"{doc_key}_si_text_stream.json"
            if _validate_json_structure(si_text, ["block_count"]):
                return "complete"
            return "incomplete"
        else:
            parse_json = sample_out / f"{doc_key}_parse_layout_output.json"
            if _validate_json_structure(parse_json, ["layout_blocks"]):
                return "complete"
            return "incomplete"

    # downstream_only / all: check downstream artifacts.
    if is_si and (si_mode == "text_only" or is_word_si):
        # Plan A produces only IUPAC records for SI; the main document runs OPSIN for all records.
        si_iupac_json = sample_out / f"{doc_key}_si_iupac_from_text.json"
        if _validate_json_structure(si_iupac_json, ["records"]):
            return "complete"
        # si_text_stream without si_iupac is incomplete.
        si_text = sample_out / f"{doc_key}_si_text_stream.json"
        if si_text.exists():
            return "incomplete"
        return "missing"
    else:
        # Main document or SI full_ocr
        if downstream_mode in {"full"}:
            final_json = sample_out / f"{doc_key}_final_output_from_parse.json"
            if _validate_json_structure(final_json, ["compounds"]):
                return "complete"
            parse_json = sample_out / f"{doc_key}_parse_layout_output.json"
            if parse_json.exists():
                return "incomplete"
            return "missing"
        elif downstream_mode == "activity_only":
            activity_json = sample_out / f"{doc_key}_activity_from_parse_output.json"
            if _validate_json_structure(activity_json, []):
                return "complete"
            parse_json = sample_out / f"{doc_key}_parse_layout_output.json"
            if parse_json.exists():
                return "incomplete"
            return "missing"

    return "missing"


def _cleanup_doc_outputs(job: dict[str, Any]) -> list[str]:
    """Remove residual artifacts and run directories for doc_key.
Delete sample_out/{doc_key}_* files and runs/{doc_key}_* directories. Return deleted paths for logging."""
    sample_out = Path(job["sample_out"])
    doc_key = job["doc_key"]
    deleted: list[str] = []

    # Delete {doc_key}_* files.
    if sample_out.exists():
        for f in sample_out.iterdir():
            if f.is_file() and f.name.startswith(f"{doc_key}_"):
                try:
                    f.unlink()
                    deleted.append(str(f))
                except OSError:
                    pass

    # Delete runs/{doc_key}_* subdirectories.
    runs_dir = sample_out / "runs"
    if runs_dir.exists():
        for d in runs_dir.iterdir():
            if d.is_dir() and d.name.startswith(f"{doc_key}_"):
                try:
                    shutil.rmtree(d, ignore_errors=True)
                    deleted.append(str(d))
                except OSError:
                    pass

    return deleted


# Parsing-artifact filename patterns protected from downstream cleanup.
_PARSE_ARTIFACT_PATTERNS = (
    "_parse_layout_output.json",
    "_parse_meta.json",
    "_si_text_stream.json",
    "_si_iupac_from_text.json",
)


def _cleanup_downstream_outputs(job: dict[str, Any]) -> list[str]:
    """Remove downstream artifacts while preserving parsing inputs.
In downstream_only mode, parsing outputs are external inputs. Remove only _final_output, _activity, _si_staged_structure and related downstream files plus runs/{doc_key}_* directories. Return deleted paths for logging."""
    sample_out = Path(job["sample_out"])
    doc_key = job["doc_key"]
    deleted: list[str] = []

    # Delete {doc_key}_* files except parsing artifacts.
    if sample_out.exists():
        for f in sample_out.iterdir():
            if not f.is_file():
                continue
            if not f.name.startswith(f"{doc_key}_"):
                continue
            # Preserve parsing artifacts.
            if any(f.name.endswith(pat) for pat in _PARSE_ARTIFACT_PATTERNS):
                continue
            try:
                f.unlink()
                deleted.append(str(f))
            except OSError:
                pass

    # Delete runs/{doc_key}_* subdirectories.
    runs_dir = sample_out / "runs"
    if runs_dir.exists():
        for d in runs_dir.iterdir():
            if d.is_dir() and d.name.startswith(f"{doc_key}_"):
                try:
                    shutil.rmtree(d, ignore_errors=True)
                    deleted.append(str(d))
                except OSError:
                    pass

    return deleted


def _delete_final_output_only(job: dict[str, Any]) -> bool:
    """Resume cleanup removes only incomplete final outputs and INTERRUPTED files.
Preserve parse_layout_output, parse_meta, steps/checkpoints and SI IUPAC JSON. run_full_from_parse.py reuses completed stages. Return True if any file was deleted."""
    sample_out = Path(job["sample_out"])
    doc_key = job["doc_key"]
    deleted_any = False

    if not sample_out.exists():
        return False

    # Delete incomplete final outputs, which may exist but be truncated or corrupt.
    final_json = sample_out / f"{doc_key}_final_output_from_parse.json"
    if final_json.exists():
        try:
            final_json.unlink()
            deleted_any = True
        except OSError:
            pass

    # Delete INTERRUPTED files created by _save_partial_and_exit.
    interrupted_json = sample_out / f"{doc_key}_final_output_from_parse_INTERRUPTED.json"
    if interrupted_json.exists():
        try:
            interrupted_json.unlink()
            deleted_any = True
        except OSError:
            pass

    return deleted_any


# A module-level graceful-shutdown flag is shared by main() and _run_downstream_job threads,
# avoiding NameError from workers trying to access a main() local variable.
_batch_shutdown = False


def main() -> int:
    args = parse_args()

    # Graceful interruption handler for batch mode
    global _batch_shutdown
    _batch_shutdown = False

    def _batch_signal_handler(signum: int, frame: Any) -> None:
        global _batch_shutdown
        if _batch_shutdown:
            print("\n[ABORT] 第二次中断信号，强制退出。", file=sys.stderr)
            # SystemExit raised by sys.exit(1) can be blocked by ThreadPoolExecutor
            # __exit__ -> shutdown(wait=True), leaving the process hung;
            # therefore a second interruption uses os._exit to bypass executor cleanup and terminate immediately.
            os._exit(1)
        _batch_shutdown = True
        print(
            "\n[SIGNAL] 收到中断信号，当前作业完成后将优雅退出..."
            "\n         再次按 Ctrl+C 可强制退出。",
            file=sys.stderr,
        )

    signal.signal(signal.SIGINT, _batch_signal_handler)
    signal.signal(signal.SIGTERM, _batch_signal_handler)

    input_root = Path(args.input_root).resolve()
    if not input_root.exists() or not input_root.is_dir():
        raise NotADirectoryError(f"input root not found or not a directory: {input_root}")

    output_root = Path(args.output_root).resolve() if args.output_root else (PROJECT_ROOT / "batch_outputs")
    output_root.mkdir(parents=True, exist_ok=True)

    manifest_path = output_root / "batch_manifest.jsonl"
    start_all = time.perf_counter()

    # Write the invocation and configuration to the manifest header.
    run_meta = {
        "stage": "_meta",
        "run_command": " ".join(sys.argv),
        "python": sys.executable,
        "arguments": vars(args),
        "started_at": time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(start_all)),
    }
    _write_manifest_line(manifest_path=manifest_path, payload=run_meta)

    sample_dirs = _sample_dirs(input_root)
    all_jobs: list[dict[str, Any]] = []
    for sample_dir in sample_dirs:
        all_jobs.extend(_build_jobs_for_sample(sample_dir=sample_dir, output_root=output_root))

    # Print a startup summary separating directory/document counts and PDF/Word formats.
    si_count = sum(1 for j in all_jobs if j.get("is_si", False))
    main_count = len(all_jobs) - si_count
    word_count = sum(1 for j in all_jobs if j.get("source_format") == "word")
    doc_type_str = "文档" if word_count > 0 else "PDF 文档"
    word_note = f"，{word_count} 个 Word SI" if word_count > 0 else ""
    print(f"发现 {len(sample_dirs)} 个样本文件夹，共 {len(all_jobs)} 个{doc_type_str} ({main_count} 正文 + {si_count} SI{word_note})")

    if not all_jobs:
        empty_summary = {
            "input_root": str(input_root),
            "output_root": str(output_root),
            "sample_count": len(sample_dirs),
            "doc_count": 0,
            "message": "No PDF documents found in sample folders",
            "manifest_path": str(manifest_path),
            "run_command": " ".join(sys.argv),
            "duration_ms": round((time.perf_counter() - start_all) * 1000.0, 3),
        }
        print(json.dumps(empty_summary, ensure_ascii=False, indent=2))
        _write_manifest_line(manifest_path=manifest_path, payload=empty_summary)
        return 0

    # Integrity check: skip complete documents and remove incomplete outputs.
    skipped_complete: list[dict[str, Any]] = []
    cleaned_incomplete: list[dict[str, Any]] = []
    jobs_to_run: list[dict[str, Any]] = []
    for job in all_jobs:
        status = _check_doc_completeness(
            job=job,
            stage=args.stage,
            downstream_mode=args.downstream_mode,
            si_mode=args.si_mode,
        )
        if status == "complete":
            skipped_complete.append(job)
        elif status == "incomplete":
            if args.stage == "downstream_only":
                # In downstream_only mode, parsing files are external inputs and must not be deleted.
                # Delete downstream artifacts only: _final_output, _activity, _si_staged, etc.
                # Preserve _parse_layout_output and _parse_meta.
                deleted_paths = _cleanup_downstream_outputs(job)
                cleaned_incomplete.append(job)
                jobs_to_run.append(job)
                if deleted_paths:
                    print(f"  [清理] {job['sample_id']}/{job['doc_key']}: 删除 {len(deleted_paths)} 个残留下游产物，将重新运行")
            else:
                # Resume in all mode preserves parsing, steps and checkpoints,
                # deleting only incomplete final outputs and INTERRUPTED files;
                # run_full_from_parse.py checkpoints skip completed stages.
                _deleted_final = _delete_final_output_only(job)
                cleaned_incomplete.append(job)
                jobs_to_run.append(job)
                if _deleted_final:
                    print(f"  [续跑] {job['sample_id']}/{job['doc_key']}: 删除残缺 final output，从断点续跑")
                else:
                    print(f"  [续跑] {job['sample_id']}/{job['doc_key']}: 从断点续跑（保留已完成步骤）")
        else:
            jobs_to_run.append(job)

    if skipped_complete:
        print(f"  [跳过] {len(skipped_complete)} 个文档产物完整，无需重新运行")
    if cleaned_incomplete:
        if args.stage == "all":
            print(f"  [续跑] {len(cleaned_incomplete)} 个文档从断点续跑（保留已完成步骤）")
        else:
            print(f"  [清理] {len(cleaned_incomplete)} 个文档产物不完整，已清空并重新运行")

    if not jobs_to_run:
        print("  所有文档产物完整，无需执行任何操作。")
        summary = {
            "stage": args.stage,
            "downstream_mode": args.downstream_mode,
            "si_mode": args.si_mode,
            "sample_count": len(sample_dirs),
            "doc_count": len(all_jobs),
            "skipped_complete": len(skipped_complete),
            "cleaned_incomplete": len(cleaned_incomplete),
            "jobs_to_run": 0,
            "manifest_path": str(manifest_path),
            "run_command": " ".join(sys.argv),
            "duration_ms": round((time.perf_counter() - start_all) * 1000.0, 3),
            "finished_at": time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime()),
        }
        print(json.dumps(summary, ensure_ascii=False, indent=2))
        _write_manifest_line(manifest_path=manifest_path, payload=summary)
        return 0

    max_workers = max(int(args.max_workers or 1), 1)
    # Plan A waits for the same sample's SI IUPAC extraction before running shared OPSIN.
    # With max_workers=1, SI cannot run concurrently; skip waiting to avoid deadlock, omitting SI fusion in this mode.
    si_wait_timeout = 0.0 if max_workers <= 1 else 3600.0
    parse_results: dict[tuple[str, str], dict[str, Any]] = {}
    summary = {
        "stage": args.stage,
        "downstream_mode": args.downstream_mode,
        "si_mode": args.si_mode,
        "sample_count": len(sample_dirs),
        "doc_count": len(all_jobs),
        "parse_success": 0,
        "parse_failed": 0,
        "downstream_success": 0,
        "downstream_failed": 0,
        "manifest_path": str(manifest_path),
    }

    # Progress tracking helpers
    STUCK_TIMEOUT_SEC = 180  # Treat three minutes without progress as stalled.
    def _print_progress(stage_name: str, done: int, total: int, last_time_ref: list[float]) -> None:
        now = time.perf_counter()
        elapsed_since_last = now - last_time_ref[0]
        elapsed_total = now - start_all
        elapsed_str = f"{elapsed_total:.0f}s" if elapsed_total < 120 else f"{elapsed_total/60:.1f}min"
        if elapsed_since_last > STUCK_TIMEOUT_SEC:
            print(f"[WARN] {stage_name} 进度 | {done}/{total} | 耗时 {elapsed_str} | 上次更新已过 {elapsed_since_last:.0f}s，可能卡住，请检查 LLM 调用或 MinerU 状态")
        else:
            print(f"[{stage_name}] 进度 | {done}/{total} | 耗时 {elapsed_str}")
        last_time_ref[0] = now

    def _print_job_done(job: dict[str, Any], result: dict[str, Any]) -> None:
        """Print directory, doc_key, status and duration when each job completes."""
        sid = job.get("sample_id", "?")
        doc_key = job.get("doc_key", "?")
        status = result.get("status", "?")
        dur = float(result.get("duration_ms", 0) or 0)
        dur_str = f"{dur/1000:.1f}s" if dur < 60000 else f"{dur/60000:.1f}min"
        err = str(result.get("error", "") or "")
        err_str = f" | err={err[:100]}" if err else ""
        print(f"  [done] {sid}/{doc_key} | {status} | {dur_str}{err_str}")

    # Count jobs per sample directory to display progress by article group.
    sample_job_total: dict[str, int] = {}
    for job in jobs_to_run:
        sid = job["sample_id"]
        sample_job_total[sid] = sample_job_total.get(sid, 0) + 1

    if args.stage == "parse_only":
        # parse_only: run parsing tasks in parallel.
        sample_job_done: dict[str, int] = {sid: 0 for sid in sample_job_total}

        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            future_map = {
                executor.submit(
                    _run_parse_job,
                    job=job,
                    backend=args.backend,
                    si_mode=args.si_mode,
                    quiet=args.quiet,
                    should_abort=lambda: _batch_shutdown,
                ): job
                for job in jobs_to_run
            }
            parse_total_jobs = len(jobs_to_run)
            parse_total_folders = len(sample_job_total)
            parse_folders_done = 0
            parse_last_time = [start_all]
            for future in as_completed(future_map):
                job = future_map[future]
                sid = job["sample_id"]
                try:
                    result = future.result()
                    parse_results[(sid, job["doc_key"])] = result
                    summary["parse_success"] += 1
                except Exception as exc:
                    result = {
                        "stage": "parse_only",
                        "sample_id": sid,
                        "doc_key": job["doc_key"],
                        "source_pdf": str(Path(job["source_pdf"]).resolve()),
                        "parse_json": "",
                        "activity_json": "",
                        "final_json": "",
                        "llm_log_paths": [],
                        "status": "failed",
                        "error": str(exc),
                        "duration_ms": 0.0,
                        "run_dir": "",
                    }
                    summary["parse_failed"] += 1
                _write_manifest_line(manifest_path=manifest_path, payload=result)
                _print_job_done(job, result)
                sample_job_done[sid] += 1
                if sample_job_done[sid] == sample_job_total[sid]:
                    parse_folders_done += 1
                _print_progress("parse", parse_folders_done, parse_total_folders, parse_last_time)
                # Check for interruption.
                if _batch_shutdown:
                    print("\n[INFO] 批处理已中断，正在保存 manifest...", file=sys.stderr)
                    break
        if _batch_shutdown:
            summary["interrupted"] = True
            summary["note"] = "parse_only_interrupted"
            _write_manifest_line(manifest_path=manifest_path, payload=summary)
            print(json.dumps(summary, ensure_ascii=False, indent=2))
            return 0
        print(f"[parse] 完成 | {summary['parse_success']}/{parse_total_jobs} 文档成功, {summary['parse_failed']} 失败, 共 {parse_total_folders} 个文献组")

    elif args.stage == "downstream_only":
        # downstream_only: run downstream tasks in parallel.
        downstream_jobs: list[tuple[dict[str, Any], Path, Path]] = []
        for job in jobs_to_run:
            parse_json: Path | None = None
            run_dir: Path | None = None

            # SI text_only or Word documents: use the text stream directly without OCR parsing.
            if bool(job.get("is_si", False)) and (args.si_mode == "text_only" or job.get("source_format") == "word"):
                parse_json = Path(job["source_pdf"]).with_suffix(".pdf")
                run_dir = output_root / job["sample_id"] / "runs"
                downstream_jobs.append((job, parse_json, run_dir))
                continue

            parse_json, run_dir = _load_existing_parse_meta(job)

            if parse_json is None or not parse_json.exists():
                result = {
                    "stage": "downstream_only",
                    "sample_id": job["sample_id"],
                    "doc_key": job["doc_key"],
                    "source_pdf": str(Path(job["source_pdf"]).resolve()),
                    "parse_json": "",
                    "activity_json": "",
                    "final_json": "",
                    "llm_log_paths": [],
                    "status": "failed",
                    "error": "missing parse artifact for downstream stage",
                    "duration_ms": 0.0,
                    "run_dir": "",
                }
                summary["downstream_failed"] += 1
                _write_manifest_line(manifest_path=manifest_path, payload=result)
                continue

            if run_dir is None:
                run_dir = Path(job["sample_out"]) / "runs"
            downstream_jobs.append((job, parse_json, run_dir))

        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            future_map = {
                executor.submit(
                    _run_downstream_job,
                    job=job,
                    parse_json=parse_json,
                    run_dir=run_dir,
                    backend_override="",
                    downstream_mode=args.downstream_mode,
                    si_mode=args.si_mode,
                    quiet=args.quiet,
                    skip_pubchem=args.skip_pubchem,
                    ablation_mode=bool(args.ablation_mode),
                    opsin_jar_path=args.opsin_jar_path,
                    table_boost=args.table_boost,
                    si_wait_timeout=si_wait_timeout,
                    structure_llm_concurrency=args.structure_llm_concurrency,
                    should_abort=lambda: _batch_shutdown,
                ): job
                for job, parse_json, run_dir in downstream_jobs
            }
            downstream_results: dict[tuple[str, str], dict[str, Any]] = {}
            # Track progress by article group.
            ds_sample_job_total: dict[str, int] = {}
            for job_ds, _, _ in downstream_jobs:
                sid = job_ds["sample_id"]
                ds_sample_job_total[sid] = ds_sample_job_total.get(sid, 0) + 1
            ds_sample_job_done: dict[str, int] = {sid: 0 for sid in ds_sample_job_total}
            downstream_total_jobs = len(downstream_jobs)
            downstream_total_folders = len(ds_sample_job_total)
            downstream_folders_done = 0
            downstream_last_time = [start_all]
            for future in as_completed(future_map):
                job = future_map[future]
                sid = job["sample_id"]
                try:
                    result = future.result()
                    downstream_results[(sid, job["doc_key"])] = result
                    summary["downstream_success"] += 1
                except Exception as exc:
                    result = {
                        "stage": "downstream_only",
                        "sample_id": sid,
                        "doc_key": job["doc_key"],
                        "source_pdf": str(Path(job["source_pdf"]).resolve()),
                        "parse_json": "",
                        "activity_json": "",
                        "final_json": "",
                        "llm_log_paths": [],
                        "status": "failed",
                        "error": str(exc),
                        "duration_ms": 0.0,
                        "run_dir": "",
                    }
                    downstream_results[(sid, job["doc_key"])] = result
                    summary["downstream_failed"] += 1
                _write_manifest_line(manifest_path=manifest_path, payload=result)
                _print_job_done(job, result)
                ds_sample_job_done[sid] += 1
                if ds_sample_job_done[sid] == ds_sample_job_total[sid]:
                    downstream_folders_done += 1
                _print_progress("downstream", downstream_folders_done, downstream_total_folders, downstream_last_time)
                # Check for interruption.
                if _batch_shutdown:
                    print("\n[INFO] 批处理已中断，正在保存 manifest...", file=sys.stderr)
                    break
        if _batch_shutdown:
            summary["interrupted"] = True
            summary["note"] = "downstream_only_interrupted"
            _write_manifest_line(manifest_path=manifest_path, payload=summary)
            print(json.dumps(summary, ensure_ascii=False, indent=2))
            return 0
        print(f"[downstream] 完成 | {summary['downstream_success']}/{downstream_total_jobs} 文档成功, {summary['downstream_failed']} 失败, 共 {downstream_total_folders} 个文献组")

    elif args.stage == "all":
        # Pipeline mode: each worker performs parse -> downstream sequentially for one document.
        pipeline_parse_ok = 0
        pipeline_parse_fail = 0
        pipeline_ds_ok = 0
        pipeline_ds_fail = 0
        # Count main and SI documents separately.
        main_parse_ok = main_parse_fail = main_ds_ok = main_ds_fail = 0
        si_parse_ok = si_parse_fail = si_ds_ok = si_ds_fail = 0
        sample_job_done: dict[str, int] = {sid: 0 for sid in sample_job_total}

        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            future_map = {
                executor.submit(
                    _run_full_job,
                    job=job,
                    backend=args.backend,
                    downstream_mode=args.downstream_mode,
                    si_mode=args.si_mode,
                    quiet=args.quiet,
                    skip_pubchem=args.skip_pubchem,
                    ablation_mode=bool(args.ablation_mode),
                    opsin_jar_path=args.opsin_jar_path,
                    table_boost=args.table_boost,
                    si_wait_timeout=si_wait_timeout,
                    structure_llm_concurrency=args.structure_llm_concurrency,
                    should_abort=lambda: _batch_shutdown,
                ): job
                for job in jobs_to_run
            }
            pipeline_total_folders = len(sample_job_total)
            pipeline_folders_done = 0
            pipeline_last_time = [start_all]
            downstream_results = {}

            for future in as_completed(future_map):
                job = future_map[future]
                sid = job["sample_id"]
                is_si_job = bool(job.get("is_si", False))
                try:
                    result = future.result()
                    downstream_results[(sid, job["doc_key"])] = result
                    if result.get("parse_status") == "ok":
                        pipeline_parse_ok += 1
                        if is_si_job:
                            si_parse_ok += 1
                        else:
                            main_parse_ok += 1
                    else:
                        pipeline_parse_fail += 1
                        if is_si_job:
                            si_parse_fail += 1
                        else:
                            main_parse_fail += 1
                    if result.get("downstream_status") == "ok":
                        pipeline_ds_ok += 1
                        if is_si_job:
                            si_ds_ok += 1
                        else:
                            main_ds_ok += 1
                    else:
                        pipeline_ds_fail += 1
                        if is_si_job:
                            si_ds_fail += 1
                        else:
                            main_ds_fail += 1
                except Exception as exc:
                    result = {
                        "stage": "full_pipeline",
                        "sample_id": sid,
                        "doc_key": job["doc_key"],
                        "source_pdf": str(Path(job["source_pdf"]).resolve()),
                        "parse_json": "",
                        "activity_json": "",
                        "final_json": "",
                        "si_iupac_json": "",
                        "si_staged_structure_json": "",
                        "llm_log_paths": [],
                        "status": "failed",
                        "error": str(exc),
                        "duration_ms": 0.0,
                        "parse_duration_ms": 0.0,
                        "parse_status": "failed",
                        "downstream_status": "skipped",
                        "downstream_duration_ms": 0.0,
                        "run_dir": "",
                    }
                    downstream_results[(sid, job["doc_key"])] = result
                    pipeline_parse_fail += 1
                    pipeline_ds_fail += 1
                    if is_si_job:
                        si_parse_fail += 1
                        si_ds_fail += 1
                    else:
                        main_parse_fail += 1
                        main_ds_fail += 1

                _write_manifest_line(manifest_path=manifest_path, payload=result)
                _print_job_done(job, result)
                sample_job_done[sid] += 1
                if sample_job_done[sid] == sample_job_total[sid]:
                    pipeline_folders_done += 1
                _print_progress("pipeline", pipeline_folders_done, pipeline_total_folders, pipeline_last_time)
                # Check for interruption.
                if _batch_shutdown:
                    print("\n[INFO] 批处理已中断，正在保存 manifest...", file=sys.stderr)
                    break

        summary["parse_success"] = pipeline_parse_ok
        summary["parse_failed"] = pipeline_parse_fail
        summary["downstream_success"] = pipeline_ds_ok
        summary["downstream_failed"] = pipeline_ds_fail
        # Write separate main and SI summaries.
        summary["main_parse_ok"] = main_parse_ok
        summary["main_parse_fail"] = main_parse_fail
        summary["main_downstream_ok"] = main_ds_ok
        summary["main_downstream_fail"] = main_ds_fail
        summary["si_parse_ok"] = si_parse_ok
        summary["si_parse_fail"] = si_parse_fail
        summary["si_downstream_ok"] = si_ds_ok
        summary["si_downstream_fail"] = si_ds_fail
        # Count only samples representing article groups, excluding SI-only samples from the total.
        total_docs = len(jobs_to_run)
        si_total = si_parse_ok + si_parse_fail
        if si_total > 0:
            print(f"[pipeline] 完成 | 正文: parse {main_parse_ok}/{main_parse_ok + main_parse_fail} downstream {main_ds_ok}/{main_ds_ok + main_ds_fail} | SI: parse {si_parse_ok}/{si_total} downstream {si_ds_ok}/{si_total} | 共 {pipeline_total_folders} 个文献组")
        else:
            print(f"[pipeline] 完成 | parse: {pipeline_parse_ok}/{total_docs} 成功 {pipeline_parse_fail} 失败, downstream: {pipeline_ds_ok}/{total_docs} 成功 {pipeline_ds_fail} 失败, 共 {pipeline_total_folders} 个文献组")

    # On interruption, skip remaining SI merging, CSV processing and backfill.
    if _batch_shutdown:
        summary["interrupted"] = True
        summary["note"] = "batch_interrupted_before_postprocessing"
        _write_manifest_line(manifest_path=manifest_path, payload=summary)
        print(json.dumps(summary, ensure_ascii=False, indent=2))
        return 0

    # Post-processing: CSV SMILES reconciliation and SMILES backfill.
    # Plan A already fuses SI IUPAC records into the main result via --si-iupac-json;
    # do not merge SI again here. CSV processing and backfill use the fused main-document compounds.
    if args.stage != "parse_only":
        si_merge_total = 0
        si_smiles_added = 0
        for sample_dir in sample_dirs:
            sample_id = sample_dir.name
            main_result = downstream_results.get((sample_id, "main"))
            if not main_result or main_result.get("status") != "ok":
                continue
            main_final_path = Path(str(main_result.get("final_json", "") or ""))
            if not main_final_path.exists():
                continue

            # Load the final main output, including SI fusion.
            try:
                main_payload = _read_json(main_final_path)
            except Exception:
                continue

            merged_compounds = main_payload.get("compounds", [])
            if not isinstance(merged_compounds, list):
                merged_compounds = []

            # Reconcile CSV Compound-to-SMILES bindings with the extracted structures.
            # Run before SMILES backfill to reduce backfill work.
            csv_smiles_overrides: dict[str, Any] = {}
            try:
                from medchem_scout.pipelines.full_from_parse import find_and_load_csv_smiles, apply_csv_smiles_overrides
                from medchem_scout.clients.llm_client import QwenLLMClient
                _csv_settings = Settings()
                _csv_llm = QwenLLMClient(_csv_settings) if _csv_settings.dashscope_api_key else None
                csv_debug_path = sample_dir / "csv_smiles_raw_bindings.json"
                csv_bindings = find_and_load_csv_smiles(sample_dir, llm_client=_csv_llm, debug_output=csv_debug_path)
                if csv_bindings:
                    merged_compounds, csv_diag = apply_csv_smiles_overrides(merged_compounds, csv_bindings)
                    csv_smiles_overrides = csv_diag
                    main_payload["compounds"] = merged_compounds
                    main_payload["csv_smiles_diagnostics"] = csv_diag
                    if csv_diag.get("overridden", 0) > 0:
                        print(f"  [CSV] {sample_id}: {csv_diag['overridden']} compounds overridden by authoritative CSV SMILES "
                              f"(scanned {csv_diag.get('csv_entries', 0)} csv entries)")
                else:
                    csv_smiles_overrides = {
                        "stage": "csv_smiles_override",
                        "note": "no CSV bindings found",
                        "sample_dir": str(sample_dir.resolve()),
                    }
                    main_payload["csv_smiles_diagnostics"] = csv_smiles_overrides
            except Exception as exc:
                csv_smiles_overrides = {"stage": "csv_smiles_override", "error": str(exc)}
                main_payload["csv_smiles_diagnostics"] = csv_smiles_overrides

            # After SI fusion, backfill compounds still missing SMILES.
            backfill_diagnostics: dict[str, Any] = {}
            _settings = Settings()
            if _settings.smiles_backfill_enabled and _settings.dashscope_api_key:
                try:
                    from medchem_scout.agents.smiles_backfill_agent import SmilesBackfillAgent
                    from medchem_scout.clients.llm_client import QwenLLMClient
                    from medchem_scout.core.prompt_loader import PromptLoader
                    llm = QwenLLMClient(_settings)
                    _main_llm_log_path = main_payload.get("llm_log_path", "")
                    if _main_llm_log_path:
                        llm.set_log_file(_main_llm_log_path)
                    prompt_file = PROJECT_ROOT / "medchem_scout" / "prompts" / "extraction_prompts.yaml"
                    pl = PromptLoader(prompt_file)

                    # Load main-document layout_blocks.
                    parse_json_str = str(main_result.get("parse_json", "") or "").strip()
                    layout_blocks: list[dict[str, Any]] = []
                    if parse_json_str:
                        parse_json_path = Path(parse_json_str)
                        if parse_json_path.exists() and parse_json_path.is_file():
                            pload = json.loads(parse_json_path.read_text(encoding="utf-8"))
                            blk = pload.get("layout_blocks")
                            if not isinstance(blk, list):
                                artifact = pload.get("parse_artifact", {})
                                if isinstance(artifact, dict):
                                    blk = artifact.get("layout_blocks")
                            layout_blocks = blk if isinstance(blk, list) else []

                    iupac_pages: list[int] = []
                    page_scope_diag = main_payload.get("page_scope_diagnostics", {})
                    if isinstance(page_scope_diag, dict):
                        iupac_pages = sorted(set(page_scope_diag.get("iupac_pages", []) or []))

                    agent = SmilesBackfillAgent(llm_client=llm, prompt_loader=pl)
                    result = agent.run(
                        final_compounds=merged_compounds,
                        layout_blocks=layout_blocks,
                        iupac_pages=iupac_pages,
                        si_iupac_pages=[],
                        si_blocks_path="",
                    )
                    merged_compounds = result.get("compounds", merged_compounds)
                    backfill_diagnostics = result.get("backfill_diagnostics", {})
                    main_payload["compounds"] = merged_compounds

                    if backfill_diagnostics.get("backfilled_iupac", 0) > 0 or backfill_diagnostics.get("backfilled_pubchem", 0) > 0:
                        main_payload.setdefault("warnings", []).append(
                            f"si_merge_backfill: {backfill_diagnostics.get('backfilled_iupac', 0)} via IUPAC, "
                            f"{backfill_diagnostics.get('backfilled_pubchem', 0)} via PubChem, "
                            f"{backfill_diagnostics.get('still_missing', 0)} still missing"
                        )
                except Exception as exc:
                    backfill_diagnostics = {"error": str(exc), "stage": "si_merge_post_backfill_skipped"}
            else:
                backfill_diagnostics = {"stage": "si_merge_post_backfill_skipped", "reason": "disabled_or_no_key"}

            main_payload["backfill_diagnostics"] = backfill_diagnostics

            # Write results back.
            _write_json(main_final_path, main_payload)

            si_merge_total += 1
            si_smiles_added += sum(
                1 for c in merged_compounds
                if isinstance(c, dict) and str(c.get("smiles", "") or "").strip()
            )

            # Append post-processing events to the manifest.
            _write_manifest_line(manifest_path=manifest_path, payload={
                "stage": "postprocess",
                "sample_id": sample_id,
                "doc_key": "main",
                "source_pdf": main_result.get("source_pdf", ""),
                "compound_count": len(merged_compounds),
                "final_output": str(main_final_path),
            })

        if si_merge_total > 0:
            summary["postprocessed_samples"] = si_merge_total
            summary["si_smiles_added"] = si_smiles_added

    summary["duration_ms"] = round((time.perf_counter() - start_all) * 1000.0, 3)
    summary["finished_at"] = time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime())
    summary["run_command"] = " ".join(sys.argv)
    summary["skipped_complete"] = len(skipped_complete)
    summary["cleaned_incomplete"] = len(cleaned_incomplete)

    print(json.dumps(summary, ensure_ascii=False, indent=2))
    _write_manifest_line(manifest_path=manifest_path, payload=summary)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""
python scripts/run_batch_from_folder.py D:/dataset_root --output-root D:/batch_outputs --backend mineru --stage all --downstream-mode full --max-workers 4
python scripts/run_batch_from_folder.py D:/dataset_root --output-root D:/batch_outputs --stage parse_only --max-workers 4
python scripts/run_batch_from_folder.py D:/dataset_root --output-root D:/batch_outputs --stage downstream_only --downstream-mode both --max-workers 4

# SI text_only mode (default): SI PDFs use PyMuPDF text stream only, no OCR
python scripts/run_batch_from_folder.py D:/batch_test --si-mode text_only --stage all --downstream-mode full

# SI full_ocr mode: treat SI same as main document (full OCR pipeline)
python scripts/run_batch_from_folder.py D:/batch_test --si-mode full_ocr --stage all --downstream-mode full

# Expected folder structure:
# D:/batch_test/
# ├── 1/
# │   ├── paper.pdf              ← main document
# │   └── MOESM1_ESM.pdf        ← SI (detected by name, text_only by default)
# ├── 2/
# │   ├── s41467-025-63928-8.pdf
# │   └── ncSI.pdf
# └── 3/
#     ├── NC.pdf
#     └── supplementary_info.pdf
"""
