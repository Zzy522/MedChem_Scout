from __future__ import annotations

import json
import re
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Any, Callable

from medchem_scout.clients.llm_client import QwenLLMClient
from medchem_scout.config.settings import settings
from medchem_scout.core.prompt_loader import PromptLoader
from medchem_scout.core.schemas import DocumentBlock


class IUPACExtractorAgent:
    """Extract compound identity and mass fields from parsed markdown blocks.

    Design goals:
    1) handle heading-driven supplementary sections,
    2) handle alias-driven experimental paragraphs in main text,
    3) tolerate OCR/PDF line breaks and cross-page continuation.
    """


    EXCLUDED_BLOCK_TYPES = {"image", "figure", "table", "page_header", "page_footer", "page_number", "page_aside_text"}

    MZ_RE = re.compile(r"\[\s*M(?:\s*[+\-][^\]]+)?\s*\]\s*[+\-⁺⁻]?\s*[:=]?\s*([0-9]+(?:\.[0-9]+)?)", re.IGNORECASE)
    MZ_CALCD_RE = re.compile(r"\b(?:calcd(?:\s+for)?|calculated(?:\s+for)?)\b[^0-9]{0,30}([0-9]+(?:\.[0-9]+)?)", re.IGNORECASE)
    MZ_NAME_RE = re.compile(r"(\[\s*(?:\d+\s*)?M(?:\s*[+\-]\s*[A-Za-z0-9]+)*\s*\]\s*\d*[+\-⁺⁻])")
    FORMULA_RE = re.compile(
        r"(?:calcd(?:\s+for)?|calculated(?:\s+for)?|for)\s*([A-Za-z\s\$\{\}_0-9]{5,80})",
        re.IGNORECASE,
    )
    ADDUCT_RE = re.compile(r"\[\s*M\s*([+-])\s*([A-Za-z0-9]+)\s*\][+-]?")
    WORD_BREAK_RE = re.compile(r"([A-Za-z])\s*\n\s*([a-z])")
    HYPHEN_BREAK_RE = re.compile(r"([A-Za-z])\s*-\s*\n\s*([A-Za-z])")
    IUPAC_NA_RE = re.compile(r"^(?:na|n/a|null|none)?$", re.IGNORECASE)
    IUPAC_NOISE_RE = re.compile(
        r"(?:\bimages?/|equation_inline|<table|<tr|<td|</table>|</tr>|</td>|\b(?:table|figure|scheme)\s*\d+)"
        r"|(?:\b(?:m/z|calcd|calculated|found|purity|peak\s*area|hplc)\b)",
        re.IGNORECASE,
    )

    def __init__(self, llm_client: QwenLLMClient, prompt_loader: PromptLoader):
        self.llm_client = llm_client
        self.prompt_loader = prompt_loader

    def run(
        self,
        blocks: list[DocumentBlock],
        max_sections: int = 24,
        max_section_chars: int = 8000,
        llm_concurrency: int = 5,
        progress_hook: Callable[[dict[str, Any]], None] | None = None,
    ) -> dict[str, Any]:
        sections, selection_diag = self._collect_sections_with_diagnostics(blocks)
        warnings: list[str] = []
        records: list[dict[str, Any]] = []
        used_sections = min(len(sections), max_sections)

        # Normalize concurrency: 0 = full concurrency (all sections at once), <= 0 = max available
        concurrency = llm_concurrency
        if concurrency <= 0:
            concurrency = max(1, used_sections)

        if progress_hook is not None:
            progress_hook(
                {
                    "event": "planning",
                    "section_count": len(sections),
                    "used_sections": used_sections,
                }
            )

        template = self.prompt_loader.get(
            "IUPAC_EXTRACT_PROMPT",
            default=(
                "Extract compound_id, compound_name, iupac_name, formula, mz_name, mz, adduct. "
                "Return strict JSON (preferred columns+rows; legacy records also accepted)."
            ),
        )
        few_shot = self.prompt_loader.get("IUPAC_FEW_SHOT_EXAMPLES", default="").strip()

        concurrency = max(int(concurrency or 1), 1)
        selected_sections = list(enumerate(sections[:max_sections], start=1))
        section_rows: dict[int, list[dict[str, Any]]] = {}

        def submit_payload(idx: int, section: dict[str, Any]) -> tuple[int, dict[str, Any], dict[str, Any]]:
            prompt = self._build_prompt(
                template=template,
                few_shot=few_shot,
                section=section,
                max_section_chars=max_section_chars,
            )
            response = self.llm_client.ask_json(
                prompt=prompt,
                log_context={
                    "stage": "structure_iupac_section",
                    "section_index": idx,
                    "section_page_index": int(section.get("page_index", 0) or 0),
                    "section_heading": str(section.get("heading", ""))[:200],
                    "section_type": str(section.get("section_type", "")),
                    "source_block_ids": section.get("source_block_ids", []),
                },
            )
            return idx, section, response

        for idx, section in selected_sections:
            if progress_hook is not None:
                progress_hook(
                    {
                        "event": "before_section",
                        "index": idx,
                        "total": used_sections,
                        "page_index": section.get("page_index", 0),
                        "heading": str(section.get("heading", ""))[:120],
                    }
                )

        if concurrency == 1 or len(selected_sections) <= 1:
            for idx, section in selected_sections:
                try:
                    _, sec, response = submit_payload(idx, section)
                except Exception as exc:
                    warnings.append(f"LLM call failed at page {section.get('page_index', 0)}: {exc}")
                    if progress_hook is not None:
                        progress_hook(
                            {
                                "event": "after_section",
                                "index": idx,
                                "total": used_sections,
                                "status": "parse_error",
                                "records": 0,
                                "page_index": section.get("page_index", 0),
                            }
                        )
                    continue

                status, rows = self._extract_rows_from_response(response)
                if status == "parse_error":
                    warnings.append(f"LLM JSON parse failed at page {sec['page_index']}")
                elif status == "invalid_rows":
                    warnings.append(f"LLM returned invalid rows at page {sec['page_index']}")
                else:
                    section_rows[idx] = rows

                if progress_hook is not None:
                    progress_hook(
                        {
                            "event": "after_section",
                            "index": idx,
                            "total": used_sections,
                            "status": status,
                            "records": len(rows),
                            "page_index": sec.get("page_index", 0),
                        }
                    )
        else:
            with ThreadPoolExecutor(max_workers=concurrency) as executor:
                future_map = {
                    executor.submit(submit_payload, idx, section): (idx, section)
                    for idx, section in selected_sections
                }
                for future in as_completed(future_map):
                    idx, section = future_map[future]
                    try:
                        _, sec, response = future.result()
                    except Exception as exc:
                        warnings.append(f"LLM call failed at page {section.get('page_index', 0)}: {exc}")
                        if progress_hook is not None:
                            progress_hook(
                                {
                                    "event": "after_section",
                                    "index": idx,
                                    "total": used_sections,
                                    "status": "parse_error",
                                    "records": 0,
                                    "page_index": section.get("page_index", 0),
                                }
                            )
                        continue

                    status, rows = self._extract_rows_from_response(response)
                    if status == "parse_error":
                        warnings.append(f"LLM JSON parse failed at page {sec['page_index']}")
                    elif status == "invalid_rows":
                        warnings.append(f"LLM returned invalid rows at page {sec['page_index']}")
                    else:
                        section_rows[idx] = rows

                    if progress_hook is not None:
                        progress_hook(
                            {
                                "event": "after_section",
                                "index": idx,
                                "total": used_sections,
                                "status": status,
                                "records": len(rows),
                                "page_index": sec.get("page_index", 0),
                            }
                        )

        for idx, section in selected_sections:
            rows = section_rows.get(idx, [])
            for row in rows:
                normalized = self._normalize_record(row=row, section=section)
                if (
                    normalized["iupac_name"]
                    or normalized["compound_name"]
                    or normalized["compound_id"] not in {"", "NA"}
                ):
                    records.append(normalized)

        records = self._dedupe(records)
        if not records:
            warnings.append("No IUPAC records extracted")

        if progress_hook is not None:
            progress_hook(
                {
                    "event": "done",
                    "records": len(records),
                    "warnings": len(warnings),
                    "section_count": len(sections),
                    "used_sections": used_sections,
                }
            )

        return {
            "records": records,
            "warnings": warnings,
            "section_count": len(sections),
            "used_sections": used_sections,
            "selection_diagnostics": selection_diag,
        }

    def _collect_sections_with_diagnostics(self, blocks: list[DocumentBlock]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
        page_map, page_block_ids = self._build_page_corpus(blocks)
        page_sections = self._collect_page_sections(page_map, page_block_ids)

        selected = sorted(page_sections, key=lambda sec: int(sec.get("page_index", 0) or 0))
        source_counts: dict[str, int] = {
            "title_window": 0,
            "heading_block": 0,
            "alias_window": 0,
            "page_corpus": len(page_sections),
            "page_plus_one": 0,
        }
        diagnostics = {
            "candidate_counts": source_counts,
            "total_candidates": len(page_sections),
            "total_deduped": len(page_sections),
            "rejected_by_excluded_heading": 0,
            "rejected_by_filter": 0,
            "page_unique_selected": len(page_sections),
            "page_plus_one_added": 0,
            "selected": len(selected),
        }
        return selected, diagnostics


    def _build_page_corpus(self, blocks: list[DocumentBlock]) -> tuple[dict[int, str], dict[int, list[str]]]:
        page_map: dict[int, list[str]] = {}
        page_block_ids: dict[int, list[str]] = {}
        for block in blocks:
            block_type = (block.block_type or "").lower().strip()
            if block_type in self.EXCLUDED_BLOCK_TYPES:
                continue
            if not block.text:
                continue
            page_map.setdefault(block.page_index, []).append(block.text)
            if block.block_id:
                page_block_ids.setdefault(block.page_index, []).append(block.block_id)

        out: dict[int, str] = {}
        for page, texts in page_map.items():
            merged = "\n\n".join(texts)
            out[page] = self._normalize_text(merged)
        return out, page_block_ids

    # Tier 1: JMC-style compound headers like "4.1.4.11. " (3+ level numbered)
    COMPOUND_HEADER_RE = re.compile(r"(\d+(?:\.\d+){2,}\.\s+)")
    # Tier 2: compound-ID-in-parentheses near line start: "(15j)" or "(15j, LGF308)"
    COMPOUND_ID_NEAR_LINE_RE = re.compile(r"(?m)^.{0,40}\([A-Za-z]?\d+[a-z]?(?:,\s*\w+)?\)\s")

    def _collect_page_sections(self, page_map: dict[int, str], page_block_ids: dict[int, list[str]]) -> list[dict[str, Any]]:
        out: list[dict[str, Any]] = []
        pages = sorted(page_map.keys())
        for idx, page in enumerate(pages):
            text = self._normalize_text(page_map.get(page, "")).strip()
            if not text:
                continue

            next_page = pages[idx + 1] if idx + 1 < len(pages) else None
            if next_page is not None:
                next_text = self._normalize_text(page_map.get(next_page, "")).strip()
                if next_text:
                    # Standard prefix: first ~700 chars of next page (handles
                    # common cross-page continuation of the last compound).
                    prefix = self._page_prefix(next_text)
                    if prefix:
                        text = f"{text}\n\n{prefix}"

            # Split dense pages at safe compound boundaries to prevent LLM truncation.
            # Use max_chars semantics: every chunk is guaranteed to be <= max_chars,
            # and every character of `text` is delivered to LLM (no truncation).
            parts = self._split_at_compound_boundaries(text, max_chars=7000)

            for part_idx, part_text in enumerate(parts):
                heading = f"PAGE_{page}" if part_idx == 0 else f"PAGE_{page}_PART_{part_idx}"
                out.append(
                    {
                        "page_index": page,
                        "heading": heading,
                        "text": part_text,
                        "section_type": "page_corpus",
                        "source_block_ids": list(page_block_ids.get(page, [])),
                        "meta": {
                            "compound_id": "NA",
                            "compound_name": "",
                        },
                    }
                )
        return out

    def _split_at_compound_boundaries(self, text: str, max_chars: int = 7000) -> list[str]:
        """Split long text into chunks <= max_chars, at compound boundaries.

        Guarantees:
          - Every character of `text` is in exactly one chunk (zero loss).
          - Each chunk has length <= max_chars (when >=2 compound headers exist).
          - Cuts only occur at compound header positions (semantic integrity).

        Strategy:
          1. Tier 1: JMC-style numbered headers (e.g. "4.1.4.11. ").
          2. Tier 2: compound-ID-in-parentheses near line start (e.g. "(15j)").
          3. Fallback: paragraph-level chunking (safe, no mid-compound cuts).

        If `text` is shorter than or equal to `max_chars`, returns `[text]` as-is.
        """
        if len(text) <= max_chars:
            return [text]

        # ---- Tier 1: JMC-style multi-level numbered headers ----
        matches = list(self.COMPOUND_HEADER_RE.finditer(text))
        if len(matches) >= 2:
            return self._split_balanced(text, matches, max_chars)

        # ---- Tier 2: compound ID in parentheses near line start ----
        matches = list(self.COMPOUND_ID_NEAR_LINE_RE.finditer(text))
        if len(matches) >= 2:
            return self._split_balanced(text, matches, max_chars)

        # ---- Fallback: paragraph-level chunking (safe, no false splits) ----
        return self._chunk_at_paragraphs(text, max_chars)

    @staticmethod
    def _split_balanced(text: str, matches: list, max_chars: int) -> list[str]:
        """Balanced splitting: cut at compound boundaries so each chunk <= max_chars.

        Algorithm:
          - Walk through compound header matches.
          - Track chunk_start. For each match m_i, if the span from chunk_start
            to m_i.start() would exceed max_chars, close the chunk at the
            PREVIOUS match boundary (m_{i-1}.start()), and start a new chunk there.
          - After the loop, flush the remaining tail.
          - If any tail chunk still exceeds max_chars (no internal header to cut),
            fall back to paragraph chunking for that tail.

        This replaces the old greedy-accumulate (min_chars=3500) approach which
        produced one oversized first block and a small tail, sometimes losing
        content when combined with downstream hard truncation.
        """
        if not matches:
            return [text] if text.strip() else []

        parts: list[str] = []
        # `matches[0]` is the first header; chunks start at header boundaries.
        chunk_start = 0  # start at very beginning (covers preamble before first header)

        for i in range(1, len(matches)):
            cur_match = matches[i]
            # Span from chunk_start to current header start
            span_len = cur_match.start() - chunk_start
            if span_len > max_chars:
                # Need to close current chunk. Cut at the PREVIOUS header boundary.
                prev_match = matches[i - 1]
                cut_pos = prev_match.start()
                if cut_pos > chunk_start:
                    parts.append(text[chunk_start:cut_pos])
                    chunk_start = cut_pos
                # If still too long after cutting at prev boundary (rare case:
                # no header between two very long compound blocks), continue
                # accumulating; the tail handler below will paragraph-chunk it.

        # Flush remaining tail
        tail = text[chunk_start:]
        if tail.strip():
            if len(tail) <= max_chars:
                parts.append(tail)
            else:
                # Tail is too long and has no further compound header to cut at.
                # Fall back to paragraph-level chunking to guarantee full coverage.
                parts.extend(IUPACExtractorAgent._chunk_at_paragraphs(tail, max_chars))

        if not parts:
            # No split happened (e.g., only 1 match or all matches too close).
            # Fall back to paragraph chunking to guarantee full coverage.
            return IUPACExtractorAgent._chunk_at_paragraphs(text, max_chars)
        return parts

    @staticmethod
    def _chunk_at_paragraphs(text: str, max_chars: int) -> list[str]:
        """Safe fallback: split at paragraph breaks (2+ newlines) without cutting mid-compound.

        Guarantees full coverage: every character of `text` ends up in some chunk.
        If a single paragraph exceeds max_chars, it is hard-split at line boundaries
        as a last resort (better to send slightly oversized chunk than to drop text).
        """
        if not text.strip():
            return []
        if len(text) <= max_chars:
            return [text]

        parts: list[str] = []
        paragraphs = re.split(r"\n{2,}", text)
        current = ""
        for para in paragraphs:
            if not para.strip():
                continue
            # If adding this paragraph would overflow and we have accumulated content
            if current and len(current) + len(para) + 2 > max_chars:
                parts.append(current)
                current = para
            else:
                current = (current + "\n\n" + para).strip() if current else para
        if current.strip():
            # Last chunk: if still over limit, hard-split at line boundaries
            if len(current) <= max_chars:
                parts.append(current)
            else:
                lines = current.splitlines()
                buf = ""
                for ln in lines:
                    if buf and len(buf) + len(ln) + 1 > max_chars:
                        parts.append(buf)
                        buf = ln
                    else:
                        buf = (buf + "\n" + ln).strip() if buf else ln
                if buf.strip():
                    parts.append(buf)

        return parts if parts else [text]

    def _page_prefix(self, text: str, max_chars: int = 700) -> str:
        cleaned = self._normalize_text(text).strip()
        if not cleaned:
            return ""
        # Strip leading URL/DOI/artifact lines that commonly appear at page tops
        lines = []
        for line in cleaned.splitlines():
            s = line.strip()
            if not s:
                lines.append(line)
                continue
            if re.match(r'^(?:https?://|DOI:?\s*10\.|doi\.org/)', s, re.IGNORECASE):
                continue
            if re.match(r'^\d+$', s) and len(s) <= 4:
                continue
            lines.append(line)
        result = "\n".join(lines)[:max_chars].strip()
        return result


    def _normalize_text(self, text: str) -> str:
        cleaned = text.replace("\r", "\n").replace("\u200b", "")
        # Strip URL/DOI lines that commonly appear in headers/footers
        cleaned = re.sub(r"(?m)^\s*(?:https?://|DOI:?\s*10\.|doi\.org/)\S*\s*$", "", cleaned)
        # Strip OCR noise: image references and equation_inline markers
        cleaned = re.sub(r"\bimages?/\S+\.(?:jpg|png|jpeg|webp)\b", "", cleaned, flags=re.IGNORECASE)
        cleaned = re.sub(r"\bequation_inline\b", "", cleaned, flags=re.IGNORECASE)
        cleaned = re.sub(r"(?m)^\s*text\s+", "", cleaned)
        cleaned = self.HYPHEN_BREAK_RE.sub(r"\1\2", cleaned)
        cleaned = self.WORD_BREAK_RE.sub(r"\1\2", cleaned)
        cleaned = re.sub(r"\n{2,}", "\n\n", cleaned)
        # Repair PDF font CMap artifacts that map a hyphen to the letter e.
        # Repair only parenthesized compound-label patterns: (4e15) -> (4-15), (12ae7) -> (12a-7).
        # Limit each digit group to 1-3 digits; section and compound numbers rarely exceed 999.
        # Avoid changing valid identifiers such as 1e4.
        if settings.enable_pdf_cmap_fix:
            cleaned = re.sub(
                r'\((\d{1,3}[a-z]?)e(\d{1,3}[a-z]?)\)',
                r'(\1-\2)',
                cleaned,
            )
        return cleaned


    def _build_prompt(self, template: str, few_shot: str, section: dict[str, Any], max_section_chars: int) -> str:
        meta = section.get("meta", {}) if isinstance(section.get("meta", {}), dict) else {}
        weak_hints = {
            "page_index": int(section.get("page_index", 0) or 0),
            "section_type": str(section.get("section_type", "") or ""),
            "compound_id_hint": str(meta.get("compound_id", "") or ""),
            "compound_name_hint": str(meta.get("compound_name", "") or ""),
        }
        parts = [template.strip()]
        if few_shot:
            parts.append("Few-shot examples:\n" + few_shot)
        parts.append("Context hints (non-authoritative):\n" + json.dumps(weak_hints, ensure_ascii=False, indent=2))
        parts.append("Section text (candidate body sent to LLM):\n" + section["text"][:max(1200, max_section_chars)])
        return "\n\n".join(parts)

    def _extract_rows_from_response(self, response: dict[str, Any]) -> tuple[str, list[dict[str, Any]]]:
        if not isinstance(response, dict):
            return "invalid_rows", []

        if response.get("parse_error"):
            return "parse_error", []

        if "records" in response:
            records = response.get("records", [])
            if isinstance(records, list):
                out = [row for row in records if isinstance(row, dict)]
                return "ok", out
            return "invalid_rows", []

        columns = response.get("columns", [])
        rows = response.get("rows", [])
        out = self._records_from_columns_rows(columns=columns, rows=rows)
        if out is not None:
            return "ok", out
        return "invalid_rows", []

    @staticmethod
    def _records_from_columns_rows(columns: Any, rows: Any) -> list[dict[str, Any]] | None:
        if not isinstance(columns, list) or not isinstance(rows, list):
            return None
        col_names = [str(c).strip() for c in columns if str(c).strip()]
        if not col_names:
            return []

        out: list[dict[str, Any]] = []
        for row in rows:
            if isinstance(row, dict):
                out.append({k: row.get(k, "") for k in col_names})
                continue
            if isinstance(row, (list, tuple)):
                mapped: dict[str, Any] = {}
                for idx, key in enumerate(col_names):
                    mapped[key] = row[idx] if idx < len(row) else ""
                out.append(mapped)
        return out


    def _normalize_record(self, row: dict[str, Any], section: dict[str, Any]) -> dict[str, Any]:
        meta = section.get("meta", {}) if isinstance(section.get("meta", {}), dict) else {}
        text = section["text"]

        compound_id = str(row.get("compound_id", "")).strip() or str(meta.get("compound_id", "")).strip()
        compound_name = str(row.get("compound_name", "")).strip() or str(meta.get("compound_name", "")).strip()
        compound_name = self._clean_compound_name(compound_name)

        iupac_from_row = self._clean_iupac_name(str(row.get("iupac_name", "")).strip())
        iupac_name = iupac_from_row

        if not compound_name:
            compound_name = self._fallback_compound_name(text)
        if compound_id in {"", "N/A", "na", "NA"}:
            compound_id = "NA"
        if not iupac_name:
            iupac_name = ""

        formula = str(row.get("formula", "")).strip()
        if not formula:
            formula = self._fallback_formula(text)
        if not formula:
            formula = "NA"

        mz_name = str(row.get("mz_name", "")).strip()
        if not mz_name:
            mz_name = self._fallback_mz_name(text)

        mz_val = self._to_float(row.get("mz"))
        if mz_val is None:
            mz_val = self._fallback_mz(text)

        adduct = str(row.get("adduct", "")).strip()
        adduct = self._normalize_adduct(adduct=adduct, mz_name=mz_name)

        return {
            "compound_id": compound_id,
            "compound_name": compound_name,
            "iupac_name": iupac_name,
            "formula": formula,
            "mz_name": mz_name,
            "mz": mz_val,
            "adduct": adduct,
            "page_index": section["page_index"],
            "source_block_ids": list(section.get("source_block_ids", [])),
            "source_heading": str(section.get("heading", "")),
            "source_section_type": str(section.get("section_type", "")),
            "source_block_type": str(section.get("source_block_type", "")),
        }

    def _clean_iupac_name(self, value: str) -> str:
        text = re.sub(r"\s+", " ", (value or "").strip())
        if not text:
            return ""
        if self.IUPAC_NA_RE.match(text):
            return ""
        if self.IUPAC_NOISE_RE.search(text):
            return ""
        return text

    def _clean_compound_name(self, value: str) -> str:
        text = re.sub(r"\s+", " ", (value or "").strip())
        if not text:
            return ""
        if self.IUPAC_NA_RE.match(text):
            return ""
        if re.search(r"\bimages?/|equation_inline|<table|<tr|<td", text, re.IGNORECASE):
            return ""
        return text

    def _fallback_mz(self, text: str) -> float | None:
        m = self.MZ_RE.search(text)
        if not m:
            m = self.MZ_CALCD_RE.search(text)
            if not m:
                return None
        return self._to_float(m.group(1))

    def _fallback_mz_name(self, text: str) -> str:
        m = self.MZ_NAME_RE.search(text)
        if not m:
            return ""
        raw = m.group(1).replace("\u207a", "+").replace("\u207b", "-")
        raw = re.sub(r"\s+", "", raw)
        return raw

    def _fallback_formula(self, text: str) -> str:
        m = self.FORMULA_RE.search(text)
        if not m:
            return ""
        return self._sanitize_formula(m.group(1))

    def _fallback_compound_name(self, text: str) -> str:
        return ""

    def _sanitize_formula(self, raw: str) -> str:
        # Converts patterns like "C $ _{22} $H $ _{19} $ClN $ _{4} $O" -> "C22H19ClN4O".
        cleaned = raw.replace("$", "")
        cleaned = cleaned.replace("{", "").replace("}", "")
        cleaned = cleaned.replace("_", "").replace("^", "")
        cleaned = cleaned.replace("\\", "")
        cleaned = re.sub(r"\s+", "", cleaned)
        cleaned = re.sub(r"[^A-Za-z0-9]", "", cleaned)
        if not cleaned or not re.search(r"[A-Z][a-z]?\d*", cleaned):
            return ""
        return cleaned

    def _normalize_adduct(self, adduct: str, mz_name: str) -> str:
        raw = (adduct or "").strip()
        if raw:
            normalized_raw = raw.replace("\u207a", "+").replace("\u207b", "-").upper().replace(" ", "")
            if normalized_raw in {"[M+H]+", "[M+NA]+", "[M+K]+", "[M+NH4]+", "[M+LI]+", "[M+ACN+H]+", "[M+MEOH+H]+", "[M+2H]2+", "[2M+H]+", "[M-H]-", "[M+HCOO]-", "[M+CH3COO]-", "[M+CL]-", "[M]+", "[M]-"}:
                return self._normalize_adduct(adduct="", mz_name=normalized_raw)
            if normalized_raw in {"H", "+H"}:
                return "H"
            if normalized_raw in {"NA", "+NA"}:
                return "Na"
            if normalized_raw in {"K", "+K"}:
                return "K"
            if normalized_raw in {"NH4", "+NH4"}:
                return "NH4"
            if normalized_raw in {"LI", "+LI"}:
                return "Li"
            if normalized_raw in {"ACN+H", "+ACN+H"}:
                return "ACN+H"
            if normalized_raw in {"MEOH+H", "+MEOH+H"}:
                return "MeOH+H"
            if normalized_raw in {"2H", "+2H"}:
                return "2H"
            if normalized_raw in {"2M+H", "+2M+H"}:
                return "2M+H"
            if normalized_raw in {"-H", "H-"}:
                return "-H"
            if normalized_raw in {"HCOO", "+HCOO"}:
                return "HCOO"
            if normalized_raw in {"CH3COO", "+CH3COO"}:
                return "CH3COO"
            if normalized_raw in {"CL", "+CL"}:
                return "Cl"
            if normalized_raw in {"M", "0", "NONE", "NEUTRAL"}:
                return "M"
            return raw

        source = (mz_name or "").replace("\u207a", "+").replace("\u207b", "-")
        source = re.sub(r"\s+", "", source)
        if not source:
            return ""

        if source in {"[M]+", "[M]++"}:
            return "M"
        if source in {"[M]-", "[M]--"}:
            return "M"
        if source.startswith("[M-H]"):
            return "-H"
        if source.startswith("[M+H]"):
            return "H"
        if source.startswith("[M+NA]"):
            return "Na"
        if source.startswith("[M+K]"):
            return "K"
        if source.startswith("[M+NH4]"):
            return "NH4"
        if source.startswith("[M+LI]"):
            return "Li"
        if source.startswith("[M+ACN+H]"):
            return "ACN+H"
        if source.startswith("[M+MEOH+H]"):
            return "MeOH+H"
        if source.startswith("[M+2H]"):
            return "2H"
        if source.startswith("[2M+H]"):
            return "2M+H"
        if source.startswith("[M+HCOO]"):
            return "HCOO"
        if source.startswith("[M+CH3COO]"):
            return "CH3COO"
        if source.startswith("[M+CL]"):
            return "Cl"

        match = self.ADDUCT_RE.search(source)
        if not match:
            return ""

        sign = match.group(1)
        frag = match.group(2)
        if sign == "-":
            return f"-{frag}"
        return frag

    @staticmethod
    def _to_float(v: Any) -> float | None:
        if v is None:
            return None
        try:
            return float(str(v).strip())
        except Exception:
            return None

    @staticmethod
    def _dedupe(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
        seen: set[tuple[str, str, str]] = set()
        out: list[dict[str, Any]] = []
        for row in rows:
            key = (
                str(row.get("compound_id", "")).strip(),
                str(row.get("iupac_name", "")).strip().lower(),
                str(row.get("mz", "")),
            )
            if key in seen:
                continue
            seen.add(key)
            out.append(row)
        return out
