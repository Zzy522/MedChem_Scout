from __future__ import annotations

import csv
import html as html_lib
import io
import re
from pathlib import Path
from typing import Any

from medchem_scout.clients.llm_client import QwenLLMClient
from medchem_scout.config.settings import Settings
from medchem_scout.core.prompt_loader import PromptLoader
from medchem_scout.core.schemas import ActivityRecord, DocumentBlock


class ActivityExtractorAgent:
    KEYWORDS = re.compile(r"IC\s*50|EC\s*50|DC\s*50|Ki|Kd|Dmax|GI\s*50|inhibit|selectivity", re.IGNORECASE)
    DEGRADER_KEYWORDS = re.compile(
        r"DC\s*50|Dmax|degrad(?:ation|er)|hook\s*effect|ternary\s*complex|E3\s*ligase|resynthesis|T1/2",
        re.IGNORECASE,
    )
    INHIBITOR_KEYWORDS = re.compile(
        r"IC\s*50|Ki|Kd|inhibit(?:ion|or)?|selectivity|enzyme\s+potency|cell\s+potency|antagonist",
        re.IGNORECASE,
    )
    AGONIST_KEYWORDS = re.compile(
        r"EC\s*50|Emax|agonist|activat(?:ion|or)|activation\s+fold|signal\s+pathway|cAMP",
        re.IGNORECASE,
    )
    DUALTARGET_KEYWORDS = re.compile(
        r"dual\s*[-]?\s*target|multi\s*[-]?\s*target|bispecific|dualtarget|"
        r"双靶点|IC\s*50|Ki|Kd|inhibit(?:ion|or)?|selectivity",
        re.IGNORECASE,
    )
    VALUE_HINT_RE = re.compile(r"\b[<>]?\s*\d+(?:\.\d+)?\s*(?:nM|uM|μM|pM|%|h)\b", re.IGNORECASE)
    TABLE_OR_FIG_RE = re.compile(r"\b(table|fig\.?|figure)\b", re.IGNORECASE)
    TABLE_ROW_RE = re.compile(r"<tr\b[^>]*>.*?</tr>", re.IGNORECASE | re.DOTALL)
    TABLE_CELL_RE = re.compile(r"<t[dh]\b[^>]*>(.*?)</t[dh]>", re.IGNORECASE | re.DOTALL)
    DECIMAL_RE = re.compile(r"[-+]?\d+(?:\.\d+)?")
    UNCERTAINTY_RE = re.compile(r"(?:±|\+/-)")
    NOISE_HEADING_RE = re.compile(
        r"^(?:\d+(?:\.\d+)*[\s.)\-]*)?"
        r"(references|data availability|author contributions?|author information|competing interests?|"
        r"acknowledg(?:e)?ments?|associated content|supporting information|supplementary information)\b.*$",
        re.IGNORECASE,
    )

    PROMPT_KEY_BY_TYPE = {
        "degrader": "ACTIVITY_EXTRACT_PROMPT_DEGRADER",
        "unknown": "ACTIVITY_EXTRACT_PROMPT_DEGRADER",
    }
    FEW_SHOT_KEY_BY_TYPE = {
        "degrader": "ACTIVITY_FEW_SHOT_DEGRADER",
        "unknown": "ACTIVITY_FEW_SHOT_DEGRADER",
    }
    TYPE_TERMS = {
        # Keep these aligned with ACTIVITY_EXTRACT_PROMPT_* column fields in extraction_prompts.yaml.
        "degrader": ["recruiting_protein", "primary_target", "cell_type", "dc50", "dmax", "ternary_kd", "other_targets", "pk"],
        "inhibitor": ["primary_target", "ic50_biochemical", "ki", "kd", "ic50_cellular", "emax_inhibition", "pk"],
        "dualtarget": [
            "primary_target",
            "ic50_biochemical",
            "ki",
            "kd",
            "ic50_cellular",
            "emax_inhibition",
            "pk",
            "secondary_target",
            "secondary_ic50_biochemical",
            "secondary_ki",
            "secondary_kd",
        ],
        "agonist": ["primary_target", "ec50", "emax_activation", "kd", "other_targets", "pk"],
        "unknown": ["target", "metric_name", "value", "unit", "context", "page_index"],
    }
    # PK/ADME fields describe compound-level pharmacokinetics rather than a specific target.
    # Clear target for these fields during post-processing to avoid target-specific binding.
    PK_FIELDS = frozenset({
        "pk", "pk_iv", "pk_po", "pk_sc", "pk_ip", "pk_ig",
        "adme", "pharmacokinetics", "pharmacokinetic",
    })
    # Skip metadata columns when expanding fields into ActivityRecord objects.
    # other_targets is intentionally excluded: it may contain structured secondary-target activity
    # such as BRD4: DC50=0.245 uM, Emax=26%; BRD7: DC50>10 uM, Emax=71%,
    # which must be emitted as a separate ActivityRecord, retaining the full text without splitting or numeric extraction.
    NON_METRIC_FIELDS = frozenset({
        "compound_id", "compound_name", "page_index",
        "context", "target", "primary_target", "secondary_target",
        "recruiting_protein", "cell_type",
    })

    def __init__(self, llm_client: QwenLLMClient | None, prompt_loader: PromptLoader, settings: Settings):
        self.llm_client = llm_client
        self.prompt_loader = prompt_loader
        self.settings = settings

    def run(
        self,
        blocks: list[DocumentBlock],
        article_type: str = "unknown",
        journal_family: str = "generic",
        route_decision: dict[str, Any] | None = None,
        run_dir: Path | str | None = None,
    ) -> dict[str, Any]:
        normalized_type = self._normalize_article_type(article_type)
        if normalized_type not in self.PROMPT_KEY_BY_TYPE:
            raise ValueError('此仓库仅保留降解剂提取提示词，不再支持该活性类型: ' + normalized_type)
        route_scope = route_decision or {}

        if bool(self.settings.activity_full_document_once):
            full_doc_result = self._run_full_document_once(
                blocks=blocks,
                article_type=normalized_type,
                journal_family=journal_family,
                route_scope=route_scope,
                run_dir=run_dir,
            )
            if full_doc_result is not None:
                return full_doc_result

        candidates = self._collect_ranked_candidates(
            blocks=blocks,
            article_type=normalized_type,
            route_decision=route_scope,
        )
        warnings: list[str] = []
        activities: list[ActivityRecord] = []
        block_diagnostics: list[dict[str, Any]] = []

        if not candidates:
            return {
                "activities": [],
                "warnings": ["No candidate activity blocks found"],
                "diagnostics": {
                    "mode": str(self.settings.activity_candidate_mode or "score_positive"),
                    "candidate_count": 0,
                    "selected_count": 0,
                    "min_score": int(self.settings.activity_candidate_min_score or 1),
                    "max_blocks": int(self.settings.activity_candidate_max_blocks or 20),
                    "llm_calls": 0,
                    "blocks": [],
                },
            }

        template = self._resolve_prompt_template(normalized_type)
        few_shot = self.prompt_loader.get(self.FEW_SHOT_KEY_BY_TYPE.get(normalized_type, ""), default="").strip()
        headers = self._headers_for_type(normalized_type)
        terms = self.TYPE_TERMS.get(normalized_type, self.TYPE_TERMS["unknown"])
        mode, min_score, max_blocks, selected_candidates = self._select_candidates(candidates)
        selected_ids = {block.block_id for _, block in selected_candidates}
        text_max_chars = max(int(self.settings.activity_block_text_max_chars or 15000), 500)
        table_chunk_rows = max(int(self.settings.activity_table_chunk_rows or 30), 1)
        regex_fallback_warned = False
        llm_call_count = 0

        for score, block in candidates:
            if block.block_id in selected_ids:
                continue
            reason = "filtered_by_mode_or_limit"
            if mode == "score_positive":
                reason = "below_min_score" if score < min_score else "filtered_by_mode"
            elif mode == "top_k":
                reason = "over_max_blocks"
            block_diagnostics.append(
                {
                    "block_id": block.block_id,
                    "page_index": block.page_index,
                    "block_type": block.block_type,
                    "score": score,
                    "sent_to_llm": False,
                    "llm_calls": 0,
                    "rows_count": 0,
                    "parse_error": "",
                    "reason": reason,
                }
            )

        for score, block in selected_candidates:
            block_diag: dict[str, Any] = {
                "block_id": block.block_id,
                "page_index": block.page_index,
                "block_type": block.block_type,
                "score": score,
                "sent_to_llm": False,
                "llm_calls": 0,
                "rows_count": 0,
                "parse_error": "",
                "reason": "selected",
            }
            if self.settings.dashscope_api_key and self.llm_client is not None:
                parsed_rows, call_count, parse_errors, table_stats = self._extract_with_llm(
                    block=block,
                    template=template,
                    few_shot=few_shot,
                    headers=headers,
                    normalized_type=normalized_type,
                    journal_family=journal_family,
                    terms=terms,
                    route_scope=route_scope,
                    max_chars=text_max_chars,
                    table_chunk_rows=table_chunk_rows,
                    run_dir=run_dir,
                )
                activities.extend(parsed_rows)
                llm_call_count += call_count
                block_diag["sent_to_llm"] = True
                block_diag["llm_calls"] = call_count
                block_diag["rows_count"] = len(parsed_rows)
                if table_stats:
                    block_diag["table"] = table_stats
                if parse_errors:
                    block_diag["parse_error"] = "; ".join(parse_errors)
                    warnings.append(
                        f"LLM JSON parse failed at block {block.block_id} page {block.page_index}: {len(parse_errors)} chunk(s)"
                    )
            else:
                parsed_rows = self._regex_extract(block)
                activities.extend(parsed_rows)
                block_diag["rows_count"] = len(parsed_rows)
                block_diag["reason"] = "regex_fallback"
                if not regex_fallback_warned:
                    warnings.append("DASHSCOPE_API_KEY missing, fallback to regex extraction")
                    regex_fallback_warned = True
            block_diagnostics.append(block_diag)

        return {
            "activities": self._dedupe_records(activities),
            "warnings": warnings,
            "diagnostics": {
                "mode": mode,
                "candidate_count": len(candidates),
                "selected_count": len(selected_candidates),
                "min_score": min_score,
                "max_blocks": max_blocks,
                "llm_calls": llm_call_count,
                "blocks": block_diagnostics,
            },
        }

    def _run_full_document_once(
        self,
        blocks: list[DocumentBlock],
        article_type: str,
        journal_family: str,
        route_scope: dict[str, Any],
        run_dir: Path | str | None,
    ) -> dict[str, Any] | None:
        if self.llm_client is None or not self.settings.dashscope_api_key:
            return None

        assembled_text, assemble_diag = self._build_full_document_text(blocks)
        if not assembled_text:
            return None

        # Table enhancement injects structured summaries of all tables into a separate prompt field
        # and requires the LLM to check each table, preventing prose from obscuring table data.
        tables_digest = ""
        if bool(self.settings.activity_table_boost):
            tables_digest = self._build_tables_digest(blocks)
            if tables_digest:
                assemble_diag["tables_digest_chars"] = len(tables_digest)
                assemble_diag["tables_digest_enabled"] = True

        template = self._resolve_prompt_template(article_type)
        few_shot = self.prompt_loader.get(self.FEW_SHOT_KEY_BY_TYPE.get(article_type, ""), default="").strip()
        headers = self._headers_for_type(article_type)
        terms = self.TYPE_TERMS.get(article_type, self.TYPE_TERMS["unknown"])
        warnings: list[str] = []

        model_name = str(self.settings.llm_model_long_context or self.settings.llm_model_strong).strip()
        image_hints = self._collect_image_hints(assembled_text=assembled_text, run_dir=run_dir)
        if bool(self.settings.activity_enable_multimodal) and image_hints:
            # Current llm client is text-only; keep a warning and pass image hints in prompt text.
            warnings.append("activity_multimodal_enabled_but_text_only_fallback")

        prompt = self._build_prompt(
            template=template,
            few_shot=few_shot,
            fields={
                "headers": ", ".join(headers),
                "page_index": "FULL_DOCUMENT",
                "block_text": assembled_text,
                "tables_digest": tables_digest,
                "article_type": article_type,
                "journal_family": journal_family,
                "activity_terms": ", ".join(terms),
                "route_scope": str(route_scope),
                "image_hints": "\n".join(image_hints),
            },
        )

        response = self.llm_client.ask_json(
            prompt=prompt,
            model=model_name,
            temperature=self.settings.llm_temperature_activity,
        )

        pseudo_block = DocumentBlock(page_index=0, block_type="full_document", text="")
        parsed_rows = self._parse_llm_response(response, pseudo_block)
        if response.get("parse_error"):
            warnings.append(f"LLM JSON parse failed in full-document mode: {response.get('parse_error')}")

        if not parsed_rows:
            warnings.append("No activity extracted in full-document mode")

        return {
            "activities": self._dedupe_records(parsed_rows),
            "warnings": warnings,
            "diagnostics": {
                "mode": "full_document_once",
                "candidate_count": assemble_diag["input_blocks"],
                "selected_count": 1,
                "min_score": 0,
                "max_blocks": 1,
                "llm_calls": 1,
                "model": model_name,
                "assembly": assemble_diag,
                "blocks": [
                    {
                        "block_id": "FULL_DOCUMENT",
                        "page_index": 0,
                        "block_type": "full_document",
                        "score": 1,
                        "sent_to_llm": True,
                        "llm_calls": 1,
                        "rows_count": len(parsed_rows),
                        "parse_error": response.get("parse_error", ""),
                        "reason": "full_document_once",
                    }
                ],
            },
        }

    def _build_full_document_text(self, blocks: list[DocumentBlock]) -> tuple[str, dict[str, Any]]:
        max_total_chars = max(int(self.settings.activity_full_document_max_chars or 0), 20000)
        max_block_chars = max(int(self.settings.activity_full_document_block_max_chars or 0), 1000)

        included = 0
        excluded_noise = 0
        excluded_block_type = 0
        block_truncated = 0
        total_truncated = False
        parts: list[str] = []

        for idx, block in sorted(enumerate(blocks), key=lambda item: (item[1].page_index, item[0])):
            block_type = str(block.block_type or "").strip().lower()
            if block_type in {"page_header", "page_footer", "page_number", "page_aside_text"}:
                excluded_block_type += 1
                continue

            text = (block.text or "").strip()
            if not text:
                continue
            # Strip OCR noise: image references and equation_inline markers (no chemical info)
            text = re.sub(r"\bimages?/\S+\.(?:jpg|png|jpeg|webp)\b", "", text, flags=re.IGNORECASE)
            text = re.sub(r"\bequation_inline\b", "", text, flags=re.IGNORECASE)            
            if self._is_noise_heading(text):
                excluded_noise += 1
                continue

            if len(text) > max_block_chars:
                text = text[:max_block_chars]
                block_truncated += 1

            # Convert HTML tables to CSV for easier LLM parsing
            display_block_type = block_type
            table_start = text.lower().find("<table")
            table_end = text.lower().rfind("</table>")
            if block_type == "table" and table_start >= 0 and table_end > table_start:
                prefix = text[:table_start].strip()
                html_part = text[table_start:table_end + len("</table>")]
                html_rows = self._html_table_to_rows(html_part)
                if len(html_rows) > 1:
                    csv_text = self._rows_to_csv(html_rows)
                    # Detect and convert transposed tables (compounds as columns → rows)
                    csv_text = self._normalize_transposed_csv(csv_text)
                    # Keep prefix (caption/description) + add CSV table marker
                    if prefix:
                        text = f"{prefix}\n[TABLE_START]\n{csv_text}\n[TABLE_END]"
                    else:
                        text = f"[TABLE_START]\n{csv_text}\n[TABLE_END]"
                    display_block_type = "table_csv"

            piece = f"[PAGE {block.page_index}][{display_block_type}]\n{text}"
            current_len = sum(len(x) for x in parts)
            if current_len + len(piece) + 2 > max_total_chars:
                total_truncated = True
                break

            parts.append(piece)
            included += 1

        assembled = "\n\n".join(parts)
        diagnostics = {
            "input_blocks": len(blocks),
            "included_blocks": included,
            "excluded_noise_blocks": excluded_noise,
            "excluded_block_type_blocks": excluded_block_type,
            "per_block_truncated": block_truncated,
            "total_truncated": total_truncated,
            "assembled_chars": len(assembled),
            "max_total_chars": max_total_chars,
            "max_block_chars": max_block_chars,
        }
        return assembled, diagnostics

    def _build_tables_digest(
        self,
        blocks: list[DocumentBlock],
        max_chars: int = 30000,
    ) -> str:
        """Extract structured content from all table blocks for prompt enhancement.
Match _build_full_document_text: convert HTML to CSV with transposition detection, wrap in [TABLE_START]/[TABLE_END], and avoid raw HTML/image noise."""
        digest_parts: list[str] = []
        table_idx = 0
        total_chars = 0

        for b in blocks:
            block_type = (b.block_type or "").strip().lower()
            if block_type != "table":
                continue
            text = (b.text or "").strip()
            if not text:
                continue

            table_idx += 1

            # Remove OCR noise: image paths and equation_inline markers, as in main-text processing.
            clean = re.sub(r"\bimages?/\S+\.(?:jpg|png|jpeg|webp)\b", "", text, flags=re.IGNORECASE)
            clean = re.sub(r"\bequation_inline\b", "", clean, flags=re.IGNORECASE)

            # Extract headings and descriptions by removing HTML tables, complex/simple_table markers and text markers.
            title = clean
            title = re.sub(r"<table>.*?</table>", "", title, flags=re.DOTALL)
            title = re.sub(r"\s*complex_table\s*\d+\s*$", "", title)
            title = re.sub(r"\s*simple_table\s*\d+\s*$", "", title)
            title = re.sub(r"(?i)\btext\b", " ", title)
            title = re.sub(r"\s+", " ", title).strip()

            # Always convert HTML to CSV, consistent with _build_full_document_text.
            table_content = ""
            table_start = clean.lower().find("<table")
            table_end = clean.lower().rfind("</table>")
            if table_start >= 0 and table_end > table_start:
                html_part = clean[table_start:table_end + len("</table>")]
                rows = self._html_table_to_rows(html_part)
                if len(rows) > 1:
                    csv_text = self._rows_to_csv(rows)
                    # Detect and transpose tables whose compounds are columns rather than rows.
                    csv_text = self._normalize_transposed_csv(csv_text)
                    table_content = f"[TABLE_START]\n{csv_text}\n[TABLE_END]"

            if not table_content and not title:
                continue

            part = (
                f"--- Table #{table_idx} (page {b.page_index}) ---\n"
                f"Caption: {title or '(none)'}\n"
                f"{table_content or '(no table structure extracted)'}"
            )

            if total_chars + len(part) > max_chars:
                remaining = max_chars - total_chars
                if remaining > 200:
                    digest_parts.append(part[:remaining] + "\n...[TRUNCATED]")
                break

            digest_parts.append(part)
            total_chars += len(part)

        if not digest_parts:
            return ""

        header = (
            "[TABLES_DIGEST] Total tables on activity pages: "
            f"{table_idx}. Re-listed below for completeness check — "
            "verify NOTHING is missed.\n"
            "Note: The following tables are reproductions of the original tables "
            "(table boost section), not new tables. "
            "Please cross-check the data in the tables; do not ignore any "
            "activity data that needs to be extracted."
        )
        return header + "\n\n" + "\n\n".join(digest_parts)

    def _collect_image_hints(self, assembled_text: str, run_dir: Path | str | None) -> list[str]:
        if not assembled_text:
            return []
        rels = re.findall(r"(?:src=\"|src=')([^\"']+\.(?:png|jpg|jpeg|webp))(?:\"|')", assembled_text, flags=re.IGNORECASE)
        rels = [str(x).strip() for x in rels if str(x).strip()]
        if not rels:
            return []
        rels = list(dict.fromkeys(rels))[:20]

        if run_dir is None:
            return rels

        base = Path(run_dir)
        hints: list[str] = []
        for rel in rels:
            candidate = base / rel
            if candidate.exists():
                hints.append(str(candidate))
            elif rel.startswith("imgs/") and (base / "paddle_assets" / rel).exists():
                hints.append(str(base / "paddle_assets" / rel))
            else:
                hints.append(rel)
        return hints

    def _select_candidates(
        self,
        candidates: list[tuple[int, DocumentBlock]],
    ) -> tuple[str, int, int, list[tuple[int, DocumentBlock]]]:
        mode_raw = str(self.settings.activity_candidate_mode or "score_positive").strip().lower()
        mode = mode_raw if mode_raw in {"top_k", "score_positive"} else "score_positive"
        min_score = max(int(self.settings.activity_candidate_min_score or 1), 0)
        fallback_top_k = max(int(self.settings.activity_candidate_top_k or 1), 1)
        max_blocks = max(int(self.settings.activity_candidate_max_blocks or fallback_top_k), 1)

        if mode == "top_k":
            return mode, min_score, max_blocks, candidates[:max_blocks]

        # In score_positive mode, send every candidate that passes the score gate.
        selected = [item for item in candidates if item[0] >= min_score]
        return mode, min_score, max_blocks, selected

    def _extract_with_llm(
        self,
        block: DocumentBlock,
        template: str,
        few_shot: str,
        headers: list[str],
        normalized_type: str,
        journal_family: str,
        terms: list[str],
        route_scope: dict[str, Any],
        max_chars: int,
        table_chunk_rows: int,
        run_dir: Path | str | None,
    ) -> tuple[list[ActivityRecord], int, list[str], dict[str, Any] | None]:
        chunks, table_meta = self._prepare_table_chunks(
            block=block,
            max_chars=max_chars,
            table_chunk_rows=table_chunk_rows,
        )
        out: list[ActivityRecord] = []
        parse_errors: list[str] = []
        llm_calls = 0
        table_stats: dict[str, Any] | None = None

        if table_meta is not None:
            table_stats = {
                "mode": table_meta.get("mode", ""),
                "expected_rows": int(table_meta.get("expected_rows", 0) or 0),
                "extracted_rows": 0,
                "retry_rows": 0,
                "validation": "skipped",
                "csv_path": table_meta.get("csv_path", ""),
            }

        for idx, chunk in enumerate(chunks, start=1):
            chunk_text = chunk.get("text", "")
            if not chunk_text:
                continue
            llm_calls += 1
            prompt = self._build_prompt(
                template=template,
                few_shot=few_shot,
                fields={
                    "headers": ", ".join(headers),
                    "page_index": block.page_index,
                    "block_text": chunk_text,
                    "tables_digest": "",
                    "article_type": normalized_type,
                    "journal_family": journal_family,
                    "activity_terms": ", ".join(terms),
                    "route_scope": str(route_scope),
                },
            )
            response = self.llm_client.ask_json(
                prompt=prompt,
                temperature=self.settings.llm_temperature_activity,
            )
            parsed = self._parse_llm_response(response, block)
            out.extend(parsed)
            if response.get("parse_error"):
                parse_errors.append(f"chunk_{idx}:{response.get('parse_error')}")

        if table_stats is not None:
            table_stats["extracted_rows"] = len(out)
            expected = int(table_stats.get("expected_rows", 0) or 0)
            if expected > 0 and self.settings.activity_table_row_validate:
                if len(out) >= expected:
                    table_stats["validation"] = "ok"
                else:
                    table_stats["validation"] = "mismatch"
                    retry_limit = int(self.settings.activity_table_row_retry_max or 0)
                    if (
                        table_meta is not None
                        and table_meta.get("mode") == "csv"
                        and retry_limit > 0
                        and expected <= retry_limit
                    ):
                        retry_rows = self._retry_table_rows(
                            block=block,
                            template=template,
                            few_shot=few_shot,
                            headers=headers,
                            normalized_type=normalized_type,
                            journal_family=journal_family,
                            terms=terms,
                            route_scope=route_scope,
                            table_meta=table_meta,
                        )
                        table_stats["retry_rows"] = len(retry_rows)
                        if retry_rows:
                            out.extend(retry_rows)
                            out = self._dedupe_records(out)
                            table_stats["extracted_rows"] = len(out)
                    else:
                        table_stats["validation"] = "mismatch_skip"

        return self._dedupe_records(out), llm_calls, parse_errors, table_stats

    def _prepare_table_chunks(
        self,
        block: DocumentBlock,
        max_chars: int,
        table_chunk_rows: int,
    ) -> tuple[list[dict[str, Any]], dict[str, Any] | None]:
        text = (block.text or "").strip()
        if not text:
            return [], None

        limit = max(max_chars, 500)
        block_type = (block.block_type or "").strip().lower()
        if block_type != "table":
            return [{"text": text[:limit], "row_count": 0, "row_indices": []}], None

        prefix = text.split("<table", 1)[0].strip()
        if len(prefix) > 1000:
            prefix = prefix[:1000]

        if self.settings.activity_table_preprocess_csv:
            rows = self._html_table_to_rows(text)
            if len(rows) > 1:
                header = rows[0]
                body = rows[1:]
                chunks: list[dict[str, Any]] = []
                step = max(int(table_chunk_rows or 1), 1)
                for start in range(0, len(body), step):
                    part_rows = body[start : start + step]
                    csv_text = self._rows_to_csv([header] + part_rows)
                    chunk_text = f"{prefix}\n{csv_text}" if prefix else csv_text
                    chunks.append(
                        {
                            "text": chunk_text[:limit],
                            "row_count": len(part_rows),
                            "row_indices": list(range(start + 1, start + 1 + len(part_rows))),
                        }
                    )

                table_meta = {
                    "mode": "csv",
                    "expected_rows": len(body),
                    "header": header,
                    "body_rows": body,
                    "csv_full": self._rows_to_csv(rows),
                }
                return chunks if chunks else [{"text": text[:limit], "row_count": 0, "row_indices": []}], table_meta

        chunks = self._split_html_table_chunks(text=text, prefix=prefix, limit=limit, table_chunk_rows=table_chunk_rows)
        table_meta = {
            "mode": "html",
            "expected_rows": max(len(self.TABLE_ROW_RE.findall(text)) - 1, 0),
            "header": [],
            "body_rows": [],
        }
        return chunks, table_meta

    def _split_html_table_chunks(
        self,
        text: str,
        prefix: str,
        limit: int,
        table_chunk_rows: int,
    ) -> list[dict[str, Any]]:
        rows = self.TABLE_ROW_RE.findall(text)
        if len(rows) <= 1:
            chunks = [text[idx : idx + limit] for idx in range(0, len(text), limit)]
            return [{"text": chunk, "row_count": 0, "row_indices": []} for chunk in chunks] if chunks else [{"text": text[:limit], "row_count": 0, "row_indices": []}]

        step = max(int(table_chunk_rows or 1), 1)
        header = rows[:1]
        body = rows[1:]

        chunks: list[dict[str, Any]] = []
        for start in range(0, len(body), step):
            part_rows = body[start : start + step]
            table_text = "<table>" + "".join(header + part_rows) + "</table>"
            chunk = f"{prefix}\n{table_text}" if prefix else table_text
            chunks.append(
                {
                    "text": chunk[:limit],
                    "row_count": len(part_rows),
                    "row_indices": list(range(start + 1, start + 1 + len(part_rows))),
                }
            )

        return chunks if chunks else [{"text": text[:limit], "row_count": 0, "row_indices": []}]

    def _html_table_to_rows(self, text: str) -> list[list[str]]:
        rows = self.TABLE_ROW_RE.findall(text)
        parsed: list[list[str]] = []
        for row in rows:
            cells = self.TABLE_CELL_RE.findall(row)
            cleaned = [self._strip_html(cell) for cell in cells]
            if any(cleaned):
                parsed.append(cleaned)
        return parsed

    @staticmethod
    def _strip_html(value: str) -> str:
        text = re.sub(r"<[^>]+>", " ", str(value or ""))
        text = html_lib.unescape(text)
        text = re.sub(r"\s+", " ", text).strip()
        return text

    @staticmethod
    def _rows_to_csv(rows: list[list[str]]) -> str:
        buf = io.StringIO()
        writer = csv.writer(buf)
        for row in rows:
            writer.writerow(["" if cell is None else str(cell) for cell in row])
        return buf.getvalue().strip()

    @staticmethod
    def _normalize_transposed_csv(csv_text: str) -> str:
        """Detect tables where compounds appear as column headers (transposed)
        and convert them to compound-per-row format for LLM readability."""
        lines = csv_text.replace("\r", "").strip().split("\n")
        if len(lines) < 2:
            return csv_text

        # Use csv.reader for proper quote handling
        reader = csv.reader(io.StringIO(csv_text))
        all_rows = list(reader)
        if len(all_rows) < 2:
            return csv_text

        # Collect sections delimited by "Compound" header rows
        sections: list[list[list[str]]] = []
        current: list[list[str]] = []
        header_found = False

        for row in all_rows:
            first_cell = (row[0].strip().lower() if row else "")
            if first_cell == "compound":
                if current and header_found:
                    sections.append(current)
                elif current and not header_found:
                    # Non-transposed table, bail out
                    return csv_text
                current = [row]
                header_found = True
            elif header_found:
                current.append(row)

        if current and header_found:
            sections.append(current)

        if not sections:
            return csv_text

        # Check if it's actually transposed: header columns should contain compound IDs
        any_compound = False
        for section in sections:
            header = section[0]
            for col_idx in range(1, len(header)):
                cell = header[col_idx].strip()
                if cell and re.match(r'^[A-Za-z]?\d+[a-z]?$', cell, re.IGNORECASE):
                    any_compound = True
                    break
            if any_compound:
                break

        if not any_compound:
            return csv_text

        # Convert: each compound column becomes a row with its metric values
        out_lines: list[str] = []
        for section in sections:
            header = section[0]
            compounds = [c.strip() for c in header[1:] if c.strip()]  # column 1..N = compound IDs
            metric_rows = section[1:]  # remaining rows = metric values

            for col_idx, compound_id in enumerate(compounds):
                values: list[str] = [compound_id]
                for metric_row in metric_rows:
                    metric_name = (metric_row[0].strip() if metric_row else "")
                    # header has an extra "Compound" at col 0, so col_idx+1 maps to metric_row
                    val_idx = col_idx + 1
                    val = metric_row[val_idx].strip() if val_idx < len(metric_row) else ""
                    if val:
                        values.append(f"{metric_name}={val}")
                out_lines.append(", ".join(values))

        return "\n".join(out_lines) if out_lines else csv_text

    def _retry_table_rows(
        self,
        *,
        block: DocumentBlock,
        template: str,
        few_shot: str,
        headers: list[str],
        normalized_type: str,
        journal_family: str,
        terms: list[str],
        route_scope: dict[str, Any],
        table_meta: dict[str, Any],
    ) -> list[ActivityRecord]:
        header = table_meta.get("header", [])
        body = table_meta.get("body_rows", [])
        if not header or not body:
            return []

        retry_rows: list[ActivityRecord] = []
        for row in body:
            csv_text = self._rows_to_csv([header, row])
            prompt = self._build_prompt(
                template=template,
                few_shot=few_shot,
                fields={
                    "headers": ", ".join(headers),
                    "page_index": block.page_index,
                    "block_text": csv_text,
                    "tables_digest": "",
                    "article_type": normalized_type,
                    "journal_family": journal_family,
                    "activity_terms": ", ".join(terms),
                    "route_scope": str(route_scope),
                },
            )
            response = self.llm_client.ask_json(
                prompt=prompt,
                temperature=self.settings.llm_temperature_activity,
            )
            parsed = self._parse_llm_response(response, block)
            retry_rows.extend(parsed)

        return self._dedupe_records(retry_rows)

    def _resolve_prompt_template(self, article_type: str) -> str:
        if article_type not in self.PROMPT_KEY_BY_TYPE:
            raise ValueError('此仓库仅保留降解剂提取提示词，不再支持该活性类型: ' + article_type)
        key = self.PROMPT_KEY_BY_TYPE[article_type]
        template = self.prompt_loader.get(key, default="").strip()
        if template:
            return template

        raise ValueError('缺少降解剂提取提示词: ' + key)

    def _build_prompt(self, template: str, few_shot: str, fields: dict[str, Any]) -> str:
        if getattr(self.settings, "skip_activity_context", False):
            # Remove "context" from the columns array in the JSON schema to save tokens
            template = re.sub(r'"context"\s*,?\s*', "", template)
        content = self._render_template(template, fields)
        if few_shot:
            return "\n\n".join([content, "Few-shot examples:\n" + few_shot])
        return content

    def _collect_ranked_candidates(
        self,
        blocks: list[DocumentBlock],
        article_type: str,
        route_decision: dict[str, Any],
    ) -> list[tuple[int, DocumentBlock]]:
        ranked: list[tuple[int, DocumentBlock]] = []
        for block in blocks:
            score = self._candidate_score(
                block=block,
                article_type=article_type,
                route_decision=route_decision,
            )
            if score <= 0:
                continue
            ranked.append((score, block))

        ranked.sort(key=lambda item: (item[0], -item[1].page_index), reverse=True)
        return ranked

    def _candidate_score(self, block: DocumentBlock, article_type: str, route_decision: dict[str, Any]) -> int:
        block_type = (block.block_type or "").strip().lower()
        if block_type in {"page_header", "page_footer", "page_number"}:
            return 0

        text = (block.text or "").strip()
        if not text:
            return 0
        if self._is_noise_heading(text):
            return 0

        pattern = self._pattern_for_type(article_type)
        type_hits = len(pattern.findall(text))
        generic_hits = len(self.KEYWORDS.findall(text))
        if type_hits + generic_hits <= 0:
            return 0

        score = type_hits * 3 + generic_hits
        if self.VALUE_HINT_RE.search(text):
            score += 2

        if block_type == "table":
            score += 3
        elif block_type in {"markdown", "paragraph", "text"} and self.TABLE_OR_FIG_RE.search(text):
            score += 1

        # if 120 <= len(text) <= 7000:
        #     score += 1
        # if len(text) > 7000:
        #     score -= 1

        activity_scope = route_decision.get("activity_scope", []) if isinstance(route_decision, dict) else []
        if isinstance(activity_scope, list) and activity_scope:
            lowered = text.lower()
            if any(str(term).strip().lower() in lowered for term in activity_scope if str(term).strip()):
                score += 2

        return score

    def _pattern_for_type(self, article_type: str) -> re.Pattern[str]:
        if article_type == "degrader":
            return self.DEGRADER_KEYWORDS
        if article_type == "inhibitor":
            return self.INHIBITOR_KEYWORDS
        if article_type == "dualtarget":
            return self.DUALTARGET_KEYWORDS
        if article_type == "agonist":
            return self.AGONIST_KEYWORDS
        return self.KEYWORDS

    def _headers_for_type(self, article_type: str) -> list[str]:
        if article_type == "degrader":
            return ["recruiting_protein", "primary_target", "cell_type", "dc50", "dmax", "ternary_kd", "other_targets", "pk"]
        if article_type == "inhibitor":
            return ["primary_target", "ic50_biochemical", "ki", "kd", "ic50_cellular", "emax_inhibition", "pk"]
        if article_type == "dualtarget":
            return [
                "primary_target",
                "ic50_biochemical",
                "ki",
                "kd",
                "ic50_cellular",
                "emax_inhibition",
                "pk",
                "secondary_target",
                "secondary_ic50_biochemical",
                "secondary_ki",
                "secondary_kd",
            ]
        if article_type == "agonist":
            return ["primary_target", "ec50", "emax_activation", "kd", "other_targets", "pk"]
        return self.settings.activity_headers

    def _normalize_article_type(self, article_type: str) -> str:
        text = (article_type or "").strip().lower()
        if any(token in text for token in ["degrader", "protac", "\u964d\u89e3\u5242"]):
            return "degrader"
        if any(
            token in text
            for token in ["doultarget", "dualtarget", "dual target", "dual-target", "multi target", "multi-target", "bispecific", "双靶点"]
        ):
            return "dualtarget"
        if any(token in text for token in ["inhibitor", "antagonist", "\u6291\u5236\u5242"]):
            return "inhibitor"
        if any(token in text for token in ["agonist", "activator", "\u6fc0\u52a8\u5242", "\u6fc0\u6d3b\u5242"]):
            return "agonist"
        return "unknown"

    def _is_noise_heading(self, text: str) -> bool:
        lines = [line.strip() for line in text.splitlines() if line.strip()] if text else []
        if not lines:
            return False

        first = re.sub(r"\s+", " ", lines[0]).strip()
        if self.NOISE_HEADING_RE.match(first):
            return True

        if len(first) <= 64 and len(lines) > 1:
            second = re.sub(r"\s+", " ", lines[1]).strip()
            if self.NOISE_HEADING_RE.match(second):
                return True

        return False

    @staticmethod
    def _render_template(template: str, fields: dict[str, Any]) -> str:
        out = str(template)
        for key, value in fields.items():
            out = out.replace("{" + key + "}", str(value))
        return out

    def _parse_llm_response(self, payload: dict[str, Any], block: DocumentBlock) -> list[ActivityRecord]:
        compact = self._records_from_columns_rows(
            columns=payload.get("columns"),
            rows=payload.get("rows"),
            block=block,
        )
        if compact is not None:
            return self._dedupe_records(compact)

        # Handle activities arrays containing columns+rows or wide-schema objects.
        # The LLM may return [{columns:..., rows:...}] or [{compound_id:..., primary_target:..., ec50:...}].
        # After _parse_json wraps the result, columns/rows are not top-level; detect and route them here.
        activities_list = payload.get("activities", [])
        if isinstance(activities_list, list) and activities_list:
            first = activities_list[0] if activities_list else None
            if isinstance(first, dict):
                # Case A: activities[0] contains columns+rows.
                if "columns" in first and "rows" in first:
                    result = self._records_from_columns_rows(
                        columns=first.get("columns"),
                        rows=first.get("rows"),
                        block=block,
                    )
                    if result is not None:
                        return self._dedupe_records(result)
                # Case B: activities elements are flat wide-schema dictionaries.
                # For example, Sample 1 uses compound_id/primary_target/ec50/emax_activation/....
                wide_keys = {
                    "primary_target", "ec50", "emax_activation",
                    "ic50_biochemical", "ic50_cellular", "dc50", "dmax", "ki", "kd",
                    "emax_inhibition", "recruiting_protein", "cell_type",
                    "other_targets", "pk",
                }
                if wide_keys & set(first.keys()):
                    all_cols: list[str] = []
                    seen: set[str] = set()
                    for row in activities_list:
                        if isinstance(row, dict):
                            for k in row:
                                if k not in seen:
                                    seen.add(k)
                                    all_cols.append(k)
                    return self._dedupe_records(
                        self._records_from_wide_columns_rows(
                            col_names=all_cols,
                            rows=activities_list,
                            block=block,
                        )
                    )

        out: list[ActivityRecord] = []
        rows = activities_list  # Reuse the extracted list.
        for row in rows if isinstance(rows, list) else []:
            if not isinstance(row, dict):
                continue
            out.append(
                ActivityRecord(
                    header=str(row.get("header", "TARGET_ONLY")),
                    compound_id=str(row.get("compound_id", "")),
                    compound_name=str(row.get("compound_name", "")),
                    target=str(row.get("target", "")),
                    value=self._to_float(row.get("value")),
                    unit=str(row.get("unit", "")),
                    context=str(row.get("context", "")),
                    page_index=block.page_index,
                    metric_name=str(row.get("metric_name", "")),
                    original_sentence=str(row.get("original_sentence", "")),
                    extracted_value=str(row.get("extracted_value", "")),
                    notes=str(row.get("notes", "")),
                )
            )

        custom_rows = payload.get("custom_entries", [])
        for row in custom_rows if isinstance(custom_rows, list) else []:
            if not isinstance(row, dict):
                continue
            out.append(
                ActivityRecord(
                    header="TARGET_ONLY",
                    compound_id=str(row.get("compound_id", "")),
                    compound_name=str(row.get("compound_name", "")),
                    target=str(row.get("target", "")),
                    context=str(row.get("context", "")),
                    page_index=block.page_index,
                    metric_name=str(row.get("metric_name", "")),
                    original_sentence=str(row.get("original_sentence", block.text[:400])),
                    extracted_value=str(row.get("extracted_value", "")),
                    notes=str(row.get("notes", "")),
                )
            )

        # Fallback for keyed LLM objects outside the standard columns/rows format.
        # Example: compound_id=12, primary_target=SYK, ic50_biochemical=20.8 nM, ....
        # The top-level dictionary may itself contain activity fields.
        if not out:
            activity_hint_keys = {
                "compound_id", "compound_name", "primary_target",
                "target", "ic50_biochemical", "ic50_cellular",
                "ec50", "dc50", "ki", "kd",
            }
            if activity_hint_keys & set(payload.keys()):
                out.extend(self._records_from_flat_dict(payload, block))

        return self._dedupe_records(out)

    @staticmethod
    def _records_from_flat_dict(payload: dict[str, Any], block: DocumentBlock) -> list[ActivityRecord]:
        """Parse a single keyed LLM object into ActivityRecord objects.
Support a compound object with fields such as compound_id=12, primary_target=SYK and ic50_biochemical=20.8 nM. Arrays wrapped as activities by _parse_json are handled upstream. This method handles a top-level payload that is itself an activity record."""
        records: list[ActivityRecord] = []
        compound_id = str(payload.get("compound_id", "") or "").strip()
        compound_name = str(payload.get("compound_name", "") or "").strip()

        if not compound_id and not compound_name:
            return records

        page_index = block.page_index
        raw_page = payload.get("page_index", "")
        if raw_page not in {"", None}:
            try:
                page_index = int(float(str(raw_page).strip()))
            except Exception:
                pass

        # Non-metric metadata fields
        non_metric = ActivityExtractorAgent.NON_METRIC_FIELDS

        for key, value in payload.items():
            field = str(key or "").strip()
            if not field:
                continue
            field_l = field.lower()
            if field_l in non_metric:
                continue

            raw = "" if value is None else str(value).strip()
            if raw == "":
                continue

            # Retain other_targets as one text record, consistent with columns_rows_wide.
            if field_l == "other_targets":
                records.append(ActivityRecord(
                    header="other_targets",
                    compound_id=compound_id,
                    compound_name=compound_name,
                    target=str(payload.get("primary_target", "") or payload.get("target", "") or "").strip(),
                    value=None,
                    unit="",
                    context=str(payload.get("context", "") or block.text[:400]),
                    page_index=page_index,
                    metric_name="other_targets",
                    original_sentence=str(payload.get("context", "") or block.text[:400]),
                    extracted_value=raw,
                    notes="flat_dict_fallback;other_targets_as_text",
                ))
                continue

            # Determine the target.
            target = str(payload.get("primary_target", "") or payload.get("target", "") or "").strip()
            metric_name = field_l
            if field_l in ActivityExtractorAgent.PK_FIELDS:
                target = ""  # PK data are compound-level and are not bound to a target.
            if field_l.startswith("secondary_"):
                metric_name = field_l.replace("secondary_", "", 1)
                target = str(payload.get("secondary_target", "") or target or "").strip()

            records.append(ActivityRecord(
                header=metric_name or "TARGET_ONLY",
                compound_id=compound_id,
                compound_name=compound_name,
                target=target,
                value=ActivityExtractorAgent._to_float(value),
                unit="",
                context=str(payload.get("context", "") or block.text[:400]),
                page_index=page_index,
                metric_name=metric_name,
                original_sentence=str(payload.get("context", "") or block.text[:400]),
                extracted_value=raw,
                notes="flat_dict_fallback",
            ))

        # If all activity columns are empty, emit at least one compound/target row.
        if not records and (compound_id or compound_name):
            target_info = str(payload.get("primary_target", "") or payload.get("target", "") or "").strip()
            records.append(ActivityRecord(
                header="TARGET_ONLY",
                compound_id=compound_id,
                compound_name=compound_name,
                target=target_info,
                value=None,
                unit="",
                context=str(payload.get("context", "") or block.text[:400]),
                page_index=page_index,
                metric_name="",
                original_sentence="",
                extracted_value="",
                notes="flat_dict_compound_meta",
            ))

        return records

    def _records_from_columns_rows(
        self,
        columns: Any,
        rows: Any,
        block: DocumentBlock,
    ) -> list[ActivityRecord] | None:
        if columns is None and rows is None:
            return None
        if not isinstance(columns, list) or not isinstance(rows, list):
            return []

        col_names = [str(c).strip() for c in columns if str(c).strip()]
        if not col_names:
            return []

        # Support both long schema (target/metric_name/value/unit) and
        # wide schema (primary_target/ic50_biochemical/...) returned by specialized prompts.
        col_name_set = {name.lower() for name in col_names}
        if "metric_name" not in col_name_set and "value" not in col_name_set:
            return self._records_from_wide_columns_rows(col_names=col_names, rows=rows, block=block)

        out: list[ActivityRecord] = []
        for row in rows:
            mapped: dict[str, Any]
            if isinstance(row, dict):
                mapped = {key: row.get(key, "") for key in col_names}
            elif isinstance(row, (list, tuple)):
                mapped = {key: (row[idx] if idx < len(row) else "") for idx, key in enumerate(col_names)}
            else:
                continue

            page_index = block.page_index
            raw_page = mapped.get("page_index", "")
            if raw_page not in {"", None}:
                try:
                    page_index = int(float(str(raw_page).strip()))
                except Exception:
                    page_index = block.page_index

            metric_name = str(mapped.get("metric_name", "") or "").strip()
            context = str(mapped.get("context", "") or "").strip()
            extracted_value = mapped.get("value", "")
            out.append(
                ActivityRecord(
                    header=metric_name or "TARGET_ONLY",
                    compound_id=str(mapped.get("compound_id", "") or "").strip(),
                    compound_name=str(mapped.get("compound_name", "") or "").strip(),
                    target=str(mapped.get("target", "") or "").strip(),
                    value=self._to_float(mapped.get("value")),
                    unit=str(mapped.get("unit", "") or "").strip(),
                    context=context,
                    page_index=page_index,
                    metric_name=metric_name,
                    original_sentence=context,
                    extracted_value=str(extracted_value if extracted_value is not None else "").strip(),
                    notes="columns_rows",
                )
            )
        return out

    def _records_from_wide_columns_rows(
        self,
        col_names: list[str],
        rows: Any,
        block: DocumentBlock,
    ) -> list[ActivityRecord]:
        out: list[ActivityRecord] = []
        non_metric = self.NON_METRIC_FIELDS

        for row in rows if isinstance(rows, list) else []:
            mapped: dict[str, Any]
            if isinstance(row, dict):
                mapped = {key: row.get(key, "") for key in col_names}
            elif isinstance(row, (list, tuple)):
                mapped = {key: (row[idx] if idx < len(row) else "") for idx, key in enumerate(col_names)}
            else:
                continue

            page_index = block.page_index
            raw_page = mapped.get("page_index", "")
            if raw_page not in {"", None}:
                try:
                    page_index = int(float(str(raw_page).strip()))
                except Exception:
                    page_index = block.page_index

            compound_id = str(mapped.get("compound_id", "") or "").strip()
            compound_name = str(mapped.get("compound_name", "") or "").strip()
            context = str(mapped.get("context", "") or "").strip()
            primary_target = str(mapped.get("primary_target", "") or mapped.get("target", "") or "").strip()
            secondary_target = str(mapped.get("secondary_target", "") or "").strip()

            # Track whether the *current row* produced any ActivityRecord
            # from its metric columns (dc50 / ic50_biochemical / ...).
            # Must be per-row, not per-method, because many rows carry
            # compound+target+recruiting_protein info but no numeric values.
            row_had_metrics = False

            for key, value in mapped.items():
                field = str(key or "").strip()
                if not field:
                    continue
                field_l = field.lower()
                if field_l in non_metric:
                    continue

                raw = "" if value is None else str(value).strip()
                if raw == "":
                    continue

                # other_targets may contain structured secondary-target activity data, for example:
                # "BRD4: DC50=0.245 µM, Emax=26%; BRD7: DC50>10 µM, Emax=71%"）。
                # Preserve it as one text record without splitting or extracting numbers, avoiding false numeric extraction.
                if field_l == "other_targets":
                    out.append(
                        ActivityRecord(
                            header="other_targets",
                            compound_id=compound_id,
                            compound_name=compound_name,
                            target=primary_target,
                            value=None,
                            unit="",
                            context=context,
                            page_index=page_index,
                            metric_name="other_targets",
                            original_sentence=context,
                            extracted_value=raw,
                            notes="columns_rows_wide;other_targets_as_text",
                            recruiting_protein=str(mapped.get("recruiting_protein", "") or "").strip(),
                            cell_type=str(mapped.get("cell_type", "") or "").strip(),
                        )
                    )
                    row_had_metrics = True
                    continue

                target = primary_target
                metric_name = field_l
                if field_l in self.PK_FIELDS:
                    target = ""  # PK data are compound-level and are not bound to a target.
                if field_l.startswith("secondary_"):
                    metric_name = field_l.replace("secondary_", "", 1)
                    # Split semicolon-joined multi-target selectivity panels.
                    # secondary_* fields occur only in the DUALTARGET columns schema,
                    # so this split applies only to DUALTARGET; INHIBITOR never enters this branch.
                    sec_targets = [t.strip() for t in secondary_target.split(";") if t.strip()]
                    sec_values = [v.strip() for v in raw.split(";")]
                    if len(sec_targets) > 1 and len(sec_values) > 1:
                        for idx, tgt in enumerate(sec_targets):
                            vv = sec_values[idx] if idx < len(sec_values) else ""
                            if not vv or vv.upper() == "NA":
                                continue
                            out.append(
                                ActivityRecord(
                                    header=metric_name or "TARGET_ONLY",
                                    compound_id=compound_id,
                                    compound_name=compound_name,
                                    target=tgt,
                                    value=self._to_float(vv),
                                    unit="",
                                    context=context,
                                    page_index=page_index,
                                    metric_name=metric_name,
                                    original_sentence=context,
                                    extracted_value=vv,
                                    notes="columns_rows_wide;multi_target_split",
                                    recruiting_protein=str(mapped.get("recruiting_protein", "") or "").strip(),
                                    cell_type=str(mapped.get("cell_type", "") or "").strip(),
                                )
                            )
                        row_had_metrics = True
                        continue
                    target = secondary_target or primary_target

                out.append(
                    ActivityRecord(
                        header=metric_name or "TARGET_ONLY",
                        compound_id=compound_id,
                        compound_name=compound_name,
                        target=target,
                        value=self._to_float(value),
                        unit="",
                        context=context,
                        page_index=page_index,
                        metric_name=metric_name,
                        original_sentence=context,
                        extracted_value=raw,
                        notes="columns_rows_wide",
                        recruiting_protein=str(mapped.get("recruiting_protein", "") or "").strip(),
                        cell_type=str(mapped.get("cell_type", "") or "").strip(),
                    )
                )
                row_had_metrics = True

            # Fallback when compound_id or compound_name exists but all activity columns in the row are empty:
            # still create a record containing compound, target and recruiting_protein.
            # Use row_had_metrics rather than global out so each row is assessed independently.
            # The LLM sometimes puts a name such as TMX-4116 in compound_name while leaving compound_id empty,
            # so the condition must check both fields.
            if not row_had_metrics and (compound_id or compound_name):
                extra_info_parts: list[str] = []
                recruiting = str(mapped.get("recruiting_protein", "") or "").strip()
                if recruiting:
                    extra_info_parts.append(f"recruiting_protein={recruiting}")
                other = str(mapped.get("other_targets", "") or "").strip()
                if other:
                    extra_info_parts.append(f"other_targets={other}")
                cell_type = str(mapped.get("cell_type", "") or "").strip()
                if cell_type:
                    extra_info_parts.append(f"cell_type={cell_type}")
                note_parts = ["target_only"]
                if extra_info_parts:
                    note_parts.append("; ".join(extra_info_parts))
                # Use compound_name as compound_id when the latter is empty.
                effective_cid = compound_id if compound_id else compound_name
                out.append(
                    ActivityRecord(
                        header="TARGET_ONLY",
                        compound_id=effective_cid,
                        compound_name=compound_name,
                        target=primary_target,
                        value=None,
                        unit="",
                        context=context or "",
                        page_index=page_index,
                        metric_name="",
                        original_sentence=context or "",
                        extracted_value="",
                        notes="; ".join(note_parts),
                        recruiting_protein=str(mapped.get("recruiting_protein", "") or "").strip(),
                        cell_type=str(mapped.get("cell_type", "") or "").strip(),
                    )
                )

        return out

    def _dedupe_records(self, rows: list[ActivityRecord]) -> list[ActivityRecord]:
        best: dict[tuple[str, str, str, str, str], ActivityRecord] = {}
        for row in rows:
            compound_key = (row.compound_id or "").strip().lower()
            if not compound_key:
                compound_name = (row.compound_name or "").strip().lower()
                compound_key = f"name::{compound_name}" if compound_name else "unassigned"
            value_key = self._value_key(row)
            key = (
                compound_key,
                (row.target or "").strip().lower(),
                (row.metric_name or row.header or "").strip().lower(),
                (row.unit or "").strip().lower(),
                value_key,
            )
            current = best.get(key)
            if current is None:
                best[key] = row
                continue
            if self._row_quality_score(row) > self._row_quality_score(current):
                best[key] = row
        return list(best.values())

    def _value_key(self, row: ActivityRecord) -> str:
        numeric = row.value
        if numeric is None:
            numeric = self._to_float(row.extracted_value)
        if numeric is None:
            numeric = self._to_float(row.original_sentence)
        if numeric is None:
            return ""
        return str(round(float(numeric), 8))

    def _row_quality_score(self, row: ActivityRecord) -> tuple[int, int, int, int]:
        merged_text = " ".join(
            [
                str(row.extracted_value or ""),
                str(row.original_sentence or ""),
                str(row.context or ""),
            ]
        )
        has_uncertainty = 1 if self.UNCERTAINTY_RE.search(merged_text) else 0

        precision = 0
        source_text = str(row.extracted_value or "")
        match = self.DECIMAL_RE.search(source_text)
        if match and "." in match.group(0):
            precision = len(match.group(0).split(".", 1)[1])
        elif row.value is not None:
            val_text = str(row.value)
            if "." in val_text:
                precision = len(val_text.split(".", 1)[1].rstrip("0"))

        completeness = sum(
            1
            for value in [
                row.compound_id,
                row.compound_name,
                row.target,
                row.metric_name,
                row.unit,
                row.context,
                row.original_sentence,
                row.extracted_value,
            ]
            if str(value or "").strip()
        )
        evidence_len = min(len(str(row.original_sentence or row.context or "")), 500)
        return has_uncertainty, precision, completeness, evidence_len

    def _regex_extract(self, block: DocumentBlock) -> list[ActivityRecord]:
        out: list[ActivityRecord] = []
        pattern = re.compile(
            r"(IC\s*50|EC\s*50|DC\s*50|Ki|Kd|Dmax|GI\s*50|T1/2)\s*[:=]?\s*([<>]?\s*\d+(?:\.\d+)?)\s*(nM|uM|μM|%|h)?",
            re.IGNORECASE,
        )
        for m in pattern.finditer(block.text):
            out.append(
                ActivityRecord(
                    header=m.group(1).replace(" ", ""),
                    compound_name="",
                    value=self._to_float(m.group(2)),
                    unit=(m.group(3) or "").strip(),
                    context=block.text[:300],
                    page_index=block.page_index,
                    original_sentence=block.text[:500],
                    extracted_value=m.group(2),
                    notes="regex_fallback",
                )
            )
        return out

    def _is_candidate(self, text: str) -> bool:
        return bool(text and self.KEYWORDS.search(text))

    @staticmethod
    def _to_float(v: Any) -> float | None:
        if v is None:
            return None
        try:
            text = str(v).replace(">", "").replace("<", "").strip()
            if not text:
                return None
            match = re.search(r"[-+]?\d+(?:\.\d+)?", text)
            if not match:
                return None
            return float(match.group(0))
        except Exception:
            return None
