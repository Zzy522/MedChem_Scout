from __future__ import annotations

import json
from typing import Any

from medchem_scout.clients.llm_client import QwenLLMClient
from medchem_scout.config.settings import Settings
from medchem_scout.core.prompt_loader import PromptLoader


class PageScopeAgent:
    def __init__(self, llm_client: QwenLLMClient | None, prompt_loader: PromptLoader, settings: Settings):
        self.llm_client = llm_client
        self.prompt_loader = prompt_loader
        self.settings = settings

    def run(self, pages: list[dict[str, Any]], total_pages: int) -> dict[str, Any]:
        total_pages = max(int(total_pages or 0), 1)
        default = self._default_scope(total_pages)
        if self.llm_client is None or not self.settings.dashscope_api_key:
            default["warnings"].append("page_scope_llm_unavailable")
            return default

        payload = {
            "total_pages": total_pages,
            "pages": pages,
        }
        prompt = self.prompt_loader.get(
            "PAGE_SCOPE_AGENT_PROMPT",
            default=self._default_prompt(),
        ).strip()
        if not prompt:
            prompt = self._default_prompt()

        request = prompt + "\n\nInput:\n" + json.dumps(payload, ensure_ascii=False, indent=2)
        response = self.llm_client.ask_json(
            prompt=request,
            temperature=float(self.settings.page_scope_temperature or 0.0),
        )

        parsed = self._normalize_response(response, total_pages)
        parsed["raw_response"] = response
        return parsed

    def _default_scope(self, total_pages: int) -> dict[str, Any]:
        return {
            "activity_scope": self._build_scope(1, total_pages, total_pages),
            "iupac_scope": self._build_scope(1, total_pages, total_pages),
            "warnings": [],
        }

    def _normalize_response(self, payload: dict[str, Any], total_pages: int) -> dict[str, Any]:
        if not isinstance(payload, dict):
            fallback = self._default_scope(total_pages)
            fallback["warnings"].append("page_scope_invalid_response")
            return fallback

        activity_scope = self._normalize_scope(payload.get("activity_scope"), total_pages)
        iupac_scope = self._normalize_scope(payload.get("iupac_scope"), total_pages)

        warnings: list[str] = []
        if not activity_scope.get("page_count"):
            warnings.append("page_scope_activity_empty")
        if not iupac_scope.get("page_count"):
            warnings.append("page_scope_iupac_empty")

        return {
            "activity_scope": activity_scope,
            "iupac_scope": iupac_scope,
            "warnings": warnings,
        }

    def _normalize_scope(self, scope_payload: Any, total_pages: int) -> dict[str, Any]:
        if not isinstance(scope_payload, dict):
            return self._build_scope(1, total_pages, total_pages)

        # Extract confidence without replacing 0.0 through an `or -1` fallback; preserve the LLM value.
        conf_raw = scope_payload.get("confidence", None)
        try:
            confidence = float(conf_raw) if conf_raw is not None else -1.0
        except (TypeError, ValueError):
            confidence = -1.0

        # An explicit LLM page range of 0-0 means an empty scope, regardless of confidence.
        # Do not let a falsy-zero fallback expand it to every page and invalidate iupac_skip.
        raw_start = int(scope_payload.get("start_page", 1) or 0)
        raw_end = int(scope_payload.get("end_page", 0) or 0)
        if raw_start <= 0 and raw_end <= 0:
            return {
                "start_page": 0,
                "end_page": 0,
                "expanded_start_page": 0,
                "expanded_end_page": 0,
                "expanded_pages": [],
                "page_count": 0,
                "confidence": 0.0,  # Set the range to zero so downstream should_skip_extraction skips correctly.
            }

        start = int(scope_payload.get("start_page", 1) or 1)
        end = int(scope_payload.get("end_page", total_pages) or total_pages)
        if end < start:
            start, end = end, start

        start = max(1, min(start, total_pages))
        end = max(1, min(end, total_pages))

        expand_pages = max(int(self.settings.page_scope_expand_pages or 1), 0)
        expanded_start = max(1, start - expand_pages)
        expanded_end = min(total_pages, end + expand_pages)
        expanded_start = max(1, min(expanded_start, total_pages))
        expanded_end = max(1, min(expanded_end, total_pages))
        if expanded_end < expanded_start:
            expanded_start, expanded_end = expanded_end, expanded_start

        return self._build_scope(start, end, total_pages, expanded_start=expanded_start, expanded_end=expanded_end, confidence=confidence)

    def _build_scope(
        self,
        start: int,
        end: int,
        total_pages: int,
        *,
        expanded_start: int | None = None,
        expanded_end: int | None = None,
        confidence: float | None = None,
    ) -> dict[str, Any]:
        expanded_start = expanded_start if expanded_start is not None else start
        expanded_end = expanded_end if expanded_end is not None else end
        expanded_start = max(1, min(int(expanded_start or 1), total_pages))
        expanded_end = max(1, min(int(expanded_end or total_pages), total_pages))
        if expanded_end < expanded_start:
            expanded_start, expanded_end = expanded_end, expanded_start

        expanded_pages = list(range(expanded_start, expanded_end + 1))
        result: dict[str, Any] = {
            "start_page": start,
            "end_page": end,
            "expanded_start_page": expanded_start,
            "expanded_end_page": expanded_end,
            "expanded_pages": expanded_pages,
            "page_count": len(expanded_pages),
        }
        if confidence is not None:
            result["confidence"] = confidence
        return result

    @staticmethod
    def _default_prompt() -> str:
        return (
            "You are a page-scope classifier for medicinal chemistry papers. "
            "Given per-page summaries, identify the page ranges that likely contain: "
            "(1) IUPAC/structure characterization and (2) bioactivity/assay results.\n\n"
            "Return strict JSON only:\n"
            "{\n"
            "  \"activity_scope\": {\"start_page\": 0, \"end_page\": 0, \"confidence\": 0.0, \"evidence\": []},\n"
            "  \"iupac_scope\": {\"start_page\": 0, \"end_page\": 0, \"confidence\": 0.0, \"evidence\": []}\n"
            "}\n\n"
            "Rules:\n"
            "- Ranges can overlap.\n"
            "- If uncertain, return a wider range with lower confidence.\n"
            "- Use only the provided page summaries."
        )
