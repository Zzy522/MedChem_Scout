from __future__ import annotations

import json
import re
import traceback
from typing import Any

from medchem_scout.clients.llm_client import QwenLLMClient
from medchem_scout.core.prompt_loader import PromptLoader


class IUPACRepairAgent:
    """Repair OPSIN-failed IUPAC names with strict one-record correspondence."""

    NON_IUPAC_RE = re.compile(
        r"(?:equation_inline|images?/|<table|</table>|<tr|</tr>|<td|</td>|"
        r"\b(?:references|reference_list|author\s+information|author\s+contributions|"
        r"supporting\s+information|associated\s+content|methods?|results\s+and\s+discussion)\b)",
        re.IGNORECASE,
    )

    DEFAULT_PROMPT = """
You are an expert in IUPAC nomenclature repair for OPSIN parsing.
Given an original IUPAC-like name and OPSIN error details, return a repaired IUPAC name.
If the input is clearly not an IUPAC name, return an empty string.

Return strict JSON only:
{
  "columns": ["repaired_iupac_name", "reason"],
  "rows": [
    ["", ""]
  ]
}
""".strip()

    def __init__(self, llm_client: QwenLLMClient, prompt_loader: PromptLoader):
        self.llm_client = llm_client
        self.prompt_loader = prompt_loader

    @staticmethod
    def _extract_first_cell_from_columns_rows(response: dict[str, Any], field: str) -> str:
        columns = response.get("columns", [])
        rows = response.get("rows", [])
        if not isinstance(columns, list) or not isinstance(rows, list):
            return ""

        names = [str(c).strip() for c in columns]
        if field not in names:
            return ""
        col_idx = names.index(field)
        if not rows:
            return ""

        row0 = rows[0]
        if isinstance(row0, dict):
            return str(row0.get(field, "") or "").strip()
        if isinstance(row0, (list, tuple)) and col_idx < len(row0):
            return str(row0[col_idx] or "").strip()
        return ""

    def _extract_repaired_iupac_name(self, response: Any) -> str:
        if not isinstance(response, dict):
            return ""

        direct = str(response.get("repaired_iupac_name", "") or "").strip()
        if direct:
            return direct

        records = response.get("records", [])
        if isinstance(records, list) and records:
            first = records[0]
            if isinstance(first, dict):
                val = str(first.get("repaired_iupac_name", "") or "").strip()
                if val:
                    return val

        return self._extract_first_cell_from_columns_rows(response=response, field="repaired_iupac_name")

    def _clean_candidate(self, value: str) -> str:
        text = re.sub(r"\s+", " ", str(value or "").strip())
        if not text:
            return ""
        if text.upper() in {"NA", "N/A", "NONE", "NULL"}:
            return ""
        if self.NON_IUPAC_RE.search(text):
            return ""
        return text

    def _looks_non_iupac(self, text: str) -> bool:
        value = str(text or "").strip()
        if not value:
            return True
        if self.NON_IUPAC_RE.search(value):
            return True
        token_count = len(re.findall(r"[A-Za-z]+", value))
        has_structure_fragment = bool(
            re.search(
                r"(carbox|amide|pyrid|imid|triaz|tetraz|benz|naphth|sulfon|"
                r"fluoro|chloro|bromo|methoxy|methyl|yl|one|ol)",
                value,
                flags=re.IGNORECASE,
            )
        )
        if token_count < 3 and not has_structure_fragment:
            return True
        return False

    def _build_prompt(
        self,
        original_iupac_name: str,
        opsin_error: str,
        record_key: str,
        minimal_context: dict[str, Any] | None,
    ) -> str:
        template = self.prompt_loader.get("OPSIN_REPAIR_PROMPT", default=self.DEFAULT_PROMPT).strip()
        if not template:
            template = self.DEFAULT_PROMPT

        few_shot = self.prompt_loader.get("OPSIN_REPAIR_FEW_SHOT_EXAMPLES", default="").strip()
        payload = {
            "record_key": record_key,
            "original_iupac_name": original_iupac_name,
            "opsin_error": opsin_error,
            "minimal_context": minimal_context or {},
        }

        parts = [template, "Input:\n" + json.dumps(payload, ensure_ascii=False, indent=2)]
        if few_shot:
            parts.insert(1, "Few-shot examples:\n" + few_shot)
        return "\n\n".join(parts)

    def repair_one(
        self,
        *,
        original_iupac_name: str,
        opsin_error: str,
        record_key: str,
        minimal_context: dict[str, Any] | None = None,
        max_retries: int = 1,
    ) -> dict[str, Any]:
        original = str(original_iupac_name or "").strip()
        if not original:
            return {
                "status": "empty_input",
                "repaired_iupac_name": "",
                "reason": "original_iupac_empty",
                "attempts": 0,
                "traceback": "",
            }

        if self._looks_non_iupac(original):
            return {
                "status": "skipped_non_iupac",
                "repaired_iupac_name": "",
                "reason": "input_looks_non_iupac",
                "attempts": 0,
                "traceback": "",
            }

        attempts = max(int(max_retries or 1), 1)
        last_reason = ""
        last_tb = ""

        for attempt_no in range(1, attempts + 1):
            prompt = self._build_prompt(
                original_iupac_name=original,
                opsin_error=str(opsin_error or "OPSIN returned empty output for this line."),
                record_key=record_key,
                minimal_context=minimal_context,
            )
            try:
                response = self.llm_client.ask_json(prompt=prompt)
                reason = str(response.get("reason", "") or "") if isinstance(response, dict) else ""
                repaired = self._clean_candidate(self._extract_repaired_iupac_name(response))
                if repaired and repaired != original and not self._looks_non_iupac(repaired):
                    return {
                        "status": "repaired",
                        "repaired_iupac_name": repaired,
                        "reason": reason,
                        "attempts": attempt_no,
                        "traceback": "",
                    }
                if repaired and self._looks_non_iupac(repaired):
                    last_reason = reason or "repaired_value_looks_non_iupac"
                else:
                    last_reason = reason or "empty_repair_candidate"
            except Exception as exc:
                last_reason = f"llm_error:{exc}"
                last_tb = traceback.format_exc()

        return {
            "status": "empty",
            "repaired_iupac_name": "",
            "reason": last_reason,
            "attempts": attempts,
            "traceback": last_tb,
        }
