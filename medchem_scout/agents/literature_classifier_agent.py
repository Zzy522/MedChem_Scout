from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import yaml

from medchem_scout.clients.llm_client import QwenLLMClient
from medchem_scout.config.settings import Settings
from medchem_scout.core.prompt_loader import PromptLoader
from medchem_scout.core.schemas import DocumentBlock


class LiteratureClassifierAgent:
    """Literature classification agent.
Extract title, abstract, introduction windows and DOI from layout blocks; identify the journal family; classify article_type with an LLM and rule-based fallback for low confidence; and produce route_decision for downstream extraction."""

    # DOI and journal-family recognition patterns.
    DOI_RE = re.compile(r"\b10\.\d{4,9}/[-._;()/:A-Z0-9]+\b", re.IGNORECASE)
    # Check EJMC before JMC so JMC_RE does not misclassify Eur. J. Med. Chem.
    EJMC_RE = re.compile(
        r"\bEur\.?\s*J\.?\s*Med\.?\s*Chem\b|European Journal of Medicinal Chemistry",
        re.IGNORECASE,
    )
    JMC_RE = re.compile(r"\bJ\.\s*Med\.\s*Chem\b|Journal of Medicinal Chemistry|pubs\.acs\.org/jmc", re.IGNORECASE)
    NC_RE = re.compile(r"\bNature\s+Commu(?:nications)?\b|\bNat\.\s*Commun\b", re.IGNORECASE)
    NCB_RE = re.compile(r"\bNature\s+Chemical\s+Biology\b", re.IGNORECASE)

    # Section-window recognition patterns.
    ABSTRACT_RE = re.compile(r"\babstract\b", re.IGNORECASE)
    INTRO_RE = re.compile(r"\bintroduction\b", re.IGNORECASE)

    # Article-type keywords used by the rule-based fallback.
    DEGRADER_RE = re.compile(
        r"\b(degrader|degradation|protac|molecular\s+glue|dmax|dc50|ternary\s+complex|e3\s+ligase|\u964d\u89e3\u5242)\b",
        re.IGNORECASE,
    )
    DUALTARGET_RE = re.compile(
        r"\b(dualtarget|dual\s*[-]?\s*target|multi\s*[-]?\s*target|bispecific|dual\s*inhibitor|双靶点)\b",
        re.IGNORECASE,
    )
    INHIBITOR_RE = re.compile(
        r"\b(inhibitor|inhibition|antagonist|blocker|ic\s*50|ki|kd|\u6291\u5236\u5242)\b",
        re.IGNORECASE,
    )
    AGONIST_RE = re.compile(
        r"\b(agonist|activator|activation|ec\s*50|emax|\u6fc0\u52a8\u5242|\u6fc0\u6d3b\u5242)\b",
        re.IGNORECASE,
    )

    def __init__(self, llm_client: QwenLLMClient | None, prompt_loader: PromptLoader, settings: Settings):
        """Inject the LLM client, prompt loader and settings."""
        self.llm_client = llm_client
        self.prompt_loader = prompt_loader
        self.settings = settings

    def run(self, blocks: list[DocumentBlock]) -> dict[str, Any]:
        """Classify the article and return structured routing results."""
        ordered = sorted(blocks, key=lambda b: (b.page_index, b.block_id))
        title_text = self._collect_title(ordered)
        abstract_text = self._collect_section_window(ordered, keyword_re=self.ABSTRACT_RE, max_chars=2600)
        intro_text = self._collect_section_window(ordered, keyword_re=self.INTRO_RE, max_chars=3200)
        doi_text = self._extract_doi(ordered)

        # Include first-page headers and footers when identifying the journal family.
        first_page_text = self._collect_first_page_header(ordered)
        journal_search_text = "\n".join([first_page_text, title_text, abstract_text, intro_text, doi_text])
        journal_family = self._detect_journal_family(journal_search_text)

        first_pass = self._classify_article_type(title_text=title_text, abstract_text=abstract_text, introduction_text="")
        final_result = dict(first_pass)
        intro_used = False
        first_page_used = False

        # If initial classification is below threshold, add the introduction and retry to stabilize uncertain cases.
        threshold = max(0.0, min(1.0, float(self.settings.classification_intro_threshold)))
        if intro_text and float(first_pass.get("confidence", 0.0) or 0.0) < threshold:
            intro_used = True
            # Use the full first page as extra context when the title is noisy or the abstract is absent.
            effective_title = title_text
            effective_abstract = abstract_text
            if self._is_garbage_title(title_text) or not abstract_text:
                first_page_full = self._collect_first_page_full(ordered)
                if first_page_full:
                    effective_title = first_page_full[:400]
                    effective_abstract = first_page_full[:2600]
            second_pass = self._classify_article_type(
                title_text=effective_title,
                abstract_text=effective_abstract,
                introduction_text=intro_text,
            )
            if float(second_pass.get("confidence", 0.0) or 0.0) >= float(first_pass.get("confidence", 0.0) or 0.0):
                final_result = dict(second_pass)

        # Use the full first page for a third LLM attempt when both title and abstract are absent, or a noisy title has no abstract.
        if (not title_text or self._is_garbage_title(title_text)) and not abstract_text and self.llm_client is not None and self.settings.dashscope_api_key:
            first_page_full = self._collect_first_page_full(ordered)
            if first_page_full:
                third_pass = self._classify_article_type(
                    title_text=first_page_full[:400],
                    abstract_text=first_page_full[:2600],
                    introduction_text="",
                )
                if (
                    float(third_pass.get("confidence", 0.0) or 0.0) >= 0.5
                    and third_pass.get("article_type", "unknown") != "unknown"
                ):
                    final_result = dict(third_pass)
                    first_page_used = True

        warnings = list(final_result.get("warnings", []))
        if not title_text:
            warnings.append("classification_missing_title")
        if not abstract_text:
            warnings.append("classification_missing_abstract")
        if first_page_used:
            warnings.append("classification_used_first_page_fallback")

        article_type = self._normalize_article_type(str(final_result.get("article_type", "unknown") or "unknown"))
        confidence = self._coerce_confidence(final_result.get("confidence"), fallback=0.0)

        evidence = {
            "title_excerpt": title_text[:400],
            "abstract_excerpt": abstract_text[:900],
            "intro_used": intro_used,
            "introduction_excerpt": intro_text[:900] if intro_used else "",
            "first_page_used": first_page_used,
            "doi": doi_text,
            "classification_source": str(final_result.get("source", "rule_based") or "rule_based"),
        }

        route_decision = self._build_route_decision(
            journal_family=journal_family,
            article_type=article_type,
        )

        return {
            "journal_family": journal_family,
            "article_type": article_type,
            "classification_confidence": confidence,
            "classification_evidence": evidence,
            "route_decision": route_decision,
            "warnings": warnings,
        }

    def _classify_article_type(self, title_text: str, abstract_text: str, introduction_text: str) -> dict[str, Any]:
        """Attempt LLM classification first; use rules on failure or low confidence."""
        warnings: list[str] = []
        include_intro = bool(introduction_text.strip())

        if self.llm_client is not None and self.settings.dashscope_api_key:
            # Switch to the introduction-aware template when introduction text is available.
            prompt_key = "CLASSIFY_LITERATURE_WITH_INTRO_PROMPT" if include_intro else "CLASSIFY_LITERATURE_PROMPT"
            template = self.prompt_loader.get(prompt_key, default=self._default_classifier_prompt(include_intro=include_intro))
            prompt = self._render_template(
                template,
                {
                    "title_text": title_text or "N/A",
                    "abstract_text": abstract_text or "N/A",
                    "introduction_text": introduction_text or "N/A",
                    "allowed_labels": ", ".join(self.settings.article_type_labels),
                },
            )
            response: dict[str, Any] | None = None
            try:
                response = self.llm_client.ask_json(
                    prompt=prompt,
                    temperature=self.settings.llm_temperature_classification,
                )
            except Exception as exc:  # pragma: no cover - external service error
                warnings.append(f"classification_llm_error:{exc.__class__.__name__}")

            if response is not None:
                article_type = self._normalize_article_type(
                    str(response.get("article_type") or response.get("type") or "unknown")
                )
                confidence = self._coerce_confidence(response.get("confidence"), fallback=0.0)

                # Accept only LLM results that are non-unknown and exceed the threshold.
                if article_type != "unknown" and confidence >= 0.5:
                    return {
                        "article_type": article_type,
                        "confidence": confidence,
                        "source": "llm",
                        "warnings": warnings,
                    }

                if response.get("parse_error"):
                    warnings.append("classification_llm_parse_error")
                else:
                    warnings.append("classification_llm_low_confidence")

        merged = "\n".join([title_text, abstract_text, introduction_text])
        rule_type, rule_conf = self._rule_classify(merged)
        return {
            "article_type": rule_type,
            "confidence": rule_conf,
            "source": "rule_based",
            "warnings": warnings,
        }

    def _rule_classify(self, text: str) -> tuple[str, float]:
        """Score keyword counts for rule-based classification and return a label and confidence."""
        source = text or ""
        scores = {
            "degrader": len(self.DEGRADER_RE.findall(source)),
            "dualtarget": len(self.DUALTARGET_RE.findall(source)),
            "inhibitor": len(self.INHIBITOR_RE.findall(source)),
            "agonist": len(self.AGONIST_RE.findall(source)),
        }
        max_score = max(scores.values()) if scores else 0
        if max_score <= 0:
            return "unknown", 0.35

        winners = [name for name, val in scores.items() if val == max_score]
        # Non-degrader/tied/weak mechanism evidence is outside this repository's scope.
        if winners != ["degrader"] or not re.search(r'PROTAC|degrad|DC\s*50|Dmax|降解', source, re.I):
            return "unknown", 0.45

        confidence = min(0.55 + 0.08 * max_score, 0.9)
        return winners[0], confidence

    def _collect_title(self, blocks: list[DocumentBlock]) -> str:
        """Collect and concatenate title blocks for the LLM, falling back to the first line of page one."""
        # First pass: collect every block with block_type == title.
        titles: list[str] = []
        for block in blocks:
            text = (block.text or "").strip()
            if not text:
                continue
            if (block.block_type or "").strip().lower() == "title":
                titles.append(text)
        if titles:
            return "\n".join(titles)[:400]

        # Fallback: take the first meaningful line on page_index == 1.
        # Skip obvious journal metadata lines.
        _NON_TITLE_RE = re.compile(
            r"^\s*(?:Article|Editorial|Review|Perspective|Communication|Letter|"
            r"Nature\s+Commu|Nature\s+Chemical|J\.\s*Med\.\s*Chem|"
            r"pubs\.acs\.org|https?://|Received:|Accepted:|Published:|"
            r"DOI:|Vol\.\s*\d+|Correspondence|To\s+whom|ORCID)\b",
            re.IGNORECASE,
        )
        for block in blocks:
            if block.page_index != 1:
                continue
            text = (block.text or "").strip()
            if not text:
                continue
            for line in text.splitlines():
                stripped = line.strip()
                if not stripped or _NON_TITLE_RE.search(stripped):
                    continue
                # Skip lines shorter than 15 characters; these are usually not titles.
                if len(stripped) < 15:
                    continue
                return stripped[:400]
            # If no line resembles a title, use the first nonempty line.
            for line in text.splitlines():
                stripped = line.strip()
                if stripped:
                    return stripped[:400]
        return ""

    def _collect_section_window(self, blocks: list[DocumentBlock], keyword_re: re.Pattern[str], max_chars: int) -> str:
        """Extract keyword-based section windows, stopping at a new heading."""
        for idx, block in enumerate(blocks):
            if block.page_index > 8:
                continue
            text = (block.text or "").strip()
            if not text:
                continue
            if not keyword_re.search(text):
                continue

            chunks: list[str] = [text]
            for nxt in blocks[idx + 1 : idx + 9]:
                nxt_text = (nxt.text or "").strip()
                if not nxt_text:
                    continue
                if self._looks_like_new_heading(nxt_text) and not keyword_re.search(nxt_text):
                    break
                chunks.append(nxt_text)
                if len("\n".join(chunks)) >= max_chars:
                    break
            return "\n".join(chunks)[:max_chars]
        return ""

    def _extract_doi(self, blocks: list[DocumentBlock]) -> str:
        """Extract a DOI from the first few pages."""
        text = "\n".join((b.text or "") for b in blocks if b.page_index <= 6)
        match = self.DOI_RE.search(text)
        return match.group(0).strip() if match else ""

    def _collect_first_page_header(self, blocks: list[DocumentBlock]) -> str:
        """Collect first-page header/footer text, where journal names and DOIs often appear."""
        first_page_blocks = [b for b in blocks if b.page_index == 1]
        if not first_page_blocks:
            return ""
        # Combine the first two and last two lines of each first-page block to include headers and footers.
        parts: list[str] = []
        for block in first_page_blocks:
            text = (block.text or "").strip()
            if not text:
                continue
            lines = text.splitlines()
            if len(lines) <= 4:
                parts.append(text[:600])
            else:
                # First two and last two lines
                parts.append("\n".join(lines[:2]))
                parts.append("\n".join(lines[-2:]))
        return "\n".join(parts)[:2000]

    def _collect_first_page_full(self, blocks: list[DocumentBlock]) -> str:
        """Collect all first-page text when OCR missed the title and abstract.
Unlike _collect_first_page_header, include complete text from every first-page block for fallback article classification."""
        first_page_blocks = sorted(
            [b for b in blocks if b.page_index == 1],
            key=lambda b: b.block_id,
        )
        parts: list[str] = []
        for block in first_page_blocks:
            text = (block.text or "").strip()
            if text:
                parts.append(text[:600])
        return "\n".join(parts)[:4000]

    @staticmethod
    def _is_garbage_title(title_text: str) -> bool:
        """Detect spaced-lettering artifacts or metadata noise in titles, such as a r t i c l e i n f o."""
        text = (title_text or "").strip()
        if not text:
            return True
        # Remove an optional text prefix.
        if text.lower().startswith("text "):
            text = text[5:].strip()
        # Detect spaced lettering: a single letter followed by whitespace repeated at least three times.
        if re.match(r"^(?:[a-z]\s+){3,}[a-z]\s*\d*$", text, re.IGNORECASE):
            return True
        # Too short: fewer than 20 characters after removing the text prefix.
        if len(text) < 20:
            return True
        return False

    def _detect_journal_family(self, text: str) -> str:
        """Identify the journal family with mutually exclusive regexes.
Order: EJMC -> generic to avoid a false JMC match; Journal of Medicinal Chemistry -> jmc; Nature Chemical Biology -> ncb; Nature Communications -> nc; everything else -> generic."""
        src = text or ""
        # Exclude EJMC first, otherwise JMC_RE also matches Eur. J. Med. Chem.
        if self.EJMC_RE.search(src):
            return "generic"
        if self.JMC_RE.search(src):
            return "jmc"
        if self.NCB_RE.search(src):
            return "ncb"
        if self.NC_RE.search(src):
            return "nc"
        return "generic"

    # Journal-route YAML path
    _ROUTES_YAML: Path | None = None

    @classmethod
    def _load_journal_routes(cls) -> dict[str, Any]:
        """Load journal_routes.yaml lazily on first access."""
        if cls._ROUTES_YAML is None:
            cls._ROUTES_YAML = Path(__file__).resolve().parents[1] / "config" / "journal_routes.yaml"
        try:
            with open(cls._ROUTES_YAML, "r", encoding="utf-8") as f:
                return yaml.safe_load(f) or {}
        except Exception:
            return {}

    def _build_route_decision(self, journal_family: str, article_type: str) -> dict[str, Any]:
        """Build extensible journal-specific routing from YAML.
Precedence: YAML journal_routes.{family}, hardcoded fallback, then generic defaults. Add article_type_overrides.{type}.activity_scope_append where applicable."""
        routes_config = self._load_journal_routes()
        journal_routes = routes_config.get("journal_routes", {})
        type_overrides = routes_config.get("article_type_overrides", {})

        journal_cfg = journal_routes.get(journal_family, journal_routes.get("generic", {}))
        if not isinstance(journal_cfg, dict):
            journal_cfg = {}

        # Default fallback
        default_structure = ["synthesis", "experimental", "characterization", "supplementary"]
        default_activity = ["results", "table", "figure", "supplementary", "bioactivity"]

        base: dict[str, Any] = {
            "journal_route": journal_family,
            "type_route": article_type,
            "route_version": "v2_yaml",
            "structure_scope": list(journal_cfg.get("structure_scope", default_structure)),
            "activity_scope": list(journal_cfg.get("activity_scope", default_activity)),
            "iupac_route_slice": str(journal_cfg.get("iupac_route_slice", "default")),
            "display_name": str(journal_cfg.get("display_name", "")),
        }

        # Article-type overrides
        override_cfg = type_overrides.get(article_type, {})
        if isinstance(override_cfg, dict):
            append_scopes = override_cfg.get("activity_scope_append", [])
            if isinstance(append_scopes, list):
                base["activity_scope"] = list(dict.fromkeys(
                    base["activity_scope"] + append_scopes
                ))

        return base

    def _looks_like_new_heading(self, text: str) -> bool:
        """Heuristically detect a new section heading for window truncation."""
        line = (text.splitlines()[0] if text else "").strip()
        if not line:
            return False
        if line.startswith("#"):
            return True
        if len(line) <= 96 and line == line.upper() and re.search(r"[A-Z]", line):
            return True
        if re.match(r"^\d+(?:\.\d+)*\s+[A-Z][A-Za-z\s\-_/]{1,}$", line) and len(line) <= 120:
            return True
        return False

    def _normalize_article_type(self, article_type: str) -> str:
        """Normalize synonyms and English/Chinese labels to standard routing labels."""
        raw = (article_type or "").strip().lower()
        if not raw:
            return "unknown"

        if any(x in raw for x in ["degrader", "protac", "molecular glue", "\u964d\u89e3\u5242"]):
            return "degrader"
        return "unknown"

    @staticmethod
    def _coerce_confidence(value: Any, fallback: float) -> float:
        """Safely convert confidence to a float in [0, 1]."""
        try:
            if value is None:
                return fallback
            if isinstance(value, str) and value.strip().endswith("%"):
                return max(0.0, min(1.0, float(value.strip().rstrip("%")) / 100.0))
            return max(0.0, min(1.0, float(value)))
        except Exception:
            return fallback

    @staticmethod
    def _render_template(template: str, mapping: dict[str, Any]) -> str:
        """Render a simple template by replacing {key} with field values."""
        out = str(template)
        for key, value in mapping.items():
            out = out.replace("{" + key + "}", str(value))
        return out

    @staticmethod
    def _default_classifier_prompt(include_intro: bool) -> str:
        """Default classification prompt when the matching YAML template is absent."""
        if include_intro:
            return (
                "You are a medicinal chemistry literature classifier.\n"
                "Read title and abstract first, then use introduction as auxiliary evidence.\n"
                "Allowed labels: {allowed_labels}\n"
                "Title:\n{title_text}\n\n"
                "Abstract:\n{abstract_text}\n\n"
                "Introduction:\n{introduction_text}\n\n"
                "Return strict JSON: {\"article_type\":\"\",\"confidence\":0.0,\"reason\":\"\"}"
            )
        return (
            "You are a medicinal chemistry literature classifier.\n"
            "Classify the article only from title and abstract.\n"
            "Allowed labels: {allowed_labels}\n"
            "Title:\n{title_text}\n\n"
            "Abstract:\n{abstract_text}\n\n"
            "Return strict JSON: {\"article_type\":\"\",\"confidence\":0.0,\"reason\":\"\"}"
        )
