from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any

import requests

from medchem_scout.clients.llm_client import QwenLLMClient
from medchem_scout.core.prompt_loader import PromptLoader
from medchem_scout.core.schemas import DocumentBlock

logger = logging.getLogger(__name__)


class SmilesBackfillAgent:
    """After merge, backfill SMILES for compounds that have activity data but missing SMILES.

    Three strategies:
      A) Targeted IUPAC extraction within ±1 page of activity source (in IUPAC scope)
      B) PubChem lookup by name for tool compounds (LLM-classified)
      C) Skip (paper-internal indices with no PubChem entry)

    Anti-loop guarantee: every LLM/HTTP call runs exactly once per pipeline run.
    No retries, no recursion, no feedback loops.
    """

    # Treat placeholders such as NA, N/A and PENDING as empty SMILES.
    _SMILES_PLACEHOLDERS: frozenset[str] = frozenset({"NA", "N/A", "NONE", "NULL", "PENDING", "TBD"})

    def __init__(
        self,
        llm_client: QwenLLMClient,
        prompt_loader: PromptLoader,
    ):
        self.llm_client = llm_client
        self.prompt_loader = prompt_loader

    # ------------------------------------------------------------------
    # Public entry point
    # ------------------------------------------------------------------
    def run(
        self,
        final_compounds: list[dict[str, Any]],
        layout_blocks: list[dict[str, Any]],
        iupac_pages: list[int],
        si_iupac_pages: list[int],
        si_blocks_path: str,
    ) -> dict[str, Any]:
        """
        Returns:
          {
            "compounds": [...],          # updated compound list
            "backfill_diagnostics": {...}
          }
        """
        main_set = set(iupac_pages or [])
        si_set = set(si_iupac_pages or [])

        # ── Step 1: collect candidates ──
        candidates = self._collect_missing_smiles_candidates(final_compounds)
        if not candidates:
            return {
                "compounds": final_compounds,
                "backfill_diagnostics": {"total_missing": 0, "backfilled": 0, "details": []},
            }

        diagnostics: dict[str, Any] = {
            "total_missing": len(candidates),
            "backfilled_iupac": 0,
            "backfilled_pubchem": 0,
            "still_missing": len(candidates),
            "iupac_llm_calls": 0,
            "classify_llm_call": False,
            "details": [],
        }

        # ── Step 2: classify into strategy groups ──
        strategy_a_main: list[dict[str, Any]] = []
        strategy_a_si: list[dict[str, Any]] = []
        strategy_bc: list[dict[str, Any]] = []

        for cand in candidates:
            page = cand.get("activity_page")
            is_iupac = cand.get("iupac_sourced", False)
            iupac_pgs = set(cand.get("iupac_pages", []))

            if is_iupac:
                # Type A comes from the IUPAC route: force Strategy A and revisit its IUPAC pages.
                # Determine main versus SI by intersecting iupac_pages with si_set.
                if iupac_pgs & si_set and not (iupac_pgs & main_set):
                    cand["source"] = "si"
                    strategy_a_si.append(cand)
                else:
                    cand["source"] = "main"
                    strategy_a_main.append(cand)
            elif page is not None and page in main_set:
                # Type B occurs only in activity records, with activity_page inside the main IUPAC range.
                cand["source"] = "main"
                strategy_a_main.append(cand)
            elif page is not None and page in si_set:
                # Type B occurs only in activity records, with activity_page inside the SI IUPAC range.
                cand["source"] = "si"
                strategy_a_si.append(cand)
            else:
                # Type B outside every IUPAC range uses Strategy B/C.
                strategy_bc.append(cand)

        # ── Step 3a: Strategy A — main text targeted IUPAC ──
        if strategy_a_main and layout_blocks:
            self._execute_strategy_a(
                candidates=strategy_a_main,
                doc_blocks=[DocumentBlock.model_validate(b) for b in layout_blocks],
                page_range=main_set,
                source_label="main",
                diagnostics=diagnostics,
                final_compounds=final_compounds,
            )

        # ── Step 3b: Strategy A — SI targeted IUPAC ──
        if strategy_a_si and si_blocks_path:
            try:
                si_raw = json.loads(Path(si_blocks_path).read_text(encoding="utf-8"))
                si_cfg = si_raw if isinstance(si_raw, list) else si_raw.get("blocks", [])
                si_doc_blocks = [DocumentBlock.model_validate(b) for b in si_cfg]
                self._execute_strategy_a(
                    candidates=strategy_a_si,
                    doc_blocks=si_doc_blocks,
                    page_range=si_set,
                    source_label="si",
                    diagnostics=diagnostics,
                    final_compounds=final_compounds,
                )
            except Exception as exc:
                logger.warning("smiles_backfill: failed to load SI blocks: %s", exc)
                diagnostics["details"].append(
                    {"strategy": "A_si", "error": str(exc)}
                )

        # Step 3c: append Strategy A failures to Strategy B/C.
        # Candidates whose targeted IUPAC extraction failed, such as named leads without an IUPAC name in the text,
        # fall back to Strategy B/C for PubChem name-to-SMILES lookup.
        _unbackfilled_in_a: list[dict[str, Any]] = []
        for cand in strategy_a_main + strategy_a_si:
            idx = cand.get("compound_index")
            if idx is None or idx >= len(final_compounds):
                continue
            existing = str(final_compounds[idx].get("smiles", "") or "").strip()
            if not existing:
                _unbackfilled_in_a.append(cand)

        if _unbackfilled_in_a:
            strategy_bc.extend(_unbackfilled_in_a)
            diagnostics["strategy_a_fallback_to_bc"] = len(_unbackfilled_in_a)

        # ── Step 4: Strategy B/C — LLM classify + PubChem ──
        if strategy_bc:
            self._execute_strategy_bc(
                candidates=strategy_bc,
                diagnostics=diagnostics,
                final_compounds=final_compounds,
            )

        # ── Update still_missing count ──
        still_missing = sum(
            1 for c in final_compounds
            if (
                str(c.get("smiles", "") or "").strip().upper() in self._SMILES_PLACEHOLDERS
                or not str(c.get("smiles", "") or "").strip()
            )
            and len(c.get("activities", []) if isinstance(c.get("activities", []), list) else []) > 0
        )
        diagnostics["still_missing"] = still_missing

        return {
            "compounds": final_compounds,
            "backfill_diagnostics": diagnostics,
        }

    # ------------------------------------------------------------------
    # Step 1: Collect candidates
    # ------------------------------------------------------------------
    def _collect_missing_smiles_candidates(
        self, compounds: list[dict[str, Any]]
    ) -> list[dict[str, Any]]:
        candidates: list[dict[str, Any]] = []
        for idx, c in enumerate(compounds):
            smiles_raw = str(c.get("smiles", "") or "").strip()
            if smiles_raw.upper() in self._SMILES_PLACEHOLDERS:
                smiles_raw = ""
            activities = c.get("activities", [])
            if smiles_raw or not activities:
                continue
            # get activity page from first activity record
            page = None
            for a in activities:
                if isinstance(a, dict) and a.get("page_index") is not None:
                    try:
                        page = int(a["page_index"])
                    except (ValueError, TypeError):
                        pass
                    if page is not None:
                        break

            # compound name (for targeted extraction / pubchem lookup)
            cid = str(c.get("compound_id", "") or "").strip()

            # Always extract the real chemical name from activities (e.g., "SD-36")
            chem_name = ""
            for a in activities:
                aname = str(a.get("compound_name", "") or "").strip()
                if aname:
                    chem_name = aname
                    break

            # name: used for IUPAC text search (Strategy A) — prefer compound_id
            name = cid if (cid and cid != "UNASSIGNED") else (chem_name or "")

            # pubchem_name: real chemical name for PubChem query and LLM classification
            pubchem_name = chem_name if chem_name else name

            candidates.append({
                "compound_index": idx,
                "compound_id": cid,
                "compound_name": name,
                "pubchem_name": pubchem_name,
                "activity_page": page,
                "iupac_sourced": c.get("iupac_sourced", False),
                "iupac_pages": c.get("iupac_pages", []),
            })
        return candidates

    # ------------------------------------------------------------------
    # Step 3: Strategy A — Targeted IUPAC Extraction
    # ------------------------------------------------------------------
    def _execute_strategy_a(
        self,
        candidates: list[dict[str, Any]],
        doc_blocks: list[DocumentBlock],
        page_range: set[int],
        source_label: str,
        diagnostics: dict[str, Any],
        final_compounds: list[dict[str, Any]],
    ) -> None:
        if not candidates:
            return

        # Guard: if IUPAC page_range is empty (no IUPAC scope defined),
        # targeted IUPAC extraction is meaningless.  Do NOT send non-IUPAC
        # pages to the LLM or compute search ranges based on activity pages.
        if not page_range:
            diagnostics["details"].append({
                "strategy": f"A_{source_label}",
                "compound_ids": [c["compound_id"] for c in candidates],
                "error": "empty iupac page_range – skipping Strategy A",
            })
            # Candidates routed here in error will fall back to Strategy B/C
            # via the caller's fallback logic in run().
            return

        # 3a: compute search page ranges per candidate
        for cand in candidates:
            page = cand.get("activity_page")
            is_iupac = cand.get("iupac_sourced", False)
            iupac_pgs = set(cand.get("iupac_pages", []))

            if is_iupac and iupac_pgs:
                # Type A from the IUPAC route searches within +/-1 page of the IUPAC source page.
                search_pages = set()
                for p in iupac_pgs:
                    for dp in range(-1, 2):
                        sp = p + dp
                        if sp in page_range:
                            search_pages.add(sp)
                if search_pages:
                    cand["search_min"] = min(search_pages)
                    cand["search_max"] = max(search_pages)
                else:
                    # If the IUPAC source page lies outside page_range, search all IUPAC pages.
                    cand["search_min"] = min(page_range)
                    cand["search_max"] = max(page_range)
            elif page is not None:
                # Type B found only in activities searches within +/-1 page of activity_page, as before.
                cand["search_min"] = max(min(page_range), page - 1)
                cand["search_max"] = min(max(page_range), page + 1)
            else:
                # Without activity_page, search all IUPAC pages.
                cand["search_min"] = min(page_range)
                cand["search_max"] = max(page_range)

        # 3b: merge overlapping ranges into batches
        batches = self._merge_overlapping_ranges(candidates)

        # 3c: for each batch, extract text + call LLM
        for batch in batches:
            batch_candidates = batch["candidates"]
            batch_min = batch["page_min"]
            batch_max = batch["page_max"]
            batch_pages = set(range(batch_min, batch_max + 1))

            # build text from filtered blocks
            batch_blocks = [
                b for b in doc_blocks
                if (b.page_index or 0) in batch_pages
            ]
            if not batch_blocks:
                diag_item = {
                    "strategy": f"A_{source_label}",
                    "compound_ids": [c["compound_id"] for c in batch_candidates],
                    "page_range": [batch_min, batch_max],
                    "error": "no blocks in page range",
                }
                diagnostics["details"].append(diag_item)
                continue

            batch_text = "\n\n".join(b.text for b in batch_blocks if b.text)
            if not batch_text.strip():
                diag_item = {
                    "strategy": f"A_{source_label}",
                    "compound_ids": [c["compound_id"] for c in batch_candidates],
                    "page_range": [batch_min, batch_max],
                    "error": "empty text in page range",
                }
                diagnostics["details"].append(diag_item)
                continue

            # 3d: single LLM call for this batch
            diagnostics["iupac_llm_calls"] += 1
            extracted = self._llm_targeted_iupac(batch_text, batch_candidates)

            if not extracted:
                diag_item = {
                    "strategy": f"A_{source_label}",
                    "compound_ids": [c["compound_id"] for c in batch_candidates],
                    "page_range": [batch_min, batch_max],
                    "result": "no iupac found",
                }
                diagnostics["details"].append(diag_item)
                continue

            # 3e: convert IUPAC → SMILES via PubChem
            backfilled = 0
            for row in extracted:
                target_cid = str(row.get("compound_id", "") or "").strip()
                iupac_name = str(row.get("iupac_name", "") or "").strip()
                if not iupac_name:
                    continue

                smiles = self._pubchem_iupac_to_smiles(iupac_name)
                if not smiles:
                    continue

                # match back to candidate
                for cand in batch_candidates:
                    if cand["compound_id"] == target_cid:
                        idx = cand["compound_index"]
                        final_compounds[idx]["smiles"] = smiles
                        final_compounds[idx]["verification"] = {
                            "status": "Medium-Confidence",
                            "method": f"backfill:targeted_iupac:{source_label}",
                        }
                        backfilled += 1
                        break
                else:
                    # try match by compound_name
                    for cand in batch_candidates:
                        if cand["compound_name"] and (row.get("compound_name") or "").strip() == cand["compound_name"]:
                            idx = cand["compound_index"]
                            final_compounds[idx]["smiles"] = smiles
                            final_compounds[idx]["verification"] = {
                                "status": "Medium-Confidence",
                                "method": f"backfill:targeted_iupac:{source_label}",
                            }
                            backfilled += 1
                            break

            diagnostics["backfilled_iupac"] += backfilled

            diag_item = {
                "strategy": f"A_{source_label}",
                "compound_ids": [c["compound_id"] for c in batch_candidates],
                "page_range": [batch_min, batch_max],
                "backfilled": backfilled,
            }
            diagnostics["details"].append(diag_item)

    @staticmethod
    def _merge_overlapping_ranges(
        candidates: list[dict[str, Any]],
    ) -> list[dict[str, Any]]:
        """Merge candidates with overlapping search page ranges into batches.

        Returns list of {page_min, page_max, candidates}.
        """
        if not candidates:
            return []
        # sort by search_min
        sorted_cands = sorted(candidates, key=lambda c: c["search_min"])
        batches: list[dict[str, Any]] = []
        current = {
            "page_min": sorted_cands[0]["search_min"],
            "page_max": sorted_cands[0]["search_max"],
            "candidates": [sorted_cands[0]],
        }
        for cand in sorted_cands[1:]:
            smin, smax = cand["search_min"], cand["search_max"]
            if smin <= current["page_max"] + 1:
                # overlapping or adjacent → merge
                current["page_max"] = max(current["page_max"], smax)
                current["candidates"].append(cand)
            else:
                batches.append(current)
                current = {
                    "page_min": smin,
                    "page_max": smax,
                    "candidates": [cand],
                }
        batches.append(current)
        return batches

    def _llm_targeted_iupac(
        self, text: str, candidates: list[dict[str, Any]]
    ) -> list[dict[str, Any]]:
        """Single LLM call to extract IUPAC names for specific target compounds."""
        target_desc = "\n".join(
            f"  - compound_id={c['compound_id']}"
            + (f", compound_name={c['compound_name']}" if c.get("compound_name") else "")
            for c in candidates
        )
        prompt_template = self.prompt_loader.get(
            "SMILES_BACKFILL_IUPAC_PROMPT",
            default=(
                "Extract IUPAC names for these target compounds: {target_compounds}\n"
                "Return JSON with columns: compound_id, compound_name, iupac_name, formula, mz_name, mz, adduct"
            ),
        )
        prompt = prompt_template.replace("{target_compounds}", target_desc)
        prompt = prompt + "\n\nSection text:\n" + text[:8000]

        try:
            result = self.llm_client.ask_json(
                prompt=prompt,
                system_prompt="You are a precise chemical information extraction assistant. Extract only IUPAC names for the specified target compounds.",
                temperature=0.0,
            )
        except Exception as exc:
            logger.warning("smiles_backfill: targeted IUPAC LLM call failed: %s", exc)
            return []

        if not isinstance(result, dict):
            return []

        rows = result.get("rows", [])
        if not isinstance(rows, list):
            return []

        columns = result.get("columns", [])
        if not isinstance(columns, list):
            return rows  # legacy format

        # Normalize columns+rows to dicts
        out: list[dict[str, Any]] = []
        for row in rows:
            if not isinstance(row, list):
                if isinstance(row, dict):
                    out.append(row)
                continue
            d: dict[str, Any] = {}
            for i, col in enumerate(columns):
                if i < len(row):
                    d[str(col)] = row[i]
            out.append(d)
        return out

    def _pubchem_iupac_to_smiles(self, iupac_name: str) -> str:
        """Convert IUPAC name to CanonicalSMILES via PubChem."""
        name = (iupac_name or "").strip()
        if not name:
            return ""
        try:
            url = (
                "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
                f"{requests.utils.quote(name)}/property/CanonicalSMILES/JSON"
            )
            resp = requests.get(url, timeout=15)
            if resp.status_code != 200:
                return ""
            payload = resp.json()
            props = payload.get("PropertyTable", {}).get("Properties", [])
            if not props:
                return ""
            p = props[0]
            # PubChem may return ConnectivitySMILES instead of CanonicalSMILES
            # for some compounds (e.g. CID 7616033 / H-151)
            return str(
                p.get("CanonicalSMILES", "")
                or p.get("ConnectivitySMILES", "")
                or p.get("IsomericSMILES", "")
                or ""
            ).strip()
        except Exception as exc:
            logger.warning("PubChem IUPAC lookup failed for '%s': %s", name, exc)
            return ""

    # ------------------------------------------------------------------
    # Step 4: Strategy B/C — LLM classify + PubChem
    # ------------------------------------------------------------------
    def _execute_strategy_bc(
        self,
        candidates: list[dict[str, Any]],
        diagnostics: dict[str, Any],
        final_compounds: list[dict[str, Any]],
    ) -> None:
        if not candidates:
            return

        # 4a: single LLM call to classify
        diagnostics["classify_llm_call"] = True
        classification = self._llm_classify_compounds(candidates)

        pubchem_candidates: list[dict[str, Any]] = []
        for cand in candidates:
            info = classification.get(cand["compound_id"], {"action": "skip"})
            action = info["action"]
            if action == "pubchem":
                # Store LLM-recommended query name on the candidate
                cand["_pubchem_query_name"] = info.get("pubchem_query_name", "")
                pubchem_candidates.append(cand)
            else:
                diagnostics["details"].append({
                    "strategy": "BC",
                    "compound_id": cand["compound_id"],
                    "pubchem_name": cand.get("pubchem_name", ""),
                    "action": "skip",
                    "reason": info.get("reason", "LLM classified as paper-internal"),
                })

        # 4b: query PubChem by name
        if not pubchem_candidates:
            return

        backfilled = 0
        for cand in pubchem_candidates:
            # Priority: LLM-recommended name > activity real name > compound_name > compound_id
            name = (
                cand.pop("_pubchem_query_name", "")
                or cand.get("pubchem_name", "")
                or cand.get("compound_name", "")
                or cand.get("compound_id", "")
            )
            if not name:
                continue
            smiles = self._pubchem_name_to_smiles(name)
            if smiles:
                idx = cand["compound_index"]
                final_compounds[idx]["smiles"] = smiles
                final_compounds[idx]["verification"] = {
                    "status": "Medium-Confidence",
                    "method": "backfill:pubchem_by_name",
                }
                backfilled += 1
                diagnostics["details"].append({
                    "strategy": "BC",
                    "compound_id": cand["compound_id"],
                    "pubchem_query_name": name,
                    "action": "pubchem",
                    "result": "found",
                })
            else:
                diagnostics["details"].append({
                    "strategy": "BC",
                    "compound_id": cand["compound_id"],
                    "pubchem_query_name": name,
                    "action": "pubchem",
                    "result": "not_found",
                })

        diagnostics["backfilled_pubchem"] += backfilled

    def _llm_classify_compounds(
        self, candidates: list[dict[str, Any]]
    ) -> dict[str, dict[str, str]]:
        """Single LLM call to classify: pubchem vs skip + pubchem_query_name.

        Returns {compound_id: {action, pubchem_query_name, reason}}.
        pubchem_query_name is the name LLM recommends for PubChem lookup.
        """
        # Build compound_list showing the real pubchem_name so LLM sees "SD-36" not "7"
        compound_list = "\n".join(
            f"  - compound_id={c['compound_id']}"
            + (
                f", compound_name={c['pubchem_name']}"
                if c.get("pubchem_name") and c.get("pubchem_name") != c.get("compound_id")
                else (f", compound_name={c['compound_name']}" if c.get("compound_name") and c.get("compound_name") != c.get("compound_id") else "")
            )
            for c in candidates
        )
        prompt_template = self.prompt_loader.get(
            "COMPOUND_CLASSIFY_PROMPT",
            default=(
                "Classify compounds: pubchem or skip.\n"
                "Compounds: {compound_list}\n"
                "Return JSON with columns: compound_id, compound_name, action, pubchem_query_name, reason"
            ),
        )
        prompt = prompt_template.replace("{compound_list}", compound_list)

        try:
            result = self.llm_client.ask_json(
                prompt=prompt,
                system_prompt="You are a medicinal chemistry expert classifying compounds.",
                temperature=0.0,
            )
        except Exception as exc:
            logger.warning("smiles_backfill: classify LLM call failed: %s", exc)
            return {}

        if not isinstance(result, dict):
            return {}

        rows = result.get("rows", [])
        if not isinstance(rows, list):
            return {}

        columns = result.get("columns", [])
        classification: dict[str, dict[str, str]] = {}
        for row in rows:
            if isinstance(row, dict):
                cid = str(row.get("compound_id", "") or "").strip()
                action = str(row.get("action", "") or "").strip().lower()
                query_name = str(row.get("pubchem_query_name", "") or "").strip()
                reason = str(row.get("reason", "") or "").strip()
                if cid and action in ("pubchem", "skip"):
                    classification[cid] = {
                        "action": action,
                        "pubchem_query_name": query_name,
                        "reason": reason,
                    }
            elif isinstance(row, list) and isinstance(columns, list):
                d = {}
                for i, col in enumerate(columns):
                    if i < len(row):
                        d[str(col)] = str(row[i]) if row[i] is not None else ""
                cid = d.get("compound_id", "").strip()
                action = d.get("action", "").strip().lower()
                query_name = d.get("pubchem_query_name", "").strip()
                reason = d.get("reason", "").strip()
                if cid and action in ("pubchem", "skip"):
                    classification[cid] = {
                        "action": action,
                        "pubchem_query_name": query_name,
                        "reason": reason,
                    }
        return classification

    def _pubchem_name_to_smiles(self, name: str) -> str:
        """Query PubChem by common name (e.g. H-151, SP-23)."""
        name = (name or "").strip()
        if not name:
            return ""
        try:
            url = (
                "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
                f"{requests.utils.quote(name)}/property/CanonicalSMILES/JSON"
            )
            resp = requests.get(url, timeout=10)
            if resp.status_code != 200:
                # 404 PUGREST.NotFound -> ignore
                return ""
            payload = resp.json()
            props = payload.get("PropertyTable", {}).get("Properties", [])
            if not props:
                return ""
            p = props[0]
            # PubChem may return ConnectivitySMILES instead of CanonicalSMILES
            # for some compounds (e.g. CID 7616033 / H-151)
            return str(
                p.get("CanonicalSMILES", "")
                or p.get("ConnectivitySMILES", "")
                or p.get("IsomericSMILES", "")
                or ""
            ).strip()
        except Exception as exc:
            logger.warning("PubChem name lookup failed for '%s': %s", name, exc)
            return ""
