from __future__ import annotations

import operator
from typing import Annotated, Any, TypedDict


class AgentState(TypedDict, total=False):
    run_id: str
    pdf_path: str
    backend: str
    mode: str
    run_dir: str
    journal_family: str
    article_type: str
    classification_confidence: float
    classification_evidence: dict[str, Any]
    route_decision: dict[str, Any]

    # Page scope (computed before parallel fork, shared by bind + activity)
    activity_pages: list[int]
    iupac_pages: list[int]
    iupac_skip: bool

    # Supporting-information text blocks and page ranges
    si_blocks_path: str
    si_iupac_pages: list[int]

    parsed_document: dict[str, Any]
    parse_artifact: dict[str, Any]
    layout_blocks: Annotated[list[dict[str, Any]], operator.add]

    activity_records: Annotated[list[dict[str, Any]], operator.add]
    compounds: Annotated[list[dict[str, Any]], operator.add]

    warnings: Annotated[list[str], operator.add]

    final_payload: dict[str, Any]
    output_path: str
    trace_summary_path: str
