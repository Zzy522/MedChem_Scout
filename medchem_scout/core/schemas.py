from __future__ import annotations

import uuid
from datetime import datetime
from typing import Any, Dict, List, Optional

from pydantic import BaseModel, Field


class BBox(BaseModel):
    x0: float
    y0: float
    x1: float
    y1: float
    page: int


class DocumentBlock(BaseModel):
    block_id: str = Field(default_factory=lambda: uuid.uuid4().hex[:12])
    page_index: int
    block_type: str = "paragraph"
    text: str = ""
    bbox: Optional[BBox] = None
    source_backend: str = ""
    raw_payload: Dict[str, Any] = Field(default_factory=dict)


class ParsedDocument(BaseModel):
    parser_backend: str
    pages: int = 0
    blocks: List[DocumentBlock] = Field(default_factory=list)
    raw_payload: Dict[str, Any] = Field(default_factory=dict)
    warnings: List[str] = Field(default_factory=list)


class MassCheck(BaseModel):
    found_mz: float
    adduct: str
    calculated_m: float
    error_ppm: float


class Verification(BaseModel):
    status: str = "Pending"
    method: str = "Not verified"
    mass_check: Optional[MassCheck] = None


class ActivityRecord(BaseModel):
    header: str = "TARGET_ONLY"
    compound_id: str = ""
    compound_name: str = ""
    target: str = ""
    value: Optional[float] = Field(default=None, exclude=True)
    unit: str = ""
    context: str = ""
    page_index: Optional[int] = None

    metric_name: str = ""
    original_sentence: str = ""
    extracted_value: str = ""
    notes: str = ""
    recruiting_protein: str = ""
    cell_type: str = ""


class CompoundRecord(BaseModel):
    compound_id: str
    compound_name: str = ""
    smiles: str = ""
    verification: Verification = Field(default_factory=Verification)
    activities: List[ActivityRecord] = Field(default_factory=list)
    remarks: str = ""
    # IUPAC provenance: main / si / both / empty, indicating which documents contain the name.
    iupac_source: str = ""
    structure_candidates: List[Dict[str, Any]] = Field(default_factory=list)
    structure_resolution_history: List[Dict[str, Any]] = Field(default_factory=list)
    smiles_by_source: Dict[str, Any] = Field(default_factory=dict)
    smiles_before_csv: str = ""
    smiles_status: str = ""
    verification_before_csv: Dict[str, Any] = Field(default_factory=dict)
    review_flags: List[str] = Field(default_factory=list)


class StepTraceRecord(BaseModel):
    step_index: int
    step_name: str
    started_at: datetime
    finished_at: datetime
    duration_ms: float
    status: str
    input_file: str
    output_file: str
    error: str = ""


class PipelineResult(BaseModel):
    run_id: str
    backend: str
    created_at: datetime = Field(default_factory=datetime.utcnow)
    compounds: List[CompoundRecord] = Field(default_factory=list)
    warnings: List[str] = Field(default_factory=list)
    traces: List[StepTraceRecord] = Field(default_factory=list)
