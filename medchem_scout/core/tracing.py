from __future__ import annotations

import json
import logging
import time
from datetime import datetime
from pathlib import Path
from typing import Any, Callable

from pydantic import BaseModel

from .schemas import StepTraceRecord

logger = logging.getLogger(__name__)


class PipelineTracer:
    def __init__(self, run_dir: Path, enable_dump: bool = True, quiet: bool = False):
        self.run_dir = Path(run_dir)
        self.enable_dump = enable_dump
        self.quiet = quiet
        self.steps_dir = self.run_dir / "steps"
        self.steps_dir.mkdir(parents=True, exist_ok=True)
        self.records: list[StepTraceRecord] = []
        self._step_index = 0

    def _jsonable(self, obj: Any) -> Any:
        if isinstance(obj, BaseModel):
            return obj.model_dump(mode="json")
        if isinstance(obj, Path):
            return str(obj)
        if isinstance(obj, dict):
            return {str(k): self._jsonable(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [self._jsonable(v) for v in obj]
        if isinstance(obj, tuple):
            return [self._jsonable(v) for v in obj]
        if isinstance(obj, (str, int, float, bool)) or obj is None:
            return obj
        return str(obj)

    def _write_json(self, path: Path, payload: Any) -> None:
        if not self.enable_dump:
            return
        path.write_text(
            json.dumps(self._jsonable(payload), ensure_ascii=False, indent=2),
            encoding="utf-8",
        )

    def execute(self, step_name: str, input_payload: Any, fn: Callable[[], Any]) -> Any:
        self._step_index += 1
        idx = self._step_index
        input_file = self.steps_dir / f"{idx:02d}_{step_name}_input.json"
        output_file = self.steps_dir / f"{idx:02d}_{step_name}_output.json"

        self._write_json(input_file, input_payload)

        t0 = time.perf_counter()
        started_at = datetime.utcnow()
        status = "success"
        error = ""
        output_payload: Any = {}

        try:
            output_payload = fn()
            return output_payload
        except Exception as exc:
            status = "failed"
            error = str(exc)
            output_payload = {"error": error}
            raise
        finally:
            finished_at = datetime.utcnow()
            duration_ms = round((time.perf_counter() - t0) * 1000, 3)
            self._write_json(output_file, output_payload)

            record = StepTraceRecord(
                step_index=idx,
                step_name=step_name,
                started_at=started_at,
                finished_at=finished_at,
                duration_ms=duration_ms,
                status=status,
                input_file=str(input_file),
                output_file=str(output_file),
                error=error,
            )
            self.records.append(record)
            if not self.quiet:
                logger.info("[STEP] %s | %s | %.3f ms", step_name, status, duration_ms)

    def finalize(self, extra: dict[str, Any] | None = None) -> Path:
        summary = {
            "generated_at": datetime.utcnow().isoformat(),
            "total_steps": len(self.records),
            "total_duration_ms": round(sum(r.duration_ms for r in self.records), 3),
            "steps": [r.model_dump(mode="json") for r in self.records],
            "extra": extra or {},
        }
        summary_path = self.run_dir / "trace_summary.json"
        summary_path.write_text(
            json.dumps(summary, ensure_ascii=False, indent=2),
            encoding="utf-8",
        )
        return summary_path
