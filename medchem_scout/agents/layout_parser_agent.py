from __future__ import annotations

from pathlib import Path
from typing import Callable

from medchem_scout.clients.mineru_client import MinerUClient
from medchem_scout.clients.paddleocr_vl_client import PaddleOCRVLClient
from medchem_scout.config.settings import Settings
from medchem_scout.core.schemas import ParsedDocument


class LayoutParserAgent:
    def __init__(
        self,
        settings: Settings,
        quiet: bool = False,
        should_abort: Callable[[], bool] | None = None,
        progress_hook: Callable[[dict], None] | None = None,
        resume_jobs: bool = False,
    ):
        self.settings = settings
        self.quiet = quiet
        self.should_abort = should_abort
        self.paddle_client = PaddleOCRVLClient(settings, should_abort=should_abort, progress_hook=progress_hook, resume_jobs=resume_jobs)
        self.mineru_client = MinerUClient(settings, quiet=quiet, should_abort=should_abort, progress_hook=progress_hook, resume_jobs=resume_jobs)

    def run(self, pdf_path: Path, backend: str, run_dir: Path) -> ParsedDocument:
        backend = backend.lower().strip()
        if backend == "paddleocr_vl":
            return self.paddle_client.parse_pdf(
                pdf_path=pdf_path, run_dir=run_dir, should_abort=self.should_abort
            )
        if backend == "mineru":
            return self.mineru_client.parse_pdf(
                pdf_path=pdf_path, run_dir=run_dir, should_abort=self.should_abort
            )
        raise ValueError(f"Unsupported backend: {backend}")
