from __future__ import annotations

import argparse
import json

from medchem_scout.graph.workflow import run_pipeline


def main() -> None:
    parser = argparse.ArgumentParser(description="MedChem_Scout LangGraph pipeline")
    parser.add_argument("pdf", help="Input PDF path or URL")
    parser.add_argument(
        "--backend",
        default=None,
        choices=["paddleocr_vl", "mineru"],
        help="PDF parser backend",
    )
    parser.add_argument("--output-root", default=None, help="Run output root directory")
    parser.add_argument(
        "--mode",
        default="binding_only",
        choices=["parse_only", "binding_only", "full"],
        help="Pipeline mode for stepwise validation",
    )
    args = parser.parse_args()

    result = run_pipeline(
        pdf_path=args.pdf,
        backend=args.backend,
        output_root=args.output_root,
        mode=args.mode,
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
