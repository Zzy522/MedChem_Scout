from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from medchem_scout.agents.iupac_extractor_agent import IUPACExtractorAgent
from medchem_scout.clients.llm_client import QwenLLMClient
from medchem_scout.config.settings import Settings
from medchem_scout.core.prompt_loader import PromptLoader
from medchem_scout.core.schemas import DocumentBlock


def _load_blocks(parse_output_path: Path) -> list[DocumentBlock]:
    payload = json.loads(parse_output_path.read_text(encoding="utf-8"))

    artifact = payload.get("parse_artifact", {})
    blocks = artifact.get("layout_blocks", []) if isinstance(artifact, dict) else []
    if not blocks:
        blocks = payload.get("layout_blocks", [])
    if not blocks:
        blocks = payload.get("parsed_document", {}).get("blocks", [])

    return [DocumentBlock.model_validate(item) for item in blocks if isinstance(item, dict)]


def _parse_page_selector(expr: str) -> set[int]:
    pages: set[int] = set()
    if not expr.strip():
        return pages

    for token in expr.split(","):
        token = token.strip()
        if not token:
            continue
        if "-" in token:
            start_str, end_str = token.split("-", 1)
            start, end = int(start_str), int(end_str)
            if start > end:
                start, end = end, start
            for p in range(start, end + 1):
                pages.add(p)
            continue
        pages.add(int(token))
    return pages


def main() -> None:
    parser = argparse.ArgumentParser(description="Debug IUPAC extraction from 02_parse_layout_output.json")
    parser.add_argument("parse_output", help="Path to 02_parse_layout_output.json")
    parser.add_argument(
        "--output",
        default=None,
        help="Output JSON path. Default: same directory as parse file with iupac_extraction_output.json",
    )
    parser.add_argument("--max-sections", type=int, default=24, help="Maximum split sections sent to LLM")
    parser.add_argument(
        "--page-index",
        default="",
        help="Optional page selector, e.g. 28 or 27,28 or 27-30",
    )
    parser.add_argument(
        "--page-window",
        type=int,
        default=0,
        help="Include neighbor pages around selected pages, e.g. 1 means +/-1",
    )
    parser.add_argument(
        "--max-chars",
        type=int,
        default=8000,
        help="Maximum characters per candidate section sent to LLM",
    )
    args = parser.parse_args()

    parse_output_path = Path(args.parse_output)
    if not parse_output_path.exists():
        raise FileNotFoundError(f"parse output not found: {parse_output_path}")

    settings = Settings()
    if not settings.dashscope_api_key:
        raise RuntimeError("DASHSCOPE_API_KEY is missing. Cannot run LLM extraction.")

    prompt_file = Path(__file__).resolve().parents[1] / "medchem_scout" / "prompts" / "extraction_prompts.yaml"
    prompt_loader = PromptLoader(prompt_file)
    llm_client = QwenLLMClient(settings)
    agent = IUPACExtractorAgent(llm_client=llm_client, prompt_loader=prompt_loader)

    blocks = _load_blocks(parse_output_path)
    selected = _parse_page_selector(args.page_index)
    if selected:
        expanded: set[int] = set(selected)
        window = max(args.page_window, 0)
        if window > 0:
            for p in list(selected):
                for q in range(p - window, p + window + 1):
                    if q > 0:
                        expanded.add(q)
        blocks = [b for b in blocks if b.page_index in expanded]
        print(json.dumps({"selected_pages": sorted(expanded), "filtered_blocks": len(blocks)}, ensure_ascii=False))

    result = agent.run(
        blocks=blocks,
        max_sections=max(args.max_sections, 1),
        max_section_chars=max(args.max_chars, 1200),
    )

    output_path = Path(args.output) if args.output else parse_output_path.parent / "iupac_extraction_output.json"
    output_path = output_path.resolve()
    output_path.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")

    print(
        json.dumps(
            {
                "records": len(result.get("records", [])),
                "warnings": len(result.get("warnings", [])),
                "section_count": result.get("section_count", 0),
                "used_sections": result.get("used_sections", 0),
                "output_path": str(output_path),
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
