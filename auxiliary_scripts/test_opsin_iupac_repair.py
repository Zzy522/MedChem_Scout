from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from medchem_scout.clients.llm_client import QwenLLMClient
from medchem_scout.clients.opsin_client import OpsinClient
from medchem_scout.config.settings import Settings
from medchem_scout.core.prompt_loader import PromptLoader
from examples.opsin_test import JAR_NAME, ensure_opsin_jar


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Test one-shot LLM repair for OPSIN input.txt")
    parser.add_argument(
        "--input-txt",
        default="runs/20260414_210213_490/steps/input.txt",
        help="Path to OPSIN input.txt (one IUPAC per line)",
    )
    parser.add_argument("--jar-path", default=JAR_NAME)
    parser.add_argument("--java-path", default="", help="Optional java executable path")
    parser.add_argument("--auto-download", action="store_true")
    parser.add_argument(
        "--prompt-file",
        default="medchem_scout/prompts/extraction_prompts.yaml",
        help="Prompt file containing OPSIN_REPAIR_PROMPT and OPSIN_REPAIR_FEW_SHOT_EXAMPLES",
    )
    parser.add_argument("--max-items", type=int, default=200, help="Max unresolved lines to repair")
    parser.add_argument(
        "--llm-timeout-seconds",
        type=float,
        default=120.0,
        help="Timeout per LLM repair request in seconds",
    )
    parser.add_argument(
        "--output-dir",
        default="",
        help="Output directory. Default: sibling folder of input.txt named opsin_repair_test",
    )
    parser.add_argument(
        "--write-back-output",
        default="",
        help="Optional output.txt write-back path. Default: <input_txt_dir>/output.txt",
    )
    return parser.parse_args()


def load_lines(path: Path) -> list[str]:
    return [x.strip() for x in path.read_text(encoding="utf-8", errors="ignore").splitlines()]


def write_lines_preserve_count(path: Path, lines: list[str]) -> None:
    if not lines:
        path.write_text("", encoding="utf-8")
        return
    # Keep trailing empty rows so OPSIN batch line numbers stay aligned.
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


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


def extract_repaired_iupac_name(response: Any) -> str:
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

    return _extract_first_cell_from_columns_rows(response=response, field="repaired_iupac_name")


def build_prompt(template: str, few_shot: str, original_iupac_name: str, opsin_error: str) -> str:
    payload = {
        "original_iupac_name": original_iupac_name,
        "opsin_error": opsin_error,
    }
    parts = [template.strip()]
    if few_shot.strip():
        parts.append("Few-shot examples:\n" + few_shot.strip())
    parts.append("Input:\n" + json.dumps(payload, ensure_ascii=False, indent=2))
    return "\n\n".join(parts)


def main() -> int:
    args = parse_args()

    input_txt = (PROJECT_ROOT / args.input_txt).resolve() if not Path(args.input_txt).is_absolute() else Path(args.input_txt)
    if not input_txt.exists():
        raise FileNotFoundError(f"input.txt not found: {input_txt}")

    if args.output_dir:
        output_dir = (PROJECT_ROOT / args.output_dir).resolve() if not Path(args.output_dir).is_absolute() else Path(args.output_dir)
    else:
        output_dir = (input_txt.parent / "opsin_repair_test").resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    if args.write_back_output:
        write_back_output = (
            (PROJECT_ROOT / args.write_back_output).resolve()
            if not Path(args.write_back_output).is_absolute()
            else Path(args.write_back_output)
        )
    else:
        write_back_output = (input_txt.parent / "output.txt").resolve()

    settings = Settings()
    if not settings.dashscope_api_key:
        raise RuntimeError("DASHSCOPE_API_KEY is missing")

    prompt_file = (PROJECT_ROOT / args.prompt_file).resolve() if not Path(args.prompt_file).is_absolute() else Path(args.prompt_file)
    prompt_loader = PromptLoader(prompt_file)
    template = prompt_loader.get("OPSIN_REPAIR_PROMPT", default="").strip()
    few_shot = prompt_loader.get("OPSIN_REPAIR_FEW_SHOT_EXAMPLES", default="").strip()
    if not template:
        raise RuntimeError("OPSIN_REPAIR_PROMPT is missing in prompt file")

    llm_client = QwenLLMClient(settings)

    jar_path = ensure_opsin_jar(Path(args.jar_path), auto_download=bool(args.auto_download))
    opsin_client = OpsinClient(timeout=30, jar_path=str(jar_path))

    output_txt = output_dir / "output.txt"
    before_output_txt = output_dir / "output_before.txt"
    code_before, stderr_before = opsin_client.run_batch_local(
        input_txt=input_txt,
        output_txt=before_output_txt,
        java_cmd=args.java_path,
    )
    if code_before != 0:
        raise RuntimeError(f"OPSIN before-repair run failed: {stderr_before}")

    original_names = load_lines(input_txt)
    before_smiles = load_lines(before_output_txt)

    # Strip trailing empty lines from OPSIN output (jar often appends one blank line)
    while before_smiles and not before_smiles[-1].strip():
        before_smiles.pop()

    while len(before_smiles) < len(original_names):
        before_smiles.append("")

    unresolved_idx_all = [i for i, s in enumerate(before_smiles) if not s.strip()]
    unresolved_idx = unresolved_idx_all[: max(0, args.max_items)]
    print(
        f"[opsin_repair] baseline complete: total={len(original_names)} unresolved={len(unresolved_idx_all)} "
        f"repair_attempted={len(unresolved_idx)}",
        flush=True,
    )

    attempts: list[dict[str, Any]] = []
    repaired_names: list[str] = []
    for k, i in enumerate(unresolved_idx, start=1):
        original = original_names[i] if i < len(original_names) else ""
        prompt = build_prompt(
            template=template,
            few_shot=few_shot,
            original_iupac_name=original,
            opsin_error=stderr_before or "OPSIN returned empty output for this line.",
        )

        t0 = time.perf_counter()
        print(
            f"[opsin_repair] LLM item {k}/{len(unresolved_idx)} line_no={i + 1} start",
            flush=True,
        )
        repaired = ""
        reason = ""
        try:
            resp = llm_client.ask_json(prompt=prompt, timeout=args.llm_timeout_seconds)
            if isinstance(resp, dict):
                repaired = extract_repaired_iupac_name(resp)
                reason = str(resp.get("reason", "") or "").strip()
        except Exception as exc:
            reason = f"llm_error:{exc}"
        elapsed = time.perf_counter() - t0
        print(
            f"[opsin_repair] LLM item {k}/{len(unresolved_idx)} line_no={i + 1} done "
            f"repaired_len={len(repaired)} elapsed_sec={elapsed:.2f}",
            flush=True,
        )

        attempts.append(
            {
                "line_no": i + 1,
                "original_iupac_name": original,
                "repaired_iupac_name": repaired,
                "reason": reason,
            }
        )
        repaired_names.append(repaired)

    repaired_input = output_dir / "input_repair.txt"
    repaired_output = output_dir / "output_repair.txt"
    stderr_after = ""
    repaired_smiles: list[str] = []
    if attempts:
        repaired_lines_in_order = [str(x.get("repaired_iupac_name", "") or "") for x in attempts]
        write_lines_preserve_count(repaired_input, repaired_lines_in_order)

        code_after, stderr_after = opsin_client.run_batch_local(
            input_txt=repaired_input,
            output_txt=repaired_output,
            java_cmd=args.java_path,
        )
        if code_after != 0:
            raise RuntimeError(f"OPSIN repaired run failed: {stderr_after}")
        repaired_smiles = load_lines(repaired_output)
        print(
            f"[opsin_repair] second OPSIN complete: repaired_input_lines={len(repaired_names)} "
            f"repaired_output_lines={len(repaired_smiles)}",
            flush=True,
        )
    else:
        repaired_input.write_text("", encoding="utf-8")
        repaired_output.write_text("", encoding="utf-8")
    resolved_after = 0
    merged_output = list(before_smiles)
    for idx, row in enumerate(attempts):
        rs = repaired_smiles[idx] if idx < len(repaired_smiles) else ""
        row["repaired_smiles"] = rs
        if rs.strip():
            line_idx = int(row.get("line_no", 1)) - 1
            if 0 <= line_idx < len(merged_output):
                merged_output[line_idx] = rs
                resolved_after += 1

    # Write merged output atomically so interrupted runs do not leave output.txt half-updated.
    tmp_output = output_dir / "output.txt.tmp"
    if merged_output:
        tmp_output.write_text("\n".join(merged_output) + "\n", encoding="utf-8")
    else:
        tmp_output.write_text("", encoding="utf-8")
    tmp_output.replace(output_txt)
    print(f"[opsin_repair] merged output written: {output_txt}", flush=True)

    write_back_preserved_existing = 0
    if write_back_output != output_txt:
        existing_write_back: list[str] = []
        if write_back_output.exists():
            existing_write_back = load_lines(write_back_output)

        write_back_merged: list[str] = []
        final_len = max(len(existing_write_back), len(merged_output))
        for i in range(final_len):
            new_val = merged_output[i] if i < len(merged_output) else ""
            old_val = existing_write_back[i] if i < len(existing_write_back) else ""
            if new_val.strip():
                write_back_merged.append(new_val)
            else:
                if old_val.strip():
                    write_back_preserved_existing += 1
                write_back_merged.append(old_val)

        write_back_output.parent.mkdir(parents=True, exist_ok=True)
        tmp_write_back = write_back_output.with_suffix(write_back_output.suffix + ".tmp")
        if write_back_merged:
            tmp_write_back.write_text("\n".join(write_back_merged) + "\n", encoding="utf-8")
        else:
            tmp_write_back.write_text("", encoding="utf-8")
        tmp_write_back.replace(write_back_output)
        print(
            f"[opsin_repair] write-back output updated: {write_back_output} "
            f"(preserved_existing={write_back_preserved_existing})",
            flush=True,
        )

    anomaly_rows: list[dict[str, Any]] = []
    attempt_map = {int(x.get("line_no", 0)): x for x in attempts}
    for i in unresolved_idx_all:
        line_no = i + 1
        if i < len(merged_output) and merged_output[i].strip():
            continue
        attempt = attempt_map.get(line_no, {})
        anomaly_rows.append(
            {
                "line_no": line_no,
                "iupac_name": original_names[i] if i < len(original_names) else "",
                "repaired_iupac_name": str(attempt.get("repaired_iupac_name", "") or ""),
                "opsin_error": stderr_before,
                "status": "iupac_abnormal_manual_review",
            }
        )

    attempts_path = output_dir / "opsin_repair_attempts.json"
    attempts_path.write_text(json.dumps({"records": attempts}, ensure_ascii=False, indent=2), encoding="utf-8")
    anomaly_path = output_dir / "opsin_iupac_anomaly_queue.json"
    anomaly_path.write_text(json.dumps({"records": anomaly_rows}, ensure_ascii=False, indent=2), encoding="utf-8")

    summary = {
        "input_txt": str(input_txt),
        "output_dir": str(output_dir),
        "before_total": len(original_names),
        "before_unresolved": len(unresolved_idx_all),
        "repair_attempted": len(attempts),
        "repair_resolved_after": resolved_after,
        "after_unresolved": len(anomaly_rows),
        "before_stderr": stderr_before,
        "after_stderr": stderr_after,
        "before_output_txt": str(before_output_txt),
        "attempts_json": str(attempts_path),
        "anomaly_json": str(anomaly_path),
        "output_txt": str(output_txt),
        "write_back_output": str(write_back_output),
        "write_back_preserved_existing": write_back_preserved_existing,
        "repaired_input": str(repaired_input),
        "repaired_output": str(repaired_output),
    }
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""
python auxiliary_scripts/test_opsin_iupac_repair.py --input-txt runs/20260415_185114_078/steps/input.txt --output-dir runs/20260415_185114_078/steps/opsin_repair_test --write-back-output runs/20260415_185114_078/steps/opsin_repair_test/output.txt 
"""