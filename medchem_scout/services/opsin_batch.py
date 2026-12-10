from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import urllib.request
from pathlib import Path
from typing import Any

# Configuration parameters
JAR_VERSION = "2.9.0"
JAR_NAME = f"opsin-cli-{JAR_VERSION}-jar-with-dependencies.jar"
DOWNLOAD_URL = f"https://github.com/dan2097/opsin/releases/download/{JAR_VERSION}/{JAR_NAME}"


def ensure_opsin_jar(jar_path: Path, auto_download: bool = False) -> Path:
    if jar_path.exists():
        return jar_path

    if not auto_download:
        raise FileNotFoundError(
            f"OPSIN jar not found: {jar_path}. You can download it from: {DOWNLOAD_URL}"
        )

    print(f"正在从 GitHub 下载 OPSIN {JAR_VERSION}...")
    urllib.request.urlretrieve(DOWNLOAD_URL, str(jar_path))
    print(f"下载成功: {jar_path}")
    return jar_path


def resolve_java_cmd(java_cmd: str = "") -> str:
    java_cmd = (java_cmd or "").strip()
    if java_cmd:
        return java_cmd

    env_java = (os.getenv("JAVA_EXE", "") or "").strip()
    if env_java:
        return env_java

    detected = shutil.which("java")
    if detected:
        return detected
    return "java"


def run_opsin_batch(
    input_txt: Path,
    output_txt: Path,
    jar_path: Path,
    java_cmd: str = "",
) -> tuple[int, str]:
    cmd = [resolve_java_cmd(java_cmd), "-jar", str(jar_path), "-osmi", str(input_txt), str(output_txt)]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        stderr = (proc.stderr or "").strip()
        return int(proc.returncode), stderr
    except FileNotFoundError:
        return 127, "java_not_found"


def build_opsin_resolution_map(
    unresolved_json: Path,
    output_txt: Path,
    output_json: Path,
) -> dict[str, Any]:
    unresolved_payload = json.loads(unresolved_json.read_text(encoding="utf-8"))
    unresolved_records = unresolved_payload.get("records", [])

    lines = [x.strip() for x in output_txt.read_text(encoding="utf-8", errors="ignore").splitlines()]

    # Valid marker for records sent to OPSIN, matching input.txt row origins.
    _OPSIN_DISPATCH_REASONS: frozenset[str] = frozenset({
        "pubchem_not_found_or_no_smiles",
        "pubchem_skipped_by_flag",
    })

    results: list[dict[str, Any]] = []

    missing_idx = 0
    for rec in unresolved_records:
        if not isinstance(rec, dict):
            continue
        if rec.get("reason") not in _OPSIN_DISPATCH_REASONS:
            continue

        smiles = lines[missing_idx] if missing_idx < len(lines) else ""
        missing_idx += 1
        results.append(
            {
                "compound_id": rec.get("compound_id", ""),
                "compound_name": rec.get("compound_name", ""),
                "iupac_name": rec.get("iupac_name", ""),
                "smiles": smiles,
                "smiles_source": "OPSIN_LOCAL" if smiles else "OPSIN_LOCAL_EMPTY",
            }
        )

    payload = {
        "total_candidates": len(results),
        "resolved": sum(1 for r in results if r.get("smiles")),
        "records": results,
    }
    output_json.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    return payload


def main() -> int:
    parser = argparse.ArgumentParser(description="Run local OPSIN on input.txt to output.txt")
    parser.add_argument("--input-txt", default="input.txt")
    parser.add_argument("--output-txt", default="output.txt")
    parser.add_argument("--jar-path", default=JAR_NAME)
    parser.add_argument("--java-path", default="", help="Optional java executable path")
    parser.add_argument("--auto-download", action="store_true")
    parser.add_argument(
        "--unresolved-json",
        default="runs/95610c78bc46/steps/unresolved_reasons.json",
        help="Used to generate opsin_resolution_map.json",
    )
    parser.add_argument(
        "--opsin-map-json",
        default="runs/95610c78bc46/steps/opsin_resolution_map.json",
    )
    args = parser.parse_args()

    input_txt = Path(args.input_txt)
    output_txt = Path(args.output_txt)
    jar_path = ensure_opsin_jar(Path(args.jar_path), auto_download=bool(args.auto_download))

    if not input_txt.exists():
        raise FileNotFoundError(f"input.txt not found: {input_txt}")

    print("正在启动 Java 引擎进行本地解析...")
    code, stderr = run_opsin_batch(
        input_txt=input_txt,
        output_txt=output_txt,
        jar_path=jar_path,
        java_cmd=args.java_path,
    )
    if code != 0:
        raise RuntimeError(
            "OPSIN java execution failed. Please check Java runtime and jar. "
            f"stderr={stderr}"
        )

    map_payload = build_opsin_resolution_map(
        unresolved_json=Path(args.unresolved_json),
        output_txt=output_txt,
        output_json=Path(args.opsin_map_json),
    )
    print(json.dumps({"opsin_return_code": code, **map_payload}, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
