"""JSON command adapter over the existing Scout Manager; no extraction logic lives here."""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

PACKAGE_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PACKAGE_ROOT))
os.environ["PYTHONPATH"] = str(PACKAGE_ROOT) + os.pathsep + os.environ.get("PYTHONPATH", "")


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def credentials(path=None):
    keys = {"api_key": os.environ.get("SCOUT_API_KEY") or os.environ.get("DASHSCOPE_API_KEY", ""),
            "mineru_api_key": os.environ.get("MINERU_API_KEY", "")}
    if path:
        incoming = read(path)
        if not isinstance(incoming, dict) or set(incoming) - set(keys):
            raise ValueError("Secrets file accepts api_key and mineru_api_key only")
        keys.update(incoming)
    if any(not isinstance(v, str) for v in keys.values()):
        raise ValueError("Credential values must be strings")
    return keys


def task(path):
    p = Path(path).resolve()
    data = read(p)
    if not isinstance(data, dict):
        raise ValueError("Task configuration must be a JSON object")
    if any(data.get("api", {}).get(k) for k in ("api_key", "mineru_api_key")):
        raise ValueError("Keep credentials in environment variables or a separate secrets file")
    if data.get("structure_ocr"):
        raise ValueError("The Agent adapter does not expose structure-image OCR")
    for key in ("input", "opsin_jar", "parse_manifest"):
        if data.get(key):
            value = Path(data[key])
            data[key] = str(value.resolve() if value.is_absolute() else (p.parent / value).resolve())
    for group in data.get("groups", []):
        for file in group.get("files", []):
            value = Path(file["path"])
            file["path"] = str(value.resolve() if value.is_absolute() else (p.parent / value).resolve())
    return data


def doctor(data=None, keys=None):
    data, keys = data or {}, keys or {}
    required = ("rdkit", "pydantic", "pydantic_settings", "requests", "fitz", "openai", "dotenv", "yaml", "docx", "PIL", "openpyxl", "xlrd")
    modules = {name: importlib.util.find_spec(name) is not None for name in required}
    java = data.get("java_path") or "java"
    try:
        proc = subprocess.run([java, "-version"], capture_output=True, timeout=8,
                              creationflags=subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0)
        java_ready = proc.returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        java_ready = False
    jar_ready = bool(data.get("opsin_jar") and Path(data["opsin_jar"]).is_file())
    python_ready = sys.version_info >= (3, 10)
    dependencies = python_ready and all(modules.values())
    live = dependencies and java_ready and jar_ready and bool(keys.get("api_key"))
    if data.get("parser") == "mineru":
        live = live and bool(keys.get("mineru_api_key"))
    if data.get("parser") == "cached":
        live = live and bool(data.get("parse_manifest") and Path(data["parse_manifest"]).is_file())
    return {"status": "ready_for_offline_demo" if dependencies else "needs_dependencies",
            "python": sys.version.split()[0], "modules": modules, "java_ready": java_ready,
            "opsin_jar_ready": jar_ready, "api_key_configured": bool(keys.get("api_key")),
            "mineru_key_configured": bool(keys.get("mineru_api_key")), "live_local_checks_passed": bool(live),
            "api_authentication_tested": False, "network_calls": 0,
            "note": "Local dependency checks only. A real source extraction tests provider access and scientific output."}


def startup(manager, result):
    """Let the existing child acquire its lock before a second CLI process inspects it."""
    root = manager.path(result["id"])
    deadline = time.monotonic() + 15
    while time.monotonic() < deadline:
        state = read(root / "state.json")
        proc = manager.active.get(result["id"])
        if manager.alive(root) or state.get("status") not in {"queued", "running"} or (proc and proc.poll() is not None):
            break
        time.sleep(.1)
    return manager.status(result["id"])


def wait_for(manager, identifier, timeout, interval):
    if not 0 <= timeout <= 60 or not .05 <= interval <= 5:
        raise ValueError("Wait timeout must be 0..60 seconds and interval 0.05..5 seconds")
    end = time.monotonic() + timeout
    while True:
        state = manager.status(identifier)
        if not state["running"] or time.monotonic() >= end:
            return state
        time.sleep(min(interval, max(0, end - time.monotonic())))


def exports(manager, identifier, destination=None, allow_partial=False):
    state = manager.status(identifier)
    if state["status"] != "completed" and not allow_partial:
        raise ValueError("Extraction is not completed; inspect status or explicitly request a partial export")
    root = manager.path(identifier)
    manifest = state["exports"]
    if not manifest.get("files"):
        raise ValueError("No export generation is ready")
    paths = {}
    for name, relative in manifest["files"].items():
        path = (root / relative).resolve()
        if not path.is_relative_to(root) or not path.is_file() or Path(name).name != name:
            raise ValueError("Invalid export manifest path")
        paths[name] = path
    if destination:
        dest = Path(destination).resolve()
        if dest.exists():
            raise ValueError("Export to a new directory; never overwrite an earlier library")
        dest.mkdir(parents=True)
        for name, path in paths.items():
            shutil.copyfile(path, dest / name)
        paths = {name: dest / name for name in paths}
        (dest / "export_receipt.json").write_text(json.dumps({"task_id": identifier, "generation": manifest.get("generation"),
             "extraction_status": state["status"], "partial": state["status"] != "completed"}, indent=2) + "\n", encoding="utf-8")
    return {"status": "exported", "task_id": identifier, "partial": state["status"] != "completed",
            "generation": manifest.get("generation"), "files": {k: str(v) for k, v in paths.items()},
            "next_agent": "DrugMasterSkills: read START_HERE.md and import the full knowledge.json with the design brief"}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", default="runs/scout", help="The same run root used by the local frontend")
    sub = p.add_subparsers(dest="command", required=True)
    for command in ("doctor", "start"):
        s = sub.add_parser(command)
        s.add_argument("--config", required=command == "start")
        s.add_argument("--secrets-file")
    s = sub.add_parser("scan"); s.add_argument("--input", required=True)
    s = sub.add_parser("demo"); s.add_argument("--workflow", choices=("classic", "custom"), default="classic")
    sub.add_parser("list")
    for command in ("status", "pause", "resume", "wait", "trace", "export"):
        s = sub.add_parser(command); s.add_argument("--id", required=True)
        if command == "resume": s.add_argument("--secrets-file")
        if command == "wait":
            s.add_argument("--timeout", type=float, default=30); s.add_argument("--interval", type=float, default=.25)
        if command == "trace":
            s.add_argument("--name"); s.add_argument("--offset", type=int, default=0)
        if command == "export":
            s.add_argument("--output"); s.add_argument("--allow-partial", action="store_true")
    a = p.parse_args(argv)
    try:
        if a.command == "doctor":
            result = doctor(task(a.config) if a.config else {}, credentials(a.secrets_file))
        else:
            from medchem_scout.scout.manager import Manager
            from medchem_scout.core.checkpoints import RunLock
            manager = Manager(a.root)
            if a.command in {"start", "demo", "pause", "resume"}:
                with RunLock(manager.root / "agent-control.lock"):
                    if a.command == "demo":
                        result = startup(manager, manager.start({"demo": True, "workflow": a.workflow,
                            "api": {"base_url": "https://example.invalid/v1", "model": "offline-fixture"}, "workers": 1, "llm_workers": 1}))
                    elif a.command == "start":
                        data = task(a.config); data.setdefault("api", {}).update(credentials(a.secrets_file))
                        result = startup(manager, manager.start(data))
                    elif a.command == "resume":
                        result = startup(manager, manager.resume(a.id, credentials(a.secrets_file)))
                    else:
                        result = manager.pause(a.id)
            elif a.command == "scan": result = {"groups": manager.scan(str(Path(a.input).resolve()))}
            elif a.command == "list": result = {"runs": manager.list()}
            elif a.command == "status": result = manager.status(a.id)
            elif a.command == "wait": result = wait_for(manager, a.id, a.timeout, a.interval)
            elif a.command == "trace": result = manager.trace(a.id, a.name, a.offset) if a.name else {"traces": manager.trace_files(a.id)}
            else: result = exports(manager, a.id, a.output, a.allow_partial)
        print(json.dumps(result, ensure_ascii=False, indent=2))
        return 2 if result.get("status") in {"needs_dependencies", "failed", "interrupted", "needs_attention"} else 0
    except (ValueError, KeyError, OSError, RuntimeError, TypeError, ImportError) as exc:
        print(json.dumps({"status": "error", "error": str(exc)}, ensure_ascii=False), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
