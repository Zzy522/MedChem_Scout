"""Locate the independent Scout package and forward its JSON command interface."""
from pathlib import Path
import json
import runpy

locator = Path(__file__).resolve().parents[1] / "package-location.json"
root = Path(json.loads(locator.read_text(encoding="utf-8"))["package_root"]) if locator.exists() else Path(__file__).resolve().parents[3]
entry = root / "agent_tools" / "scout_agent.py"
if not entry.is_file():
    raise SystemExit("Scout package is missing at its recorded location; reinstall the Skill from its current package path.")
runpy.run_path(str(entry), run_name="__main__")
