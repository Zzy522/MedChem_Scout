"""Offline adapter smoke test using the original explicitly labeled Scout demo."""
from pathlib import Path
import argparse
import json
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    output = Path(args.output).resolve()
    if output.exists():
        raise SystemExit("Use a new selftest directory to preserve earlier checks.")
    output.mkdir(parents=True)
    def call(*arguments):
        result = subprocess.run([sys.executable, str(ROOT / "agent_tools/scout_agent.py"), "--root", str(output / "jobs root"), *arguments], capture_output=True, text=True, encoding="utf-8", timeout=90)
        if result.returncode:
            raise RuntimeError(result.stderr or result.stdout)
        return json.loads(result.stdout)
    receipts = []
    for mode in ("classic", "custom"):
        state = call("demo", "--workflow", mode)
        identifier = state["id"]
        state = call("wait", "--id", identifier, "--timeout", "30")
        assert state["status"] == "completed" and not state["running"], state
        original = Path(state["config"]["groups"][0]["files"][0]["path"])
        assert original.is_file()
        call("pause", "--id", identifier)
        call("resume", "--id", identifier)
        state = call("wait", "--id", identifier, "--timeout", "30")
        assert state["status"] == "completed" and not state["running"], state
        trace = call("trace", "--id", identifier, "--name", "worker.log")
        assert "Reusing" in trace["text"] or any(t.get("stage") == "Reusing completed results" for t in state.get("tasks", {}).values())
        exported = call("export", "--id", identifier, "--output", str(output / (mode + " export")))
        knowledge = json.loads(Path(exported["files"]["knowledge.json"]).read_text(encoding="utf-8"))
        assert knowledge["compounds"] and any(c.get("smiles_status") == "conflict" for c in knowledge["compounds"])
        assert not any(".private" in p.parts for p in (output / (mode + " export")).rglob("*"))
        receipts.append({"workflow": mode, "task_id": identifier, "status": state["status"], "knowledge": exported["files"]["knowledge.json"]})
    receipt = {"status": "passed", "scope": "Offline original demo, CLI subprocesses, pause/resume, checkpoint reuse, conflicts and exports", "network_calls": 0, "scientific_accuracy_tested": False, "runs": receipts}
    (output / "selftest.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, indent=2))

if __name__ == "__main__":
    main()
