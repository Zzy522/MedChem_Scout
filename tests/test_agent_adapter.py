"""Thin adapter boundaries, preserving the original manager semantics."""
import importlib.util
import json
from pathlib import Path
import pytest

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location("scout_adapter_tests",ROOT/"agent_tools/scout_agent.py")
agent=importlib.util.module_from_spec(spec);spec.loader.exec_module(agent)


def test_config_resolves_relative_paths_and_keeps_secret_separate(tmp_path):
    p=tmp_path/"task.json"
    p.write_text(json.dumps({"input":"papers","opsin_jar":"tools/opsin.jar","api":{"model":"fixture"}}))
    config=agent.task(p)
    assert config["input"]==str((tmp_path/"papers").resolve())
    assert config["opsin_jar"]==str((tmp_path/"tools/opsin.jar").resolve())
    p.write_text(json.dumps({"api":{"api_key":"fixture-only"}}))
    with pytest.raises(ValueError,match="credentials"):agent.task(p)
    p.write_text(json.dumps({"structure_ocr":True}))
    with pytest.raises(ValueError,match="structure-image"):agent.task(p)


def test_secret_schema_rejects_unexpected_fields(tmp_path):
    p=tmp_path/"private.json";p.write_text(json.dumps({"api_key":"fixture","unexpected":True}))
    with pytest.raises(ValueError,match="accepts"):agent.credentials(p)


def test_export_requires_completion_new_destination_and_contained_paths(tmp_path):
    run=tmp_path/"run";run.mkdir();(run/"knowledge.json").write_text("{}")
    state={"status":"paused","exports":{"generation":"fixture","files":{"knowledge.json":"knowledge.json"}}}
    class Manager:
        def status(self,identifier):return state
        def path(self,identifier):return run
    m=Manager()
    with pytest.raises(ValueError,match="not completed"):agent.exports(m,"fixture")
    result=agent.exports(m,"fixture",tmp_path/"partial",True)
    assert result["partial"]
    with pytest.raises(ValueError,match="new directory"):agent.exports(m,"fixture",tmp_path/"partial",True)
    state["status"]="completed";state["exports"]["files"]["knowledge.json"]="../outside.json"
    with pytest.raises(ValueError,match="Invalid export"):agent.exports(m,"fixture")


def test_wait_enforces_bounded_polling():
    with pytest.raises(ValueError,match="0..60"):agent.wait_for(None,"fixture",61,.1)
