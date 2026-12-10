"""Delivery integrity and installation tests; no provider calls."""
import importlib.util
from pathlib import Path
import json
import zipfile

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("agent_delivery_package", ROOT / "agent_tools/package.py")
package = importlib.util.module_from_spec(spec)
spec.loader.exec_module(package)


def fixture_root(tmp_path):
    root = tmp_path / "source package"; root.mkdir()
    (root / "skills/example").mkdir(parents=True)
    (root / "skills/example/SKILL.md").write_text("---\nname: example\ndescription: Test skill.\n---\n", encoding="utf-8")
    (root / "skills/example/run.py").write_text("print('fixture')\n", encoding="utf-8")
    (root / "runs").mkdir(); (root / "runs/private.json").write_text("private fixture")
    (root / ".private").mkdir(); (root / ".private/key.json").write_text("secret fixture")
    (root / "model.ckpt").write_text("weight fixture")
    (root / "AGENT_PACKAGE.json").write_text(json.dumps({"name":"Fixture", "version":"1", "include":["AGENT_PACKAGE.json","skills","runs",".private","model.ckpt"], "skills":["skills/example"], "locator_required":True}), encoding="utf-8")
    return root


def test_deterministic_allowlisted_archive_and_tamper_detection(tmp_path):
    root=fixture_root(tmp_path)
    descriptor,payload=package.entries(root)
    assert not any(n.startswith(("runs/", ".private/")) or n.endswith(".ckpt") for n in payload)
    a=package.write_zip(tmp_path/"a.zip",descriptor["name"],payload)
    b=package.write_zip(tmp_path/"b.zip",descriptor["name"],payload)
    assert a["sha256"]==b["sha256"]
    assert package.archive_entries(a["archive"])[2]["name"]=="Fixture"
    with zipfile.ZipFile(a["archive"]) as z:z.extractall(tmp_path/"unpacked")
    extracted=tmp_path/"unpacked/Fixture"
    assert package.verify(extracted)["status"]=="valid"
    (extracted/"skills/example/run.py").write_text("changed")
    with pytest.raises(ValueError,match="changed"):package.verify(extracted)


def test_install_is_local_idempotent_and_refuses_different_content(tmp_path):
    root=fixture_root(tmp_path);project=tmp_path/"user project"
    package.install(root,project);package.install(root,project)
    installed=project/".agents/skills/example"
    assert json.loads((installed/"package-location.json").read_text())["package_root"]==str(root.resolve())
    (installed/"run.py").write_text("user change")
    with pytest.raises(ValueError,match="differs"):package.install(root,project)
    assert (installed/"run.py").read_text()=="user change"


def test_secrets_and_escaping_inputs_are_rejected(tmp_path):
    root=fixture_root(tmp_path)
    (root/".env").write_text("API_KEY=fixture")
    descriptor=json.loads((root/"AGENT_PACKAGE.json").read_text());descriptor["include"].append(".env")
    (root/"AGENT_PACKAGE.json").write_text(json.dumps(descriptor))
    with pytest.raises(ValueError,match="Private configuration"):package.entries(root)
    with pytest.raises(ValueError,match="escapes"):package.under(root,"../outside.txt")


def test_real_delivery_contains_entries_and_no_private_runtime_data():
    descriptor,payload=package.entries(ROOT)
    assert {"START_HERE.md","README.md","AGENTS.md","agent_tools/selftest.py","docs/workflow.svg"}<=set(payload)
    assert all(not any(part in package.SKIP for part in Path(n).parts) for n in payload)
    assert descriptor["version"].endswith("agent.1")
