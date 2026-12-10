# Start here: MedChem-Scout

This is an independent literature-extraction package with an English user interface, developer trace interface and a host-Agent command adapter. Unzip to a persistent local folder. Give an Agent with file access and command execution this instruction:

> Read START_HERE.md and AGENTS.md in this MedChem-Scout folder. Prepare and check the extraction configuration from my papers and requirements, run Scout, monitor its actual state, preserve every source/conflict/confidence record, and export the full library. Use DrugMasterSkills only if I also request downstream design. Ask for missing credentials or essential scientific requirements; do not invent results.

An attached ZIP alone does not install dependencies, grant filesystem access or create API credentials. If your Agent cannot execute commands, follow the same setup yourself and use the frontend.

```powershell
python -m venv .venv
.venv/Scripts/python -m pip install -e .
.venv/Scripts/python agent_tools/package.py verify
.venv/Scripts/python agent_tools/scout_agent.py doctor
.venv/Scripts/python agent_tools/selftest.py --output runs/offline-check
.venv/Scripts/python -m medchem_scout.scout.server --root runs/scout --port 8870
```

On Linux/macOS replace .venv/Scripts/python with .venv/bin/python. verify applies to a delivered archive with PACKAGE_MANIFEST.json; a source checkout builds one with agent_tools/package.py build. Selftest is offline engineering validation, not a real extraction benchmark.

Open http://127.0.0.1:8870/extract for classic extraction, /workbench for custom prompts/fields, and /developer for full traces. Enter API Base URL/model/key, separate MinerU key when selected, Java/OPSIN paths and concurrency. Java/OPSIN JAR is an external dependency; JARs, credentials, papers and models are not bundled. Start with a small literature set and inspect evidence/source conflicts before scaling.

For reusable project-local Codex discovery, run `python agent_tools/package.py install --project /absolute/project`. It installs medchem-scout under that project's .agents/skills, without changing global settings. Keep this package at the recorded path. Other hosts can read skills/medchem-scout/SKILL.md directly and use the same tools; host-specific skill discovery may differ.

See [README](README.md), [Agent operations](skills/medchem-scout/references/operations.md), [user guide](docs/USER_GUIDE.md) and [Skills handoff](docs/DRUGMASTER_HANDOFF.md). Keep original run directories/code for recovery; export into new directories rather than overwriting history.
