# Developer guide

## Components

| Location | Responsibility |
|---|---|
| `scout/server.py` | Loopback HTTP, Host / Origin and session token checks |
| `scout/manager.py` | Input discovery, frozen configuration, credentials and lifecycle |
| `scout/worker.py` | Separate worker process, article concurrency and incremental exports |
| `scout/engine.py` | Shared complete extraction adapter and custom-field binding |
| `scout/provenance.py` | CSV provenance, conflicts, candidates and original verification |
| `scout/slots.py` | Cross-process LLM slots, released by the OS on exit |
| `scout/static/` | Shared HTML / CSS / JS for all three Scout pages |
| `pipelines/`, `agents/`, `services/` | Original structure, activity and verification implementation |
| `general/` | Pluggable fields, evidence checks, tables, caches and exports |
| `core/measurement_evidence.py` | Embedded-version value, unit and table-binding corrections |

Paths are relative to `medchem_scout/`. The entrypoint is `python -m medchem_scout.scout.server`. Original scripts such as `python scripts/run_full_from_parse.py <parse.json> --output <result.json>` remain available. The old `main.py` binding-only default is not equivalent to the Scout flow, which calls `pipelines.full_from_parse`.

## Structures and fields

Both workflows call `full_article()` and retain `legacy/<article_id>/result.json` and `steps/`. Classic mode adapts results into knowledge tables. Custom mode adds compound inventory checks and `GeneralWorkflow.properties()` calls for enabled fields. Original activity remains in `activities` and legacy files.

Register fields through `fields[]`: `name/instruction/type/scope/sources/enabled`. Ordinary fields require no core changes. Specialized endpoint semantics may require measurement-evidence validation and tests based on actual failure cases. SI supplies structure identity; field sources remain main text and activity tables.

The older V2 `GeneralWorkflow.structures()` is a lighter OPSIN / CSV route. Scout deliberately executes the complete original pipeline first. Before splitting original structure and activity stages to reduce calls, establish regression coverage for provenance, verification and binding.

## State and services

`jobs/<id>/config.json` freezes inputs and non-secret settings; credentials are in `.private/<id>.json`. Workers receive keys through environment variables. Request slots cover original and custom LLM calls, including streamed response consumption. Article concurrency does not raise the total request limit.

`RunLock` prevents duplicate writers. State and checkpoints use atomic replacement. Pause files notify child processes and request slots; active requests finish before checkpointed exit. Input and code changes prevent resuming incompatible jobs. Keep old code for old jobs; new jobs may reuse OCR content caches. LLM checkpoints bind prompts, models, endpoints and temperature.

Read endpoints include `/api/status`, `/api/traces`, `/api/trace` and `/api/results`. Mutating `/api/start|pause|resume|scan|doctor` calls require a session token. Traces are chunked and redact run credentials. Downloads are limited to export-manifest entries.

## Validate and package

```powershell
python -m pip install -e . pytest build
python -m pytest tests -q
python -m build --wheel
python scripts/build_scout_release.py
```

Java / OPSIN and optional DECIMER models are not bundled. The structure OCR UI toggle and request field were removed; the optional original implementation is preserved and disabled by default. MinerU document OCR and its separate credential input remain supported.

Tests cover CSV conflicts, stereochemistry, provenance, confidence, worker processes, both exports and resume, credential exclusion and shared concurrency. Historical benchmark artifacts retain their original scientific statistics. Update documentation, validation and versions for changes; exclude runs, secrets, original papers, JARs and model weights from Git. Release manifests record every packaged file hash.

## Agent delivery adapter

Read [technical architecture](TECHNICAL_ARCHITECTURE.md) and [Agent operations](../skills/medchem-scout/references/operations.md). agent_tools/scout_agent.py invokes the existing Manager; it contains no chemistry extraction logic. Keep core Python/YAML bytes unchanged for wrapper-only revisions. Build/verify/install/combine with agent_tools/package.py, and run agent_tools/selftest.py against a new output directory. The release includes both Mermaid and a static SVG workflow.
