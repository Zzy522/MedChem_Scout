# MedChem Scout

**Agent delivery 0.1.1-agent.1.** Begin with [START_HERE](START_HERE.md) for a portable package, [Agent entry](AGENTS.md) for a host Agent, or the frontend setup below.

Extract compound structures, activity and evidence from literature. Classic extraction and custom fields share the complete multi-source structure pipeline. CSV conflicts remain reviewable and never silently replace earlier structures.

## Scout extraction workflow

Scout independently turns literature into an auditable structure-activity library. Classic and custom-field modes both run the original multi-source structure and activity pipeline. Custom mode then adds the enabled fields, including SAR when configured.

![Scout extraction workflow: inputs, shared structure/activity pipeline, custom fields, evidence checks and complete exports](docs/workflow.svg)

<details>
<summary>Editable Mermaid workflow</summary>

```mermaid
flowchart TD
    INPUT["Main papers + SI + CSV or Excel tables"] --> SETUP["Choose classic or custom fields; configure APIs, MinerU and concurrency"]
    SETUP --> PARSE["Check file roles and hashes; parse main text; read SI text locally"]
    PARSE --> STRUCT["Shared original structure pipeline: IUPAC, PubChem, OPSIN, repair and verification"]
    PARSE --> ACTIVITY["Original activity extraction; optional enhanced table checks"]
    STRUCT --> BIND["Structure-activity binding and cross-source SMILES comparison"]
    ACTIVITY --> BIND
    BIND --> CLASSIC["Classic: retain original activity records"]
    BIND --> CUSTOM["Custom: extract enabled fields and SAR with user-defined prompts"]
    CLASSIC --> CHECK["Check quotations, values, units, scope and compound links"]
    CUSTOM --> CHECK
    CHECK --> EXPORT["Full auditable library: knowledge.json, CSV, SQLite and XLSX"]
    CHECK --> REVIEW["Review queue: missing evidence, ambiguous links and structure conflicts"]
    REVIEW -. "Retained in the export; not silently discarded" .-> EXPORT
    EXPORT -. "Optional downstream use" .-> SKILLS["DrugMasterSkills: curate and validate before design"]
    classDef core fill:#edf4ff,stroke:#315a84,color:#172f50
    classDef evidence fill:#e7f5ee,stroke:#26745a,color:#174734
    class STRUCT,ACTIVITY,BIND core
    class CHECK,EXPORT,REVIEW evidence
```

</details>

Checkpoints, progress, pause/resume and developer traces span the workflow. Preserve every source SMILES, confidence and review flag; unresolved conflicts leave final SMILES empty. The export includes the review queue, so a full Scout export is not automatically a curated design library. DrugMasterSkills is an optional downstream consumer and applies its own admission checks.

## Install and start

Requires Python 3.10+. Use a separate environment:

```powershell
python -m venv .venv
.venv\Scripts\python -m pip install -e .
.venv\Scripts\python -m medchem_scout.scout.server --root runs/scout --port 8870
```

On macOS / Linux use `.venv/bin/python`. After installing a release wheel, run `medchem-scout --root runs/scout --port 8870`. The server listens on the local loopback interface only.

| Page | URL | Purpose |
|---|---|---|
| Classic extraction | http://127.0.0.1:8870/extract | Original inhibitor, degrader and agonist extraction |
| Field workbench | http://127.0.0.1:8870/workbench | Field prompts, types, scopes, sources and profile import / export |
| Developer traces | http://127.0.0.1:8870/developer | Full requests / responses, checkpoints, structure candidates and errors |

Both extraction pages expose API keys, base URL, model, protocol, timeout, article concurrency and total LLM concurrency. They support table verification, parser selection, progress, pause, resume and downloads. The interface is in English.

## First run

Choose **Run offline demo** to check jobs, conflicts, exports and resume. Demo data is explicitly labeled; it makes no API calls and does not measure scientific extraction accuracy.

Place each article's main text, SI and CSV / Excel files in one subfolder. Enter the path, choose **Scan**, and confirm exactly one main text per article. Configure your model API, Java executable and OPSIN JAR, then choose **Start extraction**. For scanned main-text PDFs select **MinerU OCR** and enter its separate **MinerU API key**. SI uses local text reading. See the [user guide](docs/USER_GUIDE.md).

The structure-image OCR checkbox has been removed from all Scout pages. MinerU document OCR remains available. The original optional DECIMER implementation is retained for developers and disabled by default.

## Structure and activity preservation

`medchem_scout/pipelines/` retains main-text / SI IUPAC extraction, PubChem, OPSIN, name repair, stereochemistry checks, formula / mass verification, optional DECIMER, LLM arbitration, name rematching, SMILES backfill and structure–activity binding. Custom fields run after the same complete pipeline. Original results remain in `legacy/<article_id>/result.json`, including original activity calls and their costs.

CSV comparison preserves stereochemistry. Equivalent SMILES agree; differing structures, internal CSV conflicts and invalid SMILES require review. Conflicts leave final `smiles` empty while preserving earlier structures, original verification and every candidate by source. CSV-only structures are marked `csv_only_unverified`.

Exports include `knowledge.xlsx/json/sqlite`, compound / activity / evidence / review CSVs and `structure_sources.csv`. JSON retains full candidates and verification. Use JSON / SQLite / CSV for content exceeding Excel cell limits.

## Use the library for molecular design

Give **`knowledge.json` plus your design requirements** to an Agent with [DrugMasterSkills](https://github.com/Zzy522/DrugMasterSkills) (0.3.4, delivery revision `agent.1` (or integration revision `scout.1`)). The Agent handles field classification, curation, validation and project setup. You do not need to write JSON mappings or manually select a small evidence subset.

```mermaid
flowchart LR
    A[Main text, SI and tables] --> B[Scout extraction]
    B --> C[Lossless knowledge.json]
    C --> D[DrugMasterSkills importer]
    R[Your design requirements] --> D
    D --> E[Accepted SAR library]
    D --> Q[Quarantine and audit bundle]
    E --> F[Agent selects seeds and prepares project]
    F --> G[Validated design, scoring and SAR review]
```

An accepted entry needs a name or article compound label, a valid structure, and at least one evidenced activity **or** SAR record. Missing structures, unresolved conflicts and unsupported bindings are quarantined. Custom fields, source-specific SMILES, confidence and original evidence remain available; the original export is never overwritten. The Agent retains the complete audit bundle, and only the accepted library is registered for design. Curation runs in DrugMasterSkills: Scout's extraction code and export schema are unchanged.

Include the target/readout, desired improvements, constraints and budget in your brief where known. The Agent can complete curation first and identify any essential missing design information. See the [handoff guide for users and Agents](docs/DRUGMASTER_HANDOFF.md) and [Agent entry](AGENTS.md).

## Development and history

- [Developer guide](docs/DEVELOPER_GUIDE.md)
- [Structure provenance](docs/STRUCTURE_PROVENANCE.md)
- [Migration and historical sources](docs/MIGRATION.md)
- [Validation](docs/VALIDATION.md)
- [Pre-migration source hashes](docs/source_manifest.json)
- [English interface revision](docs/ENGLISH_INTERFACE.md)

`auxiliary_scripts/` preserves research maintenance and evaluation tools with historical data paths. Existing V2 / MolGlue interfaces remain in `medchem_scout/web/`. Dedicated MolGlueDB and WB grayscale projects are also separately preserved at their original locations.

Credentials live only under the local run root's `.private/` directory. Git and release packages exclude credentials, original literature, user runs, JARs and model weights. Checkpoints bind inputs, code, models and prompts. Resume historical runs using their original code, or create new runs after code / input changes; reusable OCR caches remain available.

Run `python -m pip install pytest`, then `python -m pytest tests -q`. Some tests require local HTTP sockets. Java / OPSIN and optional DECIMER dependencies are configured separately.

## Independent Agent delivery

The ZIP includes source, English user/Agent guides, a local Skill, configuration examples, a thin JSON CLI and a SHA256 manifest. It does not include an autonomous LLM process: your host Agent provides file/command access and reasoning. Read [operations](skills/medchem-scout/references/operations.md) for API/MinerU configuration, progress, pause/resume, traces and exports.

```text
python agent_tools/scout_agent.py doctor
python agent_tools/selftest.py --output runs/offline-check
python agent_tools/package.py install --project /absolute/project
python agent_tools/package.py build --output /absolute/MedChem-Scout-agent.zip
python agent_tools/package.py combine --scout /absolute/MedChem-Scout-agent.zip --skills /absolute/DrugMasterSkills-agent.zip --output /absolute/MedChem-Workflow-agent.zip
```

The installed Skill records this package path; keep it available. Use one coordinator per run root. The adapter lives outside the core and uses its original Manager/worker/exports; it adds no extraction, scoring or binding algorithm. See [delivery validation](docs/AGENT_DELIVERY.md). Historical algorithms, data and releases remain backed up. English operational text and display labels coexist with untouched source-language scientific quotations and functional multilingual matching rules.

## Release downloads

The repository is private; sign in with an account that has access. Download the [independent Agent package](https://github.com/Zzy522/MedChem_Scout/releases/download/v0.1.1-agent.1/MedChem-Scout-0.1.1-agent.1.zip) or the [combined workflow package](https://github.com/Zzy522/MedChem_Scout/releases/download/v0.1.1-agent.1/MedChem-Workflow-agent.1.zip), unzip, and read START_HERE.md. The [release page](https://github.com/Zzy522/MedChem_Scout/releases/tag/v0.1.1-agent.1) includes SHA256 sidecars.
