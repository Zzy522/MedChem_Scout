# MedChem Scout

Extract compound structures, activity and evidence from literature. Classic extraction and custom fields share the complete multi-source structure pipeline. CSV conflicts remain reviewable and never silently replace earlier structures.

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
