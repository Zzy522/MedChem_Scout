# MedChem Scout developer operation and optimization

This replaces the early operation notes with an English navigation guide. The historical source/manual is preserved in the pre-delivery code archive. Current user commands are in [README](README.md) and the [Agent operations](skills/medchem-scout/references/operations.md). Read each entry's --help and medchem_scout/config/settings.py for exact options. Do not confuse the legacy main.py workflow with the complete Scout workflow.

## Entry points and architecture

Scout classic/custom extraction calls pipelines.full_from_parse through scout/engine.py. Both retain original multi-source structure resolution, confidence checks, activity extraction and binding. The separate older main.py LangGraph flow has ingest, parse_layout, bind_compounds, optional extract_activity, merge_records, quality_gate and export_json; parse_only, binding_only and full select its routes. Its historical binding_only default is not the recommended complete Scout extraction.

| Component | Purpose |
|---|---|
| graph/workflow.py and graph/state.py | Legacy LangGraph orchestration/state |
| agents/layout_parser_agent.py | PaddleOCR-VL or MinerU parsing |
| agents/verification_agent.py | Legacy ID/name-to-SMILES binding |
| agents/activity_extractor_agent.py | Activity extraction |
| pipelines/ and services/ | Complete multi-source structure/activity workflow and providers |
| core/tracing.py | Step inputs/outputs and timing |
| config/settings.py | Environment configuration/defaults |
| prompts/extraction_prompts.yaml | Shared prompts; preserve required keys/contracts |
| scout/ | Current manager, worker, full adapter and frontend |
| agent_tools/scout_agent.py | Thin JSON invocation adapter outside the engine |

Paths in the table are under medchem_scout/. Install in an isolated Python environment using pyproject.toml; environment.yml is a historical alternative. Configure actual API keys locally, never in Git/logs. Parser options include PARSER_BACKEND, polling intervals/timeouts and provider credentials. Legacy mode uses EXTRACTION_MODE; ENABLE_INTERMEDIATE_DUMP retains step snapshots. DECIMER_MAX_IMAGES applies only to optional historical image paths; the Scout browser has no structure-image OCR toggle. Current API/model/MinerU/concurrency setup is documented in USER_GUIDE.

## Trace-based debugging

Start with trace_summary.json for time/status, then failed steps/*_input.json and *_output.json, finally the complete output. Legacy parse_layout output carries parsed_document/layout_blocks used by IUPAC extraction. Structure-resolution stages preserve name candidates, PubChem hits/misses, OPSIN batch inputs and row-aligned outputs, mapped structures, RDKit/mass checks, final provenance/reliability and review-only records. Scout additionally preserves legacy/<article_id>/result.json and the full steps directory.

For MinerU, inspect polling states and mineru_status_last.json, including data.extract_result when state is absent at the outer level. Check full_zip_url recovery and mineru_full.zip when parsing reports completion but blocks are empty. A stuck API or changed status schema is not evidence that extraction finished.

## Controlled optimization

Use a fixed, manually checked document set. Compare one changed parser/prompt/rule at a time, preserving input hashes, versions, timing and original evidence. Compare page/block coverage with the actual paper; counts alone are not recall. Poll less frequently to reduce API pressure and increase appropriate timeouts for large PDFs. Keep endpoint/model conditions explicit.

For identity/binding, inspect exact compound labels, SMILES candidates and page/paragraph/table positions. Test patterns such as Cpd-12, Cmpd7a or Series-A1 against actual false positives/negatives; do not infer associations by order. Optional DECIMER coverage must be evaluated separately and never silently introduced into current workflows.

For activity, inspect parse errors, empty outputs, units, target labels, conditions, quotations and compound binding before changing prompts. Optimize field prompts through the workbench rather than rewriting shared core behavior casually. New validation logic needs meaningful regression cases. Classify missing structures by absent source information, unreadable layout, identity mismatch, name resolution or optional model failure; pair each diagnostic with an actionable next check.

Track verified binding accuracy/recall, per-document elapsed time and warning categories on the fixed set. Warning count alone is not accuracy. Retain failed cases and prior configurations; use new runs when engine fingerprints change. Do not interpret multiple self-generated rounds as independent experimental evidence.

## Recovery checklist

Missing modules usually indicate the wrong environment: check the actual interpreter and doctor. Missing parser credentials require the matching provider key. For MinerU404 inspect the configured status URL and provider response, not an invented success state. Missing compounds requires reading binding inputs/outputs before changing patterns. Slow optional image resolution requires measured profiling. File-not-found errors require actual absolute paths, not guessed names. Use isolated optional dependencies for DECIMER and verify actual imports before claiming availability.

Never erase old checkpoints to force new code into a frozen run. Preserve original code/data, start a new run for incompatible changes and reuse only valid OCR caches. The thin Agent wrapper does not alter the core's resume rules.
