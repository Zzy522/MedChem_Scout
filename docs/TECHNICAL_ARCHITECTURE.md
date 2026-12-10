# MedChem-Scout technical architecture

This English guide supersedes the early2026-09-12 architecture note, whose exact bytes remain in the pre-delivery code archive and Git history. That note's unconditional CSV-authority rule is historical and does not describe current Scout. Current CSV disagreement creates a conflict with all candidates retained. See [structure provenance](STRUCTURE_PROVENANCE.md).

## Entry points and dependency direction

The current local application uses scout/server.py -> scout/manager.py -> a separate scout/worker.py -> scout/engine.py -> pipelines.full_from_parse. Classic and custom-field modes share the full original extraction/verification/binding route. Custom fields add GeneralWorkflow.properties after original extraction, retaining legacy results and their costs.

Original compatibility scripts call package pipelines; services own OPSIN/PubChem implementations. Package dependencies run from workflow/agents to clients/services/core/config, not back into scripts/examples. main.py exposes the older LangGraph library flow; it is not equivalent to the full Scout application. Dedicated general, MolGlueDB and image-evidence interfaces preserve their own documented scope.

```mermaid
flowchart TD
    UI[Classic, field and developer pages] --> M[Manager: frozen task and credentials]
    CLI[Agent JSON adapter] --> M
    M --> W[Isolated worker and shared request slots]
    W --> P[Full original pipeline]
    P --> I[Main and SI identity/IUPAC]
    I --> S[Multi-source structure resolution and verification]
    P --> A[Activity extraction and table checks]
    S --> B[Structure-activity binding and evidence]
    A --> B
    B --> C[CSV comparison with provenance and conflicts]
    C --> F[Optional custom-field extraction and binding]
    F --> E[Versioned complete exports]
```

## Extraction components

- LayoutParserAgent dispatches MinerU/PaddleOCR-VL; PyMuPDF reads text locally. ParsedDocument contains page counts, DocumentBlocks, provider payload and warnings. DocumentBlock carries block_id/page_index/type/text/bbox/backend/raw payload.
- LiteratureClassifierAgent identifies journal family/type and routing. PageScopeAgent identifies candidate structure/activity page ranges and uncertainty. Current settings and journal_routes.yaml determine behavior; never treat guessed page boundaries as evidence of complete recall.
- IUPACExtractorAgent extracts compound label/name/IUPAC/formula/mz/adduct using actual selected sections and bounded concurrency. SI text identity can merge with main identity before a shared structure-resolution barrier. Preserve source files/pages and unresolved identities.
- The staged structure route retains PubChem lookup, local OPSIN, stereo/name repair, RDKit formula/mass checks, optional original DECIMER capability and LLM arbitration. Name repair does not authorize invented chemistry. Multiple candidates, resolution history, reliability and review reasons remain inspectable.
- ActivityExtractorAgent retains mechanism-specific schemas, reported values/units/targets/conditions, original sentences, full-document and table-enhancement logic, row checks/retries. An endpoint label alone does not prove the correct compound or assay association.
- SmilesBackfillAgent and name rematching retain original bounded repair/completion behavior. Later backfill cannot erase earlier CSV conflicts. VerificationAgent and core structure/mass utilities preserve canonical identity, formula/neutral-mass/adduct and ppm checks.

The original pipeline includes inhibitor, degrader, agonist and supported mechanism-specific fields. Frontend templates select output fields without removing original activity calls/results. Specialized older entry points may accept a narrower mode set; inspect that entry's --help. Neither the general V2 lightweight structure route nor the MolGlue workbench substitutes for Scout's complete original pipeline.

## Scientific identity and output

CompoundRecord includes compound_id/name, SMILES, verification, activities, remarks and IUPAC source. Activity records retain header/metric/value/unit/target/context/page/original sentence and mechanism-specific fields. Verification retains status/method/mass_check; MassCheck retains found_mz/adduct/calculated_m/error_ppm. Step traces bind input/output paths, start/end/duration/status/error.

Original result.json and steps remain under legacy/<article_id>. Unified knowledge exports include articles, compounds, observations, SAR statements, evidence, review queue and structure_sources.csv. Preserve source-specific SMILES, confidence, original/current checks, salt/stereo/isotope differences and conflict annotations. A conflict leaves final SMILES unresolved rather than favoring CSV. See USER_GUIDE and STRUCTURE_PROVENANCE for exact fields and export limits.

## Checkpoints, concurrency and observability

The manager freezes non-secret settings/input identities and stores keys under run-root .private. Workers receive keys through environment. OS locks prevent duplicate writers; global LLM slots span articles/stages/stream consumption. Article concurrency does not multiply the request cap. Use one external coordinator for lifecycle mutations. State/checkpoints/export manifests use atomic replacement and retain completed generations.

Pause cooperatively stops new requests, waits for active calls/timeout and saves completed work. Browser closure is not worker cancellation. Input, engine, external-file, prompt/model/endpoint/temperature identities govern reuse. Old jobs need their original code and inputs; new jobs can reuse compatible OCR content caches. Legacy CP-1..CP-6 checkpoints and optional CP-A..CP-E ablation artifacts retain their historical meanings and do not override current Scout signatures.

The developer page exposes bounded redacted trace reads, full stored requests/responses, stages, errors, candidates and progress. Original timing summaries and batch_manifest.jsonl remain available in relevant pipelines. Inspect actual failures instead of inferring completion from a UI percentage or empty output. Local exception frames avoid copying provider secrets into diagnostics. Release packages never contain user trace data.

## Configuration and limits

Settings are in config/settings.py, journal routing in config/journal_routes.yaml and original prompts in prompts/extraction_prompts.yaml. Use CLI --help for live options rather than historical line numbers/default model names. Current frontend API/MinerU/concurrency/Java/OPSIN fields are covered by USER_GUIDE; custom prompts/types/scopes/sources are in the field workbench. The structure-image OCR option is absent; original optional code remains disabled unless developers separately configure its legacy use.

OPSIN parse success is not proof of correct name-to-compound assignment. Missing SI text, complex tables, unavailable services, uncertain aliases and image-only structures can require review. Offline regression fixtures do not measure actual paper recall/accuracy. Numerical confidence does not independently certify literature truth. DrugMasterSkills separately curates the full exported library and rejects unresolved or severely incomplete entries; Scout does not weaken its extraction/binding checks to obtain downstream seeds.

## Development contract

New Agent invocation code belongs in agent_tools and skills, outside the hashed core. Validate JSON/state/export behavior and inspect a clean extracted package. For algorithm changes use genuine failure-driven regression cases and a new version/run, retaining prior data/code. This delivery compares core Python/YAML bytes with the backup baseline. Full component tests are in tests; historical benchmarks remain labeled historical. See DEVELOPER_GUIDE, VALIDATION and AGENT_DELIVERY for commands, receipts and limitations.
