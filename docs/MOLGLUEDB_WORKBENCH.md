# MolGlueDB literature workbench

This is the separately preserved MolGlueDB workflow, distinct from Scout's complete original classic/custom pipeline. Start `python scripts/run_molglue_web.py`; the general workbench opens at http://127.0.0.1:8765 and the fixed-column MolGlue interface remains at /legacy. Use --port for another local port and --workspace for management files. Keep the server running; the HTML alone is not the application.

## Inputs, storage and filename checks

Use one article per immediate subdirectory with exactly one main PDF/DOCX/TXT/MD, optional SI and article-specific structure CSV. Convert old DOC first. Deep nesting, mixed top-level/subdirectory papers or ambiguous main files produce errors. Recognized SI tokens include SI/sup/supp/suppmat/supporting/supplementary/esm/moesm/mmc, numeric suffixes and original-language supporting-material aliases; ordinary words such as simulation are not SI. Explicit main/SI selections take precedence. The tool never renames files or guesses all non-main documents are SI.

Check filenames before starting: browser folder mode sends only relative names; local-path mode reads directory listings. This creates no task/uploads/API calls and checks directory roles, not document contents or CSV semantics. Reselect folders after manual renaming; creation checks again before upload/extraction.

A local absolute input path reads files in place without copying. Browser folder selection takes precedence over single-file/path inputs until cleared, uploads only supported types to the local service, and limits each file to150MB. Upload failure does not begin extraction; copied files remain. Shared caches store uploads, content-addressed objects and parser results. On supporting filesystems identical content uses hard links, otherwise copies. Never edit uploaded copies; edit original inputs and upload again.

The task output directory stores configuration, tasks/checkpoints and versioned exports. The shared-cache directory defaults to .cache below that output location. Browser entries persist locally and actual paths are saved in task configuration. Management files, run_locations.json and default field_definitions.json remain under the service --workspace. New custom task locations get separate task IDs; changing the input affects new tasks, not migration of old ones. Preserve the index for historical discovery. Old task-local parser/uploads are neither migrated nor deleted automatically. Shared uploads can remain dependencies of old runs: inspect references before any cleanup. Export history means disk use can grow.

## Screening and mechanism routing

Screen the main first-page text, limited to10,000 characters, with a JSON classification original_research/non_research/uncertain. Only uncertainty expands to the first three pages/24,000 characters. Missing readable text can use cropped-page OCR; persistent uncertainty needs manual review. Invalid JSON/network errors are failures, never non-research labels. Reviews/news/commentary skip downstream work; original computational/method/Communication research can pass. This classification is separate from molecular-glue relevance. DOCX/TXT windows do not represent reliable physical pages. screening.json preserves results; manual decisions remain valid only for the same input hash. Historical skipped_review is retained as a compatibility state for non-research.

New web tasks default to automatic mechanism routing after research screening: first-three-page context -> degrader/non_degrader/uncertain -> matching field profile. The routing prompt is editable and checkpointed. Mixed mechanisms, non-glue papers or insufficient evidence require review rather than forced classification. Each uncached route adds one logical LLM request, with retries potentially adding sends.

Enable at least one branch. A disabled branch is processed as skipped without downstream CSV mapping/full parsing/extraction, though early screening OCR may already have occurred. Re-enabling and resuming can reuse screening/routing caches. With routing off, explicitly select a fixed category; research screening remains, routing LLM is skipped and branch toggles do not apply. An unconfigured non-degrader branch waits for fields, never borrows degradation fields. Old CLI/tasks without routing retain the degradation-compatible default.

## Field definitions and model assignment

Switch the field branch to edit degrader/non-degrader scope, identity instruction and enabled field prompts. Full JSON/CSV exports contain routing prompt, both scopes/identity prompts, field states/instructions and routing choices. Full imports replace both branches; old single-profile JSON or CSV without branch replaces only the active branch. UTF-8 CSV minimally has field,enabled,instruction, with optional branch/scope/identity_instruction/chunk_chars/profile_id. branch is degrader/non_degrader/routing. Preserve quoted multiline prompts. Unknown branches, duplicate fields, invalid booleans or protected generated fields reject the whole import.

Custom field names accept letters (including source-language characters), digits and underscores, cannot start with a digit and are at most80 characters. They append to the base53 columns, sharing a column for the same name across branches. Annotated exports include GlueRoute; plain degradation without additions retains the original53-column contract. Check downstream schema compatibility for added columns.

Save field definitions as default atomically writes workspace/field_definitions.json. Editing/importing alone does not overwrite it. Existing tasks keep separate snapshots; loading history does not overwrite defaults and page edits do not change running requests. profiles/molgluedb.yaml is the source default; browser edits do not rewrite YAML. CLI --profile accepts an exported YAML/JSON profile.

Model assignment has six nodes. Screening, CSV-column mapping and same-article alias checking default to the GLM service (GLM_API_KEY/GLM_BASE_URL/GLM_LLM_MODEL); routing, identity/IUPAC and business fields default to the global service. Each can switch services. Keys stay out of browser/task snapshots. Changing one node model invalidates that node's LLM cache and triggers downstream merge/checks, not parser caches. Historical tasks without assignments use these defaults.

## Parsing, extraction and concurrency

Select MinerU, PaddleOCR-VL or local text for the main document. Scanned main PDFs need OCR. SI always uses local text, never OCR, but its text may be sent to the configured LLM for identity; this is not an offline pipeline. Empty/whitespace SI is checkpointed as skipped_si/no_local_text and other inputs continue. Missing/corrupt/unreadable files still fail; empty main text fails. Image-only or partly scanned SI content remains unavailable. Historical SI OCR checkpoints are not reused under this routing; original exports remain.

The identity branch reads main plus SI in chunk_chars windows. Business fields read the complete parsed main text together in parser reading order, with all enabled fields in one logical request, original source IDs/pages and block boundaries; SI is excluded. Parser reading-order errors are not magically corrected. Web field concurrency is1; old larger field_workers values do not create multiple full-text requests. Oversized context raises an explicit error rather than truncating or falling back to chunks; use a compatible longer-context model and resume. Invalid JSON is a failure, not a success checkpoint. Old field-chunk checkpoints cannot stand in for full-text results; compatible identity/parsing checkpoints remain reusable. Retry sends can exceed one physical API call. Earlier notes describing chunked main business fields are superseded by this full-text behavior.

Document workers default2, global parsing2, per-article LLM4 and global LLM8. Automatic branch scheduling shares available per-article/global slots; manual CLI mode --manual-branch-concurrency restores explicit identity/field limits where applicable. One request carries all enabled fields, not one full-text request per field. Require at least one business field. OPSIN is not an LLM request and runs sequentially within each article. Concurrency changes speed, not semantic coverage or token savings. Two articles capped at16 each with a global16 still share at most16.

GLM/global services have separate adaptive429 states: lower concurrency, cooldown and event counts, displayed with node/model. A429 halves effective concurrency to a minimum1; in-flight work is not revoked. Respect Retry-After seconds/dates, increasing cooldown/jitter and configured finite retries, with pause responsiveness. Backoff occupies no article/global request slots. This run only decreases the limit; a new/resumed invocation resets counters/limits. Concurrency cannot fix account exhaustion. The mechanism covers workbench LLMs, not every OCR/PubChem/legacy client.

## Structures, names and alias review

Join within an article by explicit compound labels/names. Identity prompts put a clear number such as11a in label/Name and the full systematic name only in IUPAC, without adding unstated stereo. Preserve alternate names in name_candidates. Normalize HTML whitespace and deduplicate identical lines while retaining evidence; SMILES is case-sensitive and IUPAC stereo differences remain. Similar descriptions get possible_duplicate_values:<field>, not automatic deletion of distinct conditions.

Article CSVs supplement structures, not activity. Standard SMILES plus compound_id or Name columns need no model; unknown/ambiguous headers use a checkpointed LLM mapping after research screening. Supply actual headers and first5 nonempty rows, max400 characters/cell and20,000 total. The model may select existing columns only, never generate/repair values. Validate the full original table with RDKit; invalid mappings fail. Preserve csv_mappings samples/hash/mapping and csv_llm_column_mapping_requires_review. Explicit label/name matching ignores case/spacing and conventional compound prefixes, never row order or guessed aliases. Preserve mixed labels that cannot be matched explicitly. Irregular row widths/duplicate headers fail before model use.

Decode strictly with UTF-8, BOM-aware UTF-16 and GB18030; an explicit UTF-8-first/Windows-1252 fallback is available for western article CSVs, not reference CSVs. Never ignore bad bytes. Successful decoding does not make bibliography/expression data a structure table. Resolve every IUPAC independently using local OPSIN when enabled. Online OPSIN and PubChem fallbacks default off and require the main resolution switch; PubChem uses the original name only after OPSIN has no structure and always requires review. This MolGlue workflow has no LLM name-repair/backfill node; original Scout pipelines retain their own richer capabilities.

Compare all source/CSV/resolved candidates by canonical isomeric SMILES, preserving stereo, isotopes, salt components and tautomers. Conflicting valid candidates produce structure_source_conflict and empty final SMILES, preserving structure_provenance.candidates and structure_candidates.csv. CSV stereo versus unspecified IUPAC remains a conflict; never erase stereo or favor CSV automatically. One unique valid structure may remain even when another name fails, with multiple_iupac_unresolved/iupac_resolution_unavailable and review. All failures leave no structure. Ambiguous identity matching is ambiguous_csv_compound_match; unmatched CSV rows stay separate with csv_only_no_article_match. Changed CSV reruns binding/checking while reusing unaffected parsing/LLM results. Inputs never change.

A structure-record exception preserves fields/candidates/error location as structure_processing_failed, does not save a success checkpoint and allows other records to continue. Pause is not swallowed as a record error. Persistent unwritable progress/export storage stops the task. Windows transient replacement failures retry at most6 times (1.55seconds total); persistent errors retain old files and record location/system code in error_diagnostic.json without credentials/provider response/local-variable dumps.

Same-article alias Agent review defaults on (--no-merge-aliases disables new CLI tasks). It sees the identity inventory and at most6 evidence items per record, not the full paper. Above90,000 characters it marks review without truncation/guessing. Failure retains rows with alias_agent_failed. Hard structure checks reject merging different stereo/isotope/salt forms, ambiguous mappings or unresolved/failed structure checks; alias_structure_conflict records disagreement. Explicit aliases can merge complementary structure/activity, preserving all distinct descriptions. No cross-article merge. merged_records preserves full originals, alias_merge groups/reasons, name_candidates aliases and agent_alias_merge_requires_review. Same target/activity or similar structures are insufficient.

## Reference library and article-level annotations

An optional historical reference CSV only matches canonical structures to DATAID/aliases/conflicts. It does not supply activity, field prompts or article structure rows and is never updated. A selected reference inside an article folder is excluded from its supplemental tables. Unique existing DATAID can be retained; new IDs stay blank for database assignment. Same compounds across papers remain separate evidence records. Choose explicit append-evidence versus overwrite policy outside this tool.

Preserve explicitly bound PDB/CryoEM IDs. Source-verified article-level IDs without compound binding may optionally associate with all final-valid-SMILES records of that article, not the whole batch or conflict rows. Do not broadcast IDs already bound elsewhere in the article, ligand codes, or unsupported source strings. Mark article_level_association:PDB/CryoEM, binding_scope=article and not_confirmed_compound_binding=true; these rows enter review, not ready_for_import. Keep original article_annotations.json. Disable the option for explicit bindings only.

## Outputs and review

Each complete export writes a new exports/<generation> before atomically switching its manifest. Earlier generations remain.

| Artifact | Content |
|---|---|
| molgluedb_import.csv | All candidate rows, original53 columns plus explicitly added custom columns; not preapproved data |
| molgluedb_annotated.csv | Base values with RecordID/DocumentID/review flags/canonical structure/routing provenance |
| review_queue.csv | Program-flagged candidates |
| same_smiles_different_names.csv | Focused alias review |
| structure_candidates.csv | Every source candidate with raw/canonical SMILES, IUPAC and RecordID |
| ready_for_import.csv | Only unflagged subset, not scientific certification |
| extraction_evidence.json | Values, file/page/block/quote, source structures, reference matches and original merged rows |
| run_summary.json | Completed/failed/skipped/review states, hashes and counts |

Keep historical spellings such as StdInChl. Missing cells remain blank. A single-dose70% degradation at100nM is not DC50 or automatically Dmax. Multiline experiment descriptions use standard CSV quoting. RDKit generates Formula/MolWeight/ExactMass/clogP/tPSA/counts/InChI/InChIKey with method/version, Lipinski HBA/HBD and isotope-aware formula. logP_exp/logD_exp/logS_exp require actual reported experiments; logS stays blank without a specified predictor.

Pharmacophore/Core use user-defined profiles/structure_rules.yaml: Dihydrouracil then Glutarimide, else miscellaneous; Core prioritizes ThalidomideType then LenalidomideType, else Non-domideType. Multiple matches are flagged with rule/match details. Missing/invalid structures get structure_classification_unavailable, not a no-match label. Rules preserve graph element/bond/aromatic semantics without hydrogen/radical/stereo constraints; the supplied Dihydrouracil [N] parses as radical nitrogen, requiring intent review. Rule changes invalidate structure checking, not OCR/text extraction. Labels are user-defined classes, not independent chemistry certification.

ResearchStage/TherapeuticUsage remain blank: no extraction, web lookup or reference backfill. Optional future enrichment should separately verify identity, trial/regulatory source, region, indication, query date and conflicts; trial Completed is not approval and absent registration is not automatically preclinical.

Review flags cover same_smiles_different_names, same_document_name_multiple_structures, multiple_database_ids, database_id_multiple_structures, missing_smiles/invalid_smiles, inchikey_smiles_mismatch, unspecified_stereochemistry, iupac_structure_requires_review, pubchem_structure_requires_review, conflicting_values:<field>, unverified_evidence:<field>, unverified_smiles_text, unverified_compound_label, no_enabled_fields_extracted, missing_doi, invalid_is_active and invalid_binding_mode. Unsupported quotes/SMILES are rejected as candidate values. Flags are review leads, not an error count; unflagged output can still have scientific misbinding.

Offline existing-CSV review: `python scripts/mark_smiles_name_review.py new.csv --reference-csv historical.csv --output runs/csv_review`. It adds flags/evidence indexes without model/OCR calls, source changes, field recalculation or row deduplication.

## Pause, resume and network

Pause stops new work and waits for active requests to return/timeout before checkpointed exit. Preserve completed article exports and partial internal checkpoints; incomplete article rows do not enter complete candidate tables. One article failure does not prevent saving others. A completed batch can contain documents_needing_review; inspect per-document state.

Load an existing task, inspect configuration/routing/fields and explicitly resume with current settings. External task registration requires an absolute original32-character task-ID directory with config.json/tasks and valid original input paths; it registers in place without copying, rewriting or running. A lone checkpoint JSON or relocated inputs cannot be automatically remapped. Same-ID location conflicts are rejected.

Checkpoints bind input/prompt/model/settings/content hashes, using temporary writes, fsync and same-directory replacement. Changed prompts/models invalidate relevant LLM nodes; changed scope can invalidate identity; changed content invalidates related parsing/extraction and manual screening. OS locks prevent concurrent task/cache writers and release on crash. One web batch runs at a time with internal article concurrency. Remote MinerU/Paddle task IDs permit continued polling when still valid; failed/expired tasks are resubmitted later. A processed API response lost before local commit can be requested/charged again: no exactly-once billing guarantee.

LLM and MinerU upload/poll/download clients default trust_env=False through BYPASS_SYSTEM_PROXY=true, retaining TLS verification and leaving OS proxy settings unchanged. Set false in the service environment and restart when a proxy is required. This does not bypass network permissions. Other independent clients may have different proxy behavior.

```powershell
python scripts/run_molglue.py run D:/papers/article.pdf --si D:/papers/si.pdf --compound-csv D:/papers/structures.csv --output runs/article01 --backend mineru --document-workers 1 --parse-workers 2 --agent-workers 4 --iupac-workers 2 --field-workers 1 --global-llm-workers 4
python scripts/run_molglue.py resume runs/article01
python scripts/run_molglue.py resume runs/article01 --profile D:/profiles/custom.json
```

run refuses existing tasks; use resume. Ctrl+C requests cooperative pause. CLI custom tasks are resumed through CLI; web history tracks registered web task IDs. --no-resolve-iupac disables conversion; --opsin-remote-fallback/--pubchem-fallback explicitly enable those nodes. Resume setting changes only after pause completes; restart code only when tasks are stopped. Never update running requests in place.

## Development and validation

Dependencies flow from entries/scripts/web to workflows/pipelines/graph, then agents/services/clients, then core/config. core/checkpoints.py is shared; package code does not reverse-import scripts/examples. Original entry compatibility does not imply identical behavior to Scout or this workbench. Adding database columns is an explicit profile/database schema change, not a prompt-only change. For a different mechanism, save a suitable profile and avoid storing non-degradation effects in degradation-specific fields.

Run `python -B -m unittest discover -s tests -v`. Offline fixtures test screening,53-column contracts, source quotes, cache invalidation, failure/pause recovery, atomic storage/locks, conflicts and local API protections without paid calls. Validate real extraction with a small manually checked paper set. Current text workflow does not reconstruct SMILES from structure drawings, digitize curves or guarantee cross-page-table/alias recall. Separate image evidence workflows are documented in VISION_EXTRACTION.md; they do not silently replace structure/activity fields.
