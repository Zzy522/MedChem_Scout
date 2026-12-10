# General MedChem workbench

The default web page is a general medicinal chemistry workflow. The former fixed-column MolGlueDB interface remains at `/legacy`. API keys stay in `.env`; they are never included in task configuration or exports.

## Run locally

```powershell
conda activate medchem-agent
python scripts/run_molglue_web.py --port 8765
```

Open `http://127.0.0.1:8765`. Import article folders or a ZIP, inspect the detected main/SI/table roles, select the inhibitor or degrader template, and edit property prompts if needed. Prompt assistance displays an editable draft before adoption. Generated prompts and knowledge-base descriptions are English. Verbatim source quotations and original filenames remain unchanged.

The default inhibitor fields are IC50, Ki, Kd and SAR. The degrader fields are DC50, Dmax and SAR. Users can add fields and choose compound, series, article or automatic scope. Missing values are not inferred. Different experimental systems, targets, treatment times and methods remain distinct observations. EC50 is not relabeled as DC50 and a fixed-dose degradation percentage is not automatically Dmax.

## Pipeline and checkpoints

1. Discover article groups, safely expand ZIP files, hash source files, and preview file roles. Correct ambiguous roles before running. Identical main PDFs share OCR and one article identity; complementary SI files are retained.
2. Parse the complete main PDF using MinerU, or reuse a valid existing parse. SI cannot enter the OCR path.
3. Classify the article using its title, abstract and early sections. Reviews are recorded as `skipped_review`; uncertain classifications are held as `needs_classification_review`. Neither enters identity, structure or property extraction.
4. Build an evidence-supported inventory of research compounds, including inactive tested analogues and optional controls. Exclude intermediates, building blocks, background compounds and reagents. Inventories involving synthesis-yield tables, by-products or possible scaffold fragments receive one shared role review against the article context before name/property extraction. Number ranges are not expanded without explicit individual records.
5. Read SI text locally, extract only IUPAC/systematic names, validate quotations and identifiers, and resolve names using local OPSIN. Bind CSV/XLSX/XLS SMILES by explicit identifiers or verified aliases, never row order. Conflicting structures remain unresolved for review.
6. Extract each configured property across all compounds in document chunks. SAR is a separate article-level pass, not one request per molecule; individual statements retain article/series/compound scope.
7. Publish complete CSV, JSON, SQLite and XLSX generations, switching the export manifest only after files are written.

Each LLM request has a checksum-verified checkpoint keyed by prompt, model, temperature, workflow prompt version and input. Updating one property prompt reuses unaffected identity, structure and property requests. Failed requests are not saved as successful checkpoints. Process locks prevent concurrent writes to the same run or OCR object. Original source files are not modified.

Oversized or malformed property responses can be split into smaller input nodes. Successful children are checkpointed separately and then assembled; a truncated response is never treated as a complete record list. Explicitly labelled target/value pairs such as `HDAC1: 0.013; HDAC6: >5` are expanded into separate measurements while preserving shared source evidence. Unlabelled or mismatched multi-target pairs are held for review rather than assigned by guessed order.

## OCR first, extraction later

The interface has three execution modes:

- **Main-text OCR only**: creates complete main-text parses and a `parse_manifest.json` index without LLM extraction.
- **Extract from existing parses only**: requires valid cached parses. Missing or damaged parses are reported; this mode never submits a replacement OCR request.
- **Parse and extract, reusing valid caches**: reuses valid parses and obtains missing main-text parses as needed.

The cache is content-addressed under `cache/ocr/<digest>/parsed_document.json`. `cache_manifest.json` validates source and parsed content. `parse_manifest.json` links article groups, original main files and parse files with SHA-256 hashes. Importing a manifest verifies both files before reuse. The manifest is an index, not a self-contained copy: referenced local files must remain accessible.

```powershell
# First stage: all main PDFs. SI is never OCRed.
python scripts/run_general_batch.py D:/papers --mode ocr --output runs/ocr --cache runs/shared_cache

# Second stage: use existing main parses only.
python scripts/run_general_batch.py --parse-manifest runs/ocr/parse_manifest.json --mode parsed --profile inhibitor --output runs/extraction --cache runs/shared_cache

# Re-run the same command to resume checkpoints. A custom exported profile is supported.
python scripts/run_general_batch.py --manifest runs/extraction/input_manifest.json --mode parsed --profile-file my_profile.json --output runs/extraction --cache runs/shared_cache

# Complete 30 research articles, skipping reviews and replacing failures where possible.
python scripts/run_general_campaign.py D:/papers --profile inhibitor --target 30 --output runs/research30 --cache runs/shared_cache --mode parsed
python scripts/run_general_campaign.py --output runs/research30 --resume

# Process every discovered article, skipping reviews without a research quota.
python scripts/run_general_campaign.py D:/papers --profile inhibitor --all --mode parsed --output runs/all_papers --cache runs/shared_cache
python scripts/run_general_campaign.py --output runs/all_papers --resume --all
```

The web interface supports pause, resume with edited properties and individual-article reruns. Successful nodes are reused, not forcibly repeated. Open a command-line task by entering its output directory. Resume only after its command-line process has stopped.

## SI selection and limitations

PDF text is read using PyMuPDF; DOCX paragraphs and tables are read in document order. Full extracted SI text is cached locally before selection. Default selection uses chemical-name fragments and adjacent context, followed by a separate identifier search for research compounds whose names remain unresolved. Several windows from the same page are verified against the full original text block, avoiding accidental loss of evidence from another window.

`si_selection.json` records selected source blocks, additional identifier windows and unresolved labels. `si_status.json` records full/selected character counts and text coverage. **Text coverage is not measured name recall.** Unusual naming, layout corruption, or names split across blocks can still be missed. The **Full-text recheck** option submits all readable SI text in chunks; it costs more tokens and still cannot recover text contained only in images. No SI OCR, image recognition, inferred IUPAC or generated SMILES is used.

OPSIN success establishes that a name is parseable, not that it has been assigned to the correct compound. Assignment still requires source evidence; unresolved or conflicting cases remain in the review queue. SI local text is used only for names, not activity or SAR extraction. Activity properties may use the main text and relevant accompanying data tables.

ZIP packages are expanded with path, file-count and size checks. RAR/7z and legacy `.doc` documents require local conversion; unsupported files are reported. XLSX/XLS are read as stored cell values, without executing formulas or macros. Relevant compound tables preserve sheet/row provenance. Images embedded in spreadsheets are not interpreted. Tables with unclear headers need review.

## Knowledge-base tables

| Table | Purpose |
| --- | --- |
| `articles` | Article identity, type/skip reason, field status, coverage and article-level SAR synthesis |
| `compounds` | Article-scoped compound identity, IUPAC, validated structure, selected measurements and review flags |
| `observations` | Individual field values with assay conditions and compound links |
| `sar_statements` | Author SAR/design conclusions with scope, explicit compound links and English evidence-based summaries |
| `evidence` | Verbatim quotations, source IDs, filenames, pages and table locations |
| `review_queue` | Missing/conflicting structures, unsupported candidates and input-quality issues |

Article-wide SAR is stored once and is not duplicated into every compound row. The article synthesis assembles extracted, evidence-linked conclusions; it is not a new ungrounded design hypothesis. Original author wording and generated summaries are distinguished. A consumer Agent should follow evidence links and honor scope and review status.

JSON/SQLite/CSV retain full text. XLSX cells exceeding 32,767 characters are truncated for display. Export generations are retained so earlier results remain inspectable. A completed run means processing finished, not that all compounds had recoverable structures or that extraction recall was measured against an expert gold standard.

`sar_statements` is the text-property subset of `observations`: `statement_id` equals the corresponding `observation_id`. Do not add the two tables when counting unique results. List/dictionary columns in CSV are JSON strings; parse them before joining `compound_ids`, `evidence_ids` or statement-ID arrays. Compound IDs are article-scoped, so the same printed label in different papers is not a shared identity. Empty measurements mean not reported or not verified, not zero activity.

Publisher CSVs are read without dropping undecodable bytes. UTF-8 and UTF-16 are recognized first. An explicit Windows-1252 micro-unit signature prevents `µM` being silently decoded as a CJK character by the GB18030 fallback. Other ambiguous encodings still require an explicit encoding or source conversion.

## Validation

```powershell
python -m unittest discover -s tests -v
```

Regression tests cover case-sensitive identifiers, fabricated values, unit mismatches, IUPAC source support, SI OCR exclusion, ZIP traversal, publisher CSV headers, local spreadsheet provenance, parse integrity/import, article-level SAR, review skipping, research-article quotas and selective checkpoint reuse.
