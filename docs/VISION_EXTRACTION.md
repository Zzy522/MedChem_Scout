# Workbench image evidence extraction

This separate image workflow extracts experimental panels and their reported observations. It is not a new structure-image OCR toggle in the Scout frontend and is not the separate quantitative WB grayscale project.

## Four modes

Start `python scripts/run_molglue_web.py` and choose the mode:

| Mode | Input and output |
|---|---|
| Text only | Main/SI workflow; ArticleID and DocumentID supplement base business columns |
| Images only | Existing task or image-test directory; independent paths, compound links and activity descriptions |
| Text plus images | Normal literature input with MinerU; bind images after text identity extraction; preserve text export and add supplemented.csv |
| Images supplement existing CSV | Upload/specify CSV, choose an existing parse source, preview article/compound column mappings; preserve original columns/order in a new file |

ArticleID is the original article-folder name; DocumentID is stable task identity. Reuse the configured API/key with an optional separate vision model,1-8 concurrent images and extra extraction requirements. Changing requirements affects image-request caches only.

For CSV supplementation, select a historical config.json or image-test manifest.json, read/select articles, upload or specify CSV, preview and map article/document/name/record columns. A single-paper CSV may assign one article globally; multi-article inputs need article/DocumentID rather than guessed row matching. Match same-article record ID first, then names/aliases. Preserve unmatched/ambiguous rows with flags. Prefer historical molgluedb_annotated.csv with RecordID/DocumentID. Save a source CSV snapshot, deduplicate merged image paths/descriptions and never overwrite original text activity.

## Progress and manual review

Show selected/completed counts separately from whole-paper coverage. Unselected figures do not mark every compound incomplete or prove no relevant experiments. Status distinguishes unselected, waiting, failed, no relevant panel, extracted and review required.

From a historical task inspect source figures, experimental crops, conditions and descriptions. Run all/selected/failed-only images; pause waits for an active request to return/timeout and saves checkpoints. Partial image reruns in text-plus-image mode do not rerun text.

The editor can bind original labels to article compounds, edit descriptions and0-1 normalized bbox relative to the displayed crop source. Zoom to inspect; save recrops/reexports locally without model calls. Full association JSON permits adding/removing compounds. Manual changes are a separate override layer retained by ordinary exports; changed underlying model results mark manual_override_stale for rechecking. image_results.zip includes CSV and relative-path images. Full request/response traces remain under vision/<article>/logs and static review pages.

## Existing MinerU-cache CLI

This independent pilot does not resubmit MinerU or rerun structure parsing. VLM_MODEL defaults to deepseek-flash and uses DASHSCOPE_API_KEY/DASHSCOPE_BASE_URL (existing OPENAI_API_KEY/OPENAI_API_BASE aliases also work). Configure a provider/model that actually accepts the compatible multimodal Chat Completions requests; text-model settings remain separate. Install documented dependencies including Pillow.

```powershell
python scripts/run_vision_from_parse.py prepare --run-config runs/molglue/TASK/config.json --articles 117 118 --output outputs/vision_pilot
python scripts/run_vision_from_parse.py extract --output outputs/vision_pilot --articles 117 --figures p6-b88
python scripts/run_vision_from_parse.py extract --output outputs/vision_pilot --articles 117 --limit 2
python scripts/run_vision_from_parse.py extract --output outputs/vision_pilot --articles 117 118
python scripts/run_vision_from_parse.py export --output outputs/vision_pilot
```

prepare accepts article names/IDs, or all when omitted. --cache-dir overrides a root containing parser/<hash>/mineru_full.zip. Match via content/config signatures, validated main checkpoints or PDF hashes within ZIPs and record the basis in manifest.json. Provider-rewritten PDFs may not share original byte hashes. Choose the newest match while retaining candidate details; missing_cache never triggers order guessing or network reparse.

Open index.html to browse. Preserve original article-folder names with Windows-safe substitutions/short-ID collision suffixes. Keep immutable original caches and one auditable image snapshot per source rather than copies per compound. compounds.json imports historical task records and accepts explicit aliases, for example [{"id":"compound-7","name":"Ponatinib","aliases":["7","compound 7","Ponatinib"]}]. Matching is exact normalized within the article; unresolved/ambiguous labels remain flagged, never guessed SMILES. Images can still be read without historical compounds.

--limit counts source figures selected, including cache hits, not model calls. A figure may need context supplementation, panel review or page localization. Omitting --figures covers all article figures; unfinished figures remain explicit. Inputs include source image, same/neighbor-page caption/title/table candidates, relevant body references and article compounds, not default full text. If a recognized figure number reveals additional references, an extra contextual extraction occurs.

The VLM proposes panel bboxes; local crops are then checked with source plus actual crop. At most one bbox correction occurs. When source labels are incomplete and the original PDF is unchanged, render/localize the relevant page. Unreliable crops fall back to complete source/page with review flags; invalid coordinates fail rather than being clipped/guessed. Default sent longest side2400 pixels (--max-side overrides), without padding. Record sent/original dimensions and snapshots; normalize EXIF orientation before cropping.

Cache identity includes image, context, model, prompt and resize settings. --force requests again while retaining old logs. Update vision/client.py PROMPT_VERSION when changing prompts. Invalid article/figure selections fail, not empty success. A failed figure does not block others but yields nonzero final exit.

## Artifacts and export semantics

Top-level manifest.json/results.csv/index.html/last_run.json summarize the pilot. Each article has article.json, compounds.json, figures.json, text_blocks.json, sources, Proteomic/ and WB/ crops, image_registry.json, observations.json, compound_figure_links.json, extraction_status.json, review.html and per-image results/errors.

logs contains llm.jsonl, requests, responses, inputs, crops, pages and checkpoints. Responses preserve actual returned provider content/usage; local keys and duplicate Base64 are not logged. Errors preserve type/status/request ID without raw SDK exception bodies that could contain secrets/images. Review HTML escapes content and displays source/crops/results/requests/responses.

CSV uses UTF-8 BOM, forward-slash relative paths and columns ArticleID, DocumentID, CompoundID, CompoundName, ProteomicsFolderName, ProteomicsActivityDescription, WB_1/WB_id_1/WB_Activity_1 through WB_4/WB_id_4/WB_Activity_4, ImageExtractionStatus, ImageReviewNotes, ReviewNotes. One row per article-compound; proteomics paths use semicolons and descriptions are path-prefixed lines. Each WB description stays bound to its image/original figure label. Shared panels reuse paths but retain compound-specific descriptions. WB_id preserves the original label. CSV shows the first4 panels in source order; all panels/associations remain in JSON/review, with overflow noted. Existing compounds with no images retain empty columns; unbound panels remain in observations/review.

Initial numbering follows page/panel order; partial reruns append new numbers without renaming assigned paths. Changed crops preserve historical images while CSV references current results. Byte-identical same-type crops deduplicate; merely similar experiments do not. Editing compounds.json followed by export rematches locally without another image call.

## Validation and scope

Run `python -m unittest tests.test_vision -v` and tests.test_vision_workbench. Coverage includes MinerU versions/cache matching, path/bbox checks, crop correction, shared compounds/panels, WB limits, ambiguous aliases, isolated failures, logs/cache invalidation, mode configuration, CSV idempotence, article isolation, text-plus-image recovery, manual overrides and HTTP interfaces. Image observations append evidence without automatically replacing business fields. Main-text cache sources are supported; SI images require independently available parse artifacts. Offline fixtures do not measure real VLM accuracy.
