# User guide

## Prepare inputs

```text
papers/
  paper-01/
    main.pdf
    supporting_information.pdf
    compounds.csv
```

Choose **Scan** and check Main text, SI, CSV / Excel and Attachment roles. Resolve multiple main-text candidates before starting. Choose **Reuse cached OCR**, or provide a `medchem-parse-v1` manifest exported by the workbench. Referenced files are checked by hash. Convert legacy `.doc` files to `.docx` locally.

## Configure services

Enter the compatible **API Base URL**, an available **Model name** and **API Key**. Chat Completions and Responses are supported. For document OCR choose **MinerU OCR** under **Main text parser** and enter **MinerU API key (required for OCR)**. **Check environment** checks local dependencies and the presence of settings; it does not authenticate remote APIs.

Under **Existing parses and structure tools**, enter Java and OPSIN JAR paths. The official JAR can be placed in `third_party/`. **Enable PubChem lookup** controls the original structure lookup. The structure-image OCR checkbox has been removed. MinerU document OCR remains available; the optional DECIMER implementation remains available to developers outside this browser flow.

**Concurrent articles** allows 1–16 articles. **Max LLM concurrency** limits all requests across articles and extraction stages within one run to 1–64; these limits do not multiply. Defaults are two articles and three LLM requests. One server executes one run at a time.

## Extraction workflows

**Classic extraction** retains original classification, fixed activity extraction, verification and binding. The template selects output fields; the full original result is retained.

The **Field workbench** exposes each field's name, type, scope, sources, enabled state and prompt. Structure and ID fields are reserved. **Generate prompt draft** uses a local template without a model call. Add endpoint definitions and exclusions, then export / import profiles as JSON. Enhanced table verification adds table summaries and extra custom-field checks.

For example, Dmax requires an explicitly reported maximum degradation value; a percentage at one dose must not automatically become Dmax. New fields still undergo quotation, value / unit and compound-binding checks. Configuration alone does not establish scientific correctness.

## Pause and resume

**Pause** stops scheduling new requests. Active requests finish or time out before checkpoints are saved; wait for **Paused**. Closing the browser does not stop workers. Restart with the same `--root` for history. Unexpected exits appear as **Interrupted**.

**Resume** retains frozen fields, models, table settings and inputs; credentials may be re-entered. Create a new run after changing these settings or engine code. Preserve complete run directories and original code for historical runs. The English revision changes code fingerprints; use its archived predecessor to resume older runs. New runs can reuse OCR caches.

## Review and export

Inspect the **Review queue**, structure sources and source evidence. `smiles_status=conflict` leaves final SMILES empty. `smiles_before_csv` preserves the earlier structure and `verification_before_csv` preserves confidence and mass checks. `structure_sources.csv` has one row per source with original / canonical SMILES, file, row / page and verification.

The UI supports review and export without directly overwriting scientific results. Store manual corrections and evidence separately for a new data version. JSON / SQLite / CSV retain content beyond Excel limits. Offline demos verify software behavior only; real extraction needs your own literature and billed API access.
