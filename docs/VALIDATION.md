# 0.1.1 English interface validation (2026-12-10)

- Scout: 242 passed, 1 skipped, 15 subtests passed. The skip requires an unavailable historical export fixture.
- All tracked Python files parse; comments and docstrings contain no Chinese text.
- All 11 standalone frontend / template files contain no Chinese UI text; 9 JavaScript units pass Node syntax checks.
- Modified Python control flow and numeric literals are unchanged; display strings, documentation and version strings differ.
- Both offline extraction flows completed through the browser; custom-field resume reused its checkpoint. MinerU credentials and concurrency controls remain visible; structure-image OCR is absent.
- Original source file hashes remain unchanged. Historic data and scientific quotations are preserved.
- No paid model, MinerU remote request or new scientific accuracy benchmark was run.

See [machine-readable validation](english_validation.json) and [revision notes](ENGLISH_INTERFACE.md). The original 0.1.0 validation below is retained as historical documentation.


## Historical0.1.0 validation (2026-12-10)

Windows/Python3.10/RDKit2026.03.1:242 passed,1 skipped,15 subtests passed. The skip test_saved_export_reconciles requires a local historical full-run fixture absent from the source delivery; see test_receipt.json. Tests covered real worker subprocesses for both offline modes, exports/resume, CSV provenance/conflicts/stereo/invalid values, original mass checks/activity binding, custom-field evidence checks, image-cache adaptation, shared concurrency and credential exclusion. Browser checks covered classic/custom fields, table enhancement, concurrency, traces, export and resume, including narrow layouts. Local Java/OPSIN converted ethanol to C(C)O and backup ZIP CRC checks passed.

All82 external-V2 Python files were retained:75 ASTs matched after package renaming and7 intentionally adapted concurrency, Windows checkpoint paths, evidence/schema/export/field behavior and CSV/task identities. Scout and embedded measurement_evidence were added. See source_parity.json and source_manifest.json. AST parity does not guarantee identical extraction under changing models. No paid extraction, new accuracy benchmark or DECIMER model validation was run. Demo conflicts/activity are engineering fixtures. Release archives exclude credentials, user runs, papers, JARs and weights.
