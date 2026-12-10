# From Scout output to DrugMasterSkills

## What users provide

1. Download the full **`knowledge.json`** export. Keep the rest of the Scout run for provenance and resumption. Excel is a display format; it is not the lossless import input.
2. Provide your design requirements in ordinary language: target/readout, desired improvement, constraints and budget where known.
3. Give these to an Agent with all four [DrugMasterSkills](https://github.com/Zzy522/DrugMasterSkills) role folders, revision `scout.1` or later. The Agent prepares mapping and project files for you.

Suggested request:

> Use this Scout knowledge.json and my design brief with DrugMasterSkills. Curate and validate the full library, report excluded records, preserve source-specific structures and confidence, choose justified seeds, and continue through the design workflow using the configured tools. Keep unresolved scientific requirements explicit.

## What the receiving Agent does

Read DrugMasterSkills `medchem-optimize/references/scout-import.md`. From its package root:

```powershell
python medchem-optimize/scripts/medchem_runtime.py import-scout --input knowledge.json --requirements-file design-requirements.txt --output imports/scout-001
python medchem-optimize/scripts/medchem_runtime.py validate-scout --bundle imports/scout-001
python medchem-optimize/scripts/medchem_runtime.py connect-scout --bundle imports/scout-001 --project project.json --run runs/design
python medchem-optimize/scripts/medchem_runtime.py status --run runs/design
```

The Agent saves the brief, classifies custom fields with an optional `--field-policy` file, and authors `project.json` after reviewing the accepted library. It follows `status.context_entry` after connection. An unknown custom field returns `needs_field_mapping`: the Agent reads its original extraction prompt and evidence, supplies a justified classification and creates a new import. It must not call arbitrary numerical fields activity or arbitrary prose SAR.

## Quality and provenance

Each accepted source entry needs a name/IUPAC name/article compound label, a valid unconflicted structure, and at least one explicitly bound, evidenced activity **or** SAR record. Article-level context alone does not qualify every compound in that article. Invalid or missing structures, unresolved review flags, CSV-only unverified structures, conflicting sources, unsupported evidence and invalid bindings remain outside the design library. Negative/inactive results count; untested and unknown placeholders alone do not.

`curated_knowledge.json` is the accepted library. `quarantine.json` contains excluded records and reasons. `source_snapshot.json` preserves the original export byte-for-byte. Profile prompts, custom fields, multi-source SMILES, confidence and verification are retained in accepted records or the audit bundle as appropriate. No source is silently overwritten. Keep the entire import directory alongside the design run.

The importer resides in DrugMasterSkills and does not require a local Scout installation. It uses the existing export schema; no Scout extraction-code changes are required. This automated quality check verifies structure validity, identity, evidence links and completeness, not the scientific truth of every original paper. The Agent still reviews assay comparability and SAR applicability during design.
