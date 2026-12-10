# Structure provenance and conflicts

| Field | Meaning |
|---|---|
| smiles | Final usable structure; empty for unresolved CSV conflicts/invalid input |
| smiles_status | extracted / cross_source_agreement / csv_only_unverified / conflict / invalid_csv / missing |
| smiles_before_csv | Original pipeline selection before CSV comparison |
| verification | Current status; Review-Required on conflict |
| verification_before_csv | Full original status/method/mass_check snapshot |
| structure_candidates | Original/canonical SMILES by source, file, row/page, IUPAC and validation |
| smiles_by_source | All source-specific SMILES side by side |
| structure_resolution_history | Original multi-source arbitration, candidate checks, selection, reliability and review reason |
| review_flags | Including csv_structure_conflict, invalid_csv_smiles and csv_only_unverified |

Compare RDKit canonical isomeric SMILES while preserving stereo, salts and tautomers. Identifiers remain case-sensitive; normalized aliases matching multiple compounds require review. Retain duplicate CSV rows and multiple files as provenance.

Agreement preserves original verification and records cross-source agreement; CSV origin alone does not promote confidence. CSV-only structures remain uncorroborated. Conflicts do not delete bound activity and later backfill must not erase conflict evidence.

structure_sources.csv is one row per candidate. compounds.csv includes final/prior values, source maps and original/current checks; JSON holds complete stage detail. Store manual adoption in a separate review record. The frontend does not directly rewrite source candidates.
