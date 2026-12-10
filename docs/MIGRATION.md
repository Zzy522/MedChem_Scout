# Sources, backups and migration

The independent import name medchem_scout and distribution medchem-scout can coexist with DrugMaster's embedded medchem_agent. Original directories were not renamed in place, overwritten or deleted.

The complete original MedChem_Agent structure/activity pipeline had been reorganized in the external MedChem_AgentV2 into pipelines/ and services/. Scout uses that organization as its migration base, retaining functions/algorithms and original auxiliary scripts/tests, then adding its frontend. Historical names remain in provenance records.

DrugMaster/MedChem_AgentV2_literature and the external V2 are different snapshots. The embedded version includes stricter value/unit/compound-binding verification and study-specific defaults. Scout adopted the verification into measurement_evidence.py, evidence.py and general/workflow.py while retaining general defaults; it did not impose a study-specific TARGET_ONLY restriction on everyone. Both original directories remain separately preserved.

source_manifest.json records pre-migration SHA256 and destinations. Six benchmark CSVs came from the original outputs/benchmark_release_20260907 and remain tests/fixtures/benchmark: historical scoring-contract fixtures, not new performance results.

Local historical backups under DrugMaster/backups/20261210-before-scout include MedChem_Agent.zip (12,541 files), MedChem_AgentV2.zip (6,234 files), per-file hash/size manifests and host-before-upgrade files/patches. Credentials, Git internals, environments and caches stayed at their original locations rather than entering release archives. Original data remains local; Git contains source, documentation and required fixtures. Skills0.2.0 is preserved under the host releases/medchem-skills/0.2.0/source; new runs use0.3.4.

The Agent-package delivery has an additional backups/20261210-before-agent-bundles snapshot: both repository HEAD archives, historical libraries/runs, checksums and a Scout core-file baseline. Agent wrappers live outside medchem_scout/. Original core Python/YAML bytes are checked against that baseline; documentation-only changes do not change extraction logic. Old frozen runs must use their original code and inputs.
