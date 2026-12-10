# Agent delivery agent.1

Delivery layout: START_HERE.md for initial setup, README.md for users, AGENTS.md and role SKILL.md files for host Agents, agent_tools for invocation/packaging/selftests, examples for explicitly labeled configuration or engineering fixtures, and docs for diagrams and operation. The combined bundle preserves both independent components.

Build with agent_tools/package.py build; combine two verified archives with combine. PACKAGE_MANIFEST.json hashes delivered files, and ZIP sidecars hash whole archives. Repeated builds from identical bytes are deterministic. Install writes project-local .agents/skills only, is idempotent for identical content, and refuses a different existing Skill. Verification detects accidental changes; checksums are not cryptographic publisher signatures.

Archives exclude Git internals, private credentials, user runs/libraries, original papers, caches, JARs and model weights. Explicit engineering examples are labeled and isolated. Never build a release with private data added to allowlisted source/docs/examples. Historical source-language scientific quotations and matching rules retain their exact meaning; operational documentation, UI and new comments are English.

Before this revision, both repository HEADs and historical libraries/runs were archived locally under DrugMaster/backups/20261210-before-agent-bundles, with byte hashes and ZIP integrity checks. Earlier original/V2/Skills backups and frozen releases remain. New Skills docs change its package fingerprint, so old design runs use their original archived package. Scout wrappers are outside medchem_scout; core Python/YAML bytes remain unchanged.

Validation results are recorded in agent_delivery_validation.json. Offline tests establish software contracts, not real extraction accuracy, API authentication, MolSkill readiness, experimental activity or clinical conclusions. Actual literature and real providers require the documented local configuration.
