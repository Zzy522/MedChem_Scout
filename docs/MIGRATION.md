# 来源、备份与迁移

新项目使用独立 Python 名称 `medchem_scout` 与发行名称 `medchem-scout`，可与 DrugMaster 的 `medchem_agent` 嵌入包并存。用户入口名为 MedChem Scout。旧目录没有原地重命名、覆盖或删除。

原始项目 MedChem_Agent 的完整结构/活性链，在外部 MedChem_AgentV2 已按 `pipelines/` 与 `services/` 重新组织；本包以该组织作为移植底座，保留原函数和算法，再接入新前端。原项目 auxiliary_scripts 和测试亦已保留。原始名字只在来源清单或历史说明中出现，作为可追溯的历史身份。

DrugMaster 内嵌的 `MedChem_AgentV2_literature/` 与外部 V2 不是同一快照。嵌入版有更严格的测量数值/单位/化合物绑定校核，以及针对特定研究的字段默认值。本次采纳前者到 Scout 的 `measurement_evidence.py`、`evidence.py` 和 `general/workflow.py`，保留通用字段默认值，没有把特定靶点的 TARGET_ONLY 限制强加给所有使用者。两个原目录继续分别保留。

移植前每个文件的 SHA-256 与目的路径记录在 `source_manifest.json`。历史基准的 6 个统计 CSV 来自原始项目 outputs/benchmark_release_20260907，复制到 tests/fixtures/benchmark；仅用于既有评分合同回归，不代表本次生成的新效果数据。

此次本机整理前备份位于 DrugMaster/backups/20261210-before-scout：

- MedChem_Agent.zip：原始源码和数据，12,541 文件。
- MedChem_AgentV2.zip：外部 V2 源码和数据，6,234 文件。
- 同名 manifest.json：每个文件的 SHA-256 和大小。
- host-before-upgrade：宿主、Skills、构建和测试原文件以及未提交补丁。

备份排除凭据、Git 内部目录、环境与缓存；这些内容留在原位置。历史数据继续保留原位，仓库只上传源码、说明和必要测试附件。原 Skills 0.2.0 源码另保存在宿主 releases/medchem-skills/0.2.0/source，新运行采用 0.3.4。
