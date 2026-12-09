# 降解剂提取提示词入口

## 当前 MolGlueDB 工作台

当前有 24 个 LLM 业务字段。Pharmacophore / Core 改由 `medchem_scout/profiles/structure_rules.yaml` 中的四个 SMILES 子结构规则生成，不使用提取提示词；ResearchStage / TherapeuticUsage 本版本不收集、导出留空。旧配置里的这四个字段会自动移出 LLM 提取列表。

逐字段规则在 `medchem_scout/profiles/molgluedb.yaml` 的 `fields.<CSV列名>.instruction`；`enabled` 控制是否提取。网页的“逐字段定义提取要求”编辑相同结构，并可下载/导入 JSON。

文件是新任务的默认值，网页编辑不会覆盖该 YAML。任务创建时保存配置快照 `runs/molglue/<任务ID>/config.json` 中的 `profile`；续跑应先载入任务配置，再按需要修改。修改默认文件后刷新网页获取新默认值（先保存未保存的编辑）；已有任务快照不自动更新。CLI 支持 `--profile` 指定 YAML 或 JSON。

`scope` 控制分子胶降解剂及对照范围，`identity_instruction` 控制 Name/IUPAC/原文明示 SMILES。通用证据与输出约束、综述筛选提示在 `medchem_scout/molglue/engine.py`，不建议日常调整。计算描述符由程序生成，没有可让 LLM 填写的字段提示词。

## 旧入口兼容提示词

`extraction_prompts.yaml` 供旧入口的文献判别、页范围定位、IUPAC 提取与修复、降解活性提取及结构补全使用，不是当前工作台的逐字段配置。

已删除抑制剂、激动剂、双靶点专用模板及其示例，以及无机制限制的通用活性模板/示例。旧分类提示收敛到 degrader/unknown。保留共用的身份、页定位、名称修复和结构补全模板，因为降解剂流程也需要这些步骤。对照化合物的结合/增殖/PK等字段仍属于降解剂研究数据，不因出现 IC50 等词而删除。

修改时保留调用方所需键名和输出格式，对应调用位于 `medchem_scout/agents/` 和 `medchem_scout/pipelines/`。已移除机制专用模板不能再通过旧参数调用；显式调用其他活性类型会报错，不静默回退到通用提取。
