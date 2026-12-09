# 结构来源与冲突协议

| 字段 | 内容 |
|---|---|
| `smiles` | 最终可使用结构；CSV 冲突或无效时暂留空 |
| `smiles_status` | extracted / cross_source_agreement / csv_only_unverified / conflict / invalid_csv / missing |
| `smiles_before_csv` | CSV 校核前原版流程选出的结构 |
| `verification` | 当前校核状态，冲突时为 Review-Required |
| `verification_before_csv` | 原状态、方法与 mass_check 完整快照 |
| `structure_candidates` | 每个来源的原/规范 SMILES、file、row/page、IUPAC 与 validation |
| `smiles_by_source` | 按来源分别列出的全部 SMILES，方便横向比较 |
| `structure_resolution_history` | 原多来源仲裁记录，包含候选校核、最终选择、可靠性和 review reason |
| `review_flags` | csv_structure_conflict、invalid_csv_smiles、csv_only_unverified 等 |

比较使用 RDKit 的 canonical isomeric SMILES，保留立体化学，不把盐、互变异构体或不同立体异构体自动视为等价。标识符区分大小写；规范化后的别名若匹配多个化合物，进入歧义复核。CSV 重复行和多文件来源全部保留。

CSV 与原选定结构一致时保留原验证结果并标记跨来源一致，不凭来源本身提升到最高置信度。只有 CSV 的结构可保留，但必须标为未独立佐证。冲突不删除已绑定的活性，补全阶段也不得消除已有冲突证据。

`structure_sources.csv` 是长表，每个候选占一行。`compounds.csv` 同时列出最终值、CSV 前值、来源映射和原/当前校核。完整阶段细节以 JSON 为准。人工采纳时应新增独立审阅记录；当前前端不直接修改源候选。
