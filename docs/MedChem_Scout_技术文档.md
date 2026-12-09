# MedChemAgent 技术文档

> **文档版本**：v2.0（对应代码基线 2026-09-12）
> **适用范围**：`medchem_scout/` 核心包 + `scripts/` 流水线脚本
> **用途**：主流程实现、配置与运行说明。
> **版本说明**：保留代码架构说明与内嵌 Mermaid；论文图件、测评脚本和投稿内容已移除。

---

## 目录

- [1. 系统概述](#1-系统概述)
- [2. 总体架构](#2-总体架构)
- [3. Agent 层详解](#3-agent-层详解)
- [4. 客户端与外部工具层](#4-客户端与外部工具层)
- [5. 单篇主流水线（run_full_from_parse）](#5-单篇主流水线run_full_from_parse)
- [6. 正文 + SI 融合（方案 A）](#6-正文--si-融合方案-a)
- [7. 并发与调度模型](#7-并发与调度模型)
- [8. 可靠性与容错设计](#8-可靠性与容错设计)
- [9. 断点续跑（Checkpoint）契约](#9-断点续跑checkpoint契约)
- [10. 配置与参数参考](#10-配置与参数参考)
- [11. 输出产物与数据模型](#11-输出产物与数据模型)
- [13. 可观测性与运维](#13-可观测性与运维)
- [14. 已知限制与优化方向](#14-已知限制与优化方向)
- [附录 A：文件-功能索引](#附录-a文件-功能索引)
- [附录 B：术语表](#附录-b术语表)

---

## 1. 系统概述

### 1.1 定位

**MedChemAgent** 是一个面向药物化学文献的**多智能体结构化信息抽取系统**，从论文正文（PDF/Word）及其补充材料（SI）中自动抽取三类可机读数据：

| 抽取对象 | 内容 | 主要产物字段 |
|---|---|---|
| **化合物身份** | 化合物编号、名称、IUPAC 名、分子式、m/z、adduct | `compound_id` / `compound_name` / `iupac_name` / `formula` / `mz` |
| **化学结构** | 标准化 SMILES + 结构可信度等级与验证方法 | `smiles` / `verification.status` / `verification.method` |
| **生物活性** | IC₅₀ / EC₅₀ / DC₅₀ / Dmax / Ki / Kd / Emax / 三元复合物 Kd / PK-ADME 等 | `activities[].metric_name` / `value` / `unit` / `target` |

核心目标是把**非结构化论文**转成**可验证、可追溯、可批量复现**的结构化数据资产。

### 1.2 上下游边界

- **输入**：正文 PDF（MinerU / PaddleOCR-VL OCR 解析）、SI PDF（文本流模式）或 Word（`.doc`/`.docx`，OOXML 兜底）、样本目录内可选 `*.csv`（权威 SMILES 绑定）。
- **输出**：`*_final_output_from_parse.json`（化合物-活性合并结果）、`*_activity_from_parse_output.json`、`*_si_iupac_from_text.json`、批处理 `batch_manifest.jsonl`、以及合并 CSV。
- **不做的事**：不做化学结构图像→SMILES 的默认通路（DECIMER 预留、默认关闭）；不做人工审核 UI 的写回。

### 1.3 技术栈

| 维度 | 选型 |
|---|---|
| 编排引擎（单篇库模式） | LangGraph `StateGraph`（10 节点声明式状态图） |
| 编排引擎（生产批量模式） | 自研 artifact-first 脚本流水线 + `ThreadPoolExecutor` + `subprocess` |
| LLM 访问 | OpenAI SDK 兼容协议（DashScope 兼容模式 / TokenHub / GPUGEEK 可切换） |
| 主力模型 | `deepseek-v4-flash`（默认）；`llm_model_long_context` 可配长上下文模型 |
| PDF 解析 | MinerU API（默认 `vlm`）/ PaddleOCR-VL API / PyMuPDF 文本层 |
| 结构解析 | PubChem PUG-REST + OPSIN 本地 JAR（v2.9.0）+ RDKit 校验 |
| 化合物画像 | RDKit（`ExactMolWt`、`MolFromSmiles` 规范化） |
| 图像→结构（预留） | DECIMER（`decimer_enabled=False`） |
| 配置管理 | Pydantic Settings + YAML（期刊路由 + Prompt 模板） |
| 可观测性 | PipelineTracer + LLM JSONL 日志 + `timings_ms` + `batch_manifest.jsonl` |

### 1.4 三种运行层级

| 层级 | 入口 | 粒度 | 用途 |
|---|---|---|---|
| **库模式（LangGraph）** | `main.py` → `medchem_scout.run_pipeline` | 单篇，mode = `parse_only` / `binding_only` / `full` | 端到端一体化运行、集成测试 |
| **单篇生产模式** | `scripts/run_full_from_parse.py` | 单篇，从 parse 产物起跑 | 论文复现主入口，含 checkpoint 续跑、SI 融合、CSV 覆盖 |
| **批量生产模式** | `scripts/run_batch_from_folder.py` | 目录级（每个子目录 = 一篇文献 + 其 SI） | 数据集全量跑，含并发、manifest、断点续跑、进度与中断 |

> 论文方法学与评测实验均以**批量生产模式**为准；LangGraph 模式保留了同一套 Agent，用于教学演示与快速冒烟测试。

---

## 2. 总体架构

### 2.1 分层结构

```
┌──────────────────────────────────────────────────────────────────┐
│ 编排层  scripts/                                                  │
│  run_batch_from_folder.py  目录调度 / 并发 / manifest / 续跑       │
│  run_full_from_parse.py    单篇全流水线 / checkpoint / SI 融合     │
│  run_staged_structure_resolution.py 结构解析级联（子进程）         │
│  run_activity_from_parse.py / export_merged_summary.py            │
├──────────────────────────────────────────────────────────────────┤
│ 图编排层 graph/   state.py（黑板状态）  workflow.py（10 节点图）   │
├──────────────────────────────────────────────────────────────────┤
│ 智能体层 agents/  8 个 Agent（提取/分类/定位/修复/校验/回填）      │
├──────────────────────────────────────────────────────────────────┤
│ 客户端层 clients/ 7 个 Client（LLM/OCR/OPSIN/PubChem/PyMuPDF/…）  │
├──────────────────────────────────────────────────────────────────┤
│ 核心层 core/  schemas / tracing / structure_validation /          │
│                mass_utils / shared_utils / prompt_loader          │
├──────────────────────────────────────────────────────────────────┤
│ 配置层 config/  settings.py（Pydantic Settings）  journal_routes   │
└──────────────────────────────────────────────────────────────────┘
```

设计要点：

1. **artifact-first**：每个阶段都把中间产物落盘（`steps/*.json`），阶段之间通过文件解耦——这既是断点续跑的基础，也是审计与消融实验的基础。
2. **Agent 不直接做 IO 编排**：Agent 只负责"给定 blocks → 返回结构化 dict"，落盘/调度/并发由编排层负责。
3. **类型驱动（type-driven）**：文章类型（degrader / inhibitor / dualtarget / agonist / unknown）贯穿"Prompt 选择 → Schema 选择 → 关键词评分 → Few-shot 示例"，而非统一 Schema 抽取。
4. **级联容错（cascade with fallback）**：每一条结构解析路径都有下一层兜底，任何一层失败都不会丢掉整篇结果。

### 2.2 模块清单与代码规模

| 文件 | 行数 | 职责 |
|---|---|---|
| `medchem_scout/agents/activity_extractor_agent.py` | 1567 | 活性提取（5 类 Schema、全文档单次、表格强化、行重试） |
| `medchem_scout/agents/iupac_extractor_agent.py` | 767 | IUPAC/分子式/m/z 提取（section 级并发） |
| `medchem_scout/agents/smiles_backfill_agent.py` | 686 | 缺失 SMILES 的三策略补全 |
| `medchem_scout/agents/literature_classifier_agent.py` | 509 | 期刊家族识别 + 文章类型分类 + 路由决策 |
| `medchem_scout/agents/iupac_repair_agent.py` | 197 | OPSIN 失败 IUPAC 名称修复 |
| `medchem_scout/agents/verification_agent.py` | 179 | 规则绑定 + 质谱校验（verify_only 模式与兜底） |
| `medchem_scout/agents/page_scope_agent.py` | 162 | IUPAC / 活性页码范围定位 |
| `medchem_scout/agents/layout_parser_agent.py` | 35 | PDF 解析分发（MinerU / PaddleOCR-VL） |
| `medchem_scout/clients/llm_client.py` | 356 | LLM 调用、JSON 修复、重试退避、JSONL 日志、中断回调 |
| `medchem_scout/clients/mineru_client.py` | 336 | MinerU 批量上传/轮询/下载，支持中断 |
| `medchem_scout/clients/paddleocr_vl_client.py` | 263 | PaddleOCR-VL 任务提交与轮询 |
| `medchem_scout/clients/pymupdf_client.py` | 262 | PDF 文本块提取 + 跨页拼接 |
| `medchem_scout/clients/opsin_client.py` | 111 | OPSIN 本地 JAR 批量解析 |
| `medchem_scout/clients/decimer_client.py` | 74 | 化学结构图像识别（预留，默认关闭） |
| `medchem_scout/clients/pubchem_client.py` | 49 | PubChem PUG-REST 查询 |
| `medchem_scout/core/structure_validation.py` | 282 | SMILES 规范化、分子式/质谱一致性校验 |
| `medchem_scout/core/tracing.py` | 105 | PipelineTracer 步骤追踪 |
| `medchem_scout/core/schemas.py` | 96 | Pydantic 数据模型 |
| `medchem_scout/core/mass_utils.py` | 53 | adduct → 中性质量换算、ppm 误差 |
| `medchem_scout/graph/workflow.py` | 1120 | LangGraph 图构建（节点/边/三模式） |
| `medchem_scout/graph/state.py` | 39 | `AgentState`（TypedDict 黑板） |
| `medchem_scout/config/settings.py` | 332 | 全量配置项 |
| `scripts/run_full_from_parse.py` | 2760 | 单篇全流水线 |
| `scripts/run_batch_from_folder.py` | 2114 | 批处理调度 |
| `scripts/run_staged_structure_resolution.py` | 1476 | 结构解析级联 |
| `scripts/run_activity_from_parse.py` | 243 | 仅活性通路 |

### 2.3 系统全景图

```mermaid
flowchart TB
    subgraph IN["输入层"]
        PDF["正文 PDF"]
        SI["SI：PDF 文本流 / Word"]
        CSV["样本目录 *.csv<br/>权威 Compound→SMILES"]
    end

    subgraph BATCH["批量调度层 run_batch_from_folder.py"]
        SCAN["扫描样本目录<br/>_build_jobs_for_sample"]
        JOBS["job 队列<br/>main + si_01..si_NN"]
        POOL["ThreadPoolExecutor<br/>--max-workers"]
        MANIFEST["batch_manifest.jsonl"]
        COMPLETE["完整性检查 / 断点续跑"]
    end

    subgraph PARSE["解析阶段"]
        MINERU["MinerU / PaddleOCR-VL<br/>LayoutParserAgent"]
        TEXT["SI 文本流<br/>PyMuPDF / OOXML"]
    end

    subgraph DOWN["单篇流水线 run_full_from_parse.py"]
        PIDX["page_index"]
        PSCOPE["page_scope<br/>置信度闸门 0.3"]
        CLS["classify<br/>闸门 0.5 / 0.72"]
        ACT["activity_extraction<br/>5 类 Schema"]
        IUP["IUPAC 提取<br/>并发 5"]
        FUSE["SI 融合<br/>iupac_source"]
        STAGED["staged 结构解析"]
        MERGE["merge + 智能重匹配"]
        CSVOV["CSV 权威覆盖"]
        BF["SMILES backfill"]
        QG["quality_gate"]
        OUT["final_output.json"]
    end

    subgraph TOOLS["外部工具"]
        LLM["DeepSeek LLM"]
        PUBCHEM["PubChem"]
        OPSIN["OPSIN JAR"]
        RDKIT["RDKit"]
    end

    PDF --> SCAN
    SI --> SCAN
    CSV -.-> CSVOV
    SCAN --> JOBS --> POOL
    POOL --> MINERU
    POOL --> TEXT
    MINERU --> PIDX
    TEXT --> FUSE
    PIDX --> PSCOPE --> CLS
    CLS --> ACT
    CLS --> IUP
    IUP --> FUSE --> STAGED
    ACT --> MERGE
    STAGED --> MERGE
    MERGE --> CSVOV --> BF --> QG --> OUT
    ACT -.-> LLM
    IUP -.-> LLM
    CLS -.-> LLM
    STAGED -.-> PUBCHEM
    STAGED -.-> OPSIN
    STAGED -.-> RDKIT
    OUT --> COMPLETE
    COMPLETE --> MANIFEST
```


### 2.4 LangGraph 工作流（库模式）

**节点（10 个）**（`graph/workflow.py` L958-967）：

| 节点 | 实现函数 | 职责 |
|---|---|---|
| `ingest` | `ingest_node` (L134) | 初始化运行上下文 |
| `parse_layout` | `parse_layout_node` (L145) | PDF → blocks，带解析缓存 |
| `classify_literature` | `classify_literature_node` (L249) | 期刊家族 + 文章类型 + 路由 |
| `page_scope` | `page_scope_node` (L297) | IUPAC / 活性页码范围 + 置信度闸门 |
| `bind_compounds` | `bind_compounds_node` (L370) | IUPAC 提取 → 结构解析 → 化合物构建（含 SI 分支 L477） |
| `extract_activity` | `extract_activity_node` (L698) | 活性提取 |
| `merge` | `merge_node` (L756) | 结构与活性合并 |
| `smiles_backfill` | `smiles_backfill_node` (L813) | 缺失 SMILES 补全（含 SI 参数传递 L840） |
| `quality_gate` | `quality_gate_node` (L886) | 输出前质量检查与 warnings |
| `export` | `export_node` (L921) | 写 `final_output.json` |

**三种模式的拓扑**（L970-991）：

| 模式 | 拓扑 |
|---|---|
| `parse_only` | `ingest → parse_layout → classify_literature → page_scope → export` |
| `binding_only` | `... → page_scope → bind_compounds → merge → smiles_backfill → quality_gate → export` |
| `full` | `... → page_scope → (bind_compounds ∥ extract_activity) → merge → smiles_backfill → quality_gate → export` |

**共享状态（黑板）** `AgentState`（`graph/state.py`）：`journal_family` / `article_type` / `route_decision` / `activity_pages` / `iupac_pages` / `iupac_skip` / `si_blocks_path` / `si_iupac_pages` / `layout_blocks` / `compounds` / `activity_records` / `warnings` / `final_payload`。

关键设计：`layout_blocks`、`compounds`、`activity_records`、`warnings` 用 `Annotated[list, operator.add]` 声明归约器（state.py L30-35），使 `full` 模式下并行分叉的两个节点输出**自动合并而非互相覆盖**。

**解析缓存键**（workflow.py L150-165）：

```
cache_key = hash( doc_hash, backend, parser_params_hash, model_version )
cache_file = <run_dir 的父目录>/_parse_cache/<cache_key>.json
```
命中时跳过昂贵的 OCR API 调用，仅同步图像等资源文件（`sync_parse_assets`），并追加 warning `parse_layout_cache_hit`。

---

## 3. Agent 层详解

### 3.1 Agent 总览

| # | Agent | 文件 | 角色 | LLM | 并发 | 闸门/降级 |
|---|---|---|---|---|---|---|
| 1 | `LayoutParserAgent` | `layout_parser_agent.py` | PDF → DocumentBlock 序列 | 否 | 否 | backend 分派；无重试 |
| 2 | `LiteratureClassifierAgent` | `literature_classifier_agent.py` | 期刊家族 + 文章类型 + 路由 | 是 | 否（最多 3 轮） | LLM 置信度 <0.5 → 规则分类 |
| 3 | `PageScopeAgent` | `page_scope_agent.py` | IUPAC/活性页码范围 | 是 | 否 | LLM 不可用 → 全页范围；`0-0` → confidence=0 |
| 4 | `IUPACExtractorAgent` | `iupac_extractor_agent.py` | IUPAC/分子式/m/z 提取 | 是 | 是（section 级） | 噪声拒绝规则；OCR 伪名过滤 |
| 5 | `IUPACRepairAgent` | `iupac_repair_agent.py` | 修复 OPSIN 失败的 IUPAC | 是 | 否 | 单次修复，无递归 |
| 6 | `ActivityExtractorAgent` | `activity_extractor_agent.py` | 活性数据提取 | 是 | 否（全文单次） | 表格行完整性校验 + 逐行重试 |
| 7 | `SmilesBackfillAgent` | `smiles_backfill_agent.py` | 缺失 SMILES 三策略补全 | 是 | 否 | 反循环保证：每个调用仅执行一次 |
| 8 | `VerificationAgent` | `verification_agent.py` | 规则绑定 + 质谱校验 | 否（DECIMER 可选） | 否 | 仅质量状态标注，不拦截 |

### 3.2 LiteratureClassifierAgent（分类与路由）

- 构造：`(llm_client | None, prompt_loader, settings)`（L58-62）；入口 `run(blocks) -> dict`（L64-151）。
- **三轮渐进分类**（L77-116）：
  1. 标题 + 摘要 → LLM 分类，**仅接受非 unknown 且 confidence ≥ 0.5**（L187），否则规则回退；
  2. confidence < `classification_intro_threshold`（默认 0.72）时补引言二轮；
  3. 标题/摘要缺失时用首页全文第三轮（仍需 confidence ≥ 0.5）。
- **规则回退** `_rule_classify`（L209-231）：按 degrader / dualtarget / inhibitor / agonist 关键词计数打分，置信度域 0.55–0.92。
- **期刊家族识别** `_detect_journal_family`（L360-380）：EJMC→generic、JMC→jmc、NCB→ncb、NC→nc、其余 generic。
- **路由构建** `_build_route_decision`（L396-433）：读取 `config/journal_routes.yaml`，产出 `structure_scope` / `activity_scope` / `iupac_route_slice` / `display_name`，`route_version="v2_yaml"`；`article_type == dualtarget` 时叠加 `activity_scope_append` 并去重。
- 输出字段：`journal_family` / `article_type` / `classification_confidence` / `classification_evidence` / `route_decision` / `warnings`。

### 3.3 PageScopeAgent（页范围定位）

- 入口 `run(pages, total_pages) -> dict`（L17-43）：LLM 不可用（`llm_client is None` 或未配置 API Key）时返回 `_default_scope`（全页 1..N）并告警 `page_scope_llm_unavailable`（L20-22）。
- `_normalize_scope`（L73）：LLM 返回 `0-0` 视为"无此内容"，**confidence 归零、page_count=0**（L84-97）；有效范围用 `page_scope_expand_pages`（默认 1）向两侧外扩（L107-111）。
- **是否跳过提取由调用方判定**：`should_skip_extraction(scope, threshold=page_scope_confidence_threshold(0.3))`（`run_full_from_parse.py` L840）。

### 3.4 IUPACExtractorAgent（化合物身份提取）

- 职责：从文本块中提取 `compound_id` / `compound_name` / `iupac_name` / `formula` / `mz` / `adduct` 等身份字段。
- 并发：`run(..., llm_concurrency=N)`，由 `--structure-llm-concurrency` / `iupac_llm_concurrency` 控制（默认 5；约定 `0`=不限、`-1`=串行，见 settings L183-187）。
- 主要防线：
  - **OCR 噪声拒绝**：拒绝图片路径、HTML 标签、`equation_inline`、分析片段类伪 IUPAC（`_looks_non_iupac()` 检查 carbox/amide/pyrid/imid 等结构片段特征）。
  - **PDF CMap 编码修复**：`(4e15)` → `(4-15)` 形态的连字符丢失修复（受 `enable_pdf_cmap_fix` 控制）。
  - 每段文本截断与 section 分组：`--structure-max-sections`（默认 24）、`--structure-max-chars`（默认 5000，内部兜底 8000）。
- 合并策略：`consolidate_iupac_records()`（`run_full_from_parse.py` L940）按完整性打分（`_completeness_score` L897）与排序键（`_rank_record` L902）择优，并把缺失字段从其他同化合物记录回填（`_merge_missing_fields` L922），同时输出 `consolidate_stats` 诊断计数。

### 3.5 ActivityExtractorAgent（活性提取）

- 类型驱动 Schema（L48-81）：

| article_type | 提取字段 |
|---|---|
| `degrader` | recruiting_protein, primary_target, cell_type, dc50, dmax, ternary_kd, other_targets, pk |
| `inhibitor` | primary_target, ic50_biochemical, ki, kd, ic50_cellular, emax_inhibition, pk |
| `dualtarget` | 抑制剂字段 + secondary_target, secondary_ic50_biochemical, secondary_ki, secondary_kd |
| `agonist` | primary_target, ec50, emax_activation, kd, other_targets, pk |
| `unknown` | target, metric_name, value, unit, context, page_index |

- **全文档单次提取**（默认）：`activity_full_document_once=True`，将正文（上限 `activity_full_document_max_chars=260000` 字符）拼装为**单次 LLM 调用**（L114-123），避免分块割裂表格与上下文。
- **表格强化（table boost）**：把活性页上的表格转成 CSV 摘要追加到 Prompt 末尾（`activity_table_boost`，默认开启），强制 LLM 逐表核对。
- **转置表检测**：`_normalize_transposed_csv()` 检测"化合物作列头"的表并转正。
- **行完整性校验与重试**：提取行数 < 实际行数时触发逐行重试，上限 `activity_table_row_retry_max=200`。
- **字段后处理**：`PK_FIELDS` 的 `target` 强制清空（L84-87）；`other_targets` 作为**整段文本**输出为一条独立 `ActivityRecord`（不拆数值，L88-96）；`NON_METRIC_FIELDS` 不展开为活性条目。
- 去重评分：`_row_quality_score` 按数值精度、字段完整性、不确定度（±）打分后择优。

### 3.6 IUPACRepairAgent（名称修复）

- 角色：OPSIN 解析失败时，依据错误信息修复 IUPAC 名称（中英双语 Prompt、括号配平、OCR 拼写修正）。
- 位置：被 `run_staged_structure_resolution.py` 的 `attempt_opsin_llm_repair_once()`（L652）调用，`--opsin-repair-retries` 控制重试次数，**不递归**。

### 3.7 SmilesBackfillAgent（缺失 SMILES 补全）

三策略级联（`smiles_backfill_agent.py`）：

```
Strategy A  定向 IUPAC 提取（在"活性来源页 ±1 页"范围内回搜化合物身份） → PubChem OPSIN
Strategy B  LLM 分类为 tool/external compound（可 PubChem 查询）→ 按名称查询 PubChem
Strategy C  跳过（论文内部编号、无 PubChem 记录）→ 记入 still_missing
```

关键约束（L26 注释）：**反循环保证——每次 LLM/HTTP 调用仅执行一次，无重试、无递归、无反馈循环**。
输入包含 `iupac_pages` 与 `si_iupac_pages`（SI 页码），使 Strategy A 可在 SI 页码范围内回搜。

### 3.8 VerificationAgent（绑定与质谱校验）

- 入口 `run(blocks, run_dir=None, parser_backend="") -> {"compounds", "warnings"}`（L35-103）。
- 规则抽取：化合物编号正则 `COMPOUND_PATTERNS`、SMILES 正则 `SMILES_PATTERNS`、m/z 与 adduct 正则。
- 质谱校验：RDKit 计算精确分子量 → `mass_check` → 命中 adduct 时 `status="High-Confidence"`，否则 `"Pending"` / `"Rule-based draft"`。
- DECIMER 仅在 `decimer_enabled=True` 且文本无 SMILES 时启用（L47-51），置信度 <0.2 丢弃，最多 `decimer_max_images=20` 张。
- 现实定位：在 `--structure-mode verify_only` 下作为独立结构通路；在默认 `staged_then_verify` 下，**当 staged 无任何化合物时不再回退正则抽取**（`run_full_from_parse.py` L2483-2488，避免引入噪声）。

### 3.9 LayoutParserAgent（解析分发）

- 入口 `run(pdf_path, backend, run_dir) -> ParsedDocument`（L25-35）：`mineru` → `MinerUClient.parse_pdf`，`paddleocr_vl` → `PaddleOCRVLClient.parse_pdf`，否则 `ValueError`。
- 构造时接收 `should_abort` 回调并透传给两个 client，用于中断即时停止。

---

## 4. 客户端与外部工具层

| 客户端 | 外部依赖 | 关键能力 | 超时/重试 | 中断支持 |
|---|---|---|---|---|
| `QwenLLMClient` | OpenAI 兼容 HTTP | `chat` / `ask_json`（JSON 修复）、JSONL 日志、usage/latency 埋点 | 超时 `llm_timeout_seconds=120s`；退避重试 `llm_max_retries=2`，`base=2.0^n` | ✅ `should_abort` 前置检查 |
| `MinerUClient` | MinerU REST API | 批量上传 → 轮询 → 下载解析结果 | 轮询间隔 5s，超时 `mineru_timeout_seconds=900s` | ✅ 轮询循环内检查 |
| `PaddleOCRVLClient` | PaddleOCR-VL API | 任务提交与轮询 | 轮询 3s，超时 900s | ✅ |
| `PyMuPDFClient` | 本地 `fitz` | PDF 文本块提取、跨页拼接（CMap 修复） | 本地无网络 | — |
| `OpsinClient` | 本地 Java JAR | IUPAC 批量 → SMILES（`input.txt` / `output.txt` 行对行） | `--pubchem-timeout` 复用为 OPSIN 超时（≥20s） | 由子进程超时保护 |
| `PubChemClient` | PubChem PUG-REST | 名称/IUPAC → SMILES + CID/Formula/ExactMass | `pubchem_timeout`；`--skip-pubchem` 可整体跳过 | — |
| `DecimerClient` | 本地 DECIMER 库 | 结构图像 → SMILES | `decimer_enabled=False`（默认关闭） | — |

**LLM 客户端细节**（`llm_client.py`）：

- `OpenAI(max_retries=0)`：**重试完全由业务层 `chat_with_retry` 掌控**，避免 SDK 隐式重试造成重复计费（L24-29）。
- 日志上下文使用 **thread-local**（L33-34）：结构通路与活性通路并行时各自的 `set_log_context` 互不覆盖。
- 日志字段含 `timestamp`、模型、latency_ms、usage（tokens）；`set_log_file` 指定每 run 的 `steps/full_llm_logs.jsonl`。
- 子进程超时保护：`subprocess_timeout_seconds=3600s`（settings L236-243）。

---

## 5. 单篇主流水线（run_full_from_parse）

### 5.1 数据流总览

```mermaid
flowchart LR
    A["parse json<br/>02_parse_layout_output.json"] --> B["CP-1 page_index"]
    B --> C["CP-2 page_scope<br/>置信度闸门"]
    C --> D["CP-3 classify<br/>闸门 0.5/0.72"]
    D -->|并行分叉| E["CP-4 activity<br/>（后台线程）"]
    D --> F["主文 IUPAC 提取<br/>CP-5"]
    SI["SI IUPAC json<br/>（批量 SI job）"] -.->|barrier：OPSIN 前等待| G
    F --> G["SI 融合<br/>iupac_source"]
    G --> H["CP-6 staged 结构解析"]
    E --> I["等待 activity_future"]
    H --> J["merge_records<br/>name↔ID 绑定"]
    I --> J
    J --> K["llm_smart_rematch<br/>结构↔活性纠错"]
    K --> L["CSV 权威 SMILES 覆盖"]
    L --> M["SMILES backfill<br/>三策略"]
    M --> N["quality_gate<br/>warnings 汇总"]
    N --> O["final_output_from_parse.json"]
```

执行顺序（`main()` 行号，`run_full_from_parse.py` L1883-2756）：

| 阶段 | 位置 | 产物 |
|---|---|---|
| 加载 parse + blocks + backend 推断 | L1897-1901 | — |
| 资源同步 `sync_parse_assets` | L1921 | 图像等资源 |
| **CP-1** page_index | L1947-1960 | `steps/page_index.json` |
| **CP-2** page_scope | L1963-1984 | `steps/page_scope.json` |
| 页范围计算 + 闸门 `should_skip_extraction` | L1986-2002 | — |
| 分页过滤 blocks（IUPAC / 活性） | L2004-2016 | `steps/iupac_blocks_filtered.json`、`steps/activity_blocks_filtered.json` |
| **CP-3** classify | L2058-2077 | `steps/classify.json` |
| **CP-4** 活性提取（后台线程提交） | L2083-2099 | `steps/activity_extraction.json`（线程结束落盘 L2521-2526） |
| 主文 IUPAC 路由 + 提取 + 合并（**CP-5**） | L2137-2200 | `steps/iupac_extraction_from_parse.json`、`steps/iupac_main_checkpoint.json` |
| SI 融合（方案 A，两条路径） | L2202-2321 | 覆写 `iupac_extraction_from_parse.json` |
| **CP-6** staged 结构解析 | L2323-2401 | `steps/final_structure_resolution_from_parse.json`、`human_review_queue_from_parse.json` |
| staged 崩溃抢救（opsin fallback） | L2414-2481 | 覆盖 `compounds_raw` |
| join 活性线程 | L2516-2537 | — |
| name↔ID 绑定 + `merge_records` | L2539-2540 | — |
| `llm_smart_rematch`（结构↔活性纠错） | L2542-2554 | diagnostics |
| **CP-D** CSV 权威覆盖 | L2561-2585 | `steps/csv_smiles_raw_bindings.json` |
| **CP-E** SMILES backfill | L2587-2620 | diagnostics |
| quality_gate warnings + 精简字段 | L2647-2662 | — |
| 写输出 + `structure_timing_summary.json` | L2687-2733 | 最终 JSON |

### 5.2 阶段一：解析（parse）

- 后端二选一：MinerU（默认，`mineru_model_version=vlm`）或 PaddleOCR-VL；批处理 `--backend` 仅作用于 `all`/`parse_only`。
- 产物固定为 `runs/<run_id>/steps/02_parse_layout_output.json`，批处理再从该文件复制为 `{doc_key}_parse_layout_output.json` 并写 `{doc_key}_parse_meta.json`（记 `run_id` / `run_dir` / `source_pdf`，`run_batch_from_folder.py` L574-592）。
- 文本块规范化 `_normalize_layout_blocks` + 资源同步 `sync_parse_assets(source_run_dir → target_run_dir)`。

### 5.3 阶段二：页范围识别与闸门

- `build_page_index` 为每页生成摘要（`page_scope_max_excerpt_chars=800`）。
- `PageScopeAgent` 输出 `iupac_scope` / `activity_scope`，各含 `expanded_pages` 与 `confidence`。
- 闸门规则（L1993-2002）：
  - 无 `iupac_pages` 且 `confidence < page_scope_confidence_threshold(0.3)` → `iupac_skip=True`（主文不跑 IUPAC 提取）；
  - 无 `iupac_pages` 但 confidence 达标 → 使用全页；
  - 无 `activity_pages` → 回退全页（活性提取必跑）。

### 5.4 阶段三：分类与期刊路由

- `LiteratureClassifierAgent` 产出 `journal_family` / `article_type` / `route_decision`。
- `route_iupac_blocks(blocks, journal_family)`（L1170）按 YAML 切片 IUPAC 候选块（如 `experimental_section_first` / `supplementary_first`），并对 NCB 类做噪声小节过滤（`filter_ncb_sections` L1284）与硬截断（`crop_ncb_blocks` L1322）、通用噪声过滤（`filter_universal_noise` L1332）。

### 5.5 阶段四：活性提取（与结构通路并行）

- 线程提交点：`_get_stage_pool().submit(_run_activity_extraction, ...)`（L2091）。
- 线程内只依赖 `activity_blocks` + `classify_payload`，因此可在 classify 之后立即启动，**与 IUPAC/结构通路重叠执行**以压缩墙钟时间。
- join 点：`activity_future.result()`（L2519），紧随其后落盘 checkpoint。

### 5.6 阶段五：结构通路（IUPAC → SI 融合 → staged）

```mermaid
sequenceDiagram
    participant M as 主文子进程
    participant S as SI job（并行）
    participant O as OPSIN/PubChem
    M->>M: page_scope / classify（CP-2/CP-3）
    par 并行
        M->>M: 主文 IUPAC 提取（CP-5）
    and
        S->>S: SI 文本流 → IUPAC 提取
        S->>S: 写 {si_key}_si_iupac_from_text.json
    end
    M->>M: SI 融合（等 json 就绪，超时 --si-wait-timeout）
    M->>M: iupac_source = main / si
    M->>O: staged 结构解析（统一 OPSIN，一次）
    O-->>M: SMILES + 可信度 + 复核队列
```

- 主文记录标 `iupac_source="main"`（L2182-2184）；SI 记录标 `iupac_source="si"`（L2255-2257 / L2303-2304）。
- **统一 OPSIN**：SI 不单独跑 staged，全部 IUPAC（main + si）合并后由主文子进程统一跑一次级联解析——既省算力又保证同名字段一致。
- staged 触发条件（L2324）：`if iupac_result.get("records") or not main_iupac_skipped`——**主文无 IUPAC 页但 SI 有记录时仍会执行**。

### 5.7 阶段六：合并与修复

1. `extract_name_id_bindings(raw_iupac_records_for_binding)`（L536）从原始 IUPAC 记录建立"名称/编号 → 化合物"绑定表。
2. `merge_records(compounds_raw, activities_raw, name_bindings)`（L618）把活性挂到化合物上。
3. `_llm_smart_rematch`（L651）：针对 PDF 字体编码导致的**结构↔活性错配**做 LLM 智能重匹配（受 `llm_smart_rematch_enabled` 控制）。
4. `find_and_load_csv_smiles` + `apply_csv_smiles_overrides`（L1694 / L1760）：样本目录 CSV 作为**权威 SMILES** 覆盖（CSV header 检测 v2 + LLM 兜底列识别），层次高于上面所有自动通路。
5. `SmilesBackfillAgent` 补全剩余缺失 SMILES。

### 5.8 阶段七：质量门与导出

- `quality_warnings(compounds, skip_evidence)`（L820）汇总缺失项（缺 SMILES / 缺活性 / 缺证据句等）。
- `_compact_final_output`（L1471）精简冗余字段（降 token 与体积）。
- 最终 JSON 顶层附加：`mode` / `parse_input` / `source_pdf` / `parse_artifact` / `journal_family` / `article_type` / `classification_*` / `route_decision` / `structure_diagnostics` / `page_scope_diagnostics` / `csv_smiles_diagnostics` / `backfill_diagnostics` / `llm_rematch_diagnostics` / `activity_diagnostics` / `timings_ms` / `llm_log_path`。

---

## 6. 正文 + SI 融合（方案 A）

### 6.1 设计目标

论文的化合物身份信息分布高度依赖期刊：JMC 系列集中在 Experimental Section，Nature 系列常放在 SI。因此系统将"正文"和"SI"建模为**同一融合流水线的两个来源**，而不是两篇独立文档。

方案 A 的三条原则：

1. **前置融合**：SI 的 IUPAC records 在 staged 之前合入主文，由主文统一 OPSIN，**避免 SI 单独跑一遍级联**（省算力、避免同化合物两种结果）。
2. **标记来源**：每条 record 带 `iupac_source ∈ {main, si, both}`，可从最终 JSON 反查结构证据来源（`schemas.py` L75）。
3. **可并发**：SI 提取与主文 page_scope/classify/activity/IUPAC **完全并行**，只在 OPSIN 前的 merge point 做 barrier。

### 6.2 两条 SI 输入路径

| 路径 | 触发方式 | 处理位置 | 中间产物 |
|---|---|---|---|
| **A1：SI blocks 提取** | `--si-blocks <path>`（单篇自包含） | 主文子进程内 | `steps/si_steps/si_page_index.json`、`si_page_scope.json`、(集合后) 融合写入 `iupac_extraction_from_parse.json` |
| **A2：SI IUPAC json 融合** | `--si-iupac-json <path>` + `--si-wait-timeout`（批量模式） | SI job 侧提取，主文侧融合 | `{si_doc_key}_si_iupac_from_text.json` |

A1 流程（L2205-2270）：SI blocks → `build_page_index` → `PageScopeAgent` → 页码闸门 → 过滤 → `IUPACExtractorAgent`（并发）→ 标 `iupac_source="si"` → 追加进 `iupac_result` → `consolidate_iupac_records` → 覆写 IUPAC 输出文件。

A2 流程（L2272-2321）：**barrier 语义** —— 主文可在 SI 尚未完成时先跑完自己的 IUPAC，随后按 `--si-wait-timeout`（批处理传 3600s，`max_workers=1` 时传 0 以避免死锁）轮询 SI json 文件就绪（每 5s 检查，最多等到 deadline），就绪后读取 records、补 `iupac_source="si"`、合并、重新 consolidate、覆写输出。

### 6.3 SI 文本流提取（`si_mode=text_only`）

SI 不走 OCR（`parse_json` 恒为空），而是：

1. **PDF**：`_extract_si_text_for_iupac`（`run_batch_from_folder.py` L465）→ PyMuPDF 文本层 → `DocumentBlock` 序列（含跨页拼接与 CMap 修复），并写 `{doc_key}_si_text_stream.json` 缓存（含 `method` / `total_chars`）。
2. **Word**：`_extract_si_text_for_word`（L310）→ python-docx；若打不开或 0 blocks，降级 `_extract_docx_text_via_xml`（L242）：zipfile + ElementTree 直接解析 `word/document.xml`，用 **local-name 匹配**（忽略命名空间）遍历所有 `<w:p>`，可抓取文本框 `<w:txbxContent>` 中的化合物表（兼容标准与过渡 OOXML 命名空间）。

`si_mode=full_ocr` 时 SI 与正文同等对待，走完整 OCR 解析。

### 6.4 融合后的字段语义

| 字段 | 语义 |
|---|---|
| `iupac_source` | `main`（仅正文）、`si`（仅 SI）、`both`（两侧同名化合物已合并） |
| `iupac_pages` / `si_iupac_pages` | 结构证据所在页码（前者正文，后者 SI，供 backfill Strategy A 定向回搜） |
| `structure_diagnostics.consolidate_stats` | 合并统计（重复、字段回填次数等） |
| `structure_diagnostics.record_count` | staged 输入记录数 |

---

## 7. 并发与调度模型

### 7.1 三层并发

| 层级 | 机制 | 并发度来源 | 粒度 |
|---|---|---|---|
| **跨文献** | `ThreadPoolExecutor`（批处理主线程） | `--max-workers`（默认 4） | job = 一个文档（main 或 si_XX） |
| **篇内通路** | `ThreadPoolExecutor(max_workers=2, prefix="stage")`，惰性单例 `_get_stage_pool()`（L191-196） | 固定 2 | 结构通路 ∥ 活性通路 |
| **IUPAC section** | Agent 内线程池 | `--structure-llm-concurrency`（默认 5） | 文本 section / 页块 |

### 7.2 单篇内的并行与 barrier

```mermaid
gantt
    title 单篇流水线时间线（示意）
    dateFormat X
    axisFormat %s
    section 串行主干
    load/parse 产物      :a1, 0, 2
    page_index/scope     :a2, after a1, 6
    classify             :a3, after a2, 4
    section 结构通路
    主文 IUPAC 提取      :b1, after a3, 20
    SI 融合（等待 barrier）:b2, after b1, 5
    staged（PubChem/OPSIN/修复）:b3, after b2, 30
    section 活性通路
    活性提取（后台线程）  :c1, after a3, 28
    section 收尾
    merge/rematch/CSV/backfill/export :d1, after b3, 10
```

- 活性提取在 classify 之后立刻提交后台线程，与结构通路重叠；`merge` 前 join（`activity_future.result()`）。
- **barrier 只有一处**：SI 融合处（OPSIN 之前的 merge point）。这是"最大化并行度 + 统一结构解析"的折中。
- 已知非最优：`_build_jobs_for_sample`（`run_batch_from_folder.py` L160-223）把 `main` job 排在 SI job 之前提交，主文子进程可能先启动并在 merge point 空等 SI 完成（预期为 barrier 而非死锁；`max_workers=1` 时通过 `si_wait_timeout=0` 跳过等待避免死锁，L1586）。优化方向见第 14 节。

### 7.3 批处理调度

- 任务构建：每个样本目录 → `main` job（正文，最大非 SI 文件判定：显式 main 关键词优先，否则取最大非 SI 文件）+ `si_01..si_NN` job（SI 关键词识别；Word 一律视为 SI）。`si_doc_keys` 列表被挂在 main job 上，供子进程构造 `--si-iupac-json` 参数。
- 三阶段模式：
  - `parse_only`：仅并行 parse（`_run_parse_job`），产出 `{doc_key}_parse_layout_output.json` + `_parse_meta.json`。
  - `downstream_only`：复用已存在 parse 产物，仅跑下游（`_run_downstream_job`）；SI text_only 直接走文本流。
  - `all`：每个 job 在一个 worker 内**串行**执行 parse → downstream（文档级流水线），并行度只来自跨 job。
- 进度与卡顿检测：每完成一个 job 打印 `[done] 样本/doc_key | status | 耗时`；分组进度中若 180s 无更新则打印可能卡住告警（`STUCK_TIMEOUT_SEC=180`）。
- 统计区分正文与 SI：`main_parse_ok/fail`、`si_parse_ok/fail`、`main_downstream_ok/fail`、`si_downstream_ok/fail`，并写入 manifest summary。

---

## 8. 可靠性与容错设计

### 8.1 校验闸门（quality gates）

| 闸门 | 位置 | 规则 |
|---|---|---|
| 分类置信度闸门 | `literature_classifier_agent.py` L187 | LLM 置信度 ≥ 0.5 才接受，否则规则分类回退 |
| 引言补充阈值 | `classification_intro_threshold=0.72` | 低于阈值触发第二轮（补引言）分类 |
| Page Scope 闸门 | `page_scope_confidence_threshold=0.3` | 低于阈值 → 跳过该通路 LLM 提取（IUPAC） |
| 表格行完整性校验 | `activity_table_row_validate=True` | 提取行数 < 实际行数 → 逐行重试（上限 200） |
| SMILES 有效性校验 | `core/structure_validation.py` | RDKit `MolFromSmiles` + 规范化，无效即拦截 |
| 质谱一致性校验 | `mass_utils.py` + `VerificationAgent` | m/z + adduct → 中性质量 → ppm 误差（≤0.5% 判 High-Confidence） |
| 质量门节点 | `quality_warnings()` L820 | 缺 SMILES / 缺活性 / 缺证据句汇总为 warnings |

### 8.2 自省与反思机制

1. **LLM JSON 自动修复**（`llm_client.py`）：尾随逗号 `,]` → `]`、提取 ```json 代码块、提取首个 `{...}`、数组解包为 `{activities: [...]}`。
2. **三轮渐进分类**：标题/摘要 → 补引言 → 首页全文兜底，每轮带置信度校验。
3. **表格逐行重试**：整表提取缺失行时按行重发。
4. **OPSIN 修复链**：`PubChem → OPSIN 批量 → chirality 大小写规则修复 → LLM 修复 → OPSIN 重试 → 人工复核队列`。
5. **IUPAC 噪声自省**：`_looks_non_iupac()` 拒绝伪名（图片路径、HTML 标签、`equation_inline`、结构片段词）。
6. **llm_smart_rematch**：针对 CMap 编码导致的错配做一次 LLM 校正（不递归）。

> 系统**未实现**多智能体辩论/对抗博弈（无 debate、无 multi-agent critique）；"自省"体现为分层校验与修复链，而非对抗式多轮博弈。

### 8.3 幻觉与噪声拦截

| 机制 | 说明 |
|---|---|
| OCR 噪声过滤 | 正则拒绝 image 路径、`equation_inline`、HTML 表格标签残留 |
| PDF CMap 修复 | `(4e15)` → `(4-15)`；`_norm_key_fuzzy` 模糊匹配（受 `enable_pdf_cmap_fix` 控制） |
| 转置表检测 | 化合物作列头的表自动转正，避免行/列语义颠倒 |
| 活性值合理性 | `_to_float` 数值抽取 + `_row_quality_score` 精度/完整性/不确定度打分去重 |
| PubChem 查询保护 | LLM 先判定 `pubchem` vs `skip`，保守策略避免无效查询与误配 |
| 正则兜底禁用 | staged 返回 0 化合物时**不再回退** COMPOUND_PATTERNS 正则抽取，避免噪声污染（L2483-2488） |
| 反循环保证 | 回填 Agent 明确每个 LLM/HTTP 调用仅执行一次 |

### 8.4 降级与兜底矩阵

| 故障 | 降级行为 |
|---|---|
| 无 API Key / LLM 不可用 | page_scope 返回全页范围；IUPAC 通路跳过（`main_iupac_skipped=True`）并记 warning；SI 融合与 staged 若仍有 records 则继续 |
| IUPAC 页置信度不足 | 跳过主文 IUPAC 提取（不影响 SI 记录融合） |
| MinerU 失败 | 可切换 PaddleOCR-VL 后端；解析缓存避免重复依赖 |
| PubChem 限流/无命中 | OPSIN 本地批量兜底；`--skip-pubchem` 可主动跳过 |
| OPSIN 失败 | chirality 规则修复 → LLM 修复 → OPSIN 重试 → 人工复核队列 |
| staged 子进程崩溃 | `opsin_resolution_map.json` 抢救重建化合物 SMILES（`mode="opsin_fallback"`，标注 `recovered_from_opsin_fallback`） |
| 结构解析失败但活性仍在 | 活性结果保留，缺失结构记入 warnings 与复核队列 |
| 子进程卡死 | `subprocess_timeout_seconds=3600s` → kill 并返回码 124 |
| SI 等待超时 | 打印 WARN 并跳过该 SI 文件（已就绪的仍会融合） |

### 8.5 中断与优雅退出

**批处理层**（`run_batch_from_folder.py` L1445-1468）：

| 行为 | 实现 |
|---|---|
| 一次 Ctrl+C | 置 `_batch_shutdown=True`；当前 job 完成后优雅退出并保存 manifest |
| 二次 Ctrl+C | `os._exit(1)` **强制退出**（绕过 `ThreadPoolExecutor.__exit__ → shutdown(wait=True)` 的阻塞） |
| 中断传播 | `should_abort=lambda: _batch_shutdown` 注入所有 `executor.submit(...)`；`_run_cmd` 用 `Popen + wait(0.5)` 轮询，命中即 `kill()` 并抛 `InterruptedError` |
| 更内层传播 | `should_abort` 继续透传 client → agent → workflow：MinerU/Paddle 轮询循环每轮检查，LLM `chat` 入口检查 |

**单篇层**（`run_full_from_parse.py` L147-185）：SIGINT/SIGTERM 处理器置 `_shutdown_requested`；在 3 个检查点（page_scope 后 / 结构提取后 / 最终写入前）调用 `_save_partial_and_exit`，写出 `*_INTERRUPTED.json`（含 `interrupted_at`）后退出（exit code 0）。

---

## 9. 断点续跑（Checkpoint）契约

### 9.1 缓存签名

```python
_parse_signature(parse_path) = f"{st_mtime_ns}:{st_size}"      # run_full_from_parse.py L105
_load_checkpoint(path, required_keys, sig)                    # L114：文件存在 + 可解析 + 必需键齐全 + 签名一致
_save_checkpoint(path, payload, sig)                          # L140：写入时注入 _parse_signature
```

任一条不满足即视为缓存失效、重跑该阶段。

### 9.2 六个检查点

| # | 文件（`steps/`） | 必需键 | 落盘时机 | 恢复语义 |
|---|---|---|---|---|
| CP-1 | `page_index.json` | `pages`, `total_pages` | page_index 构建后 | 跳过页索引重建 |
| CP-2 | `page_scope.json` | `iupac_scope`, `activity_scope` | page_scope LLM 返回后 | 跳过页范围 LLM 调用（`PageScopeAgent` 仍实例化，SI 融合需要） |
| CP-3 | `classify.json` | `journal_family`, `article_type` | classify 后（**新增落盘**） | 跳过分类 LLM 调用 |
| CP-4 | `activity_extraction.json` | `activities` | 活性线程结果返回后立即写（**新增落盘**） | 跳过活性提取并复用 records/warnings/diagnostics |
| CP-5 | `iupac_main_checkpoint.json` | `raw_records`, `iupac_result` | 主文 IUPAC 完成后 | 恢复 `raw_records`/`iupac_result`/`consolidate_stats`/`iupac_route_diag`，把 `iupac_output_path` 还原为 main-only 状态并置 `main_iupac_skipped=True`（**SI 融合仍执行**） |
| CP-6 | `final_structure_resolution_from_parse.json` | `records` | staged 完成后（并注入签名） | 需同时满足 **staged mtime ≥ iupac mtime**（确保 staged 是在最终 IUPAC 之上产出的） |

### 9.3 批处理层的续跑语义

| stage | incomplete 文档的处理 |
|---|---|
| `all` | **只删** `{doc_key}_final_output_from_parse.json` 与 `*_INTERRUPTED.json`（`_delete_final_output_only` L1403），**保留** parse、`steps/`、所有 checkpoint、SI IUPAC json → 交由 CP-1..CP-6 跳过已完成步骤 |
| `downstream_only` | 只删下游产物（`_cleanup_downstream_outputs` L1359），保留 `_parse_layout_output.json` / `_parse_meta.json`（parse 是外部输入，不可删） |
| `parse_only` | 完整性检查（`_check_doc_completeness` L1242）判定 complete 则跳过 |
| SI 文本流 | `{doc_key}_si_iupac_from_text.json` 结构合法（含 `records`）即缓存命中，跳过 SI 的 LLM 调用 |
| parse | `_run_full_job` 若 `{doc_key}_parse_layout_output.json` 已存在则直接跳过 OCR parse |

### 9.4 已知限制

- **IUPAC 提取是全量落盘**（非逐 section 增量）：中断后该阶段需整体重跑。
- CP-5 与 CP-6 之间存在顺序依赖（mtime 校验），时钟异常（如 NFS/容器）可能误判失效。
- `si_steps/` 下的 SI page_scope 中间结果**不参与续跑判定**，重跑时会重算（成本低）。

---

## 10. 配置与参数参考

### 10.1 `settings.py` 配置项（按组）

**LLM 与连接**

| 字段 | 默认值 | 含义 |
|---|---|---|
| `dashscope_api_key` | `""` | LLM API Key（兼容 `OPENAI_API_KEY`） |
| `dashscope_base_url` | DashScope 兼容模式 | API Base（兼容 `OPENAI_API_BASE`） |
| `llm_model_strong` | `deepseek-v4-flash` | 主力模型（兼容 `LLM_MODEL`/`QWEN_MODEL`） |
| `llm_model_long_context` | `""` | 长上下文模型（可选） |
| `llm_api_mode` | `chat_completions` | 调用模式 |
| `llm_stream` | `False` | 是否流式 |
| `tokenhub_api_key` / `gpugeek_api_key` | `""` | 备用 LLM 供应商 |
| `llm_temperature` | `0.0` | 全局温度 |
| `llm_temperature_classification` / `llm_temperature_activity` / `page_scope_temperature` | `0.0` | 分阶段温度 |
| `llm_log_enabled` | `True` | LLM 日志开关 |
| `llm_log_dir` | `<root>/logs/llm` | 日志目录 |
| `llm_timeout_seconds` | `120.0` | 单次调用超时 |
| `llm_max_retries` | `2` | 最大重试（仅超时/连接/限流类） |
| `llm_retry_backoff_base` | `2.0` | 指数退避基数 |
| `subprocess_timeout_seconds` | `3600.0` | 子进程最长执行时间 |

**分类与解析**

| 字段 | 默认值 | 含义 |
|---|---|---|
| `classification_intro_threshold` | `0.72` | 触发"补引言"二轮分类的阈值 |
| `article_type_labels_csv` | `degrader,inhibitor,dualtarget,agonist,unknown` | 允许的类型标签 |
| `parser_backend` | `mineru` | 默认 PDF 后端 |
| `pipeline_mode` | `binding_only` | 库模式默认流水线 |
| `opsin_jar_path` | `opsin-cli-2.9.0-jar-with-dependencies.jar` | OPSIN JAR |
| `enable_pdf_cmap_fix` | `True` | PDF CMap 编码修复 |
| `decimer_enabled` | `False` | DECIMER 通路（预留） |
| `decimer_max_images` | `20` | DECIMER 最多处理图片数 |

**活性提取**

| 字段 | 默认值 | 含义 |
|---|---|---|
| `activity_full_document_once` | `True` | 全文档单次提取 |
| `activity_full_document_max_chars` | `260000` | 全文最大字符 |
| `activity_full_document_block_max_chars` | `16000` | 分块上限 |
| `activity_table_boost` | `True` | 表格强化摘要 |
| `activity_table_row_validate` | `True` | 表格行完整性校验 |
| `activity_table_row_retry_max` | `200` | 逐行重试上限 |
| `activity_table_chunk_rows` | `30` | 表格分块行数 |
| `activity_table_preprocess_csv` | `True` | 表格 CSV 预处理 |
| `activity_candidate_top_k` | `200` | 候选块上限 |
| `activity_candidate_min_score` | `1` | 候选最小得分 |
| `activity_candidate_max_blocks` | `20` | 候选块数上限 |
| `activity_enable_multimodal` | `False` | 多模态（未启用） |
| `activity_headers_csv` | `IC50,DC50,EC50,Ki,Kd,Dmax,GI50,T1/2` | 兜底词头 |
| `skip_activity_context` | `False` | 跳过证据句输出（省 token） |

**页范围与结构**

| 字段 | 默认值 | 含义 |
|---|---|---|
| `page_scope_enabled` | `True` | 页范围识别开关（关闭后走全页） |
| `page_scope_expand_pages` | `1` | 页码外扩 |
| `page_scope_max_excerpt_chars` | `800` | 每页摘要长度 |
| `page_scope_confidence_threshold` | `0.3` | 跳过提取阈值 |
| `page_stitch_max_blocks` / `page_stitch_max_chars` | `6` / `4000` | 跨页拼接限制 |
| `iupac_llm_concurrency` | `5` | IUPAC 提取并发（0=不限，-1=串行） |

**后处理与其他**

| 字段 | 默认值 | 含义 |
|---|---|---|
| `smiles_backfill_enabled` | `True` | 缺失 SMILES 回填开关 |
| `llm_smart_rematch_enabled` | `True` | LLM 智能重匹配开关 |
| `ablation_mode_enabled` | `False` | 消融快照（CP-A..CP-E） |
| `output_root` | `<root>/runs` | 单篇输出根 |
| `enable_intermediate_dump` | `True` | 中间产物落盘 |
| `paddle_*` | URL / token / `PaddleOCR-VL-1.5` / 3s / 900s | PaddleOCR-VL 配置 |
| `mineru_*` | URL / key / `vlm` / 5s / 900s | MinerU 配置 |

### 10.2 CLI 参数

**`run_batch_from_folder.py`**

| 参数 | 默认 | 说明 |
|---|---|---|
| `input_root` | 必填 | 每个一级子目录 = 一篇文献 |
| `--output-root` | `<root>/batch_outputs` | 输出根 |
| `--backend` | `mineru` | `mineru` / `paddleocr_vl` |
| `--stage` | `all` | `parse_only` / `downstream_only` / `all` |
| `--downstream-mode` | `full` | `full` / `activity_only` |
| `--si-mode` | `text_only` | `text_only` / `full_ocr` |
| `--max-workers` | `4` | 并发作业数 |
| `--quiet` | off | 精简输出 |
| `--skip-pubchem` | off | 跳过 PubChem，直连 OPSIN |
| `--ablation-mode` | off | 导出 CP-A..CP-E 快照 |
| `--opsin-jar-path` | 默认 JAR | OPSIN JAR 路径 |
| `--structure-llm-concurrency` | `5` | IUPAC 提取并发 |
| `--table-boost` / `--no-table-boost` | 开启 | 表格强化开关 |

**`run_full_from_parse.py`**

| 参数 | 默认 | 说明 |
|---|---|---|
| `parse_json` | 必填 | `02_parse_layout_output.json` |
| `--output` | `steps/final_output_from_parse.json` | 输出路径 |
| `--backend` | 推断 | 覆盖 parse 内 backend |
| `--run-dir` | parse 的父目录 | 资源/输出根 |
| `--structure-mode` | `staged_then_verify` | `staged_then_verify` / `verify_only` |
| `--structure-max-sections` / `--structure-max-chars` | `24` / `5000` | IUPAC 提取范围 |
| `--structure-llm-concurrency` | `5` | IUPAC 并发 |
| `--opsin-jar-path` / `--java-path` | 默认 JAR / 自动 | OPSIN 运行环境 |
| `--disable-structure-ocr` / `--disable-structure-llm` | off | 关闭 staged 的 OCR 回退 / LLM 仲裁 |
| `--skip-pubchem` | off | 跳过 PubChem |
| `--si-blocks` | — | SI blocks 文件（路径 A1） |
| `--si-iupac-json` | 可多次 | SI IUPAC json（路径 A2） |
| `--si-wait-timeout` | `0`（批处理传 3600） | SI 等待上限（秒） |
| `--ablation-mode` | off | 消融快照 |
| `--table-boost` / `--no-table-boost` | 开启 | 表格强化下发 |
| `--skip-activity-context` | off | 跳过证据句 |

> 已知小缺口：`--no-table-boost` 未透传到 `activity_only` 下游（`run_activity_from_parse.py` 无此参数），该模式下表格强化恒为开启。

### 10.3 期刊路由 YAML（`config/journal_routes.yaml`）

按 `journal_family` 定义抽取范围与切片策略，主要字段：

| 字段 | 含义 |
|---|---|
| `display_name` | 可读名称 |
| `structure_scope` | 结构信息通常所在章节（如 `experimental section`、`synthesis`） |
| `activity_scope` / `activity_scope_append` | 活性范围及 dualtarget 追加范围 |
| `iupac_route_slice` | IUPAC 块切片策略（`experimental_section_first` / `supplementary_first`） |
| `noise_headings` / `hard_stop_headings` | 逐节过滤与硬截断（NCB 类） |

`route_version="v2_yaml"` 会被写入 `final_output.route_decision`，保证结果可追溯到当时的路由配置。

### 10.4 Prompt 体系（`medchem_scout/prompts/extraction_prompts.yaml`）

主要分组：IUPAC 提取（`IUPAC_EXTRACT_PROMPT` + few-shot）、OPSIN 修复（`OPSIN_REPAIR_PROMPT` + few-shot）、页范围（`PAGE_SCOPE_AGENT_PROMPT`）、文献分类（摘要版 / 含引言版）、活性提取（`ACTIVITY_EXTRACT_PROMPT_{GENERIC,DEGRADER,INHIBITOR,DUALTARGET,AGONIST}` + 各自 few-shot）、SMILES 回填（`SMILES_BACKFILL_IUPAC_PROMPT`、`COMPOUND_CLASSIFY_PROMPT`）。Prompt 与 `TYPE_TERMS` 的列名严格对齐（`activity_extractor_agent.py` L62-81）。

---

## 11. 输出产物与数据模型

### 11.1 单篇目录结构

```
runs/<run_id>/
├── steps/
│   ├── 02_parse_layout_output.json          # 解析产物（blocks）
│   ├── page_index.json                      # CP-1
│   ├── page_scope.json                      # CP-2
│   ├── classify.json                        # CP-3
│   ├── activity_extraction.json             # CP-4
│   ├── iupac_main_checkpoint.json           # CP-5
│   ├── final_structure_resolution_from_parse.json   # CP-6 / staged 输出
│   ├── iupac_extraction_from_parse.json     # 融合后的 IUPAC records（含 iupac_source）
│   ├── iupac_blocks_filtered.json / activity_blocks_filtered.json
│   ├── csv_smiles_raw_bindings.json
│   ├── pubchem_hit.json / unresolved_reasons.json / input.txt / output.txt
│   ├── opsin_resolution_map.json
│   ├── human_review_queue_from_parse.json
│   ├── structure_timing_summary.json
│   ├── si_steps/si_page_index.json, si_page_scope.json     # 路径 A1
│   ├── full_llm_logs.jsonl                  # LLM 调用日志
│   └── final_output_from_parse.json         # 最终交付
└── ...
```

### 11.2 批处理目录结构

```
<output_root>/
├── batch_manifest.jsonl                     # 每行一个 job 结果 / 运行元数据 / summary
└── <sample_id>/
    ├── main_parse_layout_output.json         # 复制的解析产物
    ├── main_parse_meta.json                  # run_id / run_dir / source_pdf
    ├── main_final_output_from_parse.json     # 正文最终结果（已融合 SI IUPAC）
    ├── si_01_si_text_stream.json             # SI 文本流缓存
    ├── si_01_si_iupac_from_text.json         # SI IUPAC records（iupac_source=si）
    ├── si_01_*_final_output_from_parse.json  # full_ocr 模式下 SI 独立下游产物
    └── runs/                                 # OCR run 目录（blocks/图像/缓存）
```

### 11.3 数据模型（`core/schemas.py`）

| 模型 | 关键字段 |
|---|---|
| `DocumentBlock` | `block_id`, `page_index`, `block_type`, `text`, `bbox`, `source_backend`, `raw_payload` |
| `ParsedDocument` | `parser_backend`, `pages`, `blocks`, `raw_payload`, `warnings` |
| `MassCheck` | `found_mz`, `adduct`, `calculated_m`, `error_ppm` |
| `Verification` | `status`（High-Confidence / Medium-Confidence / Pending / Rule-based draft）, `method`, `mass_check` |
| `ActivityRecord` | `header`, `compound_id`, `compound_name`, `target`, `value`, `unit`, `context`, `page_index`, `metric_name`, `original_sentence`, `extracted_value`, `notes`, `recruiting_protein`, `cell_type` |
| `CompoundRecord` | `compound_id`, `compound_name`, `smiles`, `verification`, `activities[]`, `remarks`, **`iupac_source`** |
| `StepTraceRecord` | `step_index`, `step_name`, `started_at`, `finished_at`, `duration_ms`, `status`, `input_file`, `output_file`, `error` |
| `PipelineResult` | `run_id`, `backend`, `created_at`, `compounds[]`, `warnings[]`, `traces[]` |

`final_output_from_parse.json` 顶层 = `PipelineResult` + 诊断字段（第 5.8 节列表）。

---

## 13. 可观测性与运维

### 13.1 三类日志

| 日志 | 位置 | 内容 |
|---|---|---|
| LLM JSONL | `steps/full_llm_logs.jsonl`、`logs/llm/llm_<ts>_<rand>.jsonl` | timestamp、stage（thread-local context）、模型、latency_ms、usage、原始响应 |
| 批处理 manifest | `batch_manifest.jsonl` | `_meta` 运行命令与参数、每 job 结果（parse/downstream 状态、耗时、输出路径）、中断记录、summary |
| 阶段计时 | `steps/structure_timing_summary.json` + `final_output.timings_ms` | `page_index` / `page_scope` / `classify` / `structure_iupac` / `structure_staged` / `extract_activity` / `smiles_backfill` / `llm_smart_rematch` / `total` |

### 13.2 诊断字段

`structure_diagnostics`（含 `staged_summary` / `staged_timing` / `consolidate_stats` / `record_count`）、`page_scope_diagnostics`（页范围、置信度、块数、原始响应）、`csv_smiles_diagnostics`、`backfill_diagnostics`、`llm_rematch_diagnostics`、`activity_diagnostics`（含 `table_stats`）。

### 13.3 常见故障排查

| 现象 | 首查位置 | 常见原因 |
|---|---|---|
| 化合物全空 | `structure_diagnostics.record_count`、`warnings` | IUPAC 页判定错误（`page_scope.json`）；无 API Key；staged 崩溃 |
| 有 IUPAC 无 SMILES | `opsin_resolution_map.json`、`unresolved_reasons.json` | OPSIN JAR 路径缺失/Java 不可用；PubChem 无命中 |
| SI 化合物缺失 | `{si_key}_si_iupac_from_text.json`、`si_text_stream.json` | SI 文本层为空（扫描版 PDF）；等待超时（`[WARN] SI IUPAC wait timeout`） |
| 活性少 | `activity_extraction.json`、`activity_diagnostics` | 活性页判定过窄；表格强化关闭；表格行重试触顶 |
| 运行卡住 | `[WARN] 进度 ... 可能卡住` | LLM/MinerU 长时间无响应（超时上限 120s / 900s） |
| 无法立即停止 | 见 8.5 | 一次中断等当前 job；二次中断强制退出 |

---

## 14. 已知限制与优化方向

| # | 限制 | 影响 | 方向 |
|---|---|---|---|
| 1 | `--stage all` 采用**文档级串行**（每 worker 内部 parse → downstream 顺序） | 阶段间无法流水重叠，OCR 与下游 LLM 不并行 | 阶段级流水线：parse 池 + 有界队列 + downstream 池解耦（已挂起） |
| 2 | main job 先于 SI job 提交 | 主文子进程可能在 merge point 空等 SI | 重排提交顺序或单列 SI 池，减少空等 |
| 3 | IUPAC 提取全量落盘 | 中断后需重跑整个 IUPAC 阶段 | 逐 section 增量落盘 |
| 4 | 多 SI 共用等待预算 | 多 SI 串行等待时后段 SI 可能被静默跳过 | per-SI 独立 deadline |
| 5 | 跨 SI `page_index` 从 1 重叠 | 融合后 `si_iupac_pages` 语义失真（路径 A2 影响有限） | 全局页偏移映射 |
| 6 | `activity_only` 不透传 `--no-table-boost` | 该模式下表格强化关不掉 | 补参数透传 |
| 7 | 全文单次 LLM 调用（≤260K 字符） | 超长论文延迟与 token 成本高 | 分块 + 结果合并，保留表格强化 |
| 8 | DECIMER 通路默认关闭 | 无 IUPAC 的化合物只能靠活性页回搜或跳过 | 启用图像通路，提升无文本结构覆盖率 |
| 9 | 无多智能体交叉验证 | 关键活性值仅单次 LLM 输出 | 关键指标二次校验 Agent |
| 10 | `run_full_from_parse.py:1061` 存在既有 `\.` SyntaxWarning | 无功能影响 | 修正正则转义 |

---

## 附录 A：文件-功能索引

| 路径 | 说明 |
|---|---|
| `main.py` | LangGraph 库模式 CLI 入口 |
| `medchem_scout/__init__.py` | 导出 `run_pipeline` |
| `medchem_scout/graph/{state,workflow}.py` | 黑板状态 + 10 节点图 |
| `medchem_scout/agents/*` | 8 个 Agent（见第 3 节） |
| `medchem_scout/clients/*` | 7 个外部客户端（见第 4 节） |
| `medchem_scout/core/schemas.py` | 数据模型 |
| `medchem_scout/core/structure_validation.py` | SMILES/分子式/质谱一致性 |
| `medchem_scout/core/mass_utils.py` | adduct 质量换算与 ppm |
| `medchem_scout/core/tracing.py` | PipelineTracer |
| `medchem_scout/config/{settings.py,journal_routes.yaml}` | 配置与期刊路由 |
| `medchem_scout/prompts/extraction_prompts.yaml` | Prompt 模板全集 |
| `scripts/run_batch_from_folder.py` | 批量调度入口 |
| `scripts/run_full_from_parse.py` | 单篇全流水线 |
| `scripts/run_staged_structure_resolution.py` | 结构解析级联 |
| `scripts/run_activity_from_parse.py` | 仅活性通路 |

## 附录 B：术语表

| 术语 | 含义 |
|---|---|
| **parse 产物** | MinerU/PaddleOCR-VL 输出的 `02_parse_layout_output.json`（DocumentBlock 序列） |
| **SI** | Supplementary Information，补充材料（PDF 或 Word） |
| **方案 A** | 正文 + SI 的**前融合**策略：SI 只做 IUPAC 提取，统一到主文跑一次结构解析 |
| **staged 结构解析** | PubChem → OPSIN → chirality 规则修复 → LLM 修复 → 校验/复核 的多级级联 |
| **consolidate** | 同一化合物的多条 IUPAC 记录合并（完整性打分 + 缺失字段回填） |
| **CSV 权威覆盖** | 样本目录内 CSV 提供的 Compound→SMILES 绑定，优先级最高 |
| **barrier** | 并行分支的汇合点（此处为 OPSIN 前的 SI 融合点） |
| **CP-1..CP-6** | 单篇流水线的六个断点续跑检查点 |
| **CP-A..CP-E** | 消融实验的五个结构解析阶段快照 |
| **table boost** | 把表格转为 CSV 摘要注入活性提取 Prompt 的强化策略 |
