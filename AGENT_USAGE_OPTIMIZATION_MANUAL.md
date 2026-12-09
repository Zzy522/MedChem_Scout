# MedChem_Scout 使用与优化手册

> 本文保留早期运行与优化说明，部分默认配置和功能状态可能已变化。当前启动方法以 `README.md` 为准，完整参数以各入口 `--help` 和 `medchem_scout/config/settings.py` 为准。

## 1. 手册目标
本手册用于帮助你在 MedChem_Scout 中完成以下工作：

1. 安装并激活可运行的 conda 环境。
2. 配置 .env 环境变量并安全使用 API Key。
3. 按分步模式运行 Agent（parse_only、binding_only、full）。
4. 理解当前 LangGraph 架构和每个节点的职责。
5. 基于中间产物与耗时报告优化模块与提示词。

---

## 2. 当前实现范围
当前项目默认聚焦在 compound_id/name 与 SMILES 的绑定链路：

1. 支持双解析后端：PaddleOCR-VL、MinerU。
2. 支持分步执行与每步耗时记录。
3. 默认模式为 binding_only。
4. full 模式可启用活性提取，但当前建议先用 binding_only 打基础。

---

## 3. 项目结构总览
关键目录和文件：

1. [main.py](main.py): 命令行入口。
2. [medchem_scout/graph/workflow.py](medchem_scout/graph/workflow.py): LangGraph 节点编排。
3. [medchem_scout/graph/state.py](medchem_scout/graph/state.py): 工作流状态定义。
4. [medchem_scout/agents/layout_parser_agent.py](medchem_scout/agents/layout_parser_agent.py): 版面解析代理。
5. [medchem_scout/agents/verification_agent.py](medchem_scout/agents/verification_agent.py): ID/名称与 SMILES 绑定代理。
6. [medchem_scout/agents/activity_extractor_agent.py](medchem_scout/agents/activity_extractor_agent.py): 活性提取代理（full 模式）。
7. [medchem_scout/core/tracing.py](medchem_scout/core/tracing.py): 分步追踪与耗时记录。
8. [medchem_scout/config/settings.py](medchem_scout/config/settings.py): 配置读取与默认值。
9. [medchem_scout/prompts/extraction_prompts.yaml](medchem_scout/prompts/extraction_prompts.yaml): Prompt 配置。
10. [environment.yml](environment.yml): conda 环境文件。
11. [.env.example](.env.example): 环境变量模板。

---

## 4. LangGraph 架构

### 4.1 节点说明

1. ingest: 记录本次运行的输入和模式。
2. parse_layout: 调用 PaddleOCR-VL 或 MinerU 解析 PDF。
3. bind_compounds: 从文本推断 compound ID/name，并与 SMILES 绑定。
4. extract_activity: 活性提取（仅 full 模式启用）。
5. merge_records: 合并 compound 与 activity 数据。
6. quality_gate: 输出前质量检查。
7. export_json: 导出 final_output.json。

### 4.2 路由模式

1. parse_only:
   ingest -> parse_layout -> export_json
2. binding_only:
   ingest -> parse_layout -> bind_compounds -> merge_records -> quality_gate -> export_json
3. full:
   ingest -> parse_layout -> bind_compounds + extract_activity -> merge_records -> quality_gate -> export_json

### 4.3 架构图（逻辑）

```mermaid
flowchart TD
    A[ingest] --> B[parse_layout]
    B -->|parse_only| G[export_json]
    B -->|binding_only/full| C[bind_compounds]
    B -->|full only| D[extract_activity]
    C --> E[merge_records]
    D --> E
    E --> F[quality_gate]
    F --> G
```

---

## 5. 环境文件设置与使用

### 5.1 创建 conda 环境
在项目根目录执行：

```bash
conda env create -f environment.yml
conda activate medchem-agent
```

可验证环境是否正确：

```bash
python -c "import importlib.util as u; print('langgraph', bool(u.find_spec('langgraph'))); print('openai', bool(u.find_spec('openai'))); print('pydantic', bool(u.find_spec('pydantic')))"
```

如果输出都是 True，说明基础依赖就绪。

### 5.2 生成 .env

```bash
copy .env.example .env
```

然后编辑 [.env](.env) 填写真实密钥，至少填当前运行后端所需项：

1. PaddleOCR-VL 路径：PaddleORC_TOKEN_API_KEY。
2. MinerU 路径：MinerU_API_KEY。
3. full 模式活性提取：DASHSCOPE_API_KEY。

### 5.3 关键环境变量解释

1. PARSER_BACKEND:
   可选 paddleocr_vl 或 mineru。
2. PIPELINE_MODE:
   可选 parse_only、binding_only、full。
3. LLM_MODEL_STRONG:
   当前默认 qwen3.6-plus。
4. ENABLE_INTERMEDIATE_DUMP:
   true 时保存每步输入输出 JSON。
5. DECIMER_MAX_IMAGES:
   控制视觉补位时最多扫描图片数量。
6. PADDLE_POLL_INTERVAL_SECONDS / PADDLE_TIMEOUT_SECONDS:
   控制 PaddleOCR 轮询频率和超时。
7. MINERU_POLL_INTERVAL_SECONDS / MINERU_TIMEOUT_SECONDS:
   控制 MinerU 轮询频率和超时。

### 5.4 .env 示例（可直接参考）

```dotenv
DASHSCOPE_API_KEY=
DASHSCOPE_BASE_URL=https://dashscope.aliyuncs.com/compatible-mode/v1
LLM_MODEL_STRONG=qwen3.6-plus
LLM_TEMPERATURE=0.0

PARSER_BACKEND=paddleocr_vl
PIPELINE_MODE=binding_only
ENABLE_INTERMEDIATE_DUMP=true
DECIMER_MAX_IMAGES=20

PaddleORC_JOB_URL=https://paddleocr.aistudio-app.com/api/v2/ocr/jobs
PaddleORC_TOKEN_API_KEY=
PaddleORC_MODEL=PaddleOCR-VL-1.5
PADDLE_POLL_INTERVAL_SECONDS=3
PADDLE_TIMEOUT_SECONDS=900

MinerU_API_KEY=
MINERU_UPLOAD_URL=https://mineru.net/api/v4/file-urls/batch
MINERU_STATUS_URL_TEMPLATE=https://mineru.net/api/v4/extract-results/batch/{batch_id}
MINERU_MODEL_VERSION=vlm
MINERU_POLL_INTERVAL_SECONDS=5
MINERU_TIMEOUT_SECONDS=900
```

### 5.5 安全建议

1. 不要把真实 .env 提交到 Git。
2. 定期轮换 API Key。
3. 不在日志中打印完整 token。

---

## 6. Agent 运行指南

### 6.1 parse_only（先验证解析）

```bash
python main.py path/to/file.pdf --backend paddleocr_vl --mode parse_only

python main.py 41467_2026_71549_MOESM1_ESM.pdf --backend mineru --mode parse_only
python main.py pdf1zwjmc.pdf --backend paddleocr_vl --mode parse_only
python main.py 41467_2026_71549_MOESM1_ESM.pdf --backend paddleocr_vl --mode parse_only
python main.py 41467_2025_61176_MOESM1_ESM.pdf --backend paddleocr_vl --mode parse_only

# 若不在项目目录运行，建议使用绝对路径
python main.py D:/Work/YJS/Agent/MedChem_Scout/41467_2025_61176_MOESM1_ESM.pdf --backend paddleocr_vl --mode parse_only

```

适用场景：

1. 验证后端 API 是否可用。
2. 检查 layout_blocks 质量。
3. 调整轮询参数与超时。

### 6.2 binding_only（当前主推荐）

```bash
python main.py path/to/file.pdf --backend paddleocr_vl --mode binding_only
python main.py pdf1zwjmc.pdf --backend paddleocr_vl --mode binding_only
python main.py 41467_2026_71549_MOESM1.pdf --backend paddleocr_vl --mode binding_only
```

适用场景：

1. 只关注 compound_id/name 与 SMILES 绑定。
2. 暂时不引入活性提取噪声。
3. 做高质量数据集打底。

### 6.3 full（后续启用）

```bash
python main.py path/to/file.pdf --backend paddleocr_vl --mode full
```

适用场景：

1. 绑定链路稳定后，再叠加活性抽取。
2. 用于验证 Prompt 和 activity headers。

### 6.4 结构链路完整测试（不提取活性）

目标：从输入 PDF 到“已核对的化合物结构化信息（SMILES）”。

执行顺序：

1. 先跑 parse_only 生成版面解析结果。
2. 基于 02_parse_layout_output.json 抽取 IUPAC 记录。
3. 运行结构融合脚本（PubChem + OPSIN + RDKit + OCR，可选 LLM）。

推荐命令（Windows/PowerShell）：

```bash
conda activate medchem-agent
python main.py D:/Work/YJS/Agent/MedChem_Scout/41467_2026_71549_MOESM1_ESM.pdf --backend mineru --mode parse_only

# 假设 run_id 为 runs/20260414_140047_100
python scripts/debug_iupac_from_parse.py runs/20260414_140047_100/steps/02_parse_layout_output.json --output runs/20260414_140047_100/steps/iupac_extraction_output.json

python scripts/run_staged_structure_resolution.py \
   --input-json runs/20260414_140047_100/steps/iupac_extraction_output.json \
   --parse-layout runs/20260414_140047_100/steps/02_parse_layout_output.json \
   --output-dir runs/20260414_140047_100/steps \
   --opsin-jar-path opsin-cli-2.9.0-jar-with-dependencies.jar \
   --java-path D:/Users/miniconda3/envs/medchem-agent/Library/bin/java.exe \
   --disable-llm
```

说明：

1. 若想快速仅文本链路验证，可在最后一步加 `--disable-ocr`。
2. 若想验证冲突仲裁，再去掉 `--disable-llm`。
3. 若不传 `--output-dir`，默认目录格式为 `runs/YYYYMMDD_HHMMSS_XXX/steps`（时间 + 3 位随机数）。

---

## 7. 输出与调试方法
每次运行会创建 runs/<run_id>，核心文件：

1. steps/01_xxx_input.json: 对应节点输入。
2. steps/01_xxx_output.json: 对应节点输出。
3. trace_summary.json: 每个步骤耗时统计。
4. final_output.json: 最终导出结果。

建议调试顺序：

1. 先看 trace_summary.json 判断耗时瓶颈。
2. 再看 steps 中失败节点的 input/output。
3. 最后看 final_output.json 的字段完整性。

### 7.1 JSON 来龙去脉与作用（工作流主链）

1. `steps/01_ingest_input.json`
   ingest 节点输入快照，记录 pdf_path、backend、mode。
2. `steps/01_ingest_output.json`
   ingest 节点输出快照，通常是初始化状态与 warnings。
3. `steps/02_parse_layout_input.json`
   parse_layout 节点输入，便于复核当前后端与 PDF 参数。
4. `steps/02_parse_layout_output.json`
   parse_layout 节点输出，包含 `parsed_document` 与 `layout_blocks`，是后续 IUPAC/结构抽取的核心输入。
5. `steps/03_export_json_input.json`
   export_json 节点输入，反映导出前的最终状态。
6. `steps/03_export_json_output.json`
   export_json 节点输出，记录最终文件路径。
7. `trace_summary.json`
   每步耗时、状态、输入输出文件路径总览，用于定位“卡在哪一步”。
8. `final_output.json`
   主工作流结果（parse_only 为解析产物，binding_only/full 为融合后的 pipeline 输出）。

### 7.2 JSON 来龙去脉与作用（结构融合链）

这部分由 `debug_iupac_from_parse.py` 与 `run_staged_structure_resolution.py` 生成：

1. `steps/iupac_extraction_output.json`
   从 parse_layout 抽出的结构识别候选（compound_id/name, iupac_name, formula, mz/adduct）。
2. `steps/pubchem_hit.json`
   PubChem 命中记录（SMILES/Formula/ExactMass/CID）。
3. `steps/unresolved_reasons.json`
   PubChem 未命中原因，驱动 OPSIN 回退。
4. `steps/input.txt`
   写给 OPSIN 的 IUPAC 批处理输入。
5. `steps/output.txt`
   OPSIN 批处理原始输出（行对行对应 input.txt）。
6. `steps/opsin_resolution_map.json`
   OPSIN 输出回填到 compound 维度后的结构映射。
7. `steps/final_structure_resolution.json`
   结构融合最终结果（来源、候选、RDKit 校核、最终 SMILES、可靠性与复核标记）。
8. `steps/human_review_queue.json`
   仅包含需人工复核的记录。

### 7.3 MinerU 卡住排查要点

1. 若终端只看到 `[STEP] ingest | success`，优先看是否有轮询日志 `[MinerU] state=...`。
2. 若 state 长期 `<empty>`，通常是状态字段不在 `data.state`，而在 `data.extract_result[*].state`。
3. 查看 `runs/<run_id>/mineru_status_last.json`，确认返回结构和 `full_zip_url`。
4. 若 parse 完成但 blocks 为空，检查是否已启用 `full_zip_url` 回填（会生成 `mineru_full.zip` 与非空 `layout_blocks`）。

---

## 8. 模块优化手册

### 8.1 parse_layout 优化
优化目标：更快、更稳、更完整。

可调参数：

1. PARSER_BACKEND: 切换后端做 A/B 对比。
2. PADDLE_POLL_INTERVAL_SECONDS / MINERU_POLL_INTERVAL_SECONDS: 降低轮询频率可减轻 API 压力。
3. PADDLE_TIMEOUT_SECONDS / MINERU_TIMEOUT_SECONDS: 大 PDF 适当提高超时。

优化策略：

1. 用同一篇 PDF 分别跑两个后端。
2. 对比 parsed_document.pages 与 layout_blocks 数量。
3. 结合 trace_summary.json 选择“速度/质量”最优后端。

### 8.2 bind_compounds 优化
优化目标：提高 ID 识别召回率和绑定准确率。

当前逻辑在 [medchem_scout/agents/verification_agent.py](medchem_scout/agents/verification_agent.py)：

1. COMPOUND_PATTERNS: 识别 ID/name。
2. SMILES_PATTERNS: 提取 SMILES。
3. 若文本中无 SMILES 且后端为 paddleocr_vl，尝试 DECIMER 图片补位。

可优化点：

1. 扩展命名模式：如 Cpd-12、Cmpd 7a、Series-A1。
2. 增加过滤规则：剔除误判字符串（非 SMILES 长串）。
3. 改进绑定策略：按页码、段落距离或表格行位置绑定，而不只是顺序绑定。
4. 调整 DECIMER_MAX_IMAGES 以平衡速度和召回。

### 8.3 extract_activity 优化（full 模式）
优化目标：减少漏提取与误提取。

1. 在 [medchem_scout/prompts/extraction_prompts.yaml](medchem_scout/prompts/extraction_prompts.yaml) 迭代 ACTIVITY_EXTRACT_PROMPT。
2. 在 .env 中调整 ACTIVITY_HEADERS。
3. 根据 steps/*extract_activity_output.json 观察 parse_error 与空返回。
4. 对高噪声文本块先做规则预过滤再送 LLM。

### 8.4 质量门禁优化
优化目标：让 warning 更可执行。

1. 对 Missing SMILES 分类：无结构图、OCR噪声、正则漏检、DECIMER失败。
2. 给每类 warning 增加建议动作（重跑后端、增强正则、调 Prompt）。
3. 引入阈值：当 warning 比例 > X%，自动标记该 run 为低可信。

### 8.5 追踪体系优化
优化目标：让“优化闭环”可量化。

1. 保证 ENABLE_INTERMEDIATE_DUMP=true。
2. 固定测试集（建议 10 篇文献）重复跑。
3. 每次改动后记录三个指标：
   - 绑定成功率
   - 单文档总耗时
   - warning 数量

---

## 9. 标准优化闭环（推荐）

1. 选定固定样本文档集。
2. 跑 parse_only，确认解析稳定。
3. 跑 binding_only，统计绑定成功率。
4. 修改一个模块或一条规则。
5. 复跑并对比 trace_summary.json 与 final_output.json。
6. 保留优胜配置，进入下一轮。

---

## 10. 常见问题与排查

1. 报错 ModuleNotFoundError: langgraph/openai。
   原因：未激活 medchem-agent 环境。
   处理：conda activate medchem-agent。

2. 报错 PaddleOCR token missing。
   原因：未配置 PaddleORC_TOKEN_API_KEY。
   处理：在 .env 填写 token。

3. 报错 MinerU 404。
   原因：状态 URL 模板与账号区域不匹配或接口变化。
   处理：检查 MINERU_STATUS_URL_TEMPLATE。

4. final_output.json 没有 compounds。
   原因：ID 正则未命中或 SMILES 未抽到。
   处理：先看 bind_compounds 的 input/output，再扩展 COMPOUND_PATTERNS/SMILES_PATTERNS。

5. binding_only 太慢。
   原因：图片过多触发 DECIMER。
   处理：降低 DECIMER_MAX_IMAGES，优先加强文本 SMILES 提取。

6. FileNotFoundError: PDF not found。
   原因：输入文件名与真实文件不一致，或当前工作目录不在 PDF 所在路径。
   处理：
   - 先执行 dir 确认文件名。
   - 优先使用绝对路径运行。

7. 如何验证 DECIMER 已安装并可调用。
   执行以下命令：
   - python -c "import importlib.util as u; print(bool(u.find_spec('DECIMER')))"
   - python -c "from medchem_scout.clients.decimer_client import DecimerClient; from pathlib import Path; c=DecimerClient(); s,conf,src=c.predict_smiles(Path('non_existing.png')); print(src, conf, len(s))"
   结果判断：
   - 若第一条输出 False，说明 DECIMER 未安装。
   - 若第二条 src 显示 DECIMER import failed，说明当前环境不可用。
   pip install decimer

---

## 11. 最小可用命令清单

```bash
conda env create -f environment.yml
conda activate medchem-agent
copy .env.example .env
python main.py path/to/file.pdf --backend paddleocr_vl --mode parse_only
python main.py path/to/file.pdf --backend paddleocr_vl --mode binding_only
```

---

## 12. 推荐下一阶段演进

1. 在 binding_only 稳定后，再开启 full 模式。
2. 将 compound 与表格行做位置级绑定。
3. 增加回归测试集和自动评分脚本。
4. 将 warning 分类升级为可执行修复建议。
