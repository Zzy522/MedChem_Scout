# MedChem Scout

从文献提取化合物结构、活性与来源证据。经典提取和自定义字段工作台共用完整多来源结构链路，CSV 不再无条件覆盖其他结构。

## 安装与启动

需要 Python 3.10+。建议独立环境：

```powershell
python -m venv .venv
.venv\Scripts\python -m pip install -e .
.venv\Scripts\python -m medchem_scout.scout.server --root runs/scout --port 8870
```

macOS/Linux 将 `.venv\Scripts\python` 换成 `.venv/bin/python`。也可安装发行 wheel 后执行 `medchem-scout --root runs/scout --port 8870`。服务仅监听本机。

| 页面 | 地址 | 用途 |
|---|---|---|
| 经典提取 | http://127.0.0.1:8870/extract | 原版抑制剂、降解剂、激动剂结构与活性流程 |
| 字段工作台 | http://127.0.0.1:8870/workbench | 独立字段提示词、类型、层级、来源与配置导入导出 |
| 开发者 Trace | http://127.0.0.1:8870/developer | 两种流程的原始请求/响应、阶段检查点、结构候选和异常栈 |

两个使用者页面都可以填写 API Key、Base URL、模型、API 协议、超时、文章并发和最大 LLM 并发，选择表格增强与解析方式，查看进度、暂停、续跑并下载结果。无需修改源码。

## 第一次试跑

先点击“运行离线演示”，验证任务、结构冲突、导出和续跑。演示是明确标注的工程 fixture，不调用 API，不代表文献提取效果。

实际文献建议一篇一个文件夹，正文、SI、CSV/Excel 放在同一文件夹。填写路径后“扫描”，确认每篇只有一个正文并调整文件角色。填写自己的模型 API，检查 OPSIN JAR 与 Java 路径后“开始提取”。本地文本模式适合含可读文字的 PDF/TXT/DOCX；扫描 PDF 选择 MinerU 并填写其 API Key。SI 走本地文字读取。具体见 [使用者操作说明](docs/USER_GUIDE.md)。

## 结构与活性保留原则

原版完整链路保留在 `medchem_scout/pipelines/`：主文与 SI IUPAC、PubChem、OPSIN、名称修复与立体化学校核、分子式/质荷比核验、可选 DECIMER 结构图识别、LLM 仲裁、名称重匹配、SMILES 补全与结构—活性绑定。自定义字段模式先运行同一完整链路，再按字段提取；完整原版结果同时保存在 `legacy/<article_id>/result.json`，因此会包含原版活性阶段的调用成本。

CSV 与已有 SMILES 采用保留立体化学的规范化比较。等价字符串视为一致；不同结构、CSV 内部冲突、无效 SMILES 进入待复核，不将 CSV 自动标成最高置信度。冲突时最终 `smiles` 留空，原结构、原校核、CSV 和全部候选分别保留。只来自 CSV 的结构标为 `csv_only_unverified`。

主要输出：`knowledge.xlsx/json/sqlite`、化合物/活性/证据/待复核 CSV，以及独立的 `structure_sources.csv`。JSON 保留完整候选、原有校核与历史；Excel 超长单元格仅用于浏览，完整内容查看 JSON/SQLite/CSV。

## 开发与历史来源

- [开发者说明与扩展接口](docs/DEVELOPER_GUIDE.md)
- [结构来源和冲突字段](docs/STRUCTURE_PROVENANCE.md)
- [来源、备份与兼容性说明](docs/MIGRATION.md)
- [验证记录](docs/VALIDATION.md)
- [移植前文件哈希](docs/source_manifest.json)

`auxiliary_scripts/` 保存原项目研究维护、评估和迁移工具；其中历史数据路径按原研究目录组织，不作为新用户入口。`web/` 中既有 V2/MolGlue 工具页面也保留，默认入口统一为上面的 Scout 页面。MolGlueDB 专用流程与 WB 灰度项目仍保留在原独立项目中。

API 密钥仅存放在本地任务根目录的 `.private/`；Git、发布包和结果导出不包含该目录、原始文献、用户运行数据、JAR 或模型权重。检查点绑定输入内容、代码、模型和提示词配置。输入/代码改变时新建任务，旧结果保留；已完成 OCR 缓存可以复用。

测试：`python -m pip install pytest`，随后 `python -m pytest tests -q`。部分测试使用本机 HTTP 服务。Java/OPSIN 单独配置；可选结构 OCR 需安装 DECIMER 及其模型环境，默认关闭。
