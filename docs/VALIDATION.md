# 0.1.1 English interface validation (2026-12-10)

- Scout: 242 passed, 1 skipped, 15 subtests passed. The skip requires an unavailable historical export fixture.
- All tracked Python files parse; comments and docstrings contain no Chinese text.
- All 11 standalone frontend / template files contain no Chinese UI text; 9 JavaScript units pass Node syntax checks.
- Modified Python control flow and numeric literals are unchanged; display strings, documentation and version strings differ.
- Both offline extraction flows completed through the browser; custom-field resume reused its checkpoint. MinerU credentials and concurrency controls remain visible; structure-image OCR is absent.
- Original source file hashes remain unchanged. Historic data and scientific quotations are preserved.
- No paid model, MinerU remote request or new scientific accuracy benchmark was run.

See [machine-readable validation](english_validation.json) and [revision notes](ENGLISH_INTERFACE.md). The original 0.1.0 validation below is retained as historical documentation.

---

# 0.1.0 验证记录（2026-12-10）

Windows / Python 3.10 / RDKit 2026.03.1。完整回归：**242 passed、1 skipped、15 subtests passed**。包含移植后既有测试和 Scout 新接口测试。跳过项为依赖本地历史完整运行结果的 `test_saved_export_reconciles`（独立源码包不包含该批研究运行数据）；具体记录见 `test_receipt.json`。

已验证：

- 经典与自定义两种模式真实 worker 子进程的离线演示、统一导出及恢复；恢复复用已完成结果。
- CSV 逐行候选、冲突不覆盖、等价规范 SMILES、立体化学差异、无效 CSV、同编号多结构，以及原有质荷比校核和活动绑定不丢失。
- 自定义字段使用真实 GeneralWorkflow 证据校核与绑定逻辑，模型回复以明确的 fixture 替代；无来源引文进入待复核，不生成虚假证据。
- 缓存 OCR 图片转入原完整流程预期的目录；跨线程请求总并发、暂停槽位、任务快照不包含密钥。
- 浏览器实际操作经典提取、字段提示词编辑、表格增强开关、并发设置、导出、开发者 trace 与续跑；窄屏没有横向页面溢出。
- 本地 Java 与原 OPSIN JAR 实际执行 ethanol → `C(C)O`；原源码和数据备份 ZIP 的 CRC 检查通过。

原外部 V2 的 82 个 Python 文件全部保留：75 个在仅替换包名后 AST 一致；7 个有目的修改：LLM 并发约束、Windows 检查点临时文件长度、证据校核、结果 schema、来源导出、字段流程、完整流程 CSV 与任务签名适配。另新增 Scout 应用和嵌入版 measurement_evidence 模块。逐文件差异见 `source_parity.json`，移植前哈希见 `source_manifest.json`。AST 一致只证明相应源码逻辑未改，不证明提取结果在不同模型上恒定。

本次没有调用收费模型处理真实论文，没有新计算文献提取准确率，也没有执行 DECIMER 图像模型验证。离线 demo 的结构冲突和活性值是工程 fixture。真实试跑请按 USER_GUIDE 填写自己的 API，先用少量论文检查结构来源、原句和待复核项。

构建方式：`python -m build --wheel`；源码包：`python scripts/build_scout_release.py`。源码 ZIP 含逐文件 SHA-256，排除用户运行数据、凭据、原始文献、JAR 与模型权重。
