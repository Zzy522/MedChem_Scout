# 开发者说明

## 代码结构

| 位置 | 职责 |
|---|---|
| `medchem_scout/scout/server.py` | 仅回环 HTTP 服务、Host/Origin 与会话 token 校验 |
| `scout/manager.py` | 输入发现、冻结配置、私有凭据、启动/暂停/恢复 |
| `scout/worker.py` | 独立任务进程、文章并发、增量导出和任务状态 |
| `scout/engine.py` | 两种流程共享的完整原版提取适配与自定义字段绑定 |
| `scout/provenance.py` | CSV 逐行来源、结构冲突策略、候选与原校核保留 |
| `scout/slots.py` | 跨进程 LLM 请求槽位，进程退出时 OS 自动释放 |
| `scout/static/` | 经典、字段和开发者页面共用 HTML/CSS/JS |
| `pipelines/`、`agents/`、`services/` | 原多来源结构、原活性提取、校核及绑定实现 |
| `general/` | 可插拔字段、证据检查、表格映射、缓存与导出 |
| `core/measurement_evidence.py` | 来自嵌入式版本的数值、单位和表格绑定修正 |

入口为 `python -m medchem_scout.scout.server`。原脚本调用方式仍可使用，例如 `python scripts/run_full_from_parse.py <parse.json> --output <result.json>`，实现迁入 package。不要把旧 `main.py` 的默认 binding-only 路由误认为新页面完整流程；新页面明确调用 `pipelines.full_from_parse`。

## 共享结构链与字段扩展

两种页面都调用 `full_article()`，生成原版 `legacy/<article_id>/result.json` 和 `steps/`。经典流程把结果转换为统一知识表。自定义流程在同一组结构之上增加研究化合物清单检查，并对每个启用字段调用 `GeneralWorkflow.properties()`；原活性结果留在 `activities` 和 legacy 文件中。

字段通过 profile 的 `fields[]` 注册：`name/instruction/type/scope/sources/enabled`。新增普通字段无需改核心代码；若新终点有专属的单位、定义或表格语义，扩展 measurement evidence 校核并添加实际错误案例测试。不得从不支持的原文推断数值。SI 用于结构身份，字段来源仍是正文及活性表格。

原始外部 V2 的 `GeneralWorkflow.structures()` 仅包含较轻的 OPSIN/CSV 路线。新的 Scout 入口有意先运行原完整链，不把轻路线冒充等价实现。后续若拆分原结构/活性阶段以降低重复调用，必须先完成候选来源、校核和绑定一致性回归。

## 状态、并发和缓存

任务目录 `jobs/<id>/config.json` 冻结输入、字段和非秘密设置；密钥在根目录 `.private/<id>.json`。worker 只通过环境变量接收密钥，子提取进程继承相同限制。`QwenLLMClient.chat` 的 request slot 约束全部原版及自定义请求，流式响应直到读完才释放。文章并发不改变 LLM 总上限。

`RunLock` 防止同一任务重复写入；状态与检查点使用原子替换。暂停请求通过文件广播到子进程和请求槽位。当前网络请求不被强制杀死；待其返回保存阶段后退出。输入文件与代码变化阻止在旧目录继续执行，旧文件保留，新建任务时 OCR 内容缓存可重用。LLM 检查点继续绑定提示词、模型、接口与温度。

`GET /api/status`、`/api/traces`、`/api/trace`、`/api/results` 提供本地检查；`POST /api/start|pause|resume|scan|doctor` 需要页面会话 token。Trace 分段读取，服务在返回时遮盖本任务密钥。下载只允许最终导出 manifest 中的文件。

## 依赖、测试和打包

```powershell
python -m pip install -e . pytest build
python -m pytest tests -q
python -m build --wheel
python scripts/build_scout_release.py
```

Java 与 OPSIN 为本地外部工具，DECIMER 为可选模型组件，不随仓库上传。原项目 `rdkit-pypi` 依赖更新为受维护的 `rdkit` 包声明。通用 CPU 提取与结构验证不要求安装图像模型。

新逻辑测试在 `tests/test_scout_app.py`，覆盖冲突/立体化学/无效 CSV、来源与校核不丢失、真实 worker 进程、两个流程导出与恢复、密钥不入快照、总并发限制。历史过期测试已改为调用实际的 page-corpus 与表格预处理接口，旧原文件仍在项目备份中。基准附件来自原项目 `benchmark_release_20260907`，没有重新计算或更改科研统计。

修改后需同步 README、验证记录和版本号，并重新运行受影响检查。不要把本机 `runs/`、`.private/`、JAR、原文或模型权重加入 Git。源码来源哈希记录在 `source_manifest.json`；新包文件清单由发布脚本生成。
