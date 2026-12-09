# 工作台四种模式与图片活性提取

## 可视化工作台

运行 `python scripts/run_molglue_web.py`，在顶部“运行模式”选择：

| 模式 | 输入与结果 |
| --- | --- |
| 仅文本 | 原正文/SI输入流程；汇总CSV新增ArticleID和DocumentID |
| 仅图片提取 | 已有任务目录或图片测试目录，选择文章；独立导出图片路径、化合物关联和活性描述 |
| 文本＋图片提取 | 正常输入文献，使用MinerU；文本身份提取完成后绑定图片证据；保留文本导出并提供supplemented.csv |
| 提取图片，补充已有CSV | 上传或指定CSV；选择已有解析来源，预览文章/化合物列映射；保留原列及行顺序，生成新文件 |

ArticleID为原文章文件夹名，DocumentID为任务中的稳定文献ID。文本业务基础字段仍为53列，
这两个溯源列额外追加；原始CSV文件不改写。图片模式复用已配置API地址/密钥，支持独立模型、
1–8图片并发及附加提取要求。修改要求只影响图片请求缓存。

### 图片补充已有 CSV

1. 选择“提取图片，补充已有 CSV”。
2. 填写历史任务目录/config.json或图片测试目录/manifest.json；也可使用历史列表选中的任务。
3. 点击“读取文章列表”，勾选要处理的文章。
4. 上传CSV或填写本机路径，点击“读取CSV并预览匹配”。
5. 指定文章号、文献ID、化合物名称和记录ID列。无文章列的单篇CSV可以指定整表所属文章；
   多篇混合CSV需要文章列或DocumentID，不能按行号猜配。
6. 开始运行，下载supplemented.csv和图片结果包。

优先匹配同篇记录ID，其次同篇名称/别名；歧义及未匹配保留原行并标记。
推荐导入原工作台的molgluedb_annotated.csv，因为历史版本已包含RecordID和DocumentID。
上传的源CSV保存为任务内快照。已有图片列按路径合并去重，图片描述追加去重，不覆盖原文本活性字段。

### 图片进度与人工复核

“本次选择/完成数量”和“全文覆盖数量”分开显示。未选择图片不再导致每个化合物行显示“图片提取未完成”。
状态包含未选择、等待处理、处理失败、无相关面板、已提取和待复核。未运行的图片不能被视作没有相关实验。

选择历史任务后，在“图片证据与人工复核”查看原图、实验子图、化合物条件与活性描述。
可处理本篇全部图片、仅处理选中图片、仅重试失败图片；暂停在当前请求返回/超时后保存检查点。
文本＋图片任务的图片局部重跑不重新执行文本分支。

展开“编辑化合物关联、描述与裁剪”，可以为图中原始标签绑定本篇化合物、修改描述，或填写0–1归一化bbox。
坐标相对于编辑区显示的裁剪源图，可点击放大。保存后本地重新裁剪和导出，不需要再调用模型。
新增/删除化合物可使用完整关联JSON编辑器。人工修改保存为独立覆盖层；普通导出不会覆盖它，
若底层模型结果变化导致覆盖层过期，会标记manual_override_stale，需要重新核对。

下载image_results.zip可同时获得CSV和图片，解压后相对路径可用。
完整模型请求/响应日志继续通过各文章的静态复核页浏览，保留在任务目录vision/<文章>/logs。

## 命令行：已有 MinerU 缓存

该入口是独立的图片子 Agent 测试流程，不重新提交 MinerU，也不重新运行结构解析。
默认使用 `VLM_MODEL=deepseek-flash`，复用现有 `DASHSCOPE_API_KEY` / `DASHSCOPE_BASE_URL`
（也支持项目已有的 `OPENAI_API_KEY` / `OPENAI_API_BASE` 别名）。DeepSeek 地址为
`https://api.deepseek.com`。文本模型设置不变。图片请求固定使用兼容 Chat Completions 的多模态消息。
安装项目依赖（新增 Pillow），在项目根目录执行以下命令。

## 1. 离线选择文章、恢复图片

```powershell
python scripts/run_vision_from_parse.py prepare `
  --run-config runs/molglue/c479ebabe89e4f0f89f3d3d07314cadc/config.json `
  --articles 117 118 `
  --output outputs/vision_pilot
```

`--articles` 接受历史配置中的文章名或 ID；省略则选全部。`--cache-dir` 可覆盖缓存根目录，
该根目录应含 `parser/<hash>/mineru_full.zip`。按内容与解析配置签名、经过校验的完整正文检查点、
或 ZIP 内 PDF 内容哈希恢复映射，依据写入 `manifest.json`。MinerU ZIP 内 PDF 可能经过重写，
不能只依赖它与原始输入的二进制哈希一致。存在多个匹配时选择最新缓存并记录全部候选。
缺少匹配时显示 `missing_cache`，不会按顺序猜配或联网重解析。

打开 `outputs/vision_pilot/index.html` 可按文章浏览。文章文件夹使用原名称，不可用于Windows路径的字符
会替换，重名加短 ID。原缓存保持不变。该独立测试目录保留模型需要的图片快照，以便审计；
不为每个化合物重复复制实验图片。

`117/compounds.json` 自动读取历史 `tasks/<article-id>/records.json` 的标签和名称，也可手工增加别名：

```json
[{"id":"compound-7","name":"Ponatinib","aliases":["7","compound 7","Ponatinib"]}]
```

只在本篇文章范围内进行精确的规范化别名匹配。无法匹配或别名歧义保留原标签和待复核标记，
不会猜测对应SMILES。没有历史化合物结果时仍可读图。

## 2. 单图或单篇调用

先从 `117/figures.json` 或复核页面取得图片 ID：

```powershell
python scripts/run_vision_from_parse.py extract --output outputs/vision_pilot --articles 117 --figures p6-b88
python scripts/run_vision_from_parse.py extract --output outputs/vision_pilot --articles 117 --limit 2
python scripts/run_vision_from_parse.py extract --output outputs/vision_pilot --articles 117 118
```

`--limit` 限制本次源图片数（包括缓存命中），不是模型调用数。一次源图可能触发正文上下文补充、
多个面板复核和页图定位请求。省略 `--figures` 才会遍历整篇所有图片；未完成图会在结果里明确标记。

请求输入包含图片、同页标题/图注/表格说明候选、相邻页候选、正文引用段落及本篇化合物表。
如果模型读到的图号补充了新的引用段落，再请求一次上下文完善提取。默认不发送全文。
VLM 返回实验面板 bbox，本地从原图裁剪，再将源图及实际裁剪图共同发送检查完整性。
最多修正一次 bbox；源图本身标签不完整且原 PDF 未变化时，渲染对应页并重新定位。
无法可靠裁剪时保存完整源图/页图并标记复核。模型返回的非法坐标会报错，不自动截断或猜测。

默认实际发送图片最长边2400像素，使用 `--max-side` 修改；没有补边。
实际发送图、尺寸和原图尺寸均有记录。模型 bbox 使用0–1归一化坐标，裁剪前统一处理EXIF方向。

重复运行复用同一请求的缓存；图片、上下文、模型、提示词或缩放设置变化使请求缓存失效。
`--force` 强制重新请求并保留旧日志。更换提示词请同时更新 `vision/client.py` 中的 `PROMPT_VERSION`。
文章/图片选择错误会报错，不会静默输出空结果。单图失败不阻止其他图执行，命令最终以非零码退出。

## 3. 输出与复核

```text
outputs/vision_pilot/
  manifest.json
  results.csv
  index.html
  last_run.json
  117/
    article.json
    compounds.json
    figures.json
    text_blocks.json
    sources/                      原始图片审计快照
    Proteomic/1.png
    WB/1.png
    image_registry.json           稳定编号与内容去重
    observations.json             全部面板、条件、蛋白、观察与裁剪信息
    compound_figure_links.json    全部多对多关联
    extraction_status.json
    review.html
    results/                      每张源图的结果或错误
    logs/
      llm.jsonl                   调用、错误、重试及缓存命中
      requests/                   完整文本请求、模型与输入图片引用
      responses/                  原始API响应，包括用量及推理内容（如服务返回）
      inputs/                     实际发送的图片
      crops/                      本地裁剪工作文件
      pages/                      必要时生成的PDF页图
      checkpoints/                图片请求缓存
```

CSV采用UTF-8 BOM，路径相对于测试输出目录，统一使用 `/`。
列为 `ArticleID, DocumentID, CompoundID, CompoundName, ProteomicsFolderName, ProteomicsActivityDescription,
WB_1, WB_id_1, WB_Activity_1, ..., WB_4, WB_id_4, WB_Activity_4, ImageExtractionStatus, ImageReviewNotes, ReviewNotes`。
每篇每化合物一行，多组学路径用英文分号分隔；组学描述按“图片路径：描述”逐行保存。
每个WB活性描述与其图片列、图中标签对应，共享图片的不同化合物保留各自描述。
WB_id保存图中的原始化合物标签，不强行替换为统一名称。多个化合物共享同一实验面板时引用同一路径。
CSV只展示原文顺序的前四张WB，所有WB及关联仍保留于JSON/复核页，超出数量写入ReviewNotes。
已有化合物即使没有关联图片也保留空列。没有化合物归属的面板保留在观察JSON和复核页。

首次导出按原文页码和面板顺序分配编号；后续单图重跑只追加新编号，不改变已分配路径。
重新提取产生不同裁剪时旧图作为历史文件保留，CSV只引用当前有效结果。
同类型的字节一致裁剪按内容去重；不会把视觉近似但实验不同的图片自动合并。

修改 `compounds.json` 后可离线重新匹配并导出，无需再次读图：

```powershell
python scripts/run_vision_from_parse.py export --output outputs/vision_pilot
```

日志不保存API密钥，也不重复记录Base64。请求中的本地图片快照可以复现输入。
错误日志保留错误类型、HTTP状态和请求ID；为防止SDK错误包含密钥或请求图片，不直接输出原始异常正文。
复核HTML中的内容经过转义，可直接本地打开；展示原图、裁剪图、结果、完整请求和响应。

## 测试与当前范围

```powershell
python -m unittest tests.test_vision -v
```

覆盖MinerU v1/v2、文章缓存匹配、路径校验、bbox校验、裁剪修正、多化合物共享图片、WB数量上限、
别名歧义、失败结果隔离、请求日志及缓存失效。`tests.test_vision_workbench`另覆盖模式配置、
CSV补充幂等性、跨篇名称隔离、文本＋图片续跑、人工覆盖层和HTTP接口。
视觉观察作为新增证据列保存，不自动覆盖已有业务字段。当前从正文缓存选择文章；SI图片需有独立解析产物才可扩展接入。
