from pathlib import Path
import json
R=Path(__file__).resolve().parents[1];O=R/'outputs/dispatch_token_estimate_20260918'
x=json.loads((O/'analysis.json').read_text(encoding='utf-8'));rows=[]
for a in x['articles']:
 aid=a['article_uid'];dd=[r for r in x['dry_run'] if r['article_uid']==aid]
 def find(route,condition,variant=None):return next(r for r in dd if r['route']==route and r['condition']==condition and (variant is None or r.get('variant')==variant))
 af=find('activity','all_pages');ar=find('activity','routed');sf=find('iupac_main','all_pages','historical_cap24');sr=find('iupac_main','routed','historical_cap24')
 assert sr['calls']==sr['historical_used_sections']==sr['exact_prompt_matches_in_historical_log']
 at=af['measured_input_tokens'];st=sr['measured_input_tokens'];ac=at/af['estimated_input_tokens'];sc=st/sr['estimated_input_tokens'] if sr['estimated_input_tokens'] else 1
 rc=[r for r in x['routing_calls'] if r['article_uid']==aid];one=next(r for r in rc if r['script']=='run_full_from_parse');initial=next(r for r in rc if r['script']=='main')
 row={**a,'activity_all_pages_tokens':at,'activity_routed_tokens_est':ar['estimated_input_tokens']*ac,'iupac_routed_tokens':st,'iupac_all_pages_tokens_est':sf['estimated_input_tokens']*sc,'iupac_all_pages_calls':sf['calls'],'iupac_routed_calls':sr['calls'],'iupac_all_pages_section_cap_hit':sf['section_count_capped'],'iupac_routed_section_cap_hit':sr['section_count_capped'],'dispatch_single_tokens':one['input_tokens'],'dispatch_initial_tokens':initial['input_tokens'],'dispatch_single_seconds':one['latency_seconds'],'dispatch_initial_seconds':initial['latency_seconds']}
 for cond in ['all_pages','routed']:row['iupac_uncapped_'+cond+'_tokens_est']=find('iupac_main',cond,'uncapped_sensitivity')['estimated_input_tokens']*sc
 row['both_all_pages_tokens_est']=row['activity_all_pages_tokens']+row['iupac_all_pages_tokens_est']
 row['both_routed_single_dispatch_tokens_est']=row['activity_routed_tokens_est']+row['iupac_routed_tokens']+row['dispatch_single_tokens']
 row['both_routed_double_dispatch_tokens_est']=row['both_routed_single_dispatch_tokens_est']+row['dispatch_initial_tokens']
 rows.append(row)
def total(k):return sum(r[k] for r in rows)
summary=[]
def add(name,full,routed,note):summary.append(dict(comparison=name,articles=48,all_pages_input_tokens=full,routed_input_tokens=routed,tokens_saved=full-routed,estimated_saving_fraction=1-routed/full,mean_all_pages_input_tokens=full/48,mean_routed_input_tokens=routed/48,note=note))
add('activity_only',total('activity_all_pages_tokens'),total('activity_routed_tokens_est'),'全文输入实测；派发输入估算。不计派发开销。')
add('iupac_main_cap24',total('iupac_all_pages_tokens_est'),total('iupac_routed_tokens'),'派发输入实测；全页候选输入估算。保留历史24段/8000字符上限。不计派发开销。')
add('both_routes_single_dispatch',total('both_all_pages_tokens_est'),total('both_routed_single_dispatch_tokens_est'),'两正文提取通路＋一次共享派发；不含SI、分类、结构修复、回填和输出token。')
add('both_routes_historical_double_dispatch',total('both_all_pages_tokens_est'),total('both_routed_double_dispatch_tokens_est'),'两正文提取通路＋历史两次派发；不含SI和其他步骤。')
add('uncapped_section_sensitivity_single_dispatch',total('activity_all_pages_tokens')+total('iupac_uncapped_all_pages_tokens_est'),total('activity_routed_tokens_est')+total('iupac_uncapped_routed_tokens_est')+total('dispatch_single_tokens'),'敏感性分析：两条件均取消IUPAC段落数上限；仍保留每段8000字符。非纯历史配置消融。')
tables={'Token_estimate_summary.csv':summary,'Article_token_estimates.csv':rows,'Dispatch_call_latency.csv':x['routing_calls'],'Calibration_cross_validation.csv':x['cross_validation'],'Dry_run_input_estimates.csv':x['dry_run']}
(O/'export_tables.json').write_text(json.dumps(tables,ensure_ascii=False),encoding='utf-8')
lat=x['summary']['latency'];main=next(r for r in summary if r['comparison']=='both_routes_single_dispatch');double=next(r for r in summary if r['comparison']=='both_routes_historical_double_dispatch')
doc='''# 派发Agent输入token估算与实际耗时

本分析不调用模型，不改变既有Gold、预测或论文效果指标。范围为同一48篇测试文献的正文提取通路。结果分为历史实测和基于日志校准的反事实输入估算，不能称为已完成的效果或速度消融。

## 关键基线核查

当前GLM-5.3-Flash Full活性实验本身使用完整解析文档，48篇均为full_document_once。已重新组装文档和表格摘要，并在48篇历史请求中逐字匹配。因此其原有活性F1属于该全文输入实验，不能将下面“派发后”的估算成本与该F1拼接，声称派发在不损失准确性的前提下节省token。

结构IUPAC正文通路使用DeepSeek-v4-flash。基于保存的PDF来源、历史提示词、页码范围及段落构建规则，重建的48篇派发后请求全部匹配日志中的原始请求，段落数量也与历史used_sections一致。历史配置最多24段、每段8000字符；关闭派发后，仍保持这两个参数。因此这里“全页”指全部正文页进入候选选择器，并非全部字符无截断地发送给LLM。

## 48篇输入token估算

| 范围 | 全页条件输入token | 派发条件输入token | 预计节省 |
|---|---:|---:|---:|
'''
names=['活性通路，不含派发','IUPAC正文通路，不含派发','两通路＋一次派发','两通路＋历史两次派发','取消IUPAC段落数上限的敏感性分析＋一次派发']
for name,r in zip(names,summary):doc+=f"| {name} | {r['all_pages_input_tokens']:,.0f} | {r['routed_input_tokens']:,.0f} | {r['estimated_saving_fraction']:.2%} |\n"
doc+=f'''
活性全文输入为实测合计{total('activity_all_pages_tokens'):,.0f} token；IUPAC派发后输入为匹配日志的实测合计{total('iupac_routed_tokens'):,.0f} token，其余对应条件为估算值。主比较两通路加一次派发，平均每篇约{main['mean_all_pages_input_tokens']:,.0f}→{main['mean_routed_input_tokens']:,.0f}输入token。正文页码派发为两条通路共享，只计一次；一次派发使用run_full_from_parse中的实际输入用量。若按历史两次真实调用计入，节省率为{double['estimated_saving_fraction']:.2%}。

这些总量不含SI提取、文献分类、结构名称修复/回填等其他步骤，也不含输出或推理token、失败请求未报告用量。因此它们是指定步骤的输入token预算，不是整个MedChemAgent的总token、账单成本或耗时节省。历史活动与结构来自不同运行，组合结果是预算估算，不是一次完整运行的实测总量。

保留24段上限时，全页条件有{sum(r['iupac_all_pages_section_cap_hit'] for r in rows)}篇达到段落数上限，派发条件有{sum(r['iupac_routed_section_cap_hit'] for r in rows)}篇达到上限。没有假设超出上限的文本已发送。取消段落数上限的结果另列为敏感性分析；每段8000字符的限制仍在，不能称为完全无截断全文。

## 字符到token的校准与验证

分别按模型，用真实请求的字母、数字、空白、标点、非ASCII字符计数及请求固定开销拟合非负线性关系；类别可重叠，模型同时拟合，不把各列解释为独立token数。没有使用一个通用“每字多少token”比例。

验证按文章留一：测试某篇请求时，拟合不使用该篇任何请求。误差为输入token总量加权绝对百分比误差（WAPE）。

| 模型 | 校准调用数 | 文献数 | 按文章留一WAPE | 单次请求绝对相对误差P90 |
|---|---:|---:|---:|---:|
'''
for model,r in x['summary']['calibration'].items():doc+=f"| {model} | {r['calls']} | {r['articles']} | {r['leave_one_article_out_wape']:.2%} | {r['absolute_relative_error_p90']:.2%} |\n"
doc+='''
最后按每篇已有实测条件做比例校准：活性派发估算＝该篇全文实测token×模型估计派发/全文比；IUPAC全页估算＝该篇派发实测token×模型估计全页/派发比。两条件的提示词、表格强化、分块和重复固定开销均计入。上述验证误差不是反事实节省率的95%置信区间，也不能涵盖实际提取时新增重试或输出变化。

## 派发Agent实际耗时

以成功模型请求事件的latency_ms计时，排除ask_json_parse等解析日志，按request_id去重。48篇各有两次不同request_id的正文派发，提示词输入结构包含两通路页码范围；两次分别来自main和run_full_from_parse。它们不是SI派发，也不是一条请求重复记录。当前清单内未发现额外的SI派发请求，不推断其他运行没有SI调用。

| 统计范围 | 调用/文献数 | 平均秒数 | 中位秒数 | 四分位范围 |
|---|---:|---:|---:|---:|
'''
for key,label in [('main','初始main调用'),('run_full_from_parse','重解析流程调用'),('all_routing_calls','全部单次派发调用'),('all_calls_summed_per_article','每篇两次调用合计'),('initial_trace_page_scope','初始page_scope节点完整耗时')]:
 r=lat[key];doc+=f"| {label} | {r['n']} | {r['mean']:.2f} | {r['median']:.2f} | {r['p25']:.2f}–{r['p75']:.2f} |\n"
doc+='''
推荐表述：“历史测试日志中，96次正文页码派发调用的平均延迟为81.56 s；重解析流程的一次调用平均为82.26 s。历史执行路径每篇重复进行了两次派发，累计平均为163.11 s/篇。”每篇合计是两次请求延迟之和，不是整个系统的端到端运行时间。初始节点trace包含少量本地处理开销，与LLM请求延迟单列。

这提示值得检查能否复用已有page_scope结果，避免同一文献重复派发；本轮只测量，没有修改执行流程。不能据此直接声称未来运行必定加速81秒，需确认缓存条件、输入一致性及端到端关键路径。

## 输出文件与复核

- Token_estimate_summary.csv：五种比较的总量、均值与节省比例。
- Article_token_estimates.csv：48篇逐篇实测/估算与来源路径。
- Dispatch_call_latency.csv：96次实际调用，含request_id、流程标识、token及耗时。
- Calibration_cross_validation.csv：每次请求的留一文章估算与实际token。
- Dry_run_input_estimates.csv：各条件候选请求数、截断/上限状态及token估算。

所有估算均为输入token，不提供推测的F1、输出token或提速倍数。本结果可作为SI中的成本估算分析；真正的派发效果消融仍需运行新输入条件。
'''
(O/'输入token估算与派发耗时说明.md').write_text(doc,encoding='utf-8')
(O/'summary.json').write_text(json.dumps(dict(token_estimates=summary,latency=lat,calibration=x['summary']['calibration']),ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False,indent=2))
