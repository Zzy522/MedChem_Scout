"""Offline PageScope budget and output scenarios; never instantiates an LLM client."""
from pathlib import Path
import json,sys,re,statistics
import numpy as np
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R))
from medchem_scout.config.settings import Settings
from medchem_scout.core.prompt_loader import PromptLoader
from medchem_scout.agents.iupac_extractor_agent import IUPACExtractorAgent
from medchem_scout.clients.pymupdf_client import extract_pdf_text_blocks
from scripts.run_batch_from_folder import _extract_si_text_for_word
O=R/'outputs/dispatch_token_estimate_20260918'; TMP=O/'si_reconstruction';TMP.mkdir(exist_ok=True)
def read(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def events(p):
 out=[];seen=set()
 for l in Path(p).read_text(encoding='utf-8-sig').splitlines():
  d=json.loads(l)
  if d.get('event') not in ['chat_completion','response_create'] or d.get('request_id') in seen:continue
  seen.add(d.get('request_id'));out.append(d)
 return out
def parsed(s):
 if isinstance(s,dict):return s
 try:return json.loads(re.sub(r'^```(?:json)?\s*|\s*```$','',s.strip()))
 except Exception:return None
def feat(s):return np.array([1,len(re.findall('[A-Za-z]',s)),len(re.findall('[0-9]',s)),len(re.findall(r'\s',s)),len(re.findall(r'[^\w\s]',s)),len(re.findall('[^\x00-\x7f]',s))],float)
def stats(v):return dict(n=len(v),mean=statistics.mean(v),median=statistics.median(v),p25=float(np.quantile(v,.25)),p75=float(np.quantile(v,.75))) if v else {'n':0}
a=read(O/'analysis.json');summary=read(O/'summary.json');cal=np.array(summary['calibration']['deepseek-v4-flash']['coefficients'])
agent=IUPACExtractorAgent(None,PromptLoader(R/'medchem_scout/prompts/extraction_prompts.yaml'))
settings=Settings(_env_file=None)
global_events=[e for p in (R/'logs/llm').glob('*.jsonl') for e in events(p)]
si=[];empties=[];activityout=0;all_iupac=[]
for r in a['articles']:
 aid=r['article_uid'];logs=events(Path(r['run_dir'])/'steps/full_llm_logs.jsonl')
 ies=[e for e in logs if (e.get('context') or {}).get('stage')=='structure_iupac_section']
 ies=list({e['user_prompt']:e for e in ies if (e.get('usage') or {}).get('completion_tokens') is not None}.values())
 all_iupac.extend(ies)
 cp=read(R/f'outputs/activity_ablation_extended_models_20260910/glm-5.3-flash/full/checkpoints/{aid}.json')
 act=[e for e in events(cp['llm_log_path']) if (e.get('usage') or {}).get('prompt_tokens')][-1]
 activityout+=act['usage']['completion_tokens']
 for e in ies:
  obj=parsed(e.get('response_text',''))
  if obj is not None and (('records' in obj and obj['records']==[]) or ('rows' in obj and obj['rows']==[])):
   empties.append(dict(article_uid=aid,request_id=e['request_id'],output_tokens=e['usage']['completion_tokens'],visible_chars=len(e['response_text']),response_text=e['response_text'],log_path=str(Path(r['run_dir'])/'steps/full_llm_logs.jsonl')))
 exemplar=next((e for e in ies if 'Context hints (non-authoritative):\n' in e.get('user_prompt','')),None)
 if exemplar is None:exemplar=next(e for e in global_events if 'Context hints (non-authoritative):\n' in e.get('user_prompt',''))
 template=exemplar['user_prompt'].split('Context hints (non-authoritative):\n')[0].strip()
 for p in Path(r['parse_path']).parent.glob('*si_text_stream.json'):
  meta=read(p);key=meta['doc_key'];src=Path(meta.get('source_pdf') or meta['source_doc']);scopepath=p.parent/'runs'/(key+'_si_steps')/'si_page_scope.json';scope=read(scopepath)
  if src.suffix.lower()=='.pdf':blocks,_=extract_pdf_text_blocks(src,output_dir=None,settings=settings)
  else:blocks,_=_extract_si_text_for_word(src,TMP,aid+'_'+key)
  assert len(blocks)==meta['block_count'],(aid,len(blocks),meta['block_count'])
  assert sum(len(b.text) for b in blocks)==meta['total_chars'],aid
  selected=set(scope['iupac_scope']['expanded_pages'])
  matches=[e for e in global_events if 'page-scope classifier' in e.get('user_prompt','') and parsed(e.get('response_text',''))==scope.get('raw_response')]
  if len(matches)>1:
   idx=read(scopepath.with_name('si_page_index.json'));signature=idx['pages'][0]['text_excerpt'].splitlines()[0]
   matches=[e for e in matches if signature in e.get('user_prompt','')]
  row=dict(article_uid=aid,source=str(src),scope_source=str(scopepath),logical_pages=meta['total_pages'],word_logical_page=src.suffix.lower()=='.docx',selected_pages=len(selected),routing_log_matches=len(matches))
  if len(matches)==1:
   e=matches[0];row.update(routing_input=e['usage']['prompt_tokens'],routing_output=e['usage']['completion_tokens'],routing_seconds=e['latency_ms']/1000)
  for condition,bb in [('all',[b for b in blocks]),('routed',[b for b in blocks if b.page_index in selected])]:
   secs,_=agent._collect_sections_with_diagnostics(bb)
   prompts=[agent._build_prompt(template,'',s,8000) for s in secs]
   row[condition+'_calls']=len(prompts);row[condition+'_input_est']=sum(float(feat('\n'+p)@cal) for p in prompts)
   row[condition+'_truncated_sections']=sum(len(s['text'])>8000 for s in secs)
  si.append(row)
dry=a['dry_run']
def ds(cond):return [x for x in dry if x['route']=='iupac_main' and x['variant']=='uncapped_sensitivity' and x['condition']==cond]
main={c:dict(calls=sum(x['calls'] for x in ds(c)),input=sum(x['estimated_input_tokens'] for x in ds(c))) for c in ['all_pages','routed']}
anchored=read(O/'export_tables.json')['Article_token_estimates.csv']
for c in main:main[c]['input']=sum(r['iupac_uncapped_'+c+'_tokens_est'] for r in anchored)
route=[r for r in a['routing_calls'] if r['script']=='run_full_from_parse']
base=next(x for x in summary['token_estimates'] if x['comparison']=='uncapped_section_sensitivity_single_dispatch')
si_full=sum(s['all_input_est'] for s in si);si_routed=sum(s['routed_input_est'] for s in si)
si_route_in=sum(s.get('routing_input',0) for s in si);si_route_out=sum(s.get('routing_output',0) for s in si)
assert all(s['routing_log_matches']==1 for s in si),[(s['article_uid'],s['routing_log_matches']) for s in si]
full=base['all_pages_input_tokens']+si_full;enabled=base['routed_input_tokens']+si_routed+si_route_in
extra=main['all_pages']['calls']-main['routed']['calls']+sum(s['all_calls']-s['routed_calls'] for s in si)
outstats=stats([e['output_tokens'] for e in empties]);removed_output=sum(r['output_tokens'] for r in route)+si_route_out
scenarios=[dict(assumed_empty_fraction=q,additional_empty_calls=extra*q,empty_output_est=extra*q*outstats['mean'],removed_routing_output=removed_output,net_output_change_under_fixed_other_output=extra*q*outstats['mean']-removed_output) for q in [0,.5,.75,1]]
result=dict(articles=48,si_documents=len(si),main=main,si=si,input_enabled=enabled,input_disabled=full,input_saving_fraction=1-enabled/full,input_increase_fraction=full/enabled-1,additional_iupac_calls=extra,empty_response_stats=outstats,empty_responses=empties,observed_main_iupac_call_count=len(all_iupac),observed_activity_output_tokens=activityout,main_routing_output=sum(r['output_tokens'] for r in route),si_routing_output=si_route_out,output_scenarios=scenarios,main_routing_latency=stats([r['latency_seconds'] for r in route]),si_routing_latency=stats([s['routing_seconds'] for s in si]),main_and_available_si_routing_seconds_per_article=(sum(r['latency_seconds'] for r in route)+sum(s['routing_seconds'] for s in si))/48)
(O/'PageScope_main_SI_estimate.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf8')
ar=next(x for x in summary['token_estimates'] if x['comparison']=='activity_only')
table=[('活性：正文',ar['routed_input_tokens'],ar['all_pages_input_tokens']),('IUPAC：正文',main['routed']['input'],main['all_pages']['input']),('IUPAC：7份可追溯SI',si_routed,si_full),('正文及这7份SI的PageScope',sum(r['input_tokens'] for r in route)+si_route_in,0),('合计',enabled,full)]
assert abs(sum(x[1] for x in table[:-1])-enabled)<.01
assert abs(sum(x[2] for x in table[:-1])-full)<.01
text='''# PageScopeAgent 消融：离线预算估算

本次不调用LLM，不修改Gold或论文效果指标。保留LiteratureClassifierAgent及其分类结果、专家规则、表格强化、模型和分块规则；启用PageScope时按保存的页码范围提取；移除时正文全文送活性，正文及可追溯SI的全部可提取文本页送IUPAC。

范围为48篇测试正文和7份具有完整来源、文本元数据、PageScope结果及对应调用日志的SI。其他41篇的SI不在本估算覆盖范围，不能把下面合计声称为48篇全部SI或全系统成本。

两条件均取消历史max_sections=24限制，保留相同逐页构建、稠密页分块、相邻页前缀和每请求8000字符限制。这样避免“关闭派发后前24段用完，后文仍未发送”的问题。此结果是双方统一为无段数上限后的预算估算，不是原历史配置的纯开关实测。空白或无可提取文本页仍由文本解析规则排除；没有IUPAC但存在文本的页会构建请求。Word SI的page_index=1是逻辑页，不是物理单页。现有正文干运行的字符截断标记保存在Dry_run_input_estimates.csv；SI本次无超8000字符段。

## 输入token

| 计入步骤 | 启用PageScope | 移除PageScope |
|---|---:|---:|
'''
for name,on,off in table:text+=f'| {name} | {on:,.0f} | {off:,.0f} |\n'
text+=f'''
移除后输入增加{full-enabled:,.0f} token（{full/enabled-1:.2%}）；反向表述为启用后节省{1-enabled/full:.2%}。每篇平均{enabled/48:,.0f}与{full/48:,.0f} token。只计正文时，启用后节省{base['estimated_saving_fraction']:.2%}。

活性全文为实际日志用量；活性筛选后为估算。正文IUPAC输入采用每篇历史实测请求的比例校准。SI按同模型字符特征回归估算，7份重建block_count和total_chars均与历史元数据一致，未声称SI逐条提示词重建完全匹配。正文校准模型按文章留一WAPE：DeepSeek 1.63%、GLM 1.41%；这不是SI域外误差或节省率的置信区间。

IUPAC请求数：正文{main['routed']['calls']}→{main['all_pages']['calls']}；SI {sum(s['routed_calls'] for s in si)}→{sum(s['all_calls'] for s in si)}；合计{main['routed']['calls']+sum(s['routed_calls'] for s in si)}→{main['all_pages']['calls']+sum(s['all_calls'] for s in si)}，净增{extra}次。调用数不等于页数，因为稠密页会分块。

PageScope输入并非一次完整正文全文：实际请求使用页索引、信号、标题和每页最多800字符摘录。合计已计入一次正文派发及7次SI派发；历史每篇正文两次派发的重复执行不是本次理想单次共享派发配置。分类与后续修复、数据库回填等未变化步骤不计入比较，也不应计入节省量。

## 输出：可核验事实与敏感性情景

按文章及完全相同的IUPAC提示词保留最后一次成功请求，排除重复运行，得到{len(all_iupac)}次正文请求。其中{len(empties)}次明确返回records=[]或rows=[]，其API completion_tokens均值{outstats['mean']:,.2f}、中位数{outstats['median']:,.0f}、四分位数{outstats['p25']:,.0f}–{outstats['p75']:,.0f}。这是API报告的输出用量，不是可见JSON字符换算。日志中同样115字符的空JSON有时报告8000以上输出token，提示包含不可见生成开销或服务端统计差异；日志不足以把差异全部明确归因于推理token。

空页不是零输出，但“PageScope排除的页”也不等于已经证实的无IUPAC页。以下仅假设净增加的{extra}次调用中一定比例返回空结果，不能把这一比例当作观察结果。

| 假设新增请求为空的比例 | 按历史空响应均值估算的新增空响应输出 | 扣除派发输出后的已建模分量 |
|---|---:|---:|
'''
for s in scenarios[1:]:text+=f"| {s['assumed_empty_fraction']:.0%} | {s['empty_output_est']:,.0f} | {s['net_output_change_under_fixed_other_output']:+,.0f} |\n"
text+=f'''
移除派发节省其实际输出{removed_output:,.0f} token。50%和75%情景尚未计入其余新增非空请求的输出，表末列不是总输出变化。即使100%情景，也假设原有IUPAC与活性输出完全不变且新增请求与历史空响应具有相同分布；页前缀变化、漏提补回、错误提取或重试都会使该假设失效。

采用更低的历史空响应中位数，在100%为空情景下新增空输出仅{extra*outstats['median']:,.0f}，扣除派发后为{extra*outstats['median']-removed_output:+,.0f}。因此现阶段不能断言关闭派发必然增加总输出；可报告空响应成本的均值/中位数敏感性。活性全文历史实际输出为{activityout:,.0f} token，筛选后输出未知，不能把二者预计差额虚构为已知。

## 耗时和噪声

正文PageScope单次历史平均{result['main_routing_latency']['mean']:.2f}秒（48次），SI平均{result['si_routing_latency']['mean']:.2f}秒（7次）。按48篇分摊正文及已覆盖SI，调用延迟合计平均{result['main_and_available_si_routing_seconds_per_article']:.2f}秒/篇。这不是端到端加速量：移除派发也会增加后续提取输入、调用和输出，并发和缓存会改变总耗时。

活性输入从{ar['routed_input_tokens']/48:,.0f}增至{ar['all_pages_input_tokens']/48:,.0f} token/篇（增至{ar['all_pages_input_tokens']/ar['routed_input_tokens']:.2f}倍）。新增内容可能包含合成、表征、背景引述和非目标实验，增加上下文干扰；也可能补回派发漏选的活性。因此这里只能称“上下文暴露量增加”，不能直接称噪声率增加，更不能推测Precision/Recall/F1的变化方向。

特别注意：现有GLM Full评价本来使用正文全文。因此它的既有F1可注明来自全文提取条件，不能当作页码筛选条件的F1来宣称无损节省。真正验证准确性效应需新增筛选输入条件并对完整预测集合评价，复用已有适用的语义匹配记录；不需要重跑同样的全文条件。

## 建议论文表述

在48篇测试正文及7份可追溯补充材料上，采用相同的逐页分块规则并取消两条件的段落数上限，日志校准的离线预算分析估计，PageScope筛选可将所比较步骤的输入token从813万降低至467万，降幅约42.6%，并将IUPAC请求数从1575次降低至773次。该分析计入页码筛选本身的开销，但不代表端到端性能实测；输出用量采用空响应情景分析，提取准确性影响仍需配对实验验证。

推荐列出的消融指标：输入token/篇、IUPAC请求数/篇、实际空响应比例及其输出token、PageScope延迟、端到端耗时、结构和活性P/R/F1。本次前两项为预算估算，PageScope延迟与历史空响应开销为实测，剩余两条件间的效果和总耗时差值不填推测数值。

## SI逐文件可追溯清单

| 文献 | 文件类型 | 逻辑页数 | 选中页数 | IUPAC请求：筛选→全页 |
|---|---|---:|---:|---:|
'''
for s in si:text+=f"| {s['article_uid']} | {'DOCX逻辑页' if s['word_logical_page'] else 'PDF'} | {s['logical_pages']} | {s['selected_pages']} | {s['routed_calls']}→{s['all_calls']} |\n"
text+='\n逐文件来源、token估算、调用匹配和125条历史空响应可在同目录PageScope_main_SI_estimate.json复核；所有历史数据保持不变。\n'
(O/'PageScope消融预算与输出情景.md').write_text(text,encoding='utf8')
print(json.dumps({k:v for k,v in result.items() if k not in ['empty_responses','si']},ensure_ascii=False,indent=2));print('SI',json.dumps(si,ensure_ascii=False,indent=2))
