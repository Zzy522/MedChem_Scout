from pathlib import Path
import json,statistics
R=Path(__file__).resolve().parents[1];O=R/'outputs/activity_pagescope_glm_20260918'
def read(p):return json.loads(p.read_text(encoding='utf8'))
s=read(O/'run_summary.json');rows=s['paired_usage'];assert s['completed']==48 and not s['failures'];timeouts=[]
assert len({r['article_uid'] for r in rows})==48
for r in rows:
 p=read(O/'prompts'/(r['article_uid']+'.json'));c=read(O/'checkpoints'/(r['article_uid']+'.json'))
 assert p['selected_pages']==c['selected_pages']
 assert p['prompt_sha256']==c['signature']['request_prompt_sha256']
 inp=[json.loads(l) for l in Path(c['llm_log_path']).read_text(encoding='utf8').splitlines()]
 calls=[e for e in inp if e.get('event')=='chat_completion']
 timeouts.extend(dict(article_uid=r['article_uid'],timestamp=e.get('timestamp'),error=e.get('error')) for e in inp if e.get('event')=='llm_retry' and 'timed out' in e.get('error','').lower())
 assert calls and all(e['user_prompt']==p['input_prompt'] for e in calls)
tot={k:sum(r[k] for r in rows) for k in ['full_input_tokens','routed_input_tokens','full_output_tokens','routed_output_tokens','full_call_seconds','routed_call_seconds','extracted_entries','reported_input_all_attempts','reported_output_all_attempts']}
baseline_entries=sum(len(read(R/'outputs/activity_ablation_extended_models_20260910/glm-5.3-flash/full/checkpoints'/(r['article_uid']+'.json'))['activity_records']) for r in rows)
md=f'''# GLM-5.3-Flash 活性页码筛选配对提取

48篇均已完成，失败0。基线为2026-09-10保存的GLM-5.3-Flash Full正文全文提取；本轮为同模型、同provider、同温度0、同专家提示词，替换为既有PageScope扩展后活性页码内的正文与对应表格摘要。合计511个候选页，SI未进入活性提取。未重新运行分类或PageScope，未修改Gold或历史预测。

48篇原始解析文件SHA256均与历史checkpoint一致；历史全文及表格摘要均可在历史提示词中逐字匹配。新的实际请求与已准备的页码筛选提示词逐字一致。

| 指标 | 历史全文 | 本轮页码筛选 |
|---|---:|---:|
| 完成文章 | 48 | 48 |
| 输入token合计 | {tot['full_input_tokens']:,} | {tot['routed_input_tokens']:,} |
| 输出token合计 | {tot['full_output_tokens']:,} | {tot['routed_output_tokens']:,} |
| 平均成功调用耗时（秒/篇） | {tot['full_call_seconds']/48:.2f} | {tot['routed_call_seconds']/48:.2f} |
| 输出活性记录数（尚未评分） | {baseline_entries:,} | {tot['extracted_entries']:,} |

本轮相对历史全文输入变化为{(tot['routed_input_tokens']/tot['full_input_tokens']-1):+.2%}，输出变化为{(tot['routed_output_tokens']/tot['full_output_tokens']-1):+.2%}。以上为提取调用，不含PageScope自身开销。两个运行日期不同、服务端负载和并发可能不同，耗时只能作描述性对比，不能直接称为PageScope带来的因果加速。当前批次墙钟时间{s['wall_seconds']:.2f}秒，workers={s['workers']}。

累计已报告用量（包括同文件中有usage的其他尝试）：输入{tot['reported_input_all_attempts']:,}，输出{tot['reported_output_all_attempts']:,}。最初沙箱连接失败未产生成功completion或报告usage；不凭空填充其费用。每篇结果独立checkpoint，成功结果可以断点复用。

predictions.csv为新提取记录，paired_usage.csv为48篇逐篇配对的token、耗时和数量；prompts、llm_logs及checkpoints保留审计来源。模型生成记录尚未与最终Gold完成语义评分，不能把词条数变化视为Recall变化，不能沿用旧F1作为新结果。
'''
md+=f'\n本轮记录到{len(timeouts)}次请求超时后重试。成功请求延迟不包含此前失败等待；每篇checkpoint的elapsed_ms包含该篇调用及重试等待。未报告usage的超时请求是否计费无法由本地日志确定。\n'
save_data=dict(totals=tot,baseline_entries=baseline_entries,timeout_retries=timeouts,validation='PASS: 48 frozen prompts / checkpoints / actual requests')
(O/'validation_summary.json').write_text(json.dumps(save_data,ensure_ascii=False,indent=2),encoding='utf8')
(O/'运行结果与配对说明.md').write_text(md,encoding='utf8');print(json.dumps(tot,ensure_ascii=False));print('baseline entries',baseline_entries)
