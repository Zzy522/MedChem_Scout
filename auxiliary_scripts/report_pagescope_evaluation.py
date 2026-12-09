from pathlib import Path
import json,collections,statistics
import numpy as np
R=Path(__file__).resolve().parents[1];P=R/'outputs/activity_pagescope_glm_20260918';O=P/'evaluation'
def read(p):return json.loads(p.read_text(encoding='utf8'))
x=read(O/'scored.json');old=read(R/'outputs/MedChemAgent_FINAL_20260917/activity_analysis.json');base=old['models']['glm-5.3-flash__full'];s=read(P/'run_summary.json');rr=s['paired_usage']
ps=x['predictions'];assert len(ps)==3291 and len({p['row_uid'] for p in ps})==3291
tp=[p for p in ps if p['status']=='TP'];assert len(tp)==2340 and len({p['gold_uid'] for p in tp})==2340
assert collections.Counter(p['status'] for p in ps)=={'TP':2340,'FP':547,'UNSCORED':404}
assert len(x['compounds'])==1205
cost=[]
for label,pi,po in [('full_document',2167406,711439),('routed_extraction_only',879812,744002),('routed_plus_one_main_pagescope',1267945,1166037),('routed_plus_historical_two_main_pagescope',1648411,1584447)]:
 cost.append(dict(condition=label,input_tokens=pi,output_tokens=po,total_tokens=pi+po,total_token_change_vs_full=(pi+po)/2878845-1,input_change_vs_full=pi/2167406-1,output_change_vs_full=po/711439-1))
paired=[];boot=[];rng=np.random.default_rng(20260918)
for task in ['activity_entry','activity_compound']:
 aa={r['article_uid']:r for r in x['article_metrics'] if r['task']==task};bb={r['article_uid']:r for r in base['article_metrics'] if r['task']==task};assert set(aa)==set(bb) and len(aa)==48
 ids=sorted(aa);a=np.array([[aa[i][k] for k in ['tp','fp','n_gold']] for i in ids]);b=np.array([[bb[i][k] for k in ['tp','fp','n_gold']] for i in ids]);ix=rng.integers(0,48,(5000,48));ar=a[ix].sum(axis=1);br=b[ix].sum(axis=1)
 for name,num,den in [('precision',0,0),('recall',0,1),('f1',0,2)]:
  def val(v):return v[:,0]/(v[:,0]+v[:,1]) if name=='precision' else v[:,0]/v[:,2] if name=='recall' else 2*v[:,0]/v.sum(axis=1)
  delta=(val(ar)-val(br))*100;low,high=np.quantile(delta,[.025,.975]);cur=next(r for r in x['metrics'] if r['task']==task and r['arm']=='pagescope');prev=next(r for r in x['metrics'] if r['task']==task and r['arm']=='full_document')
  boot.append(dict(task=task,metric=name,delta_percentage_points=100*(cur[name]-prev[name]),paired_article_bootstrap_95_low=float(low),paired_article_bootstrap_95_high=float(high),resamples=5000))
 for i in ids:paired.append(dict(article_uid=i,task=task,full_tp=bb[i]['tp'],full_fp=bb[i]['fp'],full_fn=bb[i]['fn'],routed_tp=aa[i]['tp'],routed_fp=aa[i]['fp'],routed_fn=aa[i]['fn'],full_f1=bb[i]['f1'],routed_f1=aa[i]['f1'],f1_delta_pp=100*(aa[i]['f1']-bb[i]['f1'])))
oldtp={p['gold_uid'] for p in base['predictions'] if p['v6_status']=='TP'};newtp={p['gold_uid'] for p in tp}
transition=dict(both_recovered=len(oldtp&newtp),full_only=len(oldtp-newtp),routed_only=len(newtp-oldtp),neither=2685-len(oldtp|newtp))
tables=read(O/'export_tables.json');tables['Cost_comparison.csv']=cost;tables['Paired_article_comparison.csv']=paired;tables['Paired_bootstrap.csv']=boot
(O/'export_tables.json').write_text(json.dumps(tables,ensure_ascii=False,indent=2),encoding='utf8')
md='''# PageScope活性提取消融：开销与严格Gold评价

48篇新提取均完成。评价使用冻结的2685条活性Gold及1205个活性实体；原GLM Full评价未改动。TP要求单条预测与单条Gold完整对应，一对一匹配；FP包括值/条件错误以及Gold内化合物额外未匹配端点；Gold外化合物和既有辅助范围不评分。复合记录不通过拼接多个预测变成TP。

## 1. 耗时解释

之前报告的148.33秒是新活性提取成功API请求的平均延迟，不含PageScope，也不含两次超时等待。历史全文为104.92秒。中位数分别134.29和97.80秒；即使排除发生超时的JMC_INHIBITOR_12，两组均值仍为146.77和102.35秒，因此差异不只是这篇造成。新输入减少但输出增加4.58%；此外运行日期、并发与服务端负载不同。没有足够证据把变慢归因于PageScope筛选本身。

若将本轮超时等待纳入各篇elapsed_ms，平均为185.92秒/篇。正文PageScope单次历史平均82.26秒，若简单相加得到268.18秒/篇，但这是历史调用开销与本轮等待的组合预算，不是重跑完整流水线的端到端实测。各篇累计时间也不能直接等同于并发批次墙钟时间。

## 2. 输入/输出token

| 条件 | 输入 | 输出 | 合计 | 合计相对全文变化 |
|---|---:|---:|---:|---:|
'''
names=['历史全文活性提取','筛选后活性提取，不含派发','筛选提取＋一次正文PageScope','筛选提取＋历史两次正文PageScope']
for name,c in zip(names,cost):md+=f"| {name} | {c['input_tokens']:,} | {c['output_tokens']:,} | {c['total_tokens']:,} | {c['total_token_change_vs_full']:+.2%} |\n"
md+='''
本次活性提取不包含SI，故不加入7份SI的派发成本。PageScope同时服务结构与活性，上表为把整个正文派发开销全部归到活性路线的保守预算；联合流水线不得在两个Agent各计一次共享派发。PageScope开销取历史日志，没有本轮重新调用。输入输出单价可能不同，合计token变化不是费用变化；未报告usage的超时请求计费情况未知。

## 3. 最终P/R/F1

| 层级 | 条件 | TP | FP | FN | Precision | Recall | F1 |
|---|---|---:|---:|---:|---:|---:|---:|
'''
for task,label in [('activity_entry','活性词条'),('activity_compound','化合物完整活性')]:
 for arm,name in [('full_document','全文'),('pagescope','页码筛选')]:
  r=next(r for r in x['metrics'] if r['task']==task and r['arm']==arm);md+=f"| {label} | {name} | {r['tp']} | {r['fp']} | {r['fn']} | {r['precision']:.2%} | {r['recall']:.2%} | {r['f1']:.2%} |\n"
md+='\n新预测3291条：2340 TP＋547 FP＋404不评分。原全文3310条：2277 TP＋527 FP＋506不评分。两组Gold分母相同，预测评分分母分别2887与2804；不能仅用原始输出条数解释Recall。完整活性层级要求该化合物所有Gold恢复且无FP，故词条Recall上升时完整活性F1仍可能下降。\n\n'
md+=f"Gold词条恢复交叉统计：两组均恢复{transition['both_recovered']}条；仅全文恢复{transition['full_only']}条；仅筛选恢复{transition['routed_only']}条；两组均未恢复{transition['neither']}条。该交叉比较不是原文漏页审计，不能把所有变化都归因于页码筛选。\n\n"
md+='## 4. 配对不确定性\n\n以文献为配对重采样单位，5000次bootstrap，报告微平均指标变化的百分点区间；不代表评价模型判定的不确定性，也不构成多次运行稳定性证据。\n\n| 层级 | 指标 | 变化（百分点） | 95%配对bootstrap区间 |\n|---|---|---:|---|\n'
for r in boot:md+=f"| {r['task']} | {r['metric']} | {r['delta_percentage_points']:+.2f} | [{r['paired_article_bootstrap_95_low']:+.2f}, {r['paired_article_bootstrap_95_high']:+.2f}] |\n"
md+='''
## 5. 判定复用与限制

1130条新预测复用冻结等价关系，5条通过确定性相同Gold字段/数值匹配；65条复用冻结非匹配；255条为Gold内额外端点；350条在Gold化合物范围外，47条辅助TARGET_ONLY，7条复用既有不评分判定。1432条新或变化记录分为915组、92批，由deepseek-v4-flash按严格完整记录标准语义核对。另对2条跨模型缓存判定冲突且无GLM基线判定的预测补核对；有相同GLM基线TP的冲突记录保持基线判定。随后对全部3291条统一做一对一匹配，不只计算变化子集。复用候选关系不保证最终均为TP，同一Gold不能重复计分。

语义评价是模型辅助的冻结参考比较，不是重新回原文的人工真值审核。没有修改Gold，也没有重算其他模型结果。存在跨模型历史判定不一致的少量案例，已在conflict_decisions.json留档。本轮结果只能支持“降低输入、词条级指标与实体完整性存在取舍”，不能宣称所有指标提升或已经证明不漏页。

## 6. 文件

- PRF_comparison.csv：两组两层级最终指标。
- Article_PRF.csv：新结果逐篇指标。
- Paired_article_comparison.csv：逐篇新旧配对。
- Prediction_decisions.csv：3291条判定账本。
- Cost_comparison.csv：四种开销口径。
- Paired_bootstrap.csv：指标差值与配对区间。

所有结果来自同目录scored.json与semantic_checkpoints、conflict_checkpoints。原始新预测及调用日志位于父目录。
'''
(O/'PageScope消融_最终评价与开销说明.md').write_text(md,encoding='utf8')
(O/'validation.json').write_text(json.dumps(dict(status='PASS',predictions=3291,gold=2685,compounds=1205,unique_tp_gold=2340,gold_transition=transition,bootstrap=boot),ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(dict(gold_transition=transition,bootstrap=boot),ensure_ascii=False,indent=2))
