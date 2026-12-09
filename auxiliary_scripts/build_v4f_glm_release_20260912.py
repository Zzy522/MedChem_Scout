"""Frozen-output recombination; no LLM calls, no Gold-assisted prediction joining."""
from pathlib import Path
import csv, json, hashlib, unicodedata, re
from collections import defaultdict, Counter
from functools import lru_cache
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from rdkit import Chem, RDLogger
RDLogger.DisableLog('rdApp.*')
ROOT = Path(__file__).resolve().parents[1]
B = ROOT/'outputs/benchmark_release_20260907'
A = ROOT/'outputs/activity_ablation_extended_models_20260910/evaluation_final/glm-5.3-flash__full'
OUT = ROOT/'outputs/MedChemAgent_v4f_GLM_full_20260912'
OUT.mkdir(exist_ok=True)
INPUTS = {}
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):
    p=Path(p); INPUTS[str(p)]=sha(p)
    with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def write(name, rows):
    if not rows: return
    p=OUT/name; p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def norm(x,a=''):
    x=unicodedata.normalize('NFKC',x or '').strip()
    x=re.sub(r'[\u2010-\u2015\u2212]','-',x)
    x=re.sub(r'\s+','',x)
    if a=='EJMC_AGONIST_03': x=re.sub(r'4月(\d+)日',lambda m:'4-'+str(int(m[1])),x)
    return '' if x.lower() in {'','none','null','nan','n/a','unknown','-'} else x
@lru_cache(None)
def canon(s):
    m=Chem.MolFromSmiles(s) if s else None
    return Chem.MolToSmiles(m,isomericSmiles=True) if m else None
def counts(tp,p,g):
    assert 0<=tp<=min(p,g),(tp,p,g)
    return dict(n_gold=g,n_pred_scored=p,tp=tp,fp=p-tp,fn=g-tp)
def metrics(c):
    t,p,g=c['tp'],c['n_pred_scored'],c['n_gold']
    return dict(precision=t/p if p else 0.,recall=t/g if g else 0.,f1=2*t/(p+g) if p+g else 0.)
info={r['article_uid']:r for r in read(B/'split_manifest.csv') if r['split']=='test'}
assert len(info)==48
nativepath=B/'audit/native_records.json';INPUTS[str(nativepath)]=sha(nativepath)
native=json.loads(nativepath.read_text(encoding='utf-8'))['final_csv']
pa=read(A/'prediction_audit.csv');ga=read(A/'gold_audit.csv');ca=read(A/'compound_audit.csv')
for r in read(A/'input_manifest.csv'):
    for s in ('prediction','gold'):
        assert sha(r[s+'_path'])==r[s+'_sha256'],r[s+'_path']
        INPUTS[r[s+'_path']]=r[s+'_sha256']
gold=read(ROOT/'outputs/GOLD_FINAL_60_v2/structure/SMILES_GOLD_FINAL.csv')
goldby={'SG:'+str(i+2):r for i,r in enumerate(gold)}
paired={(r['article_uid'],r['compound_key']):r for r in read(B/'joint/entity_audit.csv')
        if r['article_uid'] in info and r['equivalence']=='stereo_sensitive' and r['paired']=='True'}
assert len(paired)==1192
# Join raw prediction identifiers only. Reference keys and semantic scores are attached later.
links={};merged=[]
for a in info:
    manifest=next(r for r in read(A/'input_manifest.csv') if r['article_uid']==a)
    raw=read(manifest['prediction_path'])
    structures=native[a]
    for i,r in enumerate(raw,2):
        cid,name=norm(r['compound_id'],a),norm(r['compound_name'],a)
        ss=[s for s in structures if cid and norm(s['compound_id'],a)==cid]
        method='EXACT_PREDICTED_ID' if ss else 'UNLINKED'
        if not ss:
            labels={x for x in [cid,name] if x}
            ss=[s for s in structures if labels & {norm(s['compound_id'],a),norm(s['compound_name'],a)}]
            identities={norm(s['compound_id'],a) or norm(s['compound_name'],a) for s in ss}
            if len(identities)>1: ss=[];method='AMBIGUOUS_LABEL'
            elif ss: method='UNIQUE_PREDICTED_LABEL'
        uid=f'{a}:P:{i}';links[uid]=ss
        merged.append(dict(row_uid=uid,article_uid=a,compound_id=r['compound_id'],compound_name=r['compound_name'],
                           join_method=method,structure_rows=' | '.join(str(s['csv_row']) for s in ss),
                           smiles=' | '.join(sorted({s['smiles'] for s in ss if s['smiles']})),
                           target=r['target'],metric_name=r['metric_name'],extracted_value=r['extracted_value'],unit=r['unit']))
assert {p['row_uid'] for p in pa}==set(links)
write('actual_combined_records.csv',merged)
bykey=defaultdict(list)
for p in pa: bykey[p['article_uid'],p['compound_key']].append(p)
ci={(r['article_uid'],r['compound_key']):r for r in ca}
# Reference-only remapping: scorer canonical alias labels changed in four entities.
# Match frozen Gold row identifiers, never alter the prediction-to-prediction links.
oldga=read(B/'activity/gold_audit.csv')
newgoldkeys={g['row_uid']:(g['article_uid'],g['compound_key']) for g in ga}
newgoldrows={g['row_uid']:g for g in ga}
keymap=defaultdict(set)
for g in oldga:
    if g['row_uid'] in newgoldkeys:
        assert all(g[f]==newgoldrows[g['row_uid']][f] for f in ['compound_id','compound_name','target','metric','value','unit'])
        keymap[g['article_uid'],g['compound_key']].add(newgoldkeys[g['row_uid']])
remapped={};mapping=[]
for key,r in paired.items():
    targets=keymap[key]
    assert len(targets)==1,(key,targets)
    target=next(iter(targets));assert target not in remapped
    remapped[target]=r
    mapping.append(dict(article_uid=key[0],old_compound_key=key[1],new_compound_key=target[1],gold_uid=r['gold_uids']))
paired=remapped
write('reference_key_mapping.csv',mapping)
assert set(paired)<=set(ci)
joint=[];outside=[]
for key,c in ci.items():
    ps=[p for p in bykey[key] if p['status'] in {'TP','FP'}]
    ss=[s for p in ps for s in links[p['row_uid']]]
    nonempty=[s['smiles'] for s in ss if s['smiles']]
    submitted=bool(nonempty)
    if key not in paired:
        outside.append(dict(article_uid=key[0],compound_key=key[1],in_activity_gold=c['in_gold'],
                            scored_activity_rows=len(ps),has_linked_structure=submitted,
                            reason='NO_PAIRED_REFERENCE_SCOPE',activity_status=c['status']))
        continue
    g=goldby[paired[key]['gold_uids']]
    graphs={canon(s) for s in nonempty}
    state=('MISSING' if not graphs else 'INVALID' if None in graphs else 'CONFLICT' if len(graphs)>1
           else 'CORRECT' if graphs=={canon(g['smiles'])} else 'WRONG_GRAPH')
    complete=c['complete_correct']=='1'
    correct=submitted and state=='CORRECT' and complete
    joint.append(dict(article_uid=key[0],compound_key=key[1],gold_uid=paired[key]['gold_uids'],
                      submitted=int(submitted),structure_state=state,activity_state=c['status'],
                      activity_correct=int(complete),joint_correct=int(correct),
                      linked_structure_rows=' | '.join(sorted({str(s['csv_row']) for s in ss}))))
write('joint_entity_audit.csv',joint);write('outside_joint_reference_scope.csv',outside)
article=[]
for r in read(B/'structure/article_metrics.csv'):
    if r['article_uid'] in info and (r['stage'],r['alignment'],r['equivalence'],r['policy'])==('Final','primary_id','stereo_sensitive','P1'):
        article.append(dict(article_uid=r['article_uid'],task='structure',**{k:int(r[k]) for k in ['n_gold','n_pred_scored','tp','fp','fn']}))
assert len(article)==48
for a in info:
    ps=[p for p in pa if p['article_uid']==a];gs=[g for g in ga if g['article_uid']==a];cs=[c for c in ca if c['article_uid']==a]
    t=sum(p['status']=='TP' for p in ps);p=sum(p['status'] in {'TP','FP'} for p in ps)
    article.append(dict(article_uid=a,task='activity_entry',**counts(t,p,len(gs))))
    assert len(gs)-t==sum(g['status']=='FN' for g in gs)
    t=sum(c['complete_correct']=='1' for c in cs);p=len({p['compound_key'] for p in ps if p['status'] in {'TP','FP'}})
    article.append(dict(article_uid=a,task='activity_compound',**counts(t,p,sum(c['in_gold']=='1' for c in cs))))
    js=[j for j in joint if j['article_uid']==a]
    article.append(dict(article_uid=a,task='joint_record',**counts(sum(j['joint_correct'] for j in js),sum(j['submitted'] for j in js),len(js))))
for r in article: r.update(metrics(r))
write('article_metrics.csv',article)
tasks=['structure','activity_entry','activity_compound','joint_record'];summary=[]
scopes=[('overall','ALL',list(info))]
for field in ['journal','article_type','benchmark_group']:
    scopes += [(field,v,[a for a in info if info[a][field]==v]) for v in sorted({i[field] for i in info.values()})]
for level,name,aa in scopes:
    for task in tasks:
        rows=[r for r in article if r['task']==task and r['article_uid'] in aa]
        c={k:sum(r[k] for r in rows) for k in ['n_gold','n_pred_scored','tp','fp','fn']}
        row=dict(level=level,name=name,task=task,articles=len(rows),**c,**metrics(c))
        x=np.array([[r['tp'],r['n_pred_scored'],r['n_gold']] for r in rows])
        rng=np.random.default_rng(20260912);s=x[rng.integers(0,len(x),(2000,len(x)))].sum(axis=1)
        for k,num,den in [('precision',s[:,0],s[:,1]),('recall',s[:,0],s[:,2]),('f1',2*s[:,0],s[:,1]+s[:,2])]:
            vals=np.divide(num,den,out=np.full(len(num),np.nan),where=den!=0)
            lo,hi=np.nanpercentile(vals,[2.5,97.5]);row[k+'_ci95_low']=float(lo);row[k+'_ci95_high']=float(hi)
        summary.append(row)
write('summary_metrics.csv',summary)
statuses=[]
for level,name,aa in scopes:
    cs=[c for c in ca if c['article_uid'] in aa and c['in_gold']=='1']
    for status in ['COMPLETE_CORRECT','MISSING_ONLY','ERROR_ONLY','MISSING_AND_ERROR']:
        statuses.append(dict(level=level,name=name,status=status,count=sum(c['status']==status for c in cs),n_gold=len(cs)))
write('compound_status_counts.csv',statuses)
# Verify model provenance without exposing prompts or responses.
provenance=[]
for r in read(B/'audit/snapshot_inventory.csv'):
    a=f"{r['journal']}_{r['article_type'].upper()}_{int(r['sample_id']):02d}"
    if a not in info or r['checkpoint']!='A': continue
    p=Path(r['selected_file']).parent.parent/'full_llm_logs.jsonl';models=Counter()
    if p.exists():
        INPUTS[str(p)]=sha(p)
        with p.open(encoding='utf-8') as f:
            for line in f:
                try:
                    rec=json.loads(line)
                    if rec.get('model'): models[rec['model']]+=1
                except (ValueError,AttributeError): pass
    provenance.append(dict(article_uid=a,log_path=str(p),log_exists=p.exists(),model_events=json.dumps(models),
                           v4f_observed='deepseek-v4-flash' in models))
write('structure_model_provenance.csv',provenance)
main=[r for r in summary if r['level']=='overall'];bytask={r['task']:r for r in main}
assert (bytask['structure']['tp'],bytask['structure']['n_gold'])==(1915,2029)
assert (bytask['activity_entry']['tp'],bytask['activity_entry']['fp'],bytask['activity_entry']['fn'])==(2366,661,441)
assert bytask['activity_compound']['tp']==906
labels=['Structure','Activity entry','Activity compound','Joint record'];colors=['#247B91','#DB8D25','#7C66B0','#429365']
def save(fig,name):
    fig.tight_layout()
    for ext in ['png','pdf','svg']: fig.savefig(OUT/f'{name}.{ext}',dpi=250,bbox_inches='tight')
    plt.close(fig)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
fig,ax=plt.subplots(figsize=(9,4.2))
for j,metric in enumerate(['precision','recall','f1']):
    xx=np.arange(4)+(j-1)*.23; yy=[r[metric]*100 for r in main]
    low=[(r[metric]-r[metric+'_ci95_low'])*100 for r in main];high=[(r[metric+'_ci95_high']-r[metric])*100 for r in main]
    ax.errorbar(xx,yy,yerr=[np.maximum(0,low),np.maximum(0,high)],fmt='o',capsize=3,label=metric.title())
ax.set(xticks=range(4),xticklabels=labels,ylim=(0,105),ylabel='Score (%)',title='Fig. 2A | Frozen v4f structure + GLM Full activity')
ax.legend(loc='lower left',ncol=3);ax.grid(axis='y',alpha=.2);save(fig,'Fig2A_four_layer_metrics')
fig,ax=plt.subplots(figsize=(8,3.8));left=0
for r,col in zip([r for r in statuses if r['level']=='overall'],colors):
    ax.barh(['Gold compounds (n=1205)'],r['count'],left=left,label=r['status'].replace('_',' ').title(),color=col)
    ax.text(left+r['count']/2,0,str(r['count']),ha='center',va='center',color='white');left+=r['count']
ax.set(xlim=(0,1205),xlabel='Number of compounds',title='Fig. 2B | Complete activity recovery and failure categories')
ax.legend(loc='upper center',bbox_to_anchor=(.5,-.32),ncol=2);save(fig,'Fig2B_activity_completeness')
fig,axs=plt.subplots(2,2,figsize=(11,7),sharey=True)
groups=sorted({r['name'] for r in summary if r['level']=='benchmark_group'})
for ax,task,label,col in zip(axs.flat,tasks,labels,colors):
    rs=[next(r for r in summary if r['level']=='benchmark_group' and r['name']==g and r['task']==task) for g in groups]
    ax.bar(range(6),[r['f1']*100 for r in rs],color=col)
    ax.set(xticks=range(6),xticklabels=[g.replace('Agonist','\nAgo').replace('Degrader','\nDeg').replace('Inhibitor','\nInh') for g in groups],ylim=(0,105),title=label,ylabel='F1 (%)')
fig.suptitle('Fig. 2C | Performance by journal and mechanism');save(fig,'Fig2C_stratified_f1')
fig,ax=plt.subplots(figsize=(8,4))
mechanisms=sorted({r['name'] for r in statuses if r['level']=='article_type'})
for j,status in enumerate(['MISSING_ONLY','ERROR_ONLY','MISSING_AND_ERROR']):
    rs=[next(r for r in statuses if r['level']=='article_type' and r['name']==m and r['status']==status) for m in mechanisms]
    ax.bar(np.arange(3)+(j-1)*.25,[100*r['count']/r['n_gold'] for r in rs],width=.24,label=status.replace('_',' ').title())
ax.set(xticks=range(3),xticklabels=mechanisms,ylabel='Gold compounds (%)',ylim=(0,100),title='Fig. 5C | Activity failure categories by mechanism');ax.legend();save(fig,'Fig5C_activity_failures')
fig,ax=plt.subplots(figsize=(8,4));rng=np.random.default_rng(7)
for i,task in enumerate(tasks):
    yy=[r['f1']*100 for r in article if r['task']==task and r['n_gold']+r['n_pred_scored']>0]
    ax.scatter(i+rng.uniform(-.14,.14,len(yy)),yy,color=colors[i],alpha=.6,s=20)
    ax.plot([i-.22,i+.22],[np.median(yy)]*2,color='black',lw=2)
ax.set(xticks=range(4),xticklabels=labels,ylabel='Per-article F1 (%)',ylim=(-3,105),title='Fig. 5D | Article-level performance; black line = median');save(fig,'Fig5D_article_f1')
table='| 评价层 | Gold | 评分预测 | TP | FP | FN | P (%) | R (%) | F1 (%) | F1 95% CI |\n|---|---:|---:|---:|---:|---:|---:|---:|---:|---|\n'
cn=['结构','活性词条','化合物完整活性','结构—活性联合（固定参考范围）']
for r,label in zip(main,cn):
    table+=f"| {label} | {r['n_gold']} | {r['n_pred_scored']} | {r['tp']} | {r['fp']} | {r['fn']} | {r['precision']*100:.2f} | {r['recall']*100:.2f} | {r['f1']*100:.2f} | {r['f1_ci95_low']*100:.2f}–{r['f1_ci95_high']*100:.2f} |\n"
(OUT/'主结果表.md').write_text(table,encoding='utf-8')
validation=dict(articles=48,structure_gold=2029,activity_gold=2807,activity_compounds=1205,joint_gold=1192,
                all_raw_prediction_rows_joined=len(merged),join_methods=dict(Counter(r['join_method'] for r in merged)),
                joint_structure_states=dict(Counter(r['structure_state'] for r in joint)),
                outside_joint_entities=len(outside),outside_joint_with_linked_structure=sum(r['has_linked_structure'] for r in outside),
                provenance_articles=len(provenance),v4f_observed_articles=sum(r['v4f_observed'] for r in provenance),
                bootstrap_replicates=2000,bootstrap_seed=20260912,reference_used_to_choose_prediction_structure=False)
(OUT/'validation.json').write_text(json.dumps(validation,ensure_ascii=False,indent=2),encoding='utf-8')
INPUTS[str(Path(__file__))]=sha(__file__)
write('input_hashes.csv',[dict(path=p,sha256=h) for p,h in INPUTS.items()])
(OUT/'README.md').write_text('''# v4f结构 + GLM-5.3-Flash Full活性：冻结输出组合评价

本版本复用既有结构导出和 GLM Full 活性预测，未调用模型、未改变 Gold，也未重新进行语义裁决。结构日志只能核验既有运行的模型来源，最终结构还包含作者附件、数据库和既有修复步骤，不能解释为纯 LLM 结构生成成绩。活动模型是参考测试结果后选择，应报告为探索性最终配置。

预测连接先使用同篇、规范化后的精确预测编号；无命中时只接受唯一的预测标签对应。不使用 Gold 别名或 Gold 结构为预测选择候选。所有原始活性行先产生 actual_combined_records.csv；然后才附加冻结评价身份和语义标签。多个非空不等价结构记冲突，非法结构记错误，不进行 Gold 择优。未匹配行仍保存。

联合主指标沿用历史固定的1192个可配对参考实体，要求有实际连接结构且该实体全部评分活性完整正确。它是固定参考范围内的实体级指标，不能称为开放集合全预测精确率。范围外实体单列 outside_joint_reference_scope.csv，未计入联合精确率；活动词条和化合物指标仍计入既有评分中的额外预测错误。未评分辅助关系继承冻结规则，不因存在结构就变为正确联合记录。

结构单层点估计未改变；所有四层区间统一按论文重采样2000次（seed=20260912），故结构区间可能与历史随机种子略异。没有参考或预测的文章不进入逐篇 F1 散点图；联合和结构的微平均仍使用固定测试论文集。图2B及图5C完整展示同时缺失且错误类别。

文件：summary_metrics.csv 为全部层级汇总；article_metrics.csv 为逐篇源数据；joint_entity_audit.csv 为联合计数审计；compound_status_counts.csv 为错误画像；每张更新图提供 PNG/PDF/SVG。原历史图表不覆盖。结构CP、BioMiner共同范围比较、六模型消融和化学检查图不受此次活性配置变更影响。

复现：使用含RDKit、NumPy和Matplotlib的Python运行 auxiliary_scripts/build_v4f_glm_release_20260912.py。input_hashes.csv 保存本次输入指纹。结果是现有语义判定规则下的重算，并不构成对语义评分器的独立人工验证；需另行盲审语义裁决子集。不报告速度提升，因本次没有重跑完整组合计时。
'''+ '\n'+table+'\n审计摘要：\n```json\n'+json.dumps(validation,ensure_ascii=False,indent=2)+'\n```\n',encoding='utf-8')
print(table);print(json.dumps(validation,ensure_ascii=False,indent=2))
