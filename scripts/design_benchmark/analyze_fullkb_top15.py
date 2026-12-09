"""Validate direct fixed-Top15 reviews and summarize; never select or rerank."""
import json,csv,hashlib,statistics,itertools,html,zipfile
from collections import Counter
from pathlib import Path
from rdkit import Chem,DataStructs
from rdkit.Chem.Scaffolds import MurckoScaffold
import evaluate_current as helper
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'outputs/fullkb_top15_20261016';OLD=ROOT/'outputs/independent_selection_20261016';SRC=ROOT/'outputs/design_F0_20261016/integrated'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def write(p,x):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def csvwrite(p,rows,fields=None):
 p.parent.mkdir(parents=True,exist_ok=True)
 if fields is None:fields=list(dict.fromkeys(k for r in rows for k in r)) if rows else ['candidate_id','smiles']
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
  for r in rows:
   x={k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else v for k,v in r.items()}
   x={k:("'"+v if isinstance(v,str) and v[:1] in '=+@-\t\r' else v) for k,v in x.items()};w.writerow(x)
def jaccard(a,b):return len(a&b)/len(a|b) if a|b else None
def mean(vals):
 v=[x for x in vals if x is not None];return statistics.mean(v) if v else None
def summary(ids,lookup):
 rr=[lookup[x] for x in ids];mm=[Chem.MolFromSmiles(r['smiles']) for r in rr];ff=[helper.h.FP.GetFingerprint(m) for m in mm]
 sims=[v for i in range(1,len(ff)) for v in DataStructs.BulkTanimotoSimilarity(ff[i],ff[:i])]
 return {'n':len(rr),'murcko_scaffolds':len({MurckoScaffold.MurckoScaffoldSmiles(mol=m,includeChirality=True) for m in mm}),'internal_diversity':1-mean(sims) if sims else None,**{k+'_mean':mean([r['properties'][k] for r in rr]) for k in ['mw','clogp','tpsa','rotatable_bonds']},'SA_mean':mean([r['SA'] for r in rr])}
def main():
 assert not (OUT/'analysis_complete.json').exists(),'Do not overwrite completed results.'
 for name in ['source_hashes.json','packet_hashes.json']:
  assert all(sha(Path(p))==h for p,h in read(OUT/name).items()),name+' changed'
 mapping=read(OUT/'private/source_mapping.json');pools={g['pool_id']:g for g in mapping['pools']};lookup={};ev={};libraries={}
 for t in ['nlrp3','gspt1']:
  for line in (OUT/f'common/{t}_candidates.jsonl').read_text(encoding='utf-8').splitlines():
   r=json.loads(line);lookup[r['candidate_id']]=r
  lib=read(OUT/f'common/{t}_complete_kb.json');libraries[t]=lib;ee={}
  for section in ['quantitative_data','design_knowledge','article_context','evidence']:
   for r in lib[section]:
    id=r.get('statement_id') or r.get('observation_id') or r.get('evidence_id');assert id
    ee.setdefault(id,[]).append({'collection':section,**r})
  def add_nested(x,location='library'):
   if isinstance(x,dict):
    eid=x.get('statement_id') or x.get('observation_id') or x.get('evidence_id')
    if isinstance(eid,str) and eid not in ee:ee[eid]=[{'collection':location,**x}]
    for k,v in x.items():add_nested(v,location+'/'+k)
   elif isinstance(x,list):
    for x2 in x:add_nested(x2,location)
  add_nested(lib)
  ev[t]=ee
 assert len(lookup)==382
 # Map historical results by exact target + structure, not by arbitrary display IDs.
 oldmap=read(OLD/'private/source_mapping.json');oldfreq=read(OLD/'selection_frequency.json')
 bystructure={(r['target'],r['smiles']):cid for cid,r in mapping['candidates'].items()}
 oldfrequency={}
 for r in oldfreq:
  oldfrequency[(r['target'],r['method'],r['branch'],bystructure[(r['target'],r['smiles'])])]=r['selected_count']
 hist={};oldsets={}
 for pid,p in pools.items():
  rr=read(SRC/p['target']/p['method']/'full_results.json')[p['branch']]
  hist[pid]={bystructure[(p['target'],r['smiles'])] for r in rr};assert hist[pid]<=set(p['ids'])
  for rid in ['R1','R2','R3']:
   rs=read(OLD/'all_assessments.json');oldsets[(pid,rid)]={bystructure[(r['target'],oldmap['candidates'][r['candidate_id']]['smiles'])] for r in rs if r['reviewer']==rid and r['target']==p['target'] and r['method']==p['method'] and r['branch']==p['branch'] and r['selected']}
 allrows=[];outputhashes={};sets={};free={};ranks={};audit=[];counts=[]
 for rid in ['R1','R2','R3']:
  path=OUT/f'reviewers/{rid}/reviews.json';obj=read(path);assert obj['reviewer']==rid
  log=OUT/f'reviewers/{rid}/access_log.json';access=read(log)
  outputhashes[str(path)]=sha(path);outputhashes[str(log)]=sha(log)
  assert len(obj['pools'])==8 and {g['pool_id'] for g in obj['pools']}==set(pools)
  for g in obj['pools']:
   p=pools[g['pool_id']];pid=p['pool_id'];aa=g['assessments'];assert len(aa)==50 and {a['candidate_id'] for a in aa}==set(p['ids'])
   assert g['target']==p['target'] and g['branch']==p['branch'];assert all(type(a['priority_rank']) is int for a in aa);assert sorted(a['priority_rank'] for a in aa)==list(range(1,51))
   assert sum(a['selected'] for a in aa)==15
   for a in aa:
    assert type(a['selected']) is bool and type(a['recommend_unconstrained']) is bool
    assert a['selected']==(a['priority_rank']<=15)
    assert all(isinstance(a[k],str) and a[k].strip() for k in ['reason','recommendation_reason','concern'])
    assert a['confidence'] in ['low','medium','high'];assert isinstance(a['evidence_ids'],list)
    assert set(a['evidence_ids'])<=set(ev[p['target']]),(rid,pid,a['candidate_id'],'unknown evidence')
    allrows.append({**a,'reviewer':rid,**{k:p[k] for k in ['pool_id','target','method','branch']},'historical_rule_selected':a['candidate_id'] in hist[pid],'previous_optional_selected':a['candidate_id'] in oldsets[(pid,rid)],'previous_optional_frequency':oldfrequency[(p['target'],p['method'],p['branch'],a['candidate_id'])]})
   sets[(pid,rid)]={a['candidate_id'] for a in aa if a['selected']};free[(pid,rid)]={a['candidate_id'] for a in aa if a['recommend_unconstrained']};ranks[(pid,rid)]={a['candidate_id']:a['priority_rank'] for a in aa}
   counts.append({**{k:p[k] for k in ['pool_id','target','method','branch']},'reviewer':rid,'assessed':50,'fixed_selected':15,'recommend_unconstrained':len(free[(pid,rid)]),'recommended_within_top15':len(sets[(pid,rid)]&free[(pid,rid)]),'quota_only_within_top15':len(sets[(pid,rid)]-free[(pid,rid)]),'recommended_outside_top15':len(free[(pid,rid)]-sets[(pid,rid)]),'pool_summary':g['pool_summary']})
  audit.append({'reviewer':rid,'assessments':400,'top15_memberships':120,'access_log':str(log),'reading_coverage':'See original access log; full JSON supplied is not evidence every quote read.'})
 stats=[];pairs=[];frequencies=[];coverage=[];overlap=[]
 for pid,p in pools.items():
  meta={k:p[k] for k in ['pool_id','target','method','branch']};ss=[sets[(pid,r)] for r in ['R1','R2','R3']];ff=[free[(pid,r)] for r in ['R1','R2','R3']]
  sf=Counter(x for s in ss for x in s);uf=Counter(x for s in ff for x in s)
  pp=[]
  for a,b in itertools.combinations(['R1','R2','R3'],2):
   s1,s2=sets[(pid,a)],sets[(pid,b)];u1,u2=free[(pid,a)],free[(pid,b)];n=50
   rho=1-6*sum((ranks[(pid,a)][x]-ranks[(pid,b)][x])**2 for x in p['ids'])/(n*(n*n-1))
   rr={**meta,'reviewer_a':a,'reviewer_b':b,'top15_intersection':len(s1&s2),'top15_jaccard':jaccard(s1,s2),'rank_spearman_all50':rho,'unconstrained_n_a':len(u1),'unconstrained_n_b':len(u2),'unconstrained_jaccard':jaccard(u1,u2),'unconstrained_agreement':1-len(u1^u2)/50}
   pairs.append(rr);pp.append(rr)
  for x in p['ids']:frequencies.append({**meta,'candidate_id':x,'smiles':lookup[x]['smiles'],'top15_frequency':sf[x],'unconstrained_frequency':uf[x],'historical_rule_selected':x in hist[pid],'previous_optional_frequency':oldfrequency[(p['target'],p['method'],p['branch'],x)]})
  row={**meta,'mean_top15_jaccard':mean([r['top15_jaccard'] for r in pp]),'mean_rank_spearman':mean([r['rank_spearman_all50'] for r in pp]),'top15_all_three':sum(v==3 for v in sf.values()),'top15_at_least_two':sum(v>=2 for v in sf.values()),'unconstrained_all_three':sum(v==3 for v in uf.values()),'unconstrained_at_least_two':sum(v>=2 for v in uf.values()),'mean_unconstrained_agreement':mean([r['unconstrained_agreement'] for r in pp])}
  for rid in ['R1','R2','R3']:
   c=next(c for c in counts if c['pool_id']==pid and c['reviewer']==rid)
   row[rid+'_unconstrained']=c['recommend_unconstrained'];row[rid+'_top15_recommended']=c['recommended_within_top15']
   for name,selection in [('fixed_top15',sets[(pid,rid)]),('unconstrained',free[(pid,rid)])]:coverage.append({**meta,'reviewer':rid,'selection':name,**summary(selection,lookup)})
   overlap.append({**meta,'reviewer':rid,'historical_rule_top15_overlap':len(sets[(pid,rid)]&hist[pid]),'previous_optional_n':len(oldsets[(pid,rid)]),'previous_optional_vs_new_top15_overlap':len(sets[(pid,rid)]&oldsets[(pid,rid)]),'previous_optional_vs_new_unconstrained_overlap':len(free[(pid,rid)]&oldsets[(pid,rid)]),'interpretation':'descriptive version comparison; same R label does not imply same reviewer state; both KB coverage and selection rule changed'})
  for n in range(4):row['top15_frequency_'+str(n)]=sum(sf[x]==n for x in p['ids']);row['unconstrained_frequency_'+str(n)]=sum(uf[x]==n for x in p['ids'])
  stats.append(row)
 for name,rr in [('all_assessments',allrows),('selection_counts',counts),('pairwise_stability',pairs),('selection_frequency',frequencies),('selection_coverage',coverage),('historical_overlap',overlap),('stability_summary',stats)]:write(OUT/f'{name}.json',rr);csvwrite(OUT/f'{name}.csv',rr)
 write(OUT/'review_output_hashes.json',outputhashes)
 exports=0
 for rid in ['R1','R2','R3']:
  for pid,p in pools.items():
   for label,flag in [('top15','selected'),('unconstrained','recommend_unconstrained')]:
    rr=sorted([r for r in allrows if r['reviewer']==rid and r['pool_id']==pid and r[flag]],key=lambda r:r['priority_rank'])
    rr=[{**r,'smiles':lookup[r['candidate_id']]['smiles'],'properties':lookup[r['candidate_id']]['properties']} for r in rr]
    base=OUT/f'selections/{rid}/{p["target"]}/{p["method"]}';name=p['branch']+'_'+label
    write(base/f'{name}.json',rr);csvwrite(base/f'{name}.csv',rr)
    w=Chem.SDWriter(str(base/f'{name}.sdf'))
    for r in rr:
     m=Chem.MolFromSmiles(r['smiles']);m.SetProp('_Name',r['candidate_id'])
     for k in ['reviewer','target','method','branch','priority_rank','recommend_unconstrained','reason','recommendation_reason','concern']:m.SetProp(k,str(r[k]))
     w.write(m)
    w.close()
    if rr:
     ms=list(Chem.SDMolSupplier(str(base/f'{name}.sdf')));assert len(ms)==len(rr) and all(m is not None for m in ms)
     assert [Chem.MolToSmiles(m) for m in ms]==[Chem.MolToSmiles(Chem.MolFromSmiles(r['smiles'])) for r in rr]
    exports+=1
 freq={(r['pool_id'],r['candidate_id']):r for r in frequencies}
 molecules={cid:{**r,'svg':helper.h.svg(r['smiles'])} for cid,r in lookup.items()}
 cited={t:{id:ev[t][id] for id in {id for r in allrows if r['target']==t for id in r['evidence_ids']}} for t in ev}
 data={'molecules':molecules,'assessments':[{**r,'top15_frequency':freq[(r['pool_id'],r['candidate_id'])]['top15_frequency'],'unconstrained_frequency':freq[(r['pool_id'],r['candidate_id'])]['unconstrained_frequency']} for r in allrows],'summary':stats,'evidence':cited,'protocol':read(OUT/'protocol.json')}
 tpl=(ROOT/'scripts/design_benchmark/fullkb_top15_template.html').read_text(encoding='utf-8')
 (OUT/'selection_review.html').write_text(tpl.replace('__DATA__',json.dumps(data,ensure_ascii=False,separators=(',',':')).replace('</','<\\/')),encoding='utf-8')
 make_report(stats,counts)
 validation={'passed':True,'assessments':len(allrows),'unique_structures':382,'selected_memberships':sum(r['selected'] for r in allrows),'exactly15_each_of24_selections':True,'all50_ranked_and_unconstrained_labeled_each_pool':True,'selected_within_corresponding_initial50':True,'citation_ids_exist':True,'semantic_citation_validation':'not established by ID existence','source_and_packet_hashes_unchanged':True,'exported_lists':exports,'reviewers':audit,'new_generation_runs':0,'human_ratings':'not performed'}
 write(OUT/'validation.json',validation);write(OUT/'analysis_complete.json',{'status':'analysis_complete_qa_pending'})
 print(json.dumps(validation,ensure_ascii=False))
def make_report(stats,counts):
 stats=sorted(stats,key=lambda r:(r['target'],r['branch'],r['method']))
 heads=['靶点','来源','分支','固定入选 R1/R2/R3','无名额仍推荐 R1/R2/R3','Top15内仍推荐 R1/R2/R3','平均Jaccard','三轮都入选','平均排名相关']
 rows=[[r['target'].upper(),r['method'],{'novelty':'结构新颖','activity':'活性假设'}[r['branch']],'15 / 15 / 15',' / '.join(str(r[x+'_unconstrained']) for x in ['R1','R2','R3']),' / '.join(str(r[x+'_top15_recommended']) for x in ['R1','R2','R3']),f"{r['mean_top15_jaccard']:.3f}",r['top15_all_three'],f"{r['mean_rank_spearman']:.3f}"] for r in stats]
 text=['# 完整精品库＋固定 Top15：三次独立评审','','八个冻结初筛池，每池50个；三个全新上下文独立评审，来源与历史名单隐藏。每轮固定选15个，同时对全部50个作无名额约束的推荐判断。R1为预先指定主名单，R2/R3只检验稳定性；没有新生成分子，也没有真人评分或实验验证。','','| '+' | '.join(heads)+' |','|'+'|'.join(['---']*len(heads))+'|']+['| '+' | '.join(map(str,r))+' |' for r in rows]
 totals={m:[sum(r['recommend_unconstrained'] for r in counts if r['method']==m and r['reviewer']==rid) for rid in ['R1','R2','R3']] for m in ['F0','F']}
 text+=['',f"每轮F0和F各固定入选60条分支归属。无名额限制仍推荐的归属数：F0为{totals['F0']}；F为{totals['F']}。跨分支可重复，不能当成独立分子总数或生成重复。",'',
 '固定Top15表示相同测试预算下的相对优先级，并不自动代表值得合成或有活性。页面明确标出“名额保留、无名额不推荐”。无名额推荐覆盖全部50个，允许超过15或为零；其理由与排名分别记录。','',
 'Jaccard是共同入选数/并集数；Spearman按完整50名的排序计算。三轮均由同一继承模型的独立上下文完成，不是三个独立训练模型或真人专家。高一致性不等于判断正确；无名额推荐的双空集合Jaccard记为未定义，另报告包含共同拒绝的总体一致率。','',
 '两靶点完整库文件逐字节提供，未按近邻截断：NLRP3有519个结构、646条定量、337条设计知识、137条文章层记录；GSPT1有343、101、401、193条。另提供68篇文章元数据及3727条原始证据记录。要求通读结构与科学记录，原始引文按需查看；每轮实际读取覆盖及限制见access_log.json。不能把提供完整文件等同于通读每一条原始引文。','',
 '本轮可以描述来源匿名条件下的固定预算选择稳定性、哪些候选得到无名额推荐，以及F/F0与既有知识的相容性。知识一致性可能偏好熟悉系列；八个50分子池已经过历史规则预选择，不能代表整个生成池。生成预算等历史差异仍存在，不能因果证明知识库提高实际活性。','',
 '旧版允许弃选结果原样保留。新旧同时改变知识覆盖和人数要求，版本差异不能仅归因于强制Top15；新旧R1也不是同一评审上下文。A～E未重新评审。','',
 '文件：selection_review.html可查看结构、完整排名、两种决定、理由及证据；selections/包含三轮各路线的Top15及无名额推荐JSON/CSV/SDF；pairwise_stability.csv、selection_frequency.csv、selection_coverage.csv与historical_overlap.csv为统计。所有页面是组织者非盲评材料，不应直接作为真人盲评包。','']
 (OUT/'report.md').write_text('\n'.join(text),encoding='utf-8')
 table='<table><tr>'+''.join('<th>'+html.escape(x)+'</th>' for x in heads)+'</tr>'+''.join('<tr>'+''.join('<td>'+html.escape(str(x))+'</td>' for x in r)+'</tr>' for r in rows)+'</table>'
 body='<h1>完整精品库＋固定 Top15</h1><p>三次独立上下文 · 同样八个50分子池 · 每池每轮固定15个 · 所有50个另标注无名额时是否推荐</p><p><a href="selection_review.html">结构与逐分子理由</a> · <a href="report.md">简洁报告</a> · <a href="../independent_selection_20261016/index.html">旧版允许弃选结果（未修改）</a></p><p class="note">R1是预设主名单，R2/R3用于稳定性。固定入选不等于认可活性；请同时查看“无名额仍推荐”。三轮是选择重复，不是生成重复。</p><div class="scroll">'+table+'</div><p>F0无名额仍推荐：'+str(totals['F0'])+'；F：'+str(totals['F'])+'（R1/R2/R3，分支归属数，可重复）。</p><p>新旧同时改变了知识覆盖和名额规则，不能把差异全部归因于Top15。当前没有真人评审或新分子实测活性。</p><div id="figures"></div>'
 (OUT/'index.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>完整精品库 Top15 三重复</title><style>body{font:16px/1.7 system-ui;background:#f3f6f5;color:#213f36;max-width:1400px;margin:32px auto;padding:0 20px}h1{font-size:28px}a{color:#146959}table{border-collapse:collapse;background:white;white-space:nowrap}td,th{padding:9px;border:1px solid #c5d6cf}th{background:#dceae3}.scroll{overflow:auto}.note{padding:12px;background:#fff0d2;border-left:4px solid #b38724}img{max-width:100%}</style>'+body+'</html>',encoding='utf-8')
if __name__=='__main__':main()
