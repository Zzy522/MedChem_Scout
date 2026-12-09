"""Re-score frozen CP snapshots, confidence tiers and chemical checks against v4 Gold."""
from pathlib import Path
import json,csv,re,unicodedata
from collections import Counter,defaultdict
from functools import lru_cache
from rdkit import Chem,RDLogger
import numpy as np
RDLogger.DisableLog('rdApp.*')
R=Path(__file__).resolve().parents[1];O=R/'outputs/MedChemAgent_FINAL_20260917';O.mkdir(exist_ok=True)
def read(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def norm(s):return re.sub(r'\s+','',unicodedata.normalize('NFKC',str(s or ''))).replace('−','-').replace('–','-')
@lru_cache(None)
def can(s,stereo=True):
 m=Chem.MolFromSmiles(s) if s else None
 return Chem.MolToSmiles(m,isomericSmiles=stereo) if m else ''
def state(ss,g):
 raw=[s for s in ss if s]
 if not raw:return 'MISSING'
 stereo=g.get('structure_evaluation_policy')!='connectivity_only'
 graphs={can(s,stereo) for s in raw}
 if '' in graphs:return 'INVALID'
 if len(graphs)>1:return 'CONFLICT'
 return 'CORRECT' if graphs=={can(g['smiles'],stereo)} else 'WRONG_GRAPH'
def ratios(tp,n,g):return dict(tp=tp,fp=n-tp,fn=g-tp,n_gold=g,n_pred_scored=n,precision=tp/n if n else None,recall=tp/g if g else None,f1=2*tp/(n+g) if n+g else None)
def outcome(b,a):
 if b=='MISSING':return 'correct_fill' if a=='CORRECT' else 'remained_missing' if a=='MISSING' else 'wrong_fill'
 if b=='CORRECT':return 'remained_correct' if a=='CORRECT' else 'correct_to_missing' if a=='MISSING' else 'introduced_error'
 return 'corrected_error' if a=='CORRECT' else 'wrong_to_missing' if a=='MISSING' else 'still_wrong'

gold=read(R/'outputs/GOLD_V4_REFERENCE_SCOPED_20260917/structure/SMILES_GOLD_FINAL.csv')
gold=[g for g in gold if can(g['smiles'])]
split={r['article_uid']:r for r in read(R/'outputs/benchmark_release_20260907/split_manifest.csv')}
native=json.loads((R/'outputs/benchmark_release_20260907/audit/native_records.json').read_text(encoding='utf-8'))
detail=[];stageby={};gby=defaultdict(list);finalpred={}
for g in gold:
 aid=g['gold_entity_id'].split(':')[0];gby[aid].append(g)
 for stage in ['A','B','C','D','E','Final']:
  source=native['final_csv'].get(aid,[]) if stage=='Final' else native['cp'].get(aid+':'+stage,[])
  pp=[p for p in source if norm(p.get('compound_id'))==norm(g['compound_id'])]
  st=state([p.get('smiles','') for p in pp],g);stageby[g['gold_entity_id'],stage]=st
  if stage=='Final':finalpred[g['gold_entity_id']]=pp
  detail.append(dict(article_uid=aid,split=split[aid]['split'],gold_entity_id=g['gold_entity_id'],compound_id=g['compound_id'],stage=stage,state=st,correct=int(st=='CORRECT'),submitted=int(st!='MISSING'),gold_smiles=g['smiles'],structure_policy=g['structure_evaluation_policy']))
article=[];stages=[]
for stage in ['A','B','C','D','E','Final']:
 for aid in split:
  rr=[r for r in detail if r['article_uid']==aid and r['stage']==stage]
  article.append(dict(article_uid=aid,split=split[aid]['split'],stage=stage,**ratios(sum(r['correct'] for r in rr),sum(r['submitted'] for r in rr),len(rr))))
 for sp in ['test','development','all60']:
  rr=[r for r in article if r['stage']==stage and (sp=='all60' or r['split']==sp)]
  row=dict(stage=stage,split=sp,**ratios(sum(r['tp'] for r in rr),sum(r['n_pred_scored'] for r in rr),sum(r['n_gold'] for r in rr)))
  row['coverage']=row['n_pred_scored']/row['n_gold']
  stages.append(row)
assert next(r for r in stages if r['stage']=='Final' and r['split']=='test')['tp']==1920
trans=[];transdetail=[]
for before,after in [('A','B'),('B','C'),('C','D'),('D','E'),('E','Final')]:
 for g in gold:
  aid=g['gold_entity_id'].split(':')[0];b=stageby[g['gold_entity_id'],before];a=stageby[g['gold_entity_id'],after]
  transdetail.append(dict(article_uid=aid,split=split[aid]['split'],compound_id=g['compound_id'],gold_entity_id=g['gold_entity_id'],transition=before+'->'+after,before_state=b,after_state=a,outcome=outcome(b,a)))
 for sp in ['test','development','all60']:
  rr=[r for r in transdetail if r['transition']==before+'->'+after and (sp=='all60' or r['split']==sp)]
  c=Counter(r['outcome'] for r in rr)
  trans.append(dict(transition=before+'->'+after,split=sp,n_gold=len(rr),**c,net_correct_gain=sum(r['after_state']=='CORRECT' for r in rr)-sum(r['before_state']=='CORRECT' for r in rr)))
tiers={'High only':{'High-Confidence'},'Medium only':{'Medium-Confidence'},'High + Medium':{'High-Confidence','Medium-Confidence'},'Tentative':{'Tentative'},'All submitted':None}
tierrows=[];tierdetail=[]
for g in gold:
 aid=g['gold_entity_id'].split(':')[0]
 pp=[p for p in finalpred[g['gold_entity_id']] if p.get('smiles')];ss={p.get('verification_status','') for p in pp}
 for tier,allowed in tiers.items():
  accept=bool(ss) and (allowed is None or ss<=allowed)
  tierdetail.append(dict(article_uid=aid,split=split[aid]['split'],gold_entity_id=g['gold_entity_id'],tier=tier,accepted=int(accept),correct=int(stageby[g['gold_entity_id'],'Final']=='CORRECT'),submitted=int(bool(pp))))
for tier in tiers:
 rr=[r for r in tierdetail if r['split']=='test' and r['tier']==tier];n=sum(r['accepted'] for r in rr);tp=sum(r['accepted']*r['correct'] for r in rr)
 row=dict(tier=tier,**ratios(tp,n,len(rr)));row['decision_coverage']=n/sum(r['submitted'] for r in rr);row['risk']=1-row['precision'] if n else None
 tierrows.append(row)
chem=[]
for c in read(R/'outputs/benchmark_release_20260907/chemistry/candidate_audit.csv'):
 gg=[g for g in gby[c['article_uid']] if norm(g['compound_id'])==norm(c['compound_id'])]
 g=gg[0] if len(gg)==1 else None
 c.update(gold_entity_id=g['gold_entity_id'] if g else '',scorable=bool(g),gold_correct=state([c['smiles']],g)=='CORRECT' if g else None)
 chem.append(c)
pool=[c for c in chem if c['split']=='test' and c['scorable'] and c['formula_match']!='' and c['mz_pass']!='']
matrix=[]
for passed in [True,False]:
 for correct in [True,False]:
  n=sum((c['formula_match'].lower()=='true' and c['mz_pass'].lower()=='true')==passed and c['gold_correct']==correct for c in pool)
  matrix.append(dict(check_pass=int(passed),structure_correct=int(correct),count=n,denominator=len(pool)))
old=read(R/'outputs/benchmark_release_20260907/structure/entity_stage_audit.csv')
oldindex={(r['article_uid'],r['compound_id'],r['stage']):r for r in old if r['alignment']=='primary_id' and r['equivalence']=='stereo_sensitive'}
impacts=[]
for r in detail:
 old=oldindex.get((r['article_uid'],r['compound_id'],r['stage']))
 if old is None or (old['state']=='CORRECT')!=bool(r['correct']) or old['gold_smiles']!=r['gold_smiles']:
  impacts.append({**r,'old_state':old['state'] if old else 'NOT_IN_OLD_GOLD','old_gold_smiles':old['gold_smiles'] if old else ''})
payload=dict(stages=stages,stage_articles=article,stage_entities=detail,transitions=trans,transition_entities=transdetail,tiers=tierrows,tier_entities=tierdetail,chemical_matrix=matrix,chemical_candidates=chem,impacts=impacts)
(O/'structure_analysis.json').write_text(json.dumps(payload,ensure_ascii=False),encoding='utf-8')
print(json.dumps({'test_stages':[r for r in stages if r['split']=='test'],'chemical_matrix':matrix,'affected_stage_rows':len(impacts)},ensure_ascii=False,indent=2))
