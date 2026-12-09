"""Recompute structure, actual frozen-output joint records and BioMiner recall."""
from pathlib import Path
import json,csv,re,unicodedata
from collections import defaultdict,Counter
from functools import lru_cache
from rdkit import Chem,RDLogger
import numpy as np
RDLogger.DisableLog('rdApp.*')
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs/GOLD_RECONCILIATION_20260917'
def read(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def norm(s):return re.sub(r'\s+','',unicodedata.normalize('NFKC',str(s or ''))).replace('−','-').replace('–','-')
def ls(r):return {norm(x) for k in ['compound_id','compound_name','adjudicated_aliases'] for x in r.get(k,'').split(' | ') if norm(x)}
@lru_cache(None)
def can(s,stereo=True):
 m=Chem.MolFromSmiles(s) if s else None
 return Chem.MolToSmiles(m,isomericSmiles=stereo) if m else ''
def metric(tp,p,g):
 assert 0<=tp<=min(p,g),(tp,p,g)
 return dict(n_gold=g,n_pred_scored=p,tp=tp,fp=p-tp,fn=g-tp,precision=tp/p if p else 0.,recall=tp/g if g else 0.,f1=2*tp/(p+g) if p+g else 0.)
def state(smiles,g,policy):
 raw=[s for s in smiles if s]
 if not raw:return 'MISSING'
 stereo=not(policy=='adjudicated_policy' and g['structure_evaluation_policy']=='connectivity_only')
 graphs={can(s,stereo) for s in raw}
 if '' in graphs:return 'INVALID'
 if len(graphs)>1:return 'CONFLICT'
 return 'CORRECT' if graphs=={can(g['smiles'],stereo)} else 'WRONG_GRAPH'
data=json.loads((OUT/'reconciliation.json').read_text(encoding='utf-8'))
act=json.loads((OUT/'activity_rescore.json').read_text(encoding='utf-8'))
assert not act['pending'],'Resolve new activity candidates before joint scoring'
split={r['article_uid']:r for r in read(ROOT/'outputs/benchmark_release_20260907/split_manifest.csv')}
test={a for a,r in split.items() if r['split']=='test'}
gold=data['structure'];gindex={r['gold_entity_id']:r for r in gold}
native=json.loads((ROOT/'outputs/benchmark_release_20260907/audit/native_records.json').read_text(encoding='utf-8'))['final_csv']
struct=[];articles=[]
for g in gold:
 a=g['gold_entity_id'].split(':')[0]
 if not can(g['smiles']):continue
 for alignment in ['primary_id','adjudicated_alias']:
  labels=ls(g)
  pp=[p for p in native[a] if norm(p['compound_id'])==norm(g['compound_id'])] if alignment=='primary_id' else [p for p in native[a] if ls(p)&labels]
  for policy in ['strict_stereo','adjudicated_policy']:
   st=state([p['smiles'] for p in pp],g,policy)
   struct.append(dict(article_uid=a,split=split[a]['split'],gold_entity_id=g['gold_entity_id'],compound_id=g['compound_id'],alignment=alignment,policy=policy,state=st,submitted=int(st!='MISSING'),correct=int(st=='CORRECT'),gold_smiles=g['smiles'],predicted_smiles=' | '.join(sorted({p['smiles'] for p in pp if p['smiles']}))))
for a in split:
 for alignment in ['primary_id','adjudicated_alias']:
  for policy in ['strict_stereo','adjudicated_policy']:
   rr=[r for r in struct if r['article_uid']==a and r['alignment']==alignment and r['policy']==policy]
   articles.append(dict(article_uid=a,task='structure',alignment=alignment,policy=policy,**metric(sum(r['correct'] for r in rr),sum(r['submitted'] for r in rr),len(rr))))
main=act['models']['glm-5.3-flash__full'];ps=main['predictions'];cs=main['compounds']
frozenlinks={r['row_uid']:r for r in read(ROOT/'outputs/MedChemAgent_v4f_GLM_full_20260912/actual_combined_records.csv')}
assert set(frozenlinks)=={p['row_uid'] for p in ps}
registry={(r['article_uid'],r['compound_key']):r for r in data['activity_registry']}
joint=[];outside=[]
for c in cs:
 key=(c['article_uid'],c['compound_key']);reg=registry.get(key)
 if not reg or reg['scope']!='STRUCTURE_AND_ACTIVITY':
  outside.append(dict(article_uid=key[0],compound_key=key[1],reason=reg['scope'] if reg else 'PREDICTION_ONLY',in_gold=c['in_gold']));continue
 g=gindex[reg['gold_entity_id']]
 scored=[p for p in ps if (p['article_uid'],p['compound_key'])==key and p['status'] in ['TP','FP']]
 smiles=[s for p in scored for s in frozenlinks[p['row_uid']]['smiles'].split(' | ') if s]
 for policy in ['strict_stereo','adjudicated_policy']:
  st=state(smiles,g,policy)
  joint.append(dict(article_uid=key[0],compound_key=key[1],gold_entity_id=g['gold_entity_id'],policy=policy,submitted=int(bool(smiles)),structure_state=st,activity_state=c['status'],activity_correct=c['complete_correct'],joint_correct=int(st=='CORRECT' and c['complete_correct']),linked_prediction_uids=' | '.join(p['row_uid'] for p in scored)))
for a in test:
 for policy in ['strict_stereo','adjudicated_policy']:
  rr=[r for r in joint if r['article_uid']==a and r['policy']==policy]
  articles.append(dict(article_uid=a,task='joint_record',alignment='FROZEN_PREDICTION_TO_PREDICTION_LINKS',policy=policy,**metric(sum(r['joint_correct'] for r in rr),sum(r['submitted'] for r in rr),len(rr))))
articles += [dict(r,alignment='ADJUDICATED_ACTIVITY_ALIASES',policy='activity') for r in main['article_metrics']]
# Same Gold universe and same matching rule for both systems; any correct
# identity+graph recovery is a hit, as in the original BioMiner comparison.
bio=[]
broot=ROOT/'outputs/MedChemAgent_manuscript_complete_20260910/03_data/biominer_comparison/audit_and_sources'
predsystems={'MedChemAgent':read(broot/'medchem_prediction_entities.csv'),'BioMiner':read(broot/'biominer_prediction_entities.csv')}
def bioaliases(*values):
 out=set()
 for value in values:
  for v in re.split(r'[|;]',str(value or '')):
   x=unicodedata.normalize('NFKC',v).strip().lower().replace('−','-').replace('–','-').replace('‑','-')
   x=re.sub(r'\s+',' ',x);x=re.sub(r'^(?:compound|compd|cmpd)\s*[:#.-]?\s*','',x)
   if x and x not in {'nan','none','null','n/a','na','unknown','unassigned'}:out.add(x)
 return out
legacy=read(broot/'active_gold_entity_registry.csv')
legacy=[r for r in legacy if r['split']=='test' and r['gold_structure_scorable']=='True']
baseline={system:sum(any(p['article_uid']==g['article_uid'] and bioaliases(p['label_aliases_normalized'])&bioaliases(g['gold_label_aliases_normalized']) and can(p['smiles'])==can(g['gold_smiles']) for p in pp) for g in legacy) for system,pp in predsystems.items()}
assert len(legacy)==1192 and baseline=={'MedChemAgent':1137,'BioMiner':460},baseline
mapping={(r['article_uid'],r['old_compound_key']):r['new_compound_key'] for r in read(ROOT/'outputs/MedChemAgent_v4f_GLM_full_20260912/reference_key_mapping.csv')}
leglabels={(r['article_uid'],mapping.get((r['article_uid'],r['compound_key']),r['compound_key'])):bioaliases(r['gold_label_aliases_normalized']) for r in legacy}
for reg in data['activity_registry']:
 a=reg['article_uid']
 if a not in test or reg['scope']!='STRUCTURE_AND_ACTIVITY':continue
 g=gindex[reg['gold_entity_id']];gl=bioaliases(g['compound_id'],g['compound_name'],g['adjudicated_aliases'],reg['compound_key'],reg['labels']) | leglabels.get((a,reg['compound_key']),set())
 for policy in ['strict_stereo','adjudicated_policy']:
  stereo=not(policy=='adjudicated_policy' and g['structure_evaluation_policy']=='connectivity_only')
  row=dict(article_uid=a,compound_key=reg['compound_key'],gold_entity_id=g['gold_entity_id'],policy=policy)
  for system,pp in predsystems.items():
   candidates=[p for p in pp if p['article_uid']==a and bioaliases(p['label_aliases_normalized'])&gl]
   row[system+'_hit']=int(any(can(p['smiles'],stereo)==can(g['smiles'],stereo) for p in candidates))
  bio.append(row)
summaries=[]
for task,alignment,policy in sorted({(r['task'],r['alignment'],r['policy']) for r in articles}):
 for scope in ['test','all60']:
  if scope=='all60' and task!='structure':continue
  rr=[r for r in articles if (r['task'],r['alignment'],r['policy'])==(task,alignment,policy) and (scope=='all60' or r['article_uid'] in test)]
  result=dict(task=task,alignment=alignment,policy=policy,scope=scope,articles=len(rr),**metric(sum(r['tp'] for r in rr),sum(r['n_pred_scored'] for r in rr),sum(r['n_gold'] for r in rr)))
  arr=np.array([[r['tp'],r['n_pred_scored'],r['n_gold']] for r in rr]);rng=np.random.default_rng(20260917);boot=arr[rng.integers(0,len(rr),(2000,len(rr)))].sum(axis=1)
  for name,num,den in [('precision',boot[:,0],boot[:,1]),('recall',boot[:,0],boot[:,2]),('f1',2*boot[:,0],boot[:,1]+boot[:,2])]:
   vv=np.divide(num,den,out=np.zeros_like(num,dtype=float),where=den!=0)
   result[name+'_ci95_low'],result[name+'_ci95_high']=np.quantile(vv,[.025,.975]).tolist()
  summaries.append(result)
bs=[]
for policy in ['strict_stereo','adjudicated_policy']:
 rr=[r for r in bio if r['policy']==policy]
 for system in predsystems:
  hits=sum(r[system+'_hit'] for r in rr)
  bs.append(dict(system=system,policy=policy,n_gold=len(rr),recovered=hits,recall=hits/len(rr)))
scopes=[]
for scope in ['all60','test','development']:
 rr=[r for r in data['activity_registry'] if scope=='all60' or split[r['article_uid']]['split']==scope]
 scopes.append(dict(scope=scope,articles=len({r['article_uid'] for r in rr}),activity_entries=sum(r['gold_activity_rows'] for r in rr),activity_entities=len(rr),joint_entities=sum(r['scope']=='STRUCTURE_AND_ACTIVITY' for r in rr),activity_only=sum(r['scope']=='ACTIVITY_ONLY_CONFIRMED' for r in rr)))
result=dict(structure=struct,joint=joint,outside_joint=outside,articles=articles,summary=summaries,biominer_entities=bio,biominer_summary=bs,scopes=scopes,biominer_legacy_reproduction=baseline)
(OUT/'structure_joint_rescore.json').write_text(json.dumps(result,ensure_ascii=False),encoding='utf-8')
print(json.dumps(dict(scopes=scopes,summary=[r for r in summaries if r['scope']=='test' and (r['alignment']=='primary_id' or r['task']!='structure')],biominer=bs),ensure_ascii=False,indent=2))
