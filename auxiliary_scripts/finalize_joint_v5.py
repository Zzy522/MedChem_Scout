"""Join revised activity completeness to unchanged actual prediction structure links.

Gold changes do not regenerate extraction or create links using Gold structures.
The frozen per-entity structure adjudications are reused, not the old joint TP.
"""
import json
from pathlib import Path
import numpy as np
from finalize_activity_v4 import metric
R=Path(__file__).resolve().parents[1];O=R/'outputs/MedChemAgent_FINAL_20260917'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def main():
 a=read(O/'activity_analysis.json');s=read(O/'structure_analysis.json')
 old=read(R/'outputs/GOLD_RECONCILIATION_20260917/structure_joint_rescore.json')
 main=a['models']['glm-5.3-flash__full'];cs={(c['article_uid'],c['compound_key']):c for c in main['compounds']}
 entities=[]
 for row in old['joint']:
  if row['policy']!='adjudicated_policy':continue
  key=(row['article_uid'],row['compound_key'])
  if key not in cs:continue
  c=cs[key];r=dict(row);r.update(activity_state=c['status'],activity_correct=c['complete_correct'])
  r['structure_group']='CORRECT' if r['structure_state']=='CORRECT' else 'MISSING' if r['structure_state']=='MISSING' else 'WRONG'
  # Require an in-scope activity assertion and an actual frozen structure link.
  r['submitted']=int(bool(row['submitted']) and bool(c['submitted']))
  r['joint_correct']=int(bool(r['submitted']) and r['structure_group']=='CORRECT' and bool(c['complete_correct']))
  entities.append(r)
 assert len({(r['article_uid'],r['compound_key']) for r in entities})==len(entities)
 articles=[]
 aids=sorted({c['article_uid'] for c in main['compounds']})
 for aid in aids:
  sr=next((r for r in s['stage_articles'] if r['article_uid']==aid and r['stage']=='Final'),None)
  articles.append(dict(article_uid=aid,task='structure',**metric(sr['tp'],sr['fp'],sr['n_gold']) if sr else metric(0,0,0)))
  articles.extend(r for r in main['article_metrics'] if r['article_uid']==aid)
  rr=[r for r in entities if r['article_uid']==aid];tp=sum(r['joint_correct'] for r in rr);n=sum(r['submitted'] for r in rr)
  articles.append(dict(article_uid=aid,task='joint_record',**metric(tp,n-tp,len(rr))))
 metrics=[]
 for task in ['structure','activity_entry','activity_compound','joint_record']:
  rr=[r for r in articles if r['task']==task]
  result=dict(task=task,**metric(sum(r['tp'] for r in rr),sum(r['fp'] for r in rr),sum(r['n_gold'] for r in rr)))
  arr=np.array([[r['tp'],r['fp'],r['n_gold']] for r in rr]);bs=arr[np.random.default_rng(20260917).integers(0,len(rr),(2000,len(rr)))].sum(axis=1)
  for name,num,den in [('precision',bs[:,0],bs[:,0]+bs[:,1]),('recall',bs[:,0],bs[:,2]),('f1',2*bs[:,0],bs[:,0]+bs[:,1]+bs[:,2])]:
   vals=np.divide(num,den,out=np.full_like(num,np.nan,dtype=float),where=den!=0)
   result[name+'_ci95_low'],result[name+'_ci95_high']=np.nanquantile(vals,[.025,.975]).tolist()
  metrics.append(result)
 (O/'joint_analysis.json').write_text(json.dumps(dict(main_metrics=metrics,article_metrics=articles,entities=entities,provenance='Actual frozen prediction-to-prediction structure links, unchanged adjudicated structure states; revised Gold-scoped GLM Full activity completeness. No Gold structure backfill.'),ensure_ascii=False),encoding='utf-8')
 print(json.dumps(metrics,ensure_ascii=False,indent=2))
if __name__=='__main__':main()
