"""Apply cached changed-case review; retain all unaffected positive decisions.

Metrics are reference-record coverage with reference-record contradiction
penalties (one FP per contradicted Gold record after duplicate normalization).
Correct partial fragments do not become false positives; several
fragments may jointly recover one reference record. Raw prediction counts and
scorable coverage are reported separately, never conflated with TP+FP.
"""
import json,sys
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'auxiliary_scripts'))
import prepare_open_world_gold as ow
import evaluate_activity_gold as ev
O=R/'outputs/MedChemAgent_FINAL_20260917';V=ow.OUT
def metric(tp,fp,ng):
 return dict(n_gold=ng,n_pred_scored=tp+fp,tp=tp,fp=fp,fn=ng-tp,precision=tp/(tp+fp) if tp+fp else None,recall=tp/ng if ng else None,f1=2*tp/(tp+fp+ng) if tp+fp+ng else None)
def run():
 tasks=json.loads((V/'review_tasks.json').read_text(encoding='utf-8'))
 reviews={};atoms={};missing=[];issues=[]
 for t in tasks['tasks']:
  p=V/'semantic_checkpoints'/(t['task_id']+'.json')
  if not p.exists():missing.append(t['group_id']);continue
  d=json.loads(p.read_text(encoding='utf-8'))['decision']
  issues.extend({'group':t['group_id'],'issue':q} for q in d['gold_issues'])
  for g in d['gold_atoms']:atoms[g['gold_uid']]={f['id'] for f in g['atoms']}
  for p in d['predictions']:reviews[t['group_id'],p['variant_id']]=p
 if missing or issues:
  (V/'remaining_review.json').write_text(json.dumps({'missing_groups':missing,'gold_issues':issues},ensure_ascii=False,indent=2),encoding='utf-8')
  print(json.dumps({'missing_groups':len(missing),'gold_issues':len(issues)}));return 2
 old=json.loads((R/'outputs/GOLD_FINAL_60_v3_20260917/audit/activity_rescore_18_arms.json').read_text(encoding='utf-8'))
 prep=json.loads((V/'publication_input.json').read_text(encoding='utf-8'))
 curated=json.loads((R/'outputs/GOLD_V5_REFERENCE_SCOPED_20260917/publication_input.json').read_text(encoding='utf-8'))
 curated_rows={r['gold_record_uid']:r for f in curated['files'] for r in f['rows']}
 prelim={(d['model_arm'],d['pred_uid']):d for d in prep['decisions']}
 models={};metrics=[];changes=[]
 for label,rr in old['models'].items():
  gs=[]
  for g in rr['gold']:
   if g['row_uid'] not in curated_rows:continue
   raw=curated_rows[g['row_uid']]
   ng=ev.load_row(raw,g['article_uid'],'G',g['csv_row'],R/'outputs/GOLD_V5_REFERENCE_SCOPED_20260917/publication_input.json')
   ng['compound_key']=g['compound_key'];gs.append(ng)
  gi={g['row_uid']:g for g in gs};covered=defaultdict(set);full=set();errors=defaultdict(list);ps=[]
  for p0 in rr['predictions']:
   p=dict(p0);k=(label,p['row_uid']);d=prelim[k];st=d['status'];ca=[];es=[];fullg=[]
   mapkey=label+'|'+p['row_uid']
   if mapkey in tasks['mapping']:
    m=tasks['mapping'][mapkey];z=reviews[m['group_id'],m['variant_id']]
    ca=z['covered_atoms'];es=z['errors'];p['v4_reason']=z['reason']
    for atom in ca:covered[atom.split('#')[0]].add(atom)
   elif st=='TP_RETAINED' and p['gold_uid'] in gi:
    assert p['gold_uid'] in gi
    full.add(p['gold_uid']);fullg=[p['gold_uid']]
   elif st=='FP_CONFIRMED_SCALAR':
    gg=[g for g in gs if ow.signature(g)==ow.signature(p)];assert len(gg)==1
    es=[{'gold_uid':gg[0]['row_uid'],'reason':d['reason']}]
   p.update(v4_status='FP' if es else 'SUPPORTED' if ca or fullg else 'UNSCORED',
            v4_covered_atoms=ca,v4_full_gold=fullg,v4_errors=es,
            has_error=int(bool(es)),has_missing=0)
   for e in es:errors[e['gold_uid']].append(p['row_uid'])
   if p0['status']=='TP' and p0.get('gold_uid') in gi and mapkey not in tasks['mapping']:
    assert p['v4_status']=='SUPPORTED','Unaffected positive changed'
   ps.append(p)
  for uid in gi:
   correct=uid in full or bool(atoms.get(uid)) and atoms[uid]<=covered[uid]
   gi[uid].update(v4_correct=int(correct),v4_covered_atoms=sorted(covered[uid]),
       v4_missing_atoms=sorted(atoms.get(uid,set())-covered[uid]) if uid not in full else [],
       v4_error_predictions=errors[uid])
  cs=[]
  for key in sorted({(g['article_uid'],g['compound_key']) for g in gs}):
   gg=[g for g in gs if (g['article_uid'],g['compound_key'])==key];pp=[p for p in ps if (p['article_uid'],p['compound_key'])==key]
   miss=any(not g['v4_correct'] for g in gg);err=any(p['v4_status']=='FP' for p in pp)
   submitted=any(p['v4_status']!='UNSCORED' for p in pp)
   status='MISSING_AND_ERROR' if miss and err else 'MISSING_ONLY' if miss else 'ERROR_ONLY' if err else 'COMPLETE_CORRECT'
   cs.append(dict(article_uid=key[0],compound_key=key[1],in_gold=1,gold_rows=len(gg),submitted=int(submitted),
       complete_correct=int(not miss and not err),has_missing=int(miss),has_error=int(err),status=status))
  aa=[]
  for aid in sorted({g['article_uid'] for g in gs}):
   gg=[g for g in gs if g['article_uid']==aid];pp=[p for p in ps if p['article_uid']==aid];cc=[c for c in cs if c['article_uid']==aid]
   aa.append(dict(article_uid=aid,task='activity_entry',**metric(sum(g['v4_correct'] for g in gg),sum(bool(g['v4_error_predictions']) for g in gg),len(gg)),raw_prediction_rows=len(pp),supported_prediction_rows=sum(p['v4_status']=='SUPPORTED' for p in pp),contradictory_prediction_rows=sum(p['v4_status']=='FP' for p in pp),unscored_prediction_rows=sum(p['v4_status']=='UNSCORED' for p in pp)))
   n=sum(c['submitted'] for c in cc);tp=sum(c['complete_correct'] for c in cc)
   aa.append(dict(article_uid=aid,task='activity_compound',**metric(tp,n-tp,len(cc))))
  for task in ['activity_entry','activity_compound']:
   ar=[r for r in aa if r['task']==task]
   row=dict(model=label.split('__')[0],arm=label.split('__')[1],task=task,**metric(sum(r['tp'] for r in ar),sum(r['fp'] for r in ar),sum(r['n_gold'] for r in ar)))
   if task=='activity_entry':
    for key in ['raw_prediction_rows','supported_prediction_rows','contradictory_prediction_rows','unscored_prediction_rows']:row[key]=sum(r[key] for r in ar)
    row['scorable_prediction_coverage']=(row['raw_prediction_rows']-row['unscored_prediction_rows'])/row['raw_prediction_rows']
   arr=np.array([[r['tp'],r['fp'],r['n_gold']] for r in ar]);boot=arr[np.random.default_rng(20260917).integers(0,len(ar),(2000,len(ar)))].sum(axis=1)
   for name,num,den in [('precision',boot[:,0],boot[:,0]+boot[:,1]),('recall',boot[:,0],boot[:,2]),('f1',2*boot[:,0],boot[:,0]+boot[:,1]+boot[:,2])]:
    b=np.divide(num,den,out=np.full_like(num,np.nan,dtype=float),where=den!=0)
    row[name+'_ci95_low'],row[name+'_ci95_high']=np.nanquantile(b,[.025,.975]).tolist()
   metrics.append(row)
  models[label]=dict(predictions=ps,gold=gs,compounds=cs,article_metrics=aa)
  changes.extend(dict(model_arm=label,pred_uid=p['row_uid'],old_status=p['status'],new_status=p['v4_status'],covered_gold_records=' | '.join(p['v4_full_gold']),errors=p['v4_errors'],reason=p.get('v4_reason',prelim[label,p['row_uid']]['reason'])) for p in ps if prelim[label,p['row_uid']]['status']!='TP_RETAINED' or label+'|'+p['row_uid'] in tasks['mapping'])
 O.mkdir(exist_ok=True)
 (O/'activity_analysis.json').write_text(json.dumps(dict(models=models,results=metrics,changes=changes,definition='Gold-reference record recovery TP; FP is one per Gold record targeted by a contradictory assertion after deduplication; partial supported fragments are not FP. Correct and contradictory assertions can coexist for a Gold record. Raw prediction denominators are reported separately.',review_type='Fixed configured DeepSeek-v4-flash model-assisted comparison for changed cases; inherited prior positive decisions; not independent expert source validation.'),ensure_ascii=False),encoding='utf-8')
 print(json.dumps([r for r in metrics if r['model']=='glm-5.3-flash' and r['arm']=='full'],ensure_ascii=False,indent=2))
 return 0
if __name__=='__main__':sys.exit(run())
