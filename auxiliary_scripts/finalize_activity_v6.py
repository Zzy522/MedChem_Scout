"""Restore legacy complete-record matching; apply only adjudicated Gold deltas.

All prediction rows are accounted for. Unaffected TP/FP judgments are immutable.
Out-of-Gold compounds are unscored. FP means a non-equivalent submitted record,
not proof that every scientific fact in it is false. Partial composite records
are not promoted by unioning fragments. The prior fact-scoped output is retracted.
"""
import json,sys
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'auxiliary_scripts'))
import evaluate_activity_gold as ev
from finalize_activity_v4 import metric
O=R/'outputs/MedChemAgent_FINAL_20260917';V=R/'outputs/GOLD_V4_REFERENCE_SCOPED_20260917'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def key(r):return r['article_uid'],r['compound_key'],r['metric']
def run():
 old=read(R/'outputs/GOLD_FINAL_60_v3_20260917/audit/activity_rescore_18_arms.json')
 curated=read(R/'outputs/GOLD_V5_REFERENCE_SCOPED_20260917/publication_input.json')
 raw={r['gold_record_uid']:r for f in curated['files'] for r in f['rows']}
 changed={r['gold_uid'] for r in curated['context_changes']}
 removed={r['gold_record_uid'] for r in curated['excluded']}
 changed|=removed
 ts=read(V/'review_tasks.json');reviews={};atoms={}
 for t in ts['tasks']:
  d=read(V/'semantic_checkpoints'/(t['task_id']+'.json'))['decision']
  assert not d['gold_issues']
  for g in d['gold_atoms']:atoms[g['gold_uid']]={a['id'] for a in g['atoms']}
  for p in d['predictions']:reviews[t['group_id'],p['variant_id']]=p
 models={};results=[];ledger=[];flows=[];scope_rows=[]
 for label,rr in old['models'].items():
  gs=[];bygroup=defaultdict(list);bycompound=defaultdict(list)
  affected={key(g) for g in rr['gold'] if g['row_uid'] in changed}
  for g in rr['gold']:
   if g['row_uid'] not in raw:continue
   ng=ev.load_row(raw[g['row_uid']],g['article_uid'],'G',g['csv_row'],R/'outputs/GOLD_V5_REFERENCE_SCOPED_20260917/publication_input.json')
   ng['compound_key']=g['compound_key'];gs.append(ng);bygroup[key(ng)].append(ng);bycompound[key(ng)[:2]].append(ng)
  gi={g['row_uid']:g for g in gs};used=set();ps=[];pending=[]
  # Reserve every unaffected legacy match before processing changed groups.
  for p0 in rr['predictions']:
   p=dict(p0);p['v6_old_status']=p0['status'];p['v6_candidates']=[]
   if key(p)[:2] not in bycompound:
    st='UNSCORED';why='OUTSIDE_GOLD_COMPOUND'
   elif p0['status'] in {'AUXILIARY_UNSCORED','TARGET_SUPPORTED_AUX','OUT_OF_SCOPE'}:
    st='UNSCORED';why='LEGACY_UNSCORED_RETAINED'
   elif key(p) not in affected:
    assert p0['status'] in {'TP','FP'},p0['status']
    st=p0['status'];why='UNCHANGED_LEGACY_'+st
    if st=='TP':
     assert p0['gold_uid'] in gi and p0['gold_uid'] not in used
     used.add(p0['gold_uid']);p['v6_candidates']=[p0['gold_uid']]
   elif p0.get('gold_uid') in removed:
    # Excluded records do not penalize predictions. Duplicate records may still
    # match a retained equivalent via the changed-group review below.
    st='PENDING';why='REMOVED_OR_MERGED_GOLD_RECORD'
   else:st='PENDING';why='ADJUDICATED_GOLD_CHANGED_GROUP'
   p.update(v6_status=st,v6_reason=why)
   ps.append(p)
   if st=='PENDING':pending.append(p)
  for p in pending:
   mk=label+'|'+p['row_uid'];candidates=[]
   if mk in ts['mapping']:
    m=ts['mapping'][mk];review=reviews[m['group_id'],m['variant_id']]
    covered=set(review['covered_atoms']);bad={e['gold_uid'] for e in review['errors']}
    candidates=[g['row_uid'] for g in bygroup[key(p)] if atoms.get(g['row_uid']) and atoms[g['row_uid']]<=covered and g['row_uid'] not in bad]
   else:
    candidates=[g['row_uid'] for g in bygroup[key(p)] if ev.contexts_compatible(p,g) and ev.values_equal(p,g)[0]]
   p['v6_candidates']=candidates
  # Maximum matching within changed groups. No cross-prediction union.
  owners={};lookup={p['row_uid']:p for p in pending}
  def match(p,seen):
   for uid in p['v6_candidates']:
    if uid in used or uid in seen:continue
    seen.add(uid)
    if uid not in owners or match(lookup[owners[uid]],seen):owners[uid]=p['row_uid'];return True
   return False
  for p in sorted(pending,key=lambda p:(p['status']!='TP',p['row_uid'])):match(p,set())
  assigned={pid:uid for uid,pid in owners.items()};used.update(owners)
  for p in pending:
   if p['row_uid'] in assigned:
    p.update(v6_status='TP',v6_reason='CHANGED_GOLD_COMPLETE_RECORD_MATCH',gold_uid=assigned[p['row_uid']])
   elif p.get('gold_uid') in removed:
    p.update(v6_status='UNSCORED',v6_reason='EXCLUDED_OR_DUPLICATE_GOLD_REFERENCE')
   elif not bygroup[key(p)]:
    p.update(v6_status='UNSCORED',v6_reason='ADJUDICATED_REFERENCE_REMOVED')
   else:p.update(v6_status='FP',v6_reason='CHANGED_GOLD_NO_COMPLETE_RECORD_MATCH')
  ppby=defaultdict(list)
  for p in ps:
   st=p['v6_status'];assert st in {'TP','FP','UNSCORED'}
   # Compatibility with existing plotting/export schema; no fragment support.
   p.update(v4_status='SUPPORTED' if st=='TP' else st,v4_full_gold=[p['gold_uid']] if st=='TP' else [],v4_errors=[],v4_covered_atoms=[],has_error=int(st=='FP'),has_missing=0)
   ppby[key(p)[:2]].append(p)
   ledger.append(dict(model_arm=label,pred_uid=p['row_uid'],article_uid=p['article_uid'],compound_key=p['compound_key'],old_status=p['status'],new_status=st,old_reason=p['reason'],change_reason=p['v6_reason'],affected_gold_group=int(key(p) in affected),matched_gold_uid=p.get('gold_uid','') if st=='TP' else ''))
   if p['status']=='FP' and p['v6_reason']=='UNCHANGED_LEGACY_FP' and p['reason']=='EXTRA_METRIC_NOT_IN_GOLD':
    scope_rows.append(dict(model_arm=label,pred_uid=p['row_uid'],article_uid=p['article_uid'],compound_key=p['compound_key'],target=p['target'],metric=p['metric'],value=p['value'],status='LEGACY_UNMATCHED_RECORD_RETAINED_NOT_SOURCE_PROVEN_FALSE'))
  assert len(ps)==len(rr['predictions']) and {p['row_uid'] for p in ps}=={p['row_uid'] for p in rr['predictions']}
  for p in ps:
   if key(p) not in affected and key(p)[:2] in bycompound and p['status'] in {'TP','FP'}:assert p['v6_status']==p['status']
  for g in gs:g.update(v4_correct=int(g['row_uid'] in used),v4_error_predictions=[],v4_missing_atoms=[],v4_covered_atoms=[])
  cs=[]
  for k,gg in sorted(bycompound.items()):
   pp=ppby[k];miss=any(not g['v4_correct'] for g in gg);err=any(p['v6_status']=='FP' for p in pp);submitted=any(p['v6_status']!='UNSCORED' for p in pp)
   cs.append(dict(article_uid=k[0],compound_key=k[1],in_gold=1,gold_rows=len(gg),submitted=int(submitted),complete_correct=int(not miss and not err),has_missing=int(miss),has_error=int(err),status='MISSING_AND_ERROR' if miss and err else 'MISSING_ONLY' if miss else 'ERROR_ONLY' if err else 'COMPLETE_CORRECT'))
  aa=[]
  for aid in sorted({g['article_uid'] for g in gs}):
   pp=[p for p in ps if p['article_uid']==aid];gg=[g for g in gs if g['article_uid']==aid];cc=[c for c in cs if c['article_uid']==aid]
   aa.append(dict(article_uid=aid,task='activity_entry',**metric(sum(p['v6_status']=='TP' for p in pp),sum(p['v6_status']=='FP' for p in pp),len(gg)),raw_prediction_rows=len(pp),supported_prediction_rows=sum(p['v6_status']=='TP' for p in pp),contradictory_prediction_rows=sum(p['v6_status']=='FP' for p in pp),unscored_prediction_rows=sum(p['v6_status']=='UNSCORED' for p in pp)))
   tp=sum(c['complete_correct'] for c in cc);aa.append(dict(article_uid=aid,task='activity_compound',**metric(tp,sum(c['submitted'] for c in cc)-tp,len(cc))))
  for task in ['activity_entry','activity_compound']:
   ar=[r for r in aa if r['task']==task];row=dict(model=label.split('__')[0],arm=label.split('__')[1],task=task,**metric(sum(r['tp'] for r in ar),sum(r['fp'] for r in ar),sum(r['n_gold'] for r in ar)))
   if task=='activity_entry':
    for k in ['raw_prediction_rows','supported_prediction_rows','contradictory_prediction_rows','unscored_prediction_rows']:row[k]=sum(r[k] for r in ar)
    row['scorable_prediction_coverage']=row['n_pred_scored']/row['raw_prediction_rows']
   arr=np.array([[r['tp'],r['fp'],r['n_gold']] for r in ar]);bs=arr[np.random.default_rng(20260917).integers(0,len(ar),(2000,len(ar)))].sum(axis=1)
   for name,num,den in [('precision',bs[:,0],bs[:,0]+bs[:,1]),('recall',bs[:,0],bs[:,2]),('f1',2*bs[:,0],bs[:,0]+bs[:,1]+bs[:,2])]:
    vv=np.divide(num,den,out=np.full_like(num,np.nan,dtype=float),where=den!=0);row[name+'_ci95_low'],row[name+'_ci95_high']=np.nanquantile(vv,[.025,.975]).tolist()
   results.append(row)
  transitions=Counter((p['status'],p['v6_status'],p['v6_reason']) for p in ps)
  flows.extend(dict(model_arm=label,old_status=k[0],new_status=k[1],reason=k[2],count=n) for k,n in transitions.items())
  models[label]=dict(predictions=ps,gold=gs,compounds=cs,article_metrics=aa)
 out=dict(models=models,results=results,changes=ledger,transition_summary=flows,scope_interpretation=scope_rows,definition='Legacy complete-record one-to-one matching on retained Gold compounds. Unaffected TP/FP preserved; only adjudicated Gold changes rechecked. FP is record non-equivalence, not automatically a source-proven false claim. No union of partial records.',review_type='Legacy semantic decisions inherited; cached comparison applied only to Gold-affected groups; no new API calls.',version='V6_LEGACY_DECISION_PRESERVING')
 (O/'activity_analysis.json').write_text(json.dumps(out,ensure_ascii=False),encoding='utf-8')
 print(json.dumps([r for r in results if r['model']=='glm-5.3-flash' and r['arm']=='full'],ensure_ascii=False,indent=2))
if __name__=='__main__':run()
