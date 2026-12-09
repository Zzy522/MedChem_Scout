"""Rescore frozen predictions with explicit 20260917 Gold identity adjudications."""
from pathlib import Path
import json,csv,sys,copy
from collections import defaultdict,Counter
import numpy as np
from rdkit import Chem,RDLogger
RDLogger.DisableLog('rdApp.*')
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs/GOLD_RECONCILIATION_20260917'
sys.path.insert(0,str(ROOT/'auxiliary_scripts'))
import evaluate_activity_gold as ev
def read(p):return ev.read_csv(p)
data=json.loads((OUT/'reconciliation.json').read_text(encoding='utf-8'))
aliases={'JMC_AGONIST_23':{'1':'danuglipron','danuglipron':'danuglipron'},
 'JMC_DEGRADER_06':{'46':'46','erd-12310b':'46'},
 'JMC_DEGRADER_10':{'10l':'10l','llc0424':'10l'},
 'EJMC_INHIBITOR_02':{'10':'y02','y02':'y02'}}
results=[];pending=[];changes=[];updated={}
reviewfile=OUT/'new_activity_pair_decisions.json'
review=json.loads(reviewfile.read_text(encoding='utf-8')) if reviewfile.exists() else {}
def score_compounds(ps,gs):
 out=[]
 for key in sorted({(r['article_uid'],r['compound_key']) for r in ps+gs}):
  pp=[p for p in ps if (p['article_uid'],p['compound_key'])==key];gg=[g for g in gs if (g['article_uid'],g['compound_key'])==key]
  missing=any(g['status']=='FN' and g['missing_cause']!='ERROR_REPLACEMENT' for g in gg) or any(p['has_missing'] for p in pp)
  error=any(p['has_error'] for p in pp);unresolved=any(p['status']=='PENDING_SEMANTIC' for p in pp)
  complete=bool(gg) and all(g['status']=='TP' for g in gg) and not error and not unresolved
  status='PREDICTION_ONLY' if not gg else 'MISSING_AND_ERROR' if missing and error else 'MISSING_ONLY' if missing else 'ERROR_ONLY' if error else 'PENDING_GOLD_COVERAGE' if unresolved else 'COMPLETE_CORRECT'
  out.append(dict(article_uid=key[0],compound_key=key[1],in_gold=int(bool(gg)),gold_rows=len(gg),pred_rows=len(pp),
   tp=sum(p['status']=='TP' for p in pp),fp=sum(p['status']=='FP' for p in pp),fn=sum(g['status']=='FN' for g in gg),
   has_missing=int(missing),has_error=int(error),has_unresolved_relation=int(unresolved),complete_correct=int(complete),status=status))
 return out
def metric(tp,npred,ng):
 assert 0<=tp<=min(npred,ng),(tp,npred,ng)
 return dict(n_gold=ng,n_pred_scored=npred,tp=tp,fp=npred-tp,fn=ng-tp,precision=tp/npred if npred else 0,recall=tp/ng if ng else 0,f1=2*tp/(npred+ng) if npred+ng else 0)
for old in data['activity_metrics']:
 model,arm=old['model'],old['arm'];label=model+'__'+arm;d=Path(old['audit_source'])
 records=json.loads((d/'normalized_records.json').read_text(encoding='utf-8'))
 ps=records['predictions'];gs=records['gold']
 moved=[]
 for p in ps:
  if p['article_uid'] not in aliases:continue
  known=aliases[p['article_uid']]
  hits={known[ev.ident(p[k])] for k in ['compound_id','compound_name'] if ev.ident(p[k]) in known}
  if len(hits)!=1:continue
  ck=next(iter(hits))
  if p['compound_key']==ck:continue
  # Do not override a conflicting identity already grounded in activity Gold.
  if not p['compound_key'].startswith('PRED:'):continue
  before=copy.deepcopy(p);p['compound_key']=ck
  candidates=[g for g in gs if g['article_uid']==p['article_uid'] and g['compound_key']==ck and g['metric']==p['metric'] and g['status']!='TP']
  matched=False
  for g in candidates:
   eq,reason=ev.values_equal(p,g)
   if eq and ev.contexts_compatible(p,g):
    p.update(status='TP',gold_uid=g['row_uid'],reason='ADJUDICATED_ALIAS_'+reason,has_error=0,has_missing=0)
    g.update(status='TP',pred_uid=p['row_uid'],reason=p['reason'],missing_cause='');matched=True;break
  if not matched and candidates:
   rk=label+'|'+p['row_uid']
   decision=review.get(rk)
   if decision:
    if decision['verdict']=='CORRECT':
     g=next(g for g in candidates if g['row_uid']==decision['gold_uid'])
     assert not g.get('pred_uid'),(rk,g['row_uid'])
     p.update(status='TP',gold_uid=g['row_uid'],reason=decision['reason'],has_error=0,has_missing=0)
     g.update(status='TP',pred_uid=p['row_uid'],reason=decision['reason'],missing_cause='')
    else:
     p.update(reason=decision['reason'],has_error=1,has_missing=int(decision.get('has_missing',False)))
     if decision.get('gold_uid'):
      g=next(g for g in candidates if g['row_uid']==decision['gold_uid'])
      if not g.get('pred_uid'):
       p['gold_uid']=g['row_uid']
       g.update(pred_uid=p['row_uid'],reason=decision['reason'],missing_cause='PARTIAL_OMISSION' if p['has_missing'] else 'ERROR_REPLACEMENT')
   else:
    pending.append(dict(key=rk,prediction={k:p[k] for k in ['row_uid','compound_id','compound_name','metric','value','unit','target','cell','recruiter','context']},gold=[{k:g[k] for k in ['row_uid','metric','value','unit','target','cell','recruiter','context']} for g in candidates]))
  moved.append(dict(model=model,arm=arm,row_uid=p['row_uid'],old_key=before['compound_key'],new_key=ck,old_status=before['status'],new_status=p['status'],gold_uid=p.get('gold_uid',''),reason=p['reason']))
 cs=score_compounds(ps,gs)
 # Verify unchanged compound classifications before accepting recomputation.
 untouched={c['compound_key'] for c in read(d/'compound_audit.csv') if c['article_uid'] not in aliases}
 oldcs={(c['article_uid'],c['compound_key']):c for c in read(d/'compound_audit.csv')}
 for c in cs:
  if c['article_uid'] not in aliases:
   orig=oldcs[c['article_uid'],c['compound_key']]
   assert int(orig['complete_correct'])==c['complete_correct'],(label,orig,c)
 perarticle=[]
 for article in sorted({g['article_uid'] for g in gs}):
  pp=[p for p in ps if p['article_uid']==article];gg=[g for g in gs if g['article_uid']==article];cc=[c for c in cs if c['article_uid']==article]
  perarticle.append(dict(article_uid=article,task='activity_entry',**metric(sum(p['status']=='TP' for p in pp),sum(p['status'] in ['TP','FP'] for p in pp),len(gg))))
  perarticle.append(dict(article_uid=article,task='activity_compound',**metric(sum(c['complete_correct'] for c in cc),len({p['compound_key'] for p in pp if p['status'] in ['TP','FP']}),sum(c['in_gold'] for c in cc))))
 updated[label]=dict(predictions=ps,gold=gs,compounds=cs,article_metrics=perarticle)
 for task in ['activity_entry','activity_compound']:
  aa=[r for r in perarticle if r['task']==task]
  results.append(dict(model=model,arm=arm,task=task,**metric(sum(r['tp'] for r in aa),sum(r['n_pred_scored'] for r in aa),sum(r['n_gold'] for r in aa))))
 changes+=moved
(OUT/'activity_rescore.json').write_text(json.dumps(dict(results=results,changes=changes,pending=pending,models=updated),ensure_ascii=False),encoding='utf-8')
(OUT/'activity_pending.json').write_text(json.dumps(pending,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(moved=len(changes),status_changes=sum(r['old_status']!=r['new_status'] for r in changes),pending=len(pending),glm=[r for r in results if r['model']=='glm-5.3-flash' and r['arm']=='full']),ensure_ascii=False,indent=2))
