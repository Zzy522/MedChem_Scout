"""Strict V6-compatible scoring of the routed arm, reusing frozen semantic decisions."""
from pathlib import Path
import sys,json,csv,collections,hashlib,argparse,copy
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R));sys.path.insert(0,str(R/'auxiliary_scripts'))
import evaluate_activity_gold as ev
from adjudicate_activity_semantics_llm import compact_record,make_batches,run_batch
from concurrent.futures import ThreadPoolExecutor,as_completed
O=R/'outputs/activity_pagescope_glm_20260918/evaluation';O.mkdir(exist_ok=True)
def read(p):return json.loads(Path(p).read_text(encoding='utf8'))
def save(p,d):p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf8')
def key(p):return (p['article_uid'],p['compound_key'],p['metric'])
def body(p):return tuple(ev.norm(p.get(k,'')) for k in ['target','metric','value','unit','cell','recruiter','context'])
def sig(p):return key(p)+body(p)
def met(tp,fp,ng):return dict(tp=tp,fp=fp,fn=ng-tp,n_gold=ng,n_pred_scored=tp+fp,precision=tp/(tp+fp) if tp+fp else 0,recall=tp/ng if ng else 0,f1=2*tp/(tp+fp+ng) if tp+fp+ng else 0)
def prepare():
 old=read(R/'outputs/MedChemAgent_FINAL_20260917/activity_analysis.json');base=old['models']['glm-5.3-flash__full'];gs=copy.deepcopy(base['gold']);gids={g['row_uid'] for g in gs};gb=collections.defaultdict(list)
 for g in gs:gb[key(g)].append(g)
 compounds={key(g)[:2] for g in gs};identities=collections.defaultdict(set);tokens=collections.defaultdict(set);cache=collections.defaultdict(list)
 for m in old['models'].values():
  for p in m['gold']+m['predictions']:
   if (p['article_uid'],p['compound_key']) in compounds:
    identities[p['article_uid'],ev.ident(p['compound_id']),ev.ident(p['compound_name'])].add(p['compound_key'])
    for f in ['compound_id','compound_name']:
     if ev.ident(p[f]):tokens[p['article_uid'],ev.ident(p[f])].add(p['compound_key'])
  for p in m['predictions']:cache[sig(p)].append(p)
 path=R/'outputs/activity_pagescope_glm_20260918/predictions.csv';ps=[]
 for i,raw in enumerate(ev.read_csv(path),2):
  p=ev.load_row(raw,raw['article_uid'],'P',i,path);aid=p['article_uid'];hit=identities[aid,ev.ident(p['compound_id']),ev.ident(p['compound_name'])]
  if len(hit)==1:ck=next(iter(hit))
  else:
   nh=tokens[aid,ev.ident(p['compound_name'])];ih=tokens[aid,ev.ident(p['compound_id'])]
   ck=next(iter(nh)) if len(nh)==1 else next(iter(ih)) if len(ih)==1 else 'PRED:'+(ev.ident(p['compound_name']) or ev.ident(p['compound_id']))
  p.update(compound_key=ck,status='',reason='',candidate_gold=[])
  if (aid,ck) not in compounds:p.update(status='UNSCORED',reason='OUTSIDE_GOLD_COMPOUND')
  else:
   matches=cache[sig(p)];states={m['v6_status'] for m in matches}
   edges={u for m in matches if m['v6_status']=='TP' for u in [m.get('gold_uid','')] if u in gids}
   if edges:p.update(candidate_gold=sorted(edges),reason='REUSED_FROZEN_EQUIVALENCE')
   elif states=={'UNSCORED'}:p.update(status='UNSCORED',reason='REUSED_FROZEN_UNSCORED')
   elif states=={'FP'} and all('DUPLICAT' not in (m.get('reason','')+m.get('v6_reason','')).upper() for m in matches):p.update(status='FP',reason='REUSED_FROZEN_NONMATCH')
   elif p['metric']=='target_only' and not gb[key(p)]:p.update(status='UNSCORED',reason='AUXILIARY_TARGET_ONLY')
   elif not gb[key(p)]:p.update(status='FP',reason='EXTRA_METRIC_NOT_IN_GOLD')
   else:
    eq=[g['row_uid'] for g in gb[key(p)] if body(p)==body(g) or (all(ev.norm(p.get(f,''))==ev.norm(g.get(f,'')) for f in ['target','cell','recruiter','context']) and ev.values_equal(p,g)[0])]
    if eq:p.update(candidate_gold=eq,reason='IDENTICAL_GOLD_FIELDS')
    else:p.update(status='PENDING',reason='NEW_OR_CONFLICTING_RECORD')
  ps.append(p)
 # Keep all records within an affected compound/metric group together for matching.
 # Cached positive edges remain reserved in final maximum matching; new reviews
 # assess equivalence to all Gold, not a changing subset of unclaimed records.
 groups=collections.defaultdict(list)
 for p in ps:
  if p['status']=='PENDING':groups[key(p)].append(p)
 byarticle=collections.defaultdict(list)
 for k,pp in groups.items():
  byarticle[k[0]].append(dict(group_id='|'.join(k),article_uid=k[0],compound_key=k[1],metric=k[2],predictions=[compact_record(p) for p in pp],gold=[compact_record(g) for g in gb[k]],allowed_pairs=[(p['row_uid'],g['row_uid']) for p in pp for g in gb[k]]))
 batches=make_batches(dict(byarticle),22000)
 payload=dict(gold=gs,predictions=ps,batches=batches,baseline_results=[r for r in old['results'] if r['model']=='glm-5.3-flash' and r['arm']=='full'])
 save(O/'prepared.json',payload)
 print(json.dumps(dict(predictions=len(ps),gold=len(gs),status=collections.Counter(p['status'] or 'CACHED_POSITIVE' for p in ps),reasons=collections.Counter(p['reason'] for p in ps),semantic_groups=len(groups),batches=len(batches)),ensure_ascii=False),flush=True)
 return payload
def finish(x):
 ps=x['predictions'];gs=x['gold'];idx={p['row_uid']:p for p in ps};decisions=[]
 for b in x['batches']:
  path=O/'semantic_checkpoints'/(b['article_uid']+'_'+str(b['batch_index']).zfill(3)+'.json')
  if not path.exists():raise RuntimeError('Missing semantic checkpoint: '+str(path))
  d=read(path)['decisions'];decisions.append(d)
  for m in d['matches']:idx[m['pred_uid']].update(status='',candidate_gold=[m['gold_uid']],reason=m['reason'])
  for m in d['unmatched_predictions']:idx[m['pred_uid']].update(status='FP',reason=m['reason'])
 supplemental=O/'conflict_decisions.json'
 if supplemental.exists():
  for d in read(supplemental)['decisions']:
   for m in d['matches']:idx[m['pred_uid']].update(status='',candidate_gold=[m['gold_uid']],reason=m['reason'])
   for m in d['unmatched_predictions']:idx[m['pred_uid']].update(status='FP',candidate_gold=[],reason=m['reason'])
 owners={}
 def match(p,seen):
  for u in p['candidate_gold']:
   if u in seen:continue
   seen.add(u)
   if u not in owners or match(idx[owners[u]],seen):owners[u]=p['row_uid'];return True
  return False
 for p in sorted(ps,key=lambda p:(p['reason']!='REUSED_FROZEN_EQUIVALENCE',p['row_uid'])):
  if p['candidate_gold']:match(p,set())
 usedpred={v:k for k,v in owners.items()}
 for p in ps:
  if p['candidate_gold']:p.update(status='TP' if p['row_uid'] in usedpred else 'FP',gold_uid=usedpred.get(p['row_uid'],''))
  assert p['status'] in ['TP','FP','UNSCORED']
 article=[];compound=[]
 for aid in sorted({g['article_uid'] for g in gs}):
  pp=[p for p in ps if p['article_uid']==aid];gg=[g for g in gs if g['article_uid']==aid]
  article.append(dict(article_uid=aid,task='activity_entry',**met(sum(p['status']=='TP' for p in pp),sum(p['status']=='FP' for p in pp),len(gg)),raw_predictions=len(pp),unscored=sum(p['status']=='UNSCORED' for p in pp)))
  cc=[]
  for ck in sorted({g['compound_key'] for g in gg}):
   gp=[g for g in gg if g['compound_key']==ck];cp=[p for p in pp if p['compound_key']==ck];submitted=any(p['status']!='UNSCORED' for p in cp);correct=all(g['row_uid'] in owners for g in gp) and not any(p['status']=='FP' for p in cp)
   c=dict(article_uid=aid,compound_key=ck,submitted=int(submitted),complete_correct=int(correct));cc.append(c);compound.append(c)
  tp=sum(c['complete_correct'] for c in cc);article.append(dict(article_uid=aid,task='activity_compound',**met(tp,sum(c['submitted'] for c in cc)-tp,len(cc))))
 metrics=[]
 for task in ['activity_entry','activity_compound']:
  aa=[r for r in article if r['task']==task];metrics.append(dict(arm='pagescope',task=task,**met(sum(r['tp'] for r in aa),sum(r['fp'] for r in aa),sum(r['n_gold'] for r in aa))))
 for r in x['baseline_results']:metrics.append({k:r[k] for k in ['task','tp','fp','fn','n_gold','n_pred_scored','precision','recall','f1']}|{'arm':'full_document'})
 save(O/'scored.json',dict(metrics=metrics,article_metrics=article,predictions=ps,compounds=compound,definition='V6 strict one-to-one complete record; frozen equivalent/nonmatch decisions reused; new records model-assisted, not source revalidation'))
 save(O/'export_tables.json',{'PRF_comparison.csv':metrics,'Article_PRF.csv':article,'Prediction_decisions.csv':[{k:p.get(k,'') for k in ['row_uid','article_uid','compound_key','metric','target','value','status','reason','gold_uid']} for p in ps]})
 print(json.dumps(metrics,ensure_ascii=False,indent=2))
def main():
 p=argparse.ArgumentParser();p.add_argument('--run',action='store_true');p.add_argument('--finish',action='store_true');p.add_argument('--conflict-review',action='store_true');p.add_argument('--workers',type=int,default=8);args=p.parse_args()
 if args.conflict_review:
  old=read(R/'outputs/MedChemAgent_FINAL_20260917/activity_analysis.json');x=read(O/'prepared.json');c=collections.defaultdict(list);base=collections.defaultdict(list)
  for label,m in old['models'].items():
   for p0 in m['predictions']:
    c[sig(p0)].append(p0)
    if label=='glm-5.3-flash__full':base[sig(p0)].append(p0)
  by=collections.defaultdict(list);audit=[]
  for p0 in x['predictions']:
   prior=c[sig(p0)]
   if len({z['v6_status'] for z in prior})<=1:continue
   bp=base[sig(p0)];audit.append(dict(pred_uid=p0['row_uid'],baseline_available=bool(bp),prior_statuses=sorted({z['v6_status'] for z in prior})))
   if bp and {z['v6_status'] for z in bp}=={'TP'}:continue
   gg=[g for g in x['gold'] if key(g)==key(p0)]
   by[p0['article_uid']].append(dict(group_id='|'.join(key(p0)),article_uid=p0['article_uid'],compound_key=p0['compound_key'],metric=p0['metric'],predictions=[compact_record(p0)],gold=[compact_record(g) for g in gg],allowed_pairs=[(p0['row_uid'],g['row_uid']) for g in gg]))
  batches=make_batches(dict(by),22000);from medchem_scout.config.settings import Settings
  cp=O/'conflict_checkpoints';cp.mkdir(exist_ok=True);ds=[];hh=hashlib.sha256(json.dumps(batches,sort_keys=True).encode()).hexdigest()
  for b in batches:ds.append(run_batch(b,cp,hh,Settings().llm_model_strong,0,False,'default','chat_completions','pagescope-strict-v1','')['decisions'])
  save(O/'conflict_decisions.json',dict(audit=audit,decisions=ds));print('Conflicting cache records reviewed:',len(batches));return
 if args.finish:return finish(read(O/'prepared.json'))
 x=prepare()
 if not args.run:return
 from medchem_scout.config.settings import Settings
 s=Settings();model=s.llm_model_strong;sha=hashlib.sha256((O/'prepared.json').read_bytes()).hexdigest();cp=O/'semantic_checkpoints';cp.mkdir(exist_ok=True);errs=[]
 print('Reviewer model: '+model,flush=True)
 with ThreadPoolExecutor(max_workers=args.workers) as pool:
  futures={pool.submit(run_batch,b,cp,sha,model,0,False,'default','chat_completions','pagescope-strict-v1',''):b for b in x['batches']}
  done=0
  for f in as_completed(futures):
   b=futures[f]
   try:f.result();done+=1;print(f'REVIEW {done}/{len(futures)} {b["article_uid"]}',flush=True)
   except Exception as e:errs.append(dict(article_uid=b['article_uid'],batch=b['batch_index'],error_type=type(e).__name__));print('FAILED '+b['article_uid']+' '+type(e).__name__,flush=True)
   save(O/'progress.json',dict(completed=done,total=len(futures),failures=errs))
 if errs:raise RuntimeError('Semantic reviews incomplete')
 finish(x)
if __name__=='__main__':main()
