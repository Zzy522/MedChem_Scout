"""Validate shared PNG/CSV data, reference UIDs and structure arithmetic."""
import csv,json,hashlib
from pathlib import Path
from PIL import Image
R=Path(__file__).resolve().parents[1];O=R/'outputs/MedChemAgent_FINAL_20260917'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def rows(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def val(x):return '' if x is None else json.dumps(x,ensure_ascii=False,separators=(',',':')) if isinstance(x,(dict,list)) else str(x)
def main():
 figures=read(O/'figure_data.json');manifest=[]
 for name,f in figures.items():
  p=O/f['file'];c=O/f['csv'];im=Image.open(p);im.verify()
  got=rows(c);assert len(got)==len(f['rows']),(name,'row count')
  for a,b in zip(got,f['rows']):
   for k,v in b.items():
    actual=a[k]
    if isinstance(v,(int,float)) and not isinstance(v,bool):assert float(actual)==float(v),(name,k)
    else:assert actual==val(v),(name,k,actual,val(v))
  for q in [p,c]:manifest.append(dict(file=str(q.relative_to(O)),sha256=hashlib.sha256(q.read_bytes()).hexdigest(),bytes=q.stat().st_size))
 assert not list(O.rglob('*.pdf')) and not list(O.rglob('*.svg'))
 assert len(list(O.rglob('*.png')))==len(figures),'Orphan PNG'
 s=read(O/'structure_analysis.json')
 for r in s['stages']:
  assert r['tp']+r['fn']==r['n_gold'] and r['tp']+r['fp']==r['n_pred_scored']
  assert abs(r['f1']-2*r['tp']/(r['n_gold']+r['n_pred_scored']))<1e-12
 g=read(R/'outputs/GOLD_V5_REFERENCE_SCOPED_20260917/publication_input.json')
 uids=[]
 for f in g['files']:
  actual=rows(R/'outputs/GOLD_V5_REFERENCE_SCOPED_20260917'/f['file'])
  assert len(actual)==len(f['rows'])
  uids.extend(x['gold_record_uid'] for x in actual)
 assert len(uids)==len(set(uids))==g['metadata']['retained_records']
 activity=read(O/'activity_analysis.json');joint=read(O/'joint_analysis.json')
 assert len(activity['models'])==18 and len(activity['results'])==36
 assert activity.get('version')=='V6_LEGACY_DECISION_PRESERVING'
 old=read(R/'outputs/GOLD_FINAL_60_v3_20260917/audit/activity_rescore_18_arms.json')
 for label,m in activity['models'].items():
  assert {p['row_uid'] for p in m['predictions']}=={p['row_uid'] for p in old['models'][label]['predictions']}
 for r in activity['changes']:
  if r['change_reason'].startswith('UNCHANGED_LEGACY_'):assert r['old_status']==r['new_status']
 for r in activity['results']+joint['main_metrics']:
  assert r['tp']+r['fn']==r['n_gold'] and r['tp']+r['fp']==r['n_pred_scored']
  assert abs(r['f1']-2*r['tp']/(r['n_gold']+r['n_pred_scored']))<1e-12
 tasks=read(R/'outputs/GOLD_V4_REFERENCE_SCOPED_20260917/review_tasks.json')
 for t in tasks['tasks']:
  review=read(R/'outputs/GOLD_V4_REFERENCE_SCOPED_20260917/semantic_checkpoints'/(t['task_id']+'.json'))
  assert not review['decision']['gold_issues']
 assert len(figures)==(17 if (O/'additional_figure_data.json').exists() else 14)
 if (O/'additional_figure_data.json').exists():
  extra=read(O/'additional_figure_data.json')
  er=[r for r in extra['Figure_05_Supplement_sources']['rows'] if r['record_type']=='entity']
  bio=read(O/'biominer_precision_audit.json')
  recovered={system:{r['gold_entity_id'] for r in bio['assertions'] if r['system']==system and r['correct']} for system in ['MedChemAgent','BioMiner']}
  assert len(er)==len({r['gold_entity_id'] for r in er})==690
  assert {r['gold_entity_id'] for r in er}==recovered['MedChemAgent']-recovered['BioMiner']
  for r in extra['Figure_05_Supplement_sources']['rows']:
   if r['record_type']!='aggregate':continue
   selected=er
   for field in ['journal','source_category','first_correct_stage']:
    if field in r:selected=[e for e in selected if e[field]==r[field]]
   assert len(selected)==r['count']
  tt=extra['Figure_03_Supplement_transitions']['rows'];details=[r for r in tt if r['record_type']=='entity']
  assert len(details)==2037*5
  for r in tt:
   if r['record_type']=='aggregate':assert r['count']==sum(e['transition']==r['transition'] and e['outcome']==r['outcome'] for e in details)
  vv=extra['Figure_S11']['rows'];pp=[r for r in vv if r['record_type']=='paper']
  assert len(pp)==6*2*48
  base={r['article_uid'] for r in pp}
  for r in vv:
   if r['record_type']=='summary':assert {p['article_uid'] for p in pp if p['model']==r['model'] and p['task']==r['task']}==base
 status={'validation':'PASS','scope':'Figure/CSV correspondence, arithmetic, unique Gold UIDs, complete cached review; not a guarantee of source infallibility',
         'release_status':'READY_V6_STRICT_LEGACY_PROTOCOL_EXCLUDING_GSPT1','figures':len(figures),'gold_records':len(uids),'manifest':manifest}
 (O/'package_validation.json').write_text(json.dumps(status,ensure_ascii=False,indent=2),encoding='utf-8')
 print(json.dumps({k:v for k,v in status.items() if k!='manifest'},ensure_ascii=False))
if __name__=='__main__':main()
