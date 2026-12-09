"""Offline, versioned Gold adjudication. Never mutates frozen predictions or v2 Gold.

Chemistry calculations emit JSON intermediates; publish_gold_20260917.mjs exports
the reviewed tables. Explicit identity decisions are not inferred from SMILES.
"""
from pathlib import Path
import csv,json,hashlib,re,unicodedata,sys
from collections import defaultdict,Counter
from functools import lru_cache
from rdkit import Chem,rdBase,RDLogger
import numpy as np
RDLogger.DisableLog('rdApp.*')
ROOT=Path(__file__).resolve().parents[1]
OLD=ROOT/'outputs/GOLD_FINAL_60_v2'
OUT=ROOT/'outputs/GOLD_RECONCILIATION_20260917'
OUT.mkdir(exist_ok=True)
def read(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def norm(s):return re.sub(r'\s+','',unicodedata.normalize('NFKC',str(s or '')).lower()).replace('−','-').replace('–','-')
def aid(r):
 m=re.fullmatch(r'(EJMC|JMC)(Agonist|Degrader|Inhibitor)',r['dataset'])
 return f'{m[1]}_{m[2].upper()}_{int(r["sample_id"]):02d}'
@lru_cache(None)
def canon(s,stereo=True):
 m=Chem.MolFromSmiles(s) if s else None
 return Chem.MolToSmiles(m,isomericSmiles=stereo) if m else ''
def labels(r):return {norm(x) for k in ['compound_id','compound_name','adjudicated_aliases'] for x in r.get(k,'').split(' | ') if norm(x)}
def exact(s):return re.sub(r'\s+','',unicodedata.normalize('NFKC',str(s or ''))).replace('−','-').replace('–','-')
def exactlabels(r):return {exact(x) for k in ['compound_id','compound_name','adjudicated_aliases'] for x in r.get(k,'').split(' | ') if exact(x)}
original=read(OLD/'structure/SMILES_GOLD_FINAL.csv')
source={};inputs={};changes=[]
for r in original:
 p=Path(r['source_gold_file'])
 if p.is_file() and p not in source:
  source[p]=read(p);inputs[str(p)]=sha(p)
def source_rows(ds,sid,cid):
 result=[]
 for p,rr in source.items():
  if p.parent.parent.name!=ds:continue
  result += [(p,i,r) for i,r in enumerate(rr,2) if r.get('sample_id')==str(sid) and norm(r['compound_id'])==norm(cid)]
 return result
def create(base,cid,name='',aliases='',policy='stereo_sensitive'):
 rr=source_rows(base['dataset'],base['sample_id'],cid)
 assert rr,(base['dataset'],base['sample_id'],cid)
 effective=[r.get('Tentative校核 如果错误则标注正确SMILES','').strip() or r.get('smiles','') for _,_,r in rr]
 canonical={canon(s) for s in effective}
 assert len(canonical)==1 and '' not in canonical,(cid,effective)
 row=dict(base,compound_id=cid,compound_name=name,smiles=effective[0],
  canonical_isomeric_smiles=next(iter(canonical)),canonical_connectivity_smiles=canon(effective[0],False),
  duplicate_compound_ids=cid,duplicate_compound_names=name,adjudicated_aliases=aliases,
  source_row_numbers=' | '.join(str(i) for _,i,_ in rr),dedup_source_row_count=str(len(rr)),
  gold_structure_status='rdkit_valid',structure_evaluation_policy=policy,
  gold_v3_decision='USER_ADJUDICATED_20260917',gold_correction_applied='USER_CONFIRMED_CURRENT_SOURCE',
  source_gold_file=str(rr[0][0]))
 changes.append(dict(article_uid=aid(row),compound_id=cid,old_primary_id=base['compound_id'],
  old_smiles=base['smiles'],new_smiles=row['smiles'],connectivity_changed=canon(base['smiles'],False)!=canon(row['smiles'],False),
  isomeric_changed=canon(base['smiles'])!=canon(row['smiles']),policy=policy,source_rows=row['source_row_numbers']))
 return row
replacements={
 ('JMCAgonist','1','ZSA-215'):[('ZSA-215','','','stereo_sensitive'),('ZSA-213','','','stereo_sensitive')],
 ('JMCAgonist','3','D49aa'):[('D49','','','stereo_sensitive')],
 ('JMCAgonist','3','D50'):[('D50','','','stereo_sensitive'),('D55','','','stereo_sensitive')],
 ('JMCAgonist','3','D68'):[('D68','','','stereo_sensitive'),('D71','','','stereo_sensitive')],
 ('JMCAgonist','25','23a'):[('23a','','','connectivity_only'),('23b','','','connectivity_only')],
 ('JMCInhibitor','12','9'):[('9','','','stereo_sensitive'),('(R)-9','','','connectivity_only')],
 ('JMCInhibitor','32','13'):[('13','','','stereo_sensitive'),('14','','','connectivity_only')],
 ('JMCDegrader','6','ERD-12310B'):[('46','ERD-12310B','ERD-12310B','stereo_sensitive')],
 ('JMCDegrader','10','LLC0424'):[('10l','LLC0424','LLC0424','stereo_sensitive')],
 ('EJMCInhibitor','2','10'):[('10','Y02','Y02','stereo_sensitive')],
}
new=[];touched=set()
for r in original:
 k=(r['dataset'],r['sample_id'],r['compound_id'])
 if k in replacements:
  new.extend(create(r,*v) for v in replacements[k]);touched.add(k)
 else:
  n=dict(r,adjudicated_aliases='',structure_evaluation_policy='stereo_sensitive',gold_v3_decision='UNCHANGED_FROM_V2')
  if k==('EJMCDegrader','5','P-SETDB1-4'):
   n.update(gold_structure_status='activity_only_no_structure',structure_evaluation_policy='not_scored',gold_v3_decision='USER_CONFIRMED_ACTIVITY_ONLY')
  new.append(n)
assert touched==set(replacements),(set(replacements)-touched)
# Danuglipron remains an explicit pending decision until the current source
# inconsistency is resolved. Do not silently choose between three graphs.
decpath=OUT/'adjudication.json'
dec=json.loads(decpath.read_text(encoding='utf-8')) if decpath.exists() else {}
pending=[]
if dec.get('danuglipron'):
 template=next(r for r in original if r['dataset']=='JMCAgonist' and r['sample_id']=='23')
 historical_exclusions=read(OLD/'audit/final_structure_exclusions.csv')
 for cid,name in [('1','Danuglipron'),('3','')]:
  prior=next(r for r in historical_exclusions if r['compound_id']==('Danuglipron' if cid=='1' else '3'))
  base=dict(template,**prior)
  n=create(base,cid,name,'Danuglipron' if cid=='1' else '')
  s=dec['danuglipron'][cid]
  assert canon(s)
  n.update(smiles=s,canonical_isomeric_smiles=canon(s),canonical_connectivity_smiles=canon(s,False),gold_v3_decision='USER_EXPLICIT_DANUGLIPRON_ADJUDICATION')
  new.append(n)
else:pending.append('JMC_AGONIST_23: final SMILES for separate entities 1/Danuglipron and 3 require clarification')
for r in new:r['gold_entity_id']=aid(r)+':'+exact(r['compound_id'] or r['compound_name'])
for r in new:
 if r['gold_entity_id']=='JMC_INHIBITOR_12:(R)-9':
  r['stereochemistry_limit']='Current corrected source SMILES is canonically identical to 9; axial/R stereochemistry is not encoded. Keep independent paper entity; do not claim stereochemical recovery.'
# Extend the audit to the development set using explicit source evidence.
dev_source=Path('D:/Work/YJS/Agent/Test_pdf/All_in_output/boosttable/JMCDegrader/7/main_parse_layout_output.json')
dev_layout=json.loads(dev_source.read_text(encoding='utf-8'))
evidence=next(b for b in dev_layout['layout_blocks'] if '<td>7 (SD-36)</td>' in b.get('text',''))
for r in new:
 if r['gold_entity_id']=='JMC_DEGRADER_07:SD-36':
  r.update(adjudicated_aliases='7',gold_v3_decision='SOURCE_TABLE_CONFIRMED_ALIAS',identity_evidence=f'{dev_source}; page_index={evidence["page_index"]}; 7 (SD-36)')
author_csv=Path('D:/Work/YJS/Agent/Test_pdf/All_in_output/JMCInhibitor/11/jm1c01688_si_002.csv')
with author_csv.open(encoding='cp1252',newline='') as f:author_rows=list(csv.DictReader(f))
for r in new:
 if r['gold_entity_id'] in ['JMC_INHIBITOR_11:10','JMC_INHIBITOR_11:11','JMC_INHIBITOR_11:12']:
  ar=next(x for x in author_rows if x['ID']==r['compound_id'])
  assert canon(ar['SMILES'])==canon(r['smiles'])
  r.update(gold_structure_status='rdkit_valid',independent_verification_status='MATCHES_ORIGINAL_AUTHOR_SI_CSV_GRAPH; NOT_GRAPHIC_REVALIDATION',
   gold_v3_decision='ORIGINAL_AUTHOR_CSV_CROSSCHECK',identity_evidence=str(author_csv))
inputs[str(author_csv)]=sha(author_csv);inputs[str(dev_source)]=sha(dev_source)
bad={'','unassigned','unknown','n/a','na','none','null','nan'}
unassigned=[r for r in new if norm(r['compound_id']) in bad and norm(r['compound_name']) in bad]
new=[r for r in new if r not in unassigned]
collisions=[(k,v) for k,v in Counter(r['gold_entity_id'] for r in new).items() if v>1]
assert not collisions,collisions
assert not any(norm(r['compound_id'])=='d49aa' for r in new)
for r in new:
 if r['gold_structure_status']=='rdkit_valid':assert canon(r['smiles']),r['gold_entity_id']
# Trace all 60 activity files, preserving values and row identifiers byte-for-byte.
sys.path.insert(0,str(ROOT/'auxiliary_scripts'))
import evaluate_activity_gold as activity
activity_registry=[];activity_hashes=[]
for p in sorted((OLD/'activity').rglob('*.csv')):
 article=re.match(r'((?:EJMC|JMC)_[A-Z]+_\d+)',p.stem)[1]
 rr=[activity.load_row(r,article,'G',i,p) for i,r in enumerate(read(p),2)]
 activity.alias_map(rr,[])
 for key in sorted({r['compound_key'] for r in rr}):
  group=[r for r in rr if r['compound_key']==key]
  ls={exact(r[k]) for r in group for k in ['compound_id','compound_name'] if r[k]}
  candidates=[s for s in new if aid(s)==article and exactlabels(s)&ls]
  if not candidates:
   candidates=[s for s in new if aid(s)==article and labels(s)&{norm(x) for x in ls}]
  valid=[s for s in candidates if canon(s['smiles'])]
  scope='STRUCTURE_AND_ACTIVITY' if len(valid)==1 else 'ACTIVITY_ONLY_CONFIRMED' if article=='EJMC_DEGRADER_05' and norm(key)=='p-setdb1-4' else 'PENDING_STRUCTURE' if article=='JMC_AGONIST_23' and not dec.get('danuglipron') else 'UNRESOLVED'
  activity_registry.append(dict(article_uid=article,compound_key=key,gold_activity_rows=len(group),scope=scope,
   gold_entity_id=valid[0]['gold_entity_id'] if len(valid)==1 else '',candidate_count=len(valid),labels=' | '.join(sorted(ls))))
 activity_hashes.append(dict(file=str(p.relative_to(OLD)),rows=len(rr),sha256=sha(p)))
unresolved=[r for r in activity_registry if r['scope']=='UNRESOLVED']
pending.extend(f"{r['article_uid']}/{r['compound_key']}: {r['candidate_count']} candidate structures" for r in unresolved)
# Verify frozen activity scoring inputs for all six models and three arms.
checks=[];amodels=[];prediction_identity_watch=[]
for base in ['activity_ablation_cross_model_full','activity_ablation_extended_models_20260910']:
 for d in sorted((ROOT/'outputs'/base/'evaluation_final').iterdir()):
  if not d.is_dir():continue
  model,arm=d.name.split('__')
  manifest=read(d/'input_manifest.csv')
  for r in manifest:
   for side in ['gold','prediction']:
    same=sha(r[side+'_path'])==r[side+'_sha256']
    checks.append(dict(model=model,arm=arm,article_uid=r['article_uid'],side=side,unchanged=same))
  ps=read(d/'prediction_audit.csv');gs=read(d/'gold_audit.csv');cs=read(d/'compound_audit.csv')
  tp=sum(p['status']=='TP' for p in ps);fp=sum(p['status']=='FP' for p in ps);fn=sum(g['status']=='FN' for g in gs)
  correct=sum(c['complete_correct']=='1' for c in cs);ng=sum(c['in_gold']=='1' for c in cs)
  npred=len({(p['article_uid'],p['compound_key']) for p in ps if p['status'] in ['TP','FP']})
  amodels.append(dict(model=model,arm=arm,articles=len(manifest),tp=tp,fp=fp,fn=fn,precision=tp/(tp+fp),recall=tp/(tp+fn),f1=2*tp/(2*tp+fp+fn),gold_compounds=ng,pred_compounds=npred,complete_correct=correct,compound_f1=2*correct/(ng+npred),audit_source=str(d)))
  for p in ps:
   if p['article_uid'] in ['JMC_AGONIST_23','EJMC_INHIBITOR_02','JMC_DEGRADER_06','JMC_DEGRADER_10'] and p['compound_key'].startswith('PRED:'):
    prediction_identity_watch.append(dict(model=model,arm=arm,**p))
assert len(amodels)==18
# Check whether newly adjudicated aliases would move any prediction to a
# different activity entity. A nonempty result requires activity rescoring.
alias_effects=[]
areg={(r['article_uid'],r['compound_key']):r for r in activity_registry}
sindex={r['gold_entity_id']:r for r in new}
target_articles={aid(r) for r in new if r['gold_v3_decision']!='UNCHANGED_FROM_V2'}
for base in ['activity_ablation_cross_model_full','activity_ablation_extended_models_20260910']:
 for d in sorted((ROOT/'outputs'/base/'evaluation_final').iterdir()):
  if not d.is_dir():continue
  for p in read(d/'prediction_audit.csv'):
   if p['article_uid'] not in target_articles:continue
   pl={norm(p[k]) for k in ['compound_id','compound_name'] if p[k]}
   hits={r['compound_key'] for r in activity_registry if r['article_uid']==p['article_uid'] and r['gold_entity_id'] and labels(sindex[r['gold_entity_id']])&pl}
   if len(hits)==1 and next(iter(hits))!=p['compound_key']:
    alias_effects.append(dict(model_arm=d.name,row_uid=p['row_uid'],old_key=p['compound_key'],new_key=next(iter(hits)),status=p['status']))
payload=dict(structure=new,excluded_unassigned=unassigned,changes=changes,activity_registry=activity_registry,activity_hashes=activity_hashes,
 activity_checks=checks,activity_metrics=amodels,prediction_identity_watch=prediction_identity_watch,
 alias_effects=alias_effects,
 metadata=dict(status='PENDING' if pending else 'ADJUDICATED',pending=pending,rdkit_version=rdBase.rdkitVersion,
 structure_rows=len(new),structure_status_counts=dict(Counter(r['gold_structure_status'] for r in new)),
 activity_files=len(activity_hashes),activity_rows=sum(r['rows'] for r in activity_hashes),activity_entities=len(activity_registry),
 activity_scopes=dict(Counter(r['scope'] for r in activity_registry)),activity_inputs_unchanged=all(r['unchanged'] for r in checks),broad_alias_candidates_not_applied=len(alias_effects),input_hashes=inputs))
(OUT/'reconciliation.json').write_text(json.dumps(payload,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(payload['metadata'],ensure_ascii=False,indent=2))
print('UNKNOWN_PREDICTION_IDENTITIES',len(prediction_identity_watch))
