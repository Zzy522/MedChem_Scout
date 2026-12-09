"""Audit prediction identity coverage before adding precision/F1 to recall plots."""
import csv,json,re,unicodedata
from pathlib import Path
from collections import defaultdict,Counter
from functools import lru_cache
from rdkit import Chem,RDLogger
RDLogger.DisableLog('rdApp.*')
R=Path(__file__).resolve().parents[1];O=R/'outputs/MedChemAgent_FINAL_20260917'
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def aliases(*values):
 out=set()
 for value in values:
  for v in re.split(r'[|;]',str(value or '')):
   x=unicodedata.normalize('NFKC',v).strip().lower().replace('−','-').replace('–','-').replace('‑','-')
   x=re.sub(r'\s+',' ',x);x=re.sub(r'^(?:compound|compd|cmpd)\s*[:#.-]?\s*','',x)
   if x and x not in {'nan','none','null','n/a','na','unknown','unassigned'}:out.add(x)
 return out
@lru_cache(None)
def can(s,stereo=True):
 m=Chem.MolFromSmiles(s) if s else None
 return Chem.MolToSmiles(m,isomericSmiles=stereo) if m else ''
data=json.loads((R/'outputs/GOLD_RECONCILIATION_20260917/reconciliation.json').read_text(encoding='utf-8'))
test={r['article_uid'] for r in read(R/'outputs/benchmark_release_20260907/split_manifest.csv') if r['split']=='test'}
broot=R/'outputs/MedChemAgent_manuscript_complete_20260910/03_data/biominer_comparison/audit_and_sources'
mapping={(r['article_uid'],r['old_compound_key']):r['new_compound_key'] for r in read(R/'outputs/MedChemAgent_v4f_GLM_full_20260912/reference_key_mapping.csv')}
legacy=[r for r in read(broot/'active_gold_entity_registry.csv') if r['split']=='test' and r['gold_structure_scorable']=='True']
leglabels={(r['article_uid'],mapping.get((r['article_uid'],r['compound_key']),r['compound_key'])):aliases(r['gold_label_aliases_normalized']) for r in legacy}
gindex={r['gold_entity_id']:r for r in data['structure']};gold={};byarticle=defaultdict(list)
for reg in data['activity_registry']:
 aid=reg['article_uid']
 if aid not in test or reg['scope']!='STRUCTURE_AND_ACTIVITY':continue
 g=gindex[reg['gold_entity_id']]
 label=aliases(g['compound_id'],g['compound_name'],g['adjudicated_aliases'],reg['compound_key'],reg['labels'])|leglabels.get((aid,reg['compound_key']),set())
 row={**g,'article_uid':aid,'aliases':label};gold[g['gold_entity_id']]=row;byarticle[aid].append(row)
audit=[];metrics=[];assertions=[]
for system,filename in [('MedChemAgent','medchem_prediction_entities.csv'),('BioMiner','biominer_prediction_entities.csv')]:
 for p in read(broot/filename):
  aid=p['article_uid']
  if aid not in test:continue
  matched=[g for g in byarticle[aid] if aliases(p['label_aliases_normalized'])&g['aliases']]
  status='OUTSIDE_REFERENCE' if not matched else 'AMBIGUOUS_IDENTITY' if len(matched)>1 else 'ALIGNED'
  uid=matched[0]['gold_entity_id'] if len(matched)==1 else ''
  stereo=len(matched)!=1 or matched[0]['structure_evaluation_policy']!='connectivity_only'
  graph=can(p['smiles'],stereo)
  audit.append(dict(system=system,article_uid=aid,prediction_uid=p['prediction_uid'],predicted_label=p['predicted_label'],gold_entity_id=uid,candidate_gold_ids=' | '.join(g['gold_entity_id'] for g in matched),status=status,canonical_smiles=graph,has_structure=int(bool(p['smiles'])),correct=int(status=='ALIGNED' and bool(graph) and graph==can(matched[0]['smiles'],stereo))))
  # A multi-label output asserts its submitted structure for every explicit
  # label. Expand all matched identities; never select a label using Gold's
  # structure. Both systems use the identical expansion/deduplication rule.
  for g in matched:
   st=g['structure_evaluation_policy']!='connectivity_only';cg=can(p['smiles'],st)
   if p['smiles']:assertions.append(dict(system=system,article_uid=aid,prediction_uid=p['prediction_uid'],gold_entity_id=g['gold_entity_id'],canonical_smiles=cg,correct=int(bool(cg) and cg==can(g['smiles'],st)),multi_label=int(len(matched)>1)))
 for journal in ['ALL','JMC','EJMC']:
  rr=[r for r in audit if r['system']==system and (journal=='ALL' or r['article_uid'].startswith(journal+'_'))]
  claims=[r for r in assertions if r['system']==system and (journal=='ALL' or r['article_uid'].startswith(journal+'_'))]
  pairs={(r['gold_entity_id'],r['canonical_smiles'] or 'INVALID'):r for r in claims}
  ng=sum(journal=='ALL' or g['article_uid'].startswith(journal+'_') for g in gold.values())
  tp=sum(r['correct'] for r in pairs.values());fp=len(pairs)-tp;amb=sum(r['status']=='AMBIGUOUS_IDENTITY' for r in rr)
  metrics.append(dict(system=system,journal=journal,n_gold=ng,raw_prediction_rows=len(rr),outside_reference_rows=sum(r['status']=='OUTSIDE_REFERENCE' for r in rr),multi_identity_rows=amb,deduplicated_aligned_structure_pairs=len(pairs),tp=tp,fp=fp,fn=ng-tp,precision=tp/len(pairs) if pairs else None,recall=tp/ng,f1=2*tp/(len(pairs)+ng),status='GOLD_SCOPED_STRUCTURE_PAIR_METRICS',definition='Explicit multiple identifiers expanded to identity-structure assertions; unique (Gold entity, submitted structure) pairs; duplicate identical outputs collapsed; outside-reference unscored.'))
baseline=json.loads((R/'outputs/GOLD_RECONCILIATION_20260917/structure_joint_rescore.json').read_text(encoding='utf-8'))
for r in metrics:
 if r['journal']=='ALL':assert r['tp']==next(x['recovered'] for x in baseline['biominer_summary'] if x['system']==r['system'] and x['policy']=='adjudicated_policy')
(O/'biominer_precision_audit.json').write_text(json.dumps(dict(metrics=metrics,predictions=audit,assertions=assertions),ensure_ascii=False),encoding='utf-8')
print(json.dumps(metrics,ensure_ascii=False,indent=2))
