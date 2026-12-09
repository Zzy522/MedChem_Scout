"""Prespecified audit positions, not a further selection algorithm."""
import json
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import Draw
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'outputs/fullkb_top15_20261016'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def main():
 rows=read(OUT/'all_assessments.json');lookup={r['candidate_id']:r for t in ['nlrp3','gspt1'] for r in map(json.loads,(OUT/f'common/{t}_candidates.jsonl').read_text(encoding='utf-8').splitlines())}
 samples=[]
 for t in ['nlrp3','gspt1']:
  lib=read(OUT/f'common/{t}_complete_kb.json');ev={}
  for k in ['quantitative_data','design_knowledge','article_context','evidence']:
   for x in lib[k]:ev[x.get('statement_id') or x.get('observation_id') or x.get('evidence_id')]=x
  def nested(x):
   if isinstance(x,dict):
    id=x.get('statement_id') or x.get('observation_id') or x.get('evidence_id')
    if isinstance(id,str):ev.setdefault(id,x)
    for v in x.values():nested(v)
   elif isinstance(x,list):
    for v in x:nested(v)
  nested(lib)
  rr=sorted([r for r in rows if r['target']==t and r['reviewer']=='R1' and r['priority_rank'] in [1,15]],key=lambda r:(r['pool_id'],r['priority_rank']))
  for r in rr:samples.append({**r,'smiles':lookup[r['candidate_id']]['smiles'],'cited_records':{id:ev[id] for id in r['evidence_ids']}})
  fd=OUT/'figures';fd.mkdir(exist_ok=True)
  labels=[f"{r['candidate_id']} | {r['method']} {r['branch']} #{r['priority_rank']} | recommend={r['recommend_unconstrained']}" for r in rr]
  Draw.MolsToGridImage([Chem.MolFromSmiles(lookup[r['candidate_id']]['smiles']) for r in rr],molsPerRow=2,subImgSize=(650,340),legends=labels).save(str(fd/f'audit_R1_{t}.png'))
 (OUT/'audit_samples.json').write_text(json.dumps(samples,ensure_ascii=False,indent=2),encoding='utf-8')
 print('R1 rank1/rank15 audit: 16 judgments and two structure montages; no selection changed.')
if __name__=='__main__':main()
