"""Freeze complete curated libraries and source-blinded pools for direct review."""
import json,hashlib,random,shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs/fullkb_top15_20261016'
SRC=ROOT/'outputs/design_F0_20261016/integrated'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def write(p,d):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 assert not OUT.exists(),'New version required; never overwrite review inputs.'
 common=OUT/'common';common.mkdir(parents=True)
 rows={};pools=[];hashes={};counts={}
 for target in ['nlrp3','gspt1']:
  p=ROOT/f'outputs/curated_design_20261015/{target}/library/curated_knowledge.json'
  d=read(p);hashes[str(p)]=sha(p);shutil.copy2(p,common/f'{target}_complete_kb.json')
  counts[target]={k:len(d[k]) for k in ['compounds','quantitative_data','design_knowledge','article_context','articles','evidence']}
  for method in ['F0','F']:
   for name in ['initial_results.json','full_results.json','generation.json','calculated.json']:
    p=SRC/target/method/name;hashes[str(p)]=sha(p)
   for branch,rr in read(SRC/target/method/'initial_results.json').items():
    if branch not in ['novelty','activity']:continue
    assert len(rr)==50
    pools.append({'target':target,'method':method,'branch':branch,'keys':[(target,r['smiles']) for r in rr]})
    for r in rr:rows[(target,r['smiles'])]=r
 # Preserve every file of the preceding independent study, not only the lists.
 old=ROOT/'outputs/independent_selection_20261016'
 for p in old.rglob('*'):
  if p.is_file():hashes[str(p)]=sha(p)
 keys=sorted(rows);random.Random(26101641).shuffle(keys);ids={k:f'X{i:04d}' for i,k in enumerate(keys,1)}
 random.Random(26101642).shuffle(pools)
 for i,p in enumerate(pools,1):p['pool_id']=f'Q{i:02d}';p['ids']=[ids[k] for k in p.pop('keys')]
 mapping={'candidates':{ids[k]:{'target':k[0],'smiles':k[1],'source_id':rows[k]['id']} for k in keys},'pools':pools}
 write(OUT/'private/source_mapping.json',mapping)
 for target in ['nlrp3','gspt1']:
  cc=[]
  for k in keys:
   if k[0]!=target:continue
   r=rows[k];cc.append({'candidate_id':ids[k],'target':target,'smiles':r['smiles'],'properties':r['properties'],'SA':r['sa_score'],'alerts':r['alerts'],'nearest_references':[{'molecule_id':n['molecule_id'],'similarity':n['similarity']} for n in r['nearest_known'][:4]],'reference_new_scaffold':not r['scaffold_known']})
  (common/f'{target}_candidates.jsonl').write_text('\n'.join(json.dumps(r,ensure_ascii=False) for r in cc)+'\n',encoding='utf-8')
 instructions='''# Full-KB fixed-budget independent review
You are a source-blinded medicinal-chemistry reviewer. Do not infer or seek the generator. Your only project inputs are this instruction file, both complete KB JSONs, both candidate JSONLs, and your own pools.json. No original chats, previous studies, mappings, other reviewers, web, external LLM/API, or additional agents. Write only inside your assigned reviewer directory. Parent messages must be process-only until final handoff.

The KB files are byte-identical complete curated libraries: no retrieval cap or removal of scientific records. Read BOTH target libraries' entire compounds, quantitative_data, design_knowledge and article_context collections, preserving all chemical structures, assay conditions, endpoints, statements/design summaries, negative results and source associations. Read article metadata for context. The complete evidence/quote collections and provenance are also supplied; inspect relevant linked source quotes when needed and record exactly which were consulted. You do not need to reverify SAR against outside publications or print every redundant raw quote. Do not describe targeted quote reading as exhaustive quote reading. Never drop records based on nearest-neighbor similarity. Nearest-reference hints are navigation only, not a restriction. You may print lossless compact tables, factor repeated fields with explicit dictionaries, or split by article and record ranges. Recover any truncated output with bounded rereads. Keep a coverage ledger with actual record IDs/ranges consumed; merely parsing JSON or counting rows is NOT reading its scientific content. Context compaction is permitted; preserve your own notes and limitations.

Read all 382 candidate structures and supplied descriptors, and assess all eight pools of 50 (400 memberships). Each pool has a target and branch goal. All candidates must receive direct chemical reasoning. No numerical rule scoring, SMARTS ranking, property-threshold sorting or automated diversity optimizer may select or rank them. Python/RDKit may display structures, look up evidence, assemble explicitly authored decisions and validate outputs. No program-generated judgment templates. Preserve unspecified stereochemistry.

For EACH pool output a COMPLETE priority ranking 1..50 with no ties; exactly ranks 1..15 have selected=true. This is a fixed comparative testing budget, NOT an endorsement threshold. Separately decide recommend_unconstrained=true/false for EVERY candidate: if no count quota existed, would you actually prioritize synthesizing/testing this molecule for the stated branch under current evidence? Lack of sufficient rationale => false, with specific reason, even if forced into Top15. True does not imply activity, safety or numerical potency. Do not mechanically derive this flag from rank or force a quota. More than15 or zero true is allowed. Record this independent recommendation judgment before finalizing relative ranks.

Novelty branch: meaningful structural change with a defensible testable target mechanism; chemical distance alone is insufficient. Activity-hypothesis branch: retain evidence-supported recognition topology and prioritize justified modifications; do not transfer measured potency from references. For NLRP3 distinguish cellular phenotype, cytotoxicity/interference and direct binding. For GSPT1, CRBN binding alone does not establish degradation; recruitment, ternary geometry, cell/time, Dmax and selectivity matter. Generic rule-of-five and SA are weak proxies, not universal exclusions or experimental synthesis proof. Avoid imposing equal parent/family quotas. Novel but weak candidates may be selected under the mandatory budget; label uncertainty candidly.

Return reviews.json:
{"reviewer":"R#","pools":[{"pool_id":"Q##","target":"nlrp3|gspt1","branch":"novelty|activity","pool_summary":"Chinese concise","assessments":[{"candidate_id":"X####","priority_rank":1,"selected":true,"recommend_unconstrained":true,"reason":"structure-specific comparative rationale in Chinese","recommendation_reason":"why genuinely recommend or not without a quota, in Chinese","concern":"main uncertainty in Chinese","confidence":"low|medium|high","evidence_ids":["observation_id, statement_id or evidence_id actually supplied"]}]}],"method":"direct independent Agent judgment; complete KB access; fixed Top15"}
Exactly 50 assessments per pool, exactly15 selected, unique ranks1..50. Cite only supporting records from the same target KB; empty citations allowed for unsupported hypotheses. Evidence IDs existing is not semantic support. Compound molecule IDs and article IDs are not evidence IDs. Keep reference measurements distinct from candidate hypotheses. No human-expert or experimental claims.

Also write access_log.json listing all accessed paths, tools, any recovered/unresolved reading failures, actual complete-library coverage per collection (IDs/ranges), linked evidence quotes inspected, and isolation/compaction limitations. Full file access does not mean every raw quote was read. R1 is prespecified primary; R2/R3 are stability repeats, do not seek better agreement. Do not read previous decisions, and do not modify frozen inputs.
'''
 (common/'review_instructions.md').write_text(instructions,encoding='utf-8')
 for n in [1,2,3]:
  rng=random.Random(26101650+n);pp=[]
  for p in pools:
   ii=p['ids'].copy();rng.shuffle(ii);pp.append({k:p[k] for k in ['pool_id','target','branch']}|{'candidate_ids':ii,'fixed_top_n':15})
  rng.shuffle(pp);write(OUT/f'reviewers/R{n}/pools.json',{'reviewer':f'R{n}','pools':pp})
 write(OUT/'protocol.json',{'status':'frozen_before_review','primary':'R1','reviewers':3,'pools':8,'pool_size':50,'fixed_top_n':15,'memberships_per_run':400,'unique_structures':382,'knowledge':counts,'kb_delivery':'byte-identical full libraries; exhaustive structured scientific records, linked quotes as needed with coverage log','separate_endpoint':'unconstrained recommendation for all50, independent of fixed rank','new_generation_runs':0,'source_blinding':'procedural allowlist and fresh contexts; not OS sandbox','model':'same inherited model; exact backend snapshot and compute not fixed','primary_metrics':['Top15 pairwise Jaccard','Top15 frequency','rank Spearman across50','unconstrained recommendation count and agreement','recommended proportion within Top15'],'limitations':['not independent generation replication','full KB and fixed count both differ from prior study','KB-consistency can favor familiar series','historical generator budgets differ','no human ratings or biological experiments']})
 write(OUT/'source_hashes.json',hashes)
 write(OUT/'packet_hashes.json',{str(p):sha(p) for p in list(common.iterdir())+list((OUT/'reviewers').glob('*/pools.json'))})
 print(json.dumps({'out':str(OUT),'knowledge':counts,'memberships':400,'structures':len(rows)},ensure_ascii=False))
if __name__=='__main__':main()
