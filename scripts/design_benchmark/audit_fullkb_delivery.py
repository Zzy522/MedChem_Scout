"""Check reviewer coverage logs against frozen inputs; not proof of cognition."""
import json,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'outputs/fullkb_top15_20261016'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 libs={t:read(OUT/f'common/{t}_complete_kb.json') for t in ['nlrp3','gspt1']}
 collections={'compounds':'molecule_id','quantitative_data':'observation_id','design_knowledge':'statement_id','article_context':'statement_id','articles':'article_id'}
 rows=[]
 for rid in ['R1','R2','R3']:
  log=read(OUT/f'reviewers/{rid}/access_log.json')
  cov=log.get('complete_library_coverage',log.get('coverage'))
  inputs=log.get('input_paths_accessed',log.get('accessed_project_input_paths',log.get('accessed_input_paths')))
  allowed=[OUT/'common/review_instructions.md',OUT/f'reviewers/{rid}/pools.json']+[OUT/f'common/{t}_{s}' for t in libs for s in ['complete_kb.json','candidates.jsonl']]
  assert {Path(p).resolve() for p in inputs}=={p.resolve() for p in allowed}
  rr=[]
  for t,lib in libs.items():
   for k,ik in collections.items():
    c=cov[t][k];n=len(lib[k]);count=c.get('count',c.get('records_read',c.get('records_scientifically_read')));assert count==n
    if 'record_ids' in c:
     assert len(c['record_ids'])==n and set(c['record_ids'])=={x[ik] for x in lib[k]}
     basis='exact record-ID set equals frozen collection'
    else:
     seen=set()
     for b in log['actual_read_batches']:
      if b.get('target')==t and b.get('collection')==k:seen.update(range(b['start'],b.get('end_exclusive',b.get('end',0))))
     assert seen==set(range(n));basis='logged batch union covers complete frozen collection'
    rr.append({'target':t,'collection':k,'expected':n,'logged_read':count,'verification':basis,'passed':True})
  gaps=log.get('unresolved_required_scientific_reading_gaps',log.get('unresolved_scientific_reading_gaps'));assert gaps==[]
  rows.append({'reviewer':rid,'log':f'reviewers/{rid}/access_log.json','declared_inputs_match_allowlist':True,'collections':rr,'unresolved_required_gaps':gaps,'raw_quotes_exhaustively_read':False,'source_roles_supplemented':'Declared for every compound; details in original log','limitation':'Counts/IDs/ranges verify log consistency, not independent proof of every item being understood or retained. Context compaction and selective quote reading documented by reviewer.'})
 frozen=[]
 for name in ['source_hashes.json','packet_hashes.json','review_output_hashes.json']:
  hashes=read(OUT/name);assert all(sha(Path(p))==h for p,h in hashes.items());frozen.append({'manifest':name,'files':len(hashes),'unchanged':True})
 for t in libs:assert sha(OUT/f'common/{t}_complete_kb.json')==sha(ROOT/f'outputs/curated_design_20261015/{t}/library/curated_knowledge.json')
 result={'passed':True,'scope':'Frozen delivery and reviewer-log consistency audit. No new literature verification or reranking.','complete_kb_byte_identical':True,'full_file_access_is_not_exhaustive_quote_reading':True,'isolation':'Fresh contexts and procedural allowlist; no OS-level access isolation claim','reviewers':rows,'hash_checks':frozen}
 (OUT/'reading_coverage_review.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8');print('30 collection coverage checks and frozen-file hashes passed.')
if __name__=='__main__':main()
