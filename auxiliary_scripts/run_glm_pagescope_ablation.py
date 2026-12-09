"""Replay frozen GLM Full prompts with only document and table content page-filtered."""
from pathlib import Path
import sys,json,time,hashlib,argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R))
from medchem_scout.config.settings import Settings
from medchem_scout.core.schemas import DocumentBlock
from medchem_scout.core.prompt_loader import PromptLoader
from medchem_scout.agents.activity_extractor_agent import ActivityExtractorAgent
from medchem_scout.clients.llm_client import QwenLLMClient
sys.path.insert(0,str(R/'auxiliary_scripts'))
from run_activity_ablation_from_parse import flatten_results
O=R/'outputs/activity_pagescope_glm_20260918';O.mkdir(exist_ok=True)
def read(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def save(p,d):p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf8')
def sha(s):return hashlib.sha256(s.encode()).hexdigest()
def events(p):
 seen=set();out=[]
 for l in Path(p).read_text(encoding='utf-8-sig').splitlines():
  e=json.loads(l)
  if e.get('event') not in ['chat_completion','response_create'] or e.get('request_id') in seen:continue
  seen.add(e.get('request_id'))
  if (e.get('usage') or {}).get('prompt_tokens'):out.append(e)
 return out
def settings():
 s=Settings();s.dashscope_api_key=s.tokenhub_api_key;s.dashscope_base_url=s.tokenhub_base_url
 s.llm_model_strong=s.llm_model_long_context='glm-5.3-flash';s.llm_api_mode='chat_completions';s.llm_stream=False;s.llm_timeout_seconds=900;s.llm_temperature_activity=0;s.llm_temperature=0;s.llm_log_enabled=True
 s.activity_table_boost=True;s.activity_full_document_max_chars=260000;s.activity_full_document_block_max_chars=16000
 return s
loader=PromptLoader(R/'medchem_scout/prompts/extraction_prompts.yaml')
def prepare():
 agent=ActivityExtractorAgent(None,loader,settings());jobs=[]
 for row in read(R/'outputs/dispatch_token_estimate_20260918/analysis.json')['articles']:
  aid=row['article_uid'];cp=read(R/f'outputs/activity_ablation_extended_models_20260910/glm-5.3-flash/full/checkpoints/{aid}.json');e=events(cp['llm_log_path'])[-1]
  assert cp['diagnostics']['mode']=='full_document_once' and not e.get('system_prompt')
  parse=Path(cp['parse_input']);assert hashlib.sha256(parse.read_bytes()).hexdigest()==cp['signature']['parse_sha256'],aid
  blocks=[DocumentBlock.model_validate(b) for b in read(parse)['layout_blocks']]
  scopepath=Path(row['run_dir'])/'steps/page_scope.json';scope=read(scopepath);pages=set(scope['activity_scope']['expanded_pages'])
  assert pages,aid
  selected=[b for b in blocks if b.page_index in pages];full,fd=agent._build_full_document_text(blocks);part,pd=agent._build_full_document_text(selected)
  digest=agent._build_tables_digest(blocks);partdigest=agent._build_tables_digest(selected)
  prompt=e['user_prompt'];assert full in prompt and (not digest or digest in prompt),aid
  routed=prompt.replace(full,part,1)
  if digest:routed=routed.replace(digest,partdigest,1)
  job=dict(article_uid=aid,baseline_checkpoint=cp,baseline_request_id=e['request_id'],baseline_input=e['usage']['prompt_tokens'],baseline_output=e['usage']['completion_tokens'],baseline_latency_seconds=e['latency_ms']/1000,scope_source=str(scopepath),selected_pages=sorted(pages),full_pages=len({b.page_index for b in blocks}),full_blocks=len(blocks),selected_blocks=len(selected),input_prompt=routed,prompt_sha256=sha(routed),baseline_prompt_sha256=sha(prompt),assembly=pd,parse_input=str(parse))
  (O/'prompts').mkdir(exist_ok=True);save(O/'prompts'/f'{aid}.json',{k:v for k,v in job.items() if k!='baseline_checkpoint'});jobs.append(job)
 assert len(jobs)==48
 save(O/'design.json',dict(articles=48,model='glm-5.3-flash',provider='tokenhub',variant='Full expert + table boost',change='Only historical full text and table digest replaced with expanded activity-page content',si_included=False,selected_pages=sum(len(j['selected_pages']) for j in jobs),baseline_input=sum(j['baseline_input'] for j in jobs),prepared=True))
 return jobs
def run_one(j):
 aid=j['article_uid'];out=O/'checkpoints'/f'{aid}.json';out.parent.mkdir(exist_ok=True)
 if out.exists():
  c=read(out);assert c['signature']['request_prompt_sha256']==j['prompt_sha256'];return c
 s=settings();assert s.dashscope_api_key,'Missing configured API key'
 client=QwenLLMClient(s);log=O/'llm_logs'/f'{aid}.jsonl';client.set_log_file(log);client.set_log_context(article_uid=aid,experiment='pagescope_activity_only',selected_pages=j['selected_pages'])
 start=time.perf_counter();response=client.ask_json(prompt=j['input_prompt'],model='glm-5.3-flash',temperature=0)
 if response.get('parse_error'):raise RuntimeError('JSON parse error; response retained in log')
 agent=ActivityExtractorAgent(None,loader,s);records=agent._dedupe_records(agent._parse_llm_response(response,DocumentBlock(page_index=0,block_type='full_document',text='')))
 cp=j['baseline_checkpoint'];sig={**cp['signature'],'request_prompt_sha256':j['prompt_sha256'],'scope_sha256':hashlib.sha256(Path(j['scope_source']).read_bytes()).hexdigest(),'input_mode':'pagescope_activity_only'}
 c={k:cp[k] for k in ['article_uid','sample_id','journal','article_type','parse_input']};c.update(signature=sig,selected_pages=j['selected_pages'],scope_source=j['scope_source'],activity_records=[r.model_dump(mode='json') for r in records],elapsed_ms=(time.perf_counter()-start)*1000,llm_log_path=str(log),diagnostics={'mode':'pagescope_activity_once','assembly':j['assembly']},warnings=[] if records else ['No extracted activity'])
 save(out,c);return c
def main():
 p=argparse.ArgumentParser();p.add_argument('--run',action='store_true');p.add_argument('--workers',type=int,default=8);args=p.parse_args();jobs=prepare();print('Verified 48 full-document baselines; routed requests prepared.',flush=True)
 if not args.run:return
 start=time.perf_counter();results=[];fails=[]
 with ThreadPoolExecutor(max_workers=args.workers) as pool:
  futures={pool.submit(run_one,j):j for j in jobs}
  for fu in as_completed(futures):
   j=futures[fu]
   try:
    c=fu.result();results.append(c);print(f"COMPLETE {len(results)}/48 {j['article_uid']} records={len(c['activity_records'])}",flush=True)
   except Exception as exc:
    fails.append(dict(article_uid=j['article_uid'],error_type=type(exc).__name__,error=str(exc)[:400]));print(f"FAILED {j['article_uid']} {type(exc).__name__}",flush=True)
   save(O/'progress.json',dict(completed=len(results),failures=fails,elapsed_seconds=time.perf_counter()-start))
 summary=[]
 for c in results:
  j=next(j for j in jobs if j['article_uid']==c['article_uid']);ee=events(c['llm_log_path']);last=ee[-1]
  summary.append(dict(article_uid=c['article_uid'],full_pages=j['full_pages'],selected_pages=len(j['selected_pages']),full_input_tokens=j['baseline_input'],routed_input_tokens=last['usage']['prompt_tokens'],full_output_tokens=j['baseline_output'],routed_output_tokens=last['usage']['completion_tokens'],full_call_seconds=j['baseline_latency_seconds'],routed_call_seconds=last['latency_ms']/1000,extracted_entries=len(c['activity_records']),reported_input_all_attempts=sum(e['usage']['prompt_tokens'] for e in ee),reported_output_all_attempts=sum(e['usage']['completion_tokens'] for e in ee)))
 save(O/'export_tables.json',{'predictions.csv':flatten_results(results,'expert',True),'paired_usage.csv':sorted(summary,key=lambda r:r['article_uid'])})
 save(O/'run_summary.json',dict(completed=len(results),failures=fails,wall_seconds=time.perf_counter()-start,workers=args.workers,paired_usage=summary))
 if fails:sys.exit(2)
if __name__=='__main__':main()
