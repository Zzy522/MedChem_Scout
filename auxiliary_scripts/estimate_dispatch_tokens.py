"""Offline input-token estimates and observed routing latency. Never calls an API."""
from pathlib import Path
import sys,json,csv,re,hashlib
from collections import Counter,defaultdict
import numpy as np
from scipy.optimize import nnls
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R))
from medchem_scout.config.settings import Settings
from medchem_scout.core.schemas import DocumentBlock
from medchem_scout.core.prompt_loader import PromptLoader
from medchem_scout.agents.activity_extractor_agent import ActivityExtractorAgent
from medchem_scout.agents.iupac_extractor_agent import IUPACExtractorAgent
from medchem_scout.clients.pymupdf_client import extract_pdf_text_blocks
O=R/'outputs/dispatch_token_estimate_20260918';O.mkdir(exist_ok=True)
def read(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def csvread(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def events(p):
 seen=set();out=[]
 for line in Path(p).read_text(encoding='utf-8-sig').splitlines():
  r=json.loads(line)
  if r.get('event') not in ['chat_completion','response_create']:continue
  key=r.get('request_id') or hashlib.sha256(line.encode()).hexdigest()
  if key in seen:continue
  seen.add(key);out.append(r)
 return out
def features(s):
 return np.array([1,len(re.findall('[A-Za-z]',s)),len(re.findall('[0-9]',s)),len(re.findall(r'\s',s)),len(re.findall(r'[^\w\s]',s)),len(re.findall('[^\x00-\x7f]',s))],float)
def prompt(r):return str(r.get('system_prompt') or '')+'\n'+str(r.get('user_prompt') or '')
def summarize(v):
 v=np.asarray(v,dtype=float)
 return dict(n=len(v),mean=float(v.mean()),median=float(np.median(v)),p25=float(np.quantile(v,.25)),p75=float(np.quantile(v,.75)),min=float(v.min()),max=float(v.max())) if len(v) else dict(n=0)
split=csvread(R/'outputs/benchmark_release_20260907/split_manifest.csv');test={r['article_uid']:r for r in split if r['split']=='test'}
inventory=csvread(R/'outputs/benchmark_release_20260907/audit/snapshot_inventory.csv')
paths={f"{r['journal']}_{r['article_type'].upper()}_{int(r['sample_id']):02d}":Path(r['selected_file']).parent.parent for r in inventory if r['checkpoint']=='A'}
for r in inventory:
 aid=f"{r['journal']}_{r['article_type'].upper()}_{int(r['sample_id']):02d}"
 if str(paths.get(aid,''))=='.' and r['selected_file']:paths[aid]=Path(r['selected_file']).parent.parent
settings=Settings(_env_file=None,activity_full_document_max_chars=260000,activity_full_document_block_max_chars=16000,activity_table_boost=True)
loader=PromptLoader(R/'medchem_scout/prompts/extraction_prompts.yaml')
activity=ActivityExtractorAgent(None,loader,settings);iupac=IUPACExtractorAgent(None,loader)
cal=[];routing=[];articles=[];dry=[];issues=[];routing_trace=[]
for aid,meta in test.items():
 steps=paths[aid];run=steps.parent;logs=events(steps/'full_llm_logs.jsonl')
 cp=read(R/f'outputs/activity_ablation_extended_models_20260910/glm-5.3-flash/full/checkpoints/{aid}.json')
 glog=events(cp['llm_log_path']);valid=[r for r in glog if r.get('usage',{}).get('prompt_tokens')]
 # Log files can contain retries or resumed runs. Use the last successful request
 # as the per-paper extraction baseline and retain all successful calls for calibration.
 for r in logs+valid:
  if not (r.get('usage') or {}).get('prompt_tokens'):continue
  if r.get('model') not in ['deepseek-v4-flash','glm-5.3-flash']:continue
  cal.append(dict(article_uid=aid,model=r['model'],request_id=r['request_id'],features=features(prompt(r)).tolist(),prompt_chars=len(prompt(r)),input_tokens=r['usage']['prompt_tokens']))
 rr=[]
 for r in logs:
  up=r.get('user_prompt','')
  if 'activity_scope' not in up or 'iupac_scope' not in up or 'page-scope classifier' not in up:continue
  row=dict(article_uid=aid,request_id=r['request_id'],model=r['model'],script=(r.get('context') or {}).get('script','unspecified'),latency_seconds=r['latency_ms']/1000,input_tokens=(r.get('usage') or {}).get('prompt_tokens'),output_tokens=(r.get('usage') or {}).get('completion_tokens'),log_path=str(steps/'full_llm_logs.jsonl'))
  routing.append(row);rr.append(row)
 trace=read(run/'trace_summary.json')
 for t in trace.get('steps',[]):
  if t['step_name']=='page_scope':routing_trace.append(dict(article_uid=aid,duration_seconds=t['duration_ms']/1000,status=t['status'],trace_path=str(run/'trace_summary.json')))
 g=valid[-1];blocks=[DocumentBlock.model_validate(b) for b in read(cp['parse_input'])['layout_blocks']]
 scope=read(steps/'page_scope.json');pages=set(scope['activity_scope']['expanded_pages'])
 if not pages:pages={b.page_index for b in blocks}
 full,diag=activity._build_full_document_text(blocks);digest=activity._build_tables_digest(blocks)
 routed_blocks=[b for b in blocks if b.page_index in pages];routed,rd=activity._build_full_document_text(routed_blocks);rdigest=activity._build_tables_digest(routed_blocks)
 gp=g['user_prompt'];match=full in gp and (not digest or digest in gp)
 row=dict(article_uid=aid,journal=meta['journal'],mechanism=meta['article_type'],main_total_pages=len({b.page_index for b in blocks}),activity_routed_pages=len(pages),activity_logged_input_tokens=g['usage']['prompt_tokens'],activity_log_chars=len(prompt(g)),activity_full_document_chars=len(full),activity_routed_document_chars=len(routed),activity_original_assembled_chars=cp['diagnostics']['assembly']['assembled_chars'],activity_reconstruction_exact=match,activity_full_truncated=diag['total_truncated'],activity_routed_truncated=rd['total_truncated'],activity_full_block_truncations=diag['per_block_truncated'],routing_call_count=len(rr),routing_all_call_seconds=sum(r['latency_seconds'] for r in rr),routing_all_input_tokens=sum(r['input_tokens'] or 0 for r in rr),parse_path=cp['parse_input'],run_dir=str(run))
 if match:
  # Both substitutions operate on literal, verified source substrings.
  routed_prompt=gp.replace(full,routed,1)
  if digest:routed_prompt=routed_prompt.replace(digest,rdigest,1)
  dry.append(dict(article_uid=aid,route='activity',condition='all_pages',model=g['model'],features=features(prompt(g)).tolist(),chars=len(prompt(g)),calls=1,measured_input_tokens=g['usage']['prompt_tokens']))
  newtext=(g.get('system_prompt') or '')+'\n'+routed_prompt
  dry.append(dict(article_uid=aid,route='activity',condition='routed',model=g['model'],features=features(newtext).tolist(),chars=len(newtext),calls=1))
 else:issues.append(dict(article_uid=aid,issue='Activity prompt reconstruction mismatch; excluded from estimate'))
 # Dry-build both IUPAC conditions from the same full local PDF text, retaining
 # the existing section selector. This is a counterfactual estimate, not measured usage.
 try:
  saved=read(steps/'iupac_extraction_from_parse.json');pdf=Path(saved['pdf_text_diagnostics']['source_pdf'])
  pb,pdiag=extract_pdf_text_blocks(pdf,output_dir=None,settings=settings)
  pp={b.page_index for b in pb};pb+= [b for b in blocks if b.page_index not in pp]
  ip=set(scope['iupac_scope']['expanded_pages'])
  exemplar=next((r for r in logs if (r.get('context') or {}).get('stage')=='structure_iupac_section' and 'Section text (candidate body sent to LLM):\n' in r.get('user_prompt','')),None)
  template=loader.get('IUPAC_EXTRACT_PROMPT');few=loader.get('IUPAC_FEW_SHOT_EXAMPLES',default='').strip()
  if exemplar and 'Context hints (non-authoritative):\n' in exemplar['user_prompt']:
   template=exemplar['user_prompt'].split('Context hints (non-authoritative):\n',1)[0].strip();few=''
  model=exemplar['model'] if exemplar else 'deepseek-v4-flash'
  logged_section_prompts={r['user_prompt'] for r in logs if (r.get('context') or {}).get('stage')=='structure_iupac_section'}
  measured_sections={r['user_prompt']:(r.get('usage') or {}).get('prompt_tokens') for r in logs if (r.get('context') or {}).get('stage')=='structure_iupac_section'}
  for condition,bb in [('all_pages',pb),('routed',[b for b in pb if b.page_index in ip])]:
   sec,_=iupac._collect_sections_with_diagnostics(bb)
   # Frozen historical runs used at most 24 sections. Keep this cap in the
   # controlled page-scope comparison; also report an uncapped sensitivity case.
   for variant,chosen in [('historical_cap24',sec[:24]),('uncapped_sensitivity',sec)]:
    prompts=[iupac._build_prompt(template,few,s,8000) for s in chosen]
    dry.append(dict(article_uid=aid,route='iupac_main',condition=condition,variant=variant,model=model,features=np.sum([features('\n'+p) for p in prompts],axis=0).tolist() if prompts else [0]*6,chars=sum(len(p)+1 for p in prompts),calls=len(prompts),candidate_sections=len(sec),section_cap=24 if variant=='historical_cap24' else None,section_count_capped=len(sec)>len(chosen),section_text_truncated=sum(len(s['text'])>8000 for s in chosen),current_builder=True,exact_prompt_matches_in_historical_log=sum(p in logged_section_prompts for p in prompts),historical_used_sections=saved.get('used_sections')))
    if condition=='routed' and variant=='historical_cap24' and len(prompts)==saved.get('used_sections') and all(measured_sections.get(p) is not None for p in prompts):dry[-1]['measured_input_tokens']=sum(measured_sections[p] for p in prompts)
  row['iupac_main_rebuilt']=True
 except Exception as exc:row['iupac_main_rebuilt']=False;issues.append(dict(article_uid=aid,issue='IUPAC rebuild unavailable: '+str(exc)))
 articles.append(row)
# Deduplicate calibration by model/request identity, including the shared copies.
cal=list({(r['model'],r['request_id']):r for r in cal}.values());fits={};cv=[]
for model in sorted({r['model'] for r in cal}):
 rr=[r for r in cal if r['model']==model];X=np.array([r['features'] for r in rr]);y=np.array([r['input_tokens'] for r in rr]);scale=np.maximum(np.max(X,axis=0),1)
 beta=nnls(X/scale,y)[0]/scale
 for aid in sorted({r['article_uid'] for r in rr}):
  hold=np.array([r['article_uid']==aid for r in rr]);b=nnls(X[~hold]/scale,y[~hold])[0]/scale;pred=X[hold]@b
  for r,v in zip([r for r in rr if r['article_uid']==aid],pred):cv.append(dict(article_uid=aid,model=model,request_id=r['request_id'],actual_input_tokens=r['input_tokens'],estimated_input_tokens=float(v),relative_error=float((v-r['input_tokens'])/r['input_tokens'])))
 errors=[r for r in cv if r['model']==model]
 fits[model]=dict(coefficients=beta.tolist(),features=['request_count','ascii_letters','digits','whitespace','punctuation','non_ascii'],calls=len(rr),articles=len({r['article_uid'] for r in rr}),leave_one_article_out_wape=sum(abs(r['estimated_input_tokens']-r['actual_input_tokens']) for r in errors)/sum(r['actual_input_tokens'] for r in errors),absolute_relative_error_p90=float(np.quantile([abs(r['relative_error']) for r in errors],.9)))
for r in dry:r['estimated_input_tokens']=float(np.dot(r['features'],fits[r['model']]['coefficients']))
latency={s:summarize([r['latency_seconds'] for r in routing if r['script']==s]) for s in sorted({r['script'] for r in routing})}
latency['all_routing_calls']=summarize([r['latency_seconds'] for r in routing]);latency['all_calls_summed_per_article']=summarize([r['routing_all_call_seconds'] for r in articles]);latency['initial_trace_page_scope']=summarize([r['duration_seconds'] for r in routing_trace])
summary=dict(articles=len(articles),activity_exact=sum(r['activity_reconstruction_exact'] for r in articles),iupac_rebuilt=sum(r['iupac_main_rebuilt'] for r in articles),calibration=fits,latency=latency,issues=issues)
payload=dict(summary=summary,articles=articles,routing_calls=routing,routing_trace=routing_trace,calibration_calls=cal,cross_validation=cv,dry_run=dry)
(O/'analysis.json').write_text(json.dumps(payload,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False,indent=2))
