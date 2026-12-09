"""Read-only audit of historical PageScope model requests."""
from pathlib import Path
import json,statistics,collections
R=Path(__file__).resolve().parents[1];O=R/'outputs/dispatch_token_estimate_20260918'
a=json.loads((O/'analysis.json').read_text(encoding='utf8'))
cache={};rows=[]
for r in a['routing_calls']:
 p=r['log_path']
 if p not in cache:
  cache[p]=[json.loads(l) for l in Path(p).read_text(encoding='utf-8-sig').splitlines()]
 e=next(e for e in cache[p] if e.get('request_id')==r['request_id'] and e.get('event') in ['chat_completion','response_create'])
 u=e['user_prompt'];payload=json.loads(u.split('Input:',1)[1]);pages=payload['pages']
 rows.append({**r,'prompt_chars':len(u),'system_chars':len(e.get('system_prompt') or ''),'payload_keys':list(payload),'page_keys':sorted({k for pg in pages for k in pg}),'pages':len(pages),'excerpt_chars':sum(len(pg.get('text_excerpt','')) for pg in pages),'max_excerpt_chars':max(len(pg.get('text_excerpt','')) for pg in pages),'visible_response_chars':len(e.get('response_text') or ''),'api_usage':e['usage']})
stats=[]
for group in ['main','run_full_from_parse','ALL']:
 rs=[r for r in rows if group=='ALL' or r['script']==group]
 stats.append(dict(group=group,n=len(rs),input_total=sum(r['input_tokens'] for r in rs),output_total=sum(r['output_tokens'] for r in rs),input_mean=statistics.mean(r['input_tokens'] for r in rs),output_mean=statistics.mean(r['output_tokens'] for r in rs),seconds_mean=statistics.mean(r['latency_seconds'] for r in rs),seconds_median=statistics.median(r['latency_seconds'] for r in rs),max_excerpt_chars=max(r['max_excerpt_chars'] for r in rs),prompt_chars_min=min(r['prompt_chars'] for r in rs),prompt_chars_max=max(r['prompt_chars'] for r in rs)))
result={'stats':stats,'requests':rows}
(O/'PageScope_actual_request_audit.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(stats,ensure_ascii=False,indent=2));print('page keys',sorted({k for r in rows for k in r['page_keys']}));print('sample',json.dumps(rows[1],ensure_ascii=False));print('max latency',json.dumps(max(rows,key=lambda r:r['latency_seconds']),ensure_ascii=False))
