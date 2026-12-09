from pathlib import Path
import json,collections
R=Path(__file__).resolve().parents[1]
a=json.loads((R/'outputs/dispatch_token_estimate_20260918/analysis.json').read_text())
for r in a['articles']:
 p=Path(r['parse_path']).parent
 files=list(p.glob('si*'))
 if files:print(r['article_uid'],[x.name for x in files])
 for f in p.glob('*si_text_stream.json'):
  d=json.loads(f.read_text(encoding='utf-8-sig'));print({k:v for k,v in d.items() if k!='diagnostics'})
  s=json.loads((p/'runs'/(d['doc_key']+'_si_steps')/'si_page_scope.json').read_text(encoding='utf-8-sig'));print(s)
c=collections.Counter()
for p in (R/'logs/llm').glob('*.jsonl'):
 for line in p.read_text(encoding='utf-8-sig').splitlines():
  d=json.loads(line)
  if d.get('event')=='chat_completion':c[(d.get('context',{}).get('stage'),d.get('model'))]+=1
print('global stages',c)
