"""Isolated stateless LLM requests with immutable prompts, outputs and usage logs."""
from common import *
import threading
sys.path.insert(0,str(ROOT))
from medchem_scout.config.settings import Settings
from openai import OpenAI,DefaultHttpxClient
_local=threading.local()
def settings():return Settings()
def client():
    if not hasattr(_local,'client'):
        s=settings();_local.client=OpenAI(api_key=s.dashscope_api_key,base_url=s.dashscope_base_url,max_retries=0,http_client=DefaultHttpxClient(trust_env=not s.bypass_system_proxy))
    return _local.client
def parse_json(text):
    text=text.strip()
    if text.startswith('```'):text=text.split('\n',1)[1].rsplit('```',1)[0]
    try:return json.loads(text)
    except json.JSONDecodeError:
        a=text.find('{');b=text.rfind('}')
        if a>=0 and b>a:return json.loads(text[a:b+1])
        raise
def ask(key,system,payload,temperature=.0,max_tokens=9000):
    if (OUT/'protocol.json').exists() and read(OUT/'protocol.json').get('external_llm_enabled') is False:
        raise RuntimeError('External LLM calls disabled by the current local-direct protocol.')
    path=OUT/'trace/llm'/f'{key}.json';s=settings();prompt=json.dumps(payload,ensure_ascii=False,separators=(',',':'))
    signature=hashlib.sha256((system+prompt+s.llm_model_strong+str(temperature)+str(max_tokens)+'json_non_thinking_v1').encode()).hexdigest()
    if path.exists():
        old=read(path)
        if old.get('signature')!=signature:raise RuntimeError('Cached prompt changed: '+key)
        if old.get('parsed') is not None:return old['parsed']
    for attempt in range(3):
        start=time.perf_counter()
        try:
            response=client().chat.completions.create(model=s.llm_model_strong,messages=[{'role':'system','content':system},{'role':'user','content':prompt}],temperature=temperature,max_tokens=max_tokens,timeout=240,response_format={'type':'json_object'},extra_body={'thinking':{'type':'disabled'}})
            raw=response.choices[0].message.content or ''
            record={'signature':signature,'model_requested':s.llm_model_strong,'model_returned':response.model,'response_id':response.id,
              'temperature':temperature,'max_tokens':max_tokens,'thinking':'disabled','response_format':'json_object','system':system,'payload':payload,'raw':raw,
              'usage':response.usage.model_dump() if response.usage else None,'finish_reason':response.choices[0].finish_reason,
              'seconds':round(time.perf_counter()-start,3),'attempt':attempt}
            try:record['parsed']=parse_json(raw)
            except Exception:record['parsed']=None
            save(OUT/'trace/llm_responses'/(response.id+'.json'),record)
            save(path,record)
            if record['parsed'] is not None:return record['parsed']
        except Exception as ex:
            save(path.with_name(path.stem+f'_error_{attempt}.json'),{'type':type(ex).__name__,'status':getattr(ex,'status_code',None),'attempt':attempt,'seconds':round(time.perf_counter()-start,3)})
            if getattr(ex,'status_code',None) in (400,401,403,404):raise RuntimeError(f'LLM request rejected: {type(ex).__name__} HTTP {ex.status_code}') from None
            if attempt==2:raise RuntimeError('LLM connection/request failed: '+type(ex).__name__) from None
            time.sleep(2**attempt)
    raise RuntimeError('LLM did not return parseable JSON: '+key)
