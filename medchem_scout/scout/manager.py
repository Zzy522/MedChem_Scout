"""Loopback task management with immutable settings and restartable job processes."""
from pathlib import Path
from urllib.parse import urlparse
import json,os,re,subprocess,sys,threading,time,uuid
from medchem_scout.core.checkpoints import atomic_json,read_json,digest,RunLock,file_hash
from medchem_scout.general.ingest import discover
from medchem_scout.general.service import normalize_groups
from medchem_scout.general.profiles import template,validate

def profile(kind):
    if kind=='agonist':
        p=template('inhibitor');p['name']='agonist'
        p['fields']=[{'name':'EC50','instruction':'Extract explicitly reported agonist EC50, preserving target, assay conditions, units and verbatim evidence. Do not substitute IC50 or DC50.',
            'scope':'compound','type':'measurement','sources':['main','activity_csv'],'enabled':True},p['fields'][-1]]
        return p
    return template(kind)

def bounded(value,name,low,high):
    if isinstance(value,bool):raise ValueError(name+' must be an integer')
    number=int(value)
    if str(number)!=str(value) or not low<=number<=high:raise ValueError(f'{name}: {low}–{high}')
    return number

class Manager:
    def __init__(self,root):
        self.root=Path(root).resolve();self.root.mkdir(parents=True,exist_ok=True)
        self.jobs=self.root/'jobs';self.jobs.mkdir(exist_ok=True)
        self.private=self.root/'.private';self.private.mkdir(exist_ok=True)
        self.cache=self.root/'cache';self.active={};self.lock=threading.RLock()
    def path(self,id):
        if not isinstance(id,str) or not re.fullmatch('[a-f0-9]{32}',id):raise ValueError('Invalid task ID')
        p=self.jobs/id
        if not p.is_dir():raise ValueError('Task not found')
        return p
    def alive(self,root):
        try:
            with RunLock(root/'run.lock'):return False
        except (RuntimeError,OSError):return True
    def status(self,id):
        root=self.path(id);state=read_json(root/'state.json',{})
        process=self.active.get(id)
        alive=(process is not None and process.poll() is None) or self.alive(root)
        if state.get('status') in {'running','queued','pausing'} and not alive:
            state['status']='interrupted';atomic_json(root/'state.json',state)
        return {'id':id,**state,'running':alive,'config':read_json(root/'config.json',{}),'exports':read_json(root/'export_manifest.json',{})}
    def list(self):
        return [self.status(p.name) for p in sorted(self.jobs.iterdir(),key=lambda p:p.stat().st_mtime,reverse=True) if re.fullmatch('[a-f0-9]{32}',p.name)]
    def scan(self,path):return discover(path,self.cache)
    def launch(self,id,keys=None):
        root=self.path(id);config=read_json(root/'config.json')
        if self.alive(root) or (id in self.active and self.active[id].poll() is None):raise ValueError('Task already running')
        # Limit one active job in this local service; article/request concurrency is inside the job.
        if any(s['running'] for s in self.list() if s['id']!=id):raise ValueError('Pause the active task before launching another task')
        stored=read_json(self.private/(id+'.json'),{})
        if keys:
            for name in ('api_key','mineru_api_key'):
                if keys.get(name):stored[name]=str(keys[name])
        if not config.get('demo') and not stored.get('api_key'):raise ValueError('Enter an API key to run extraction')
        if not config.get('demo') and config['parser']=='mineru' and not stored.get('mineru_api_key'):raise ValueError('MinerU parsing requires its API key')
        atomic_json(self.private/(id+'.json'),stored)
        (root/'pause.request').unlink(missing_ok=True)
        env=dict(os.environ,PYTHONUTF8='1',DASHSCOPE_API_KEY=stored.get('api_key',''),OPENAI_API_KEY='',
            DASHSCOPE_BASE_URL=config['base_url'],LLM_MODEL_STRONG=config['model'],LLM_MODEL_LONG_CONTEXT=config['model'],
            LLM_API_MODE=config['api_mode'],LLM_TIMEOUT_SECONDS=str(config['timeout']),
            MINERU_API_KEY=stored.get('mineru_api_key',''),OPSIN_JAR_PATH=config['opsin_jar'],
            LLM_LOG_DIR=str(root/'llm'),BYPASS_SYSTEM_PROXY=str(config['bypass_proxy']).lower(),
            SCOUT_STOP_FILE=str(root/'pause.request'),SCOUT_SLOT_DIR=str(root/'slots'),SCOUT_LLM_WORKERS=str(config['llm_workers']))
        atomic_json(root/'state.json',{'status':'queued','workflow':config['workflow'],'created':config['created'],'tasks':{}})
        with (root/'worker.log').open('a',encoding='utf-8') as log:
            process=subprocess.Popen([sys.executable,'-m','medchem_scout.scout.worker','--run',str(root)],env=env,
                stdout=log,stderr=subprocess.STDOUT,creationflags=subprocess.CREATE_NO_WINDOW if os.name=='nt' else 0)
        self.active[id]=process
        return {'id':id,'status':'queued'}
    def start(self,data):
        with self.lock:
            workflow=data.get('workflow','classic')
            if workflow not in {'classic','custom'}:raise ValueError('Unknown extraction workflow')
            api=data.get('api',{});base=str(api.get('base_url','')).strip().rstrip('/')
            url=urlparse(base)
            if url.scheme not in {'http','https'} or not url.hostname or url.username or url.password:raise ValueError('Enter a valid API Base URL without credentials')
            model=str(api.get('model','')).strip()
            if not model or len(model)>150:raise ValueError('Enter a model name')
            parser=data.get('parser','local')
            if parser not in {'local','mineru','cached'}:raise ValueError('Unknown parser')
            kind=data.get('template','inhibitor');p=validate(data.get('profile') or profile(kind))
            demo=bool(data.get('demo',False))
            if demo:
                fixture=self.root/'demo/main.txt';fixture.parent.mkdir(exist_ok=True)
                fixture.write_text('Explicit offline engineering fixture, not literature or experiment.\n',encoding='utf-8')
                groups=self.scan(fixture.parent)
            else:groups=normalize_groups(data.get('groups') or self.scan(data.get('input','')))
            if not groups or any(g['status']!='ready' for g in groups):raise ValueError('Each article requires exactly one main document; adjust file roles before starting')
            settings={'workflow':workflow,'created':time.time(),'groups':groups,'profile':p,'demo':demo,
                'input':data.get('input',''),'parser':parser,'parse_manifest':str(data.get('parse_manifest','')),
                'base_url':base,'model':model,'api_mode':api.get('mode','chat_completions'),
                'timeout':bounded(api.get('timeout',120),'API timeout',10,1800),
                'workers':bounded(data.get('workers',2),'Article concurrency',1,16),
                'llm_workers':bounded(data.get('llm_workers',3),'LLM concurrency',1,64),
                'table_boost':bool(data.get('table_boost',True)),'bypass_proxy':bool(api.get('bypass_proxy',True)),
                'pubchem':bool(data.get('pubchem',True)),'structure_ocr':bool(data.get('structure_ocr',False)),
                'opsin_jar':str(data.get('opsin_jar','')),'java_path':str(data.get('java_path','')),'cache':str(self.cache)}
            if settings['api_mode'] not in {'chat_completions','responses'}:raise ValueError('Unsupported API mode')
            settings['external_file_hashes']={k:file_hash(Path(settings[k])) for k in ('opsin_jar','parse_manifest') if settings[k] and Path(settings[k]).is_file()}
            code=Path(__file__).resolve().parents[1]
            settings['engine_hash']=digest([(str(f.relative_to(code)),file_hash(f)) for f in sorted(code.rglob('*')) if f.suffix in {'.py','.yaml'} and f.is_file()])
            settings['signature']=digest({k:v for k,v in settings.items() if k not in {'created','workers','llm_workers'}})
            id=uuid.uuid4().hex;root=self.jobs/id;root.mkdir()
            atomic_json(root/'config.json',settings)
            return self.launch(id,api)
    def pause(self,id):
        with self.lock:
            root=self.path(id);(root/'pause.request').write_text('pause',encoding='utf-8')
            state=read_json(root/'state.json',{});state['status']='pausing' if self.status(id)['running'] else 'paused';atomic_json(root/'state.json',state)
            return {'id':id,'status':state['status']}
    def resume(self,id,keys=None):
        with self.lock:
            config=read_json(self.path(id)/'config.json')
            current=normalize_groups(config['groups'])
            if current!=config['groups']:raise ValueError('Input files changed; create a new task to preserve old evidence')
            code=Path(__file__).resolve().parents[1]
            current_hash=digest([(str(f.relative_to(code)),file_hash(f)) for f in sorted(code.rglob('*')) if f.suffix in {'.py','.yaml'} and f.is_file()])
            if current_hash!=config['engine_hash']:raise ValueError('Engine code changed; create a new task. Existing OCR cache remains reusable.')
            for key,expected in config.get('external_file_hashes',{}).items():
                path=Path(config[key])
                if not path.is_file() or file_hash(path)!=expected:raise ValueError('OPSIN or parse manifest changed; create a new task')
            return self.launch(id,keys)
    def trace_files(self,id):
        root=self.path(id)
        return [{'path':p.relative_to(root).as_posix(),'bytes':p.stat().st_size} for p in sorted(root.rglob('*'))
                if p.is_file() and p.suffix in {'.json','.jsonl','.log','.txt'} and 'exports' not in p.parts]
    def trace(self,id,name,offset=0):
        root=self.path(id);p=(root/name).resolve()
        if not p.is_relative_to(root) or p.suffix not in {'.json','.jsonl','.log','.txt'} or not p.is_file():raise ValueError('Invalid trace path')
        with p.open('rb') as f:f.seek(max(0,int(offset)));raw=f.read(256000)
        text=raw.decode('utf-8',errors='replace')
        for value in read_json(self.private/(id+'.json'),{}).values():
            if value:text=text.replace(value,'[REDACTED]')
        return {'text':text,'next_offset':max(0,int(offset))+len(raw),'bytes':p.stat().st_size}
