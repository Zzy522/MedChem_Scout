"""Content-addressed full-main-text OCR; never used for supporting information."""
from pathlib import Path
import threading
import time
from concurrent.futures import ThreadPoolExecutor,as_completed
from medchem_scout.core.checkpoints import atomic_json,read_json,file_hash,digest,RunLock
from medchem_scout.general.ingest import source_blocks,local_text,main_issue
from medchem_scout.clients.mineru_client import MinerUClient
from medchem_scout.molglue.storage import parse_lock


class OCRStore:
    def __init__(self,cache,settings,stop=None,emit=None):
        self.cache=Path(cache);self.settings=settings;self.stop=stop or threading.Event()
        self.emit=emit or (lambda *args:None)

    def location(self,path):
        return self.cache/'ocr'/digest(['main-ocr-v2',file_hash(Path(path)),self.settings.mineru_model_version,self.settings.mineru_upload_url])

    @staticmethod
    def validate_parsed(parsed):
        if (not isinstance(parsed,dict) or not isinstance(parsed.get('blocks'),list) or not parsed['blocks']
            or not all(isinstance(b,dict) and isinstance(b.get('text'),str) and isinstance(b.get('page_index'),int) for b in parsed['blocks'])
            or not any(b['text'].strip() for b in parsed['blocks'])):
            raise ValueError('Parse file has no valid text blocks or is incomplete')
        return parsed

    def cached(self,path):
        root=self.location(path);parsed=read_json(root/'parsed_document.json')
        if parsed is None:return None
        try:self.validate_parsed(parsed)
        except ValueError:return None
        meta=read_json(root/'cache_manifest.json')
        if meta and (meta.get('source_sha256')!=file_hash(Path(path)) or meta.get('parsed_hash')!=digest(parsed)):return None
        return parsed

    def save(self,path,parsed):
        self.validate_parsed(parsed);root=self.location(path)
        atomic_json(root/'parsed_document.json',parsed)
        atomic_json(root/'cache_manifest.json',{'source_sha256':file_hash(Path(path)),'parsed_hash':digest(parsed),
            'model':self.settings.mineru_model_version,'parser':'mineru','version':1,'text_version':2})

    def parse(self,path,role='main',require_cached=False):
        if role!='main':raise ValueError('OCR is disabled for SI; use local_text')
        path=Path(path)
        if path.suffix.lower()!='.pdf':return source_blocks(path,local_text(path),'main')
        problem=main_issue(path)
        if problem:raise ValueError('Invalid main document: '+problem)
        root=self.location(path)
        with parse_lock(root/'parse.lock',self.stop):
            cached=self.cached(path)
            meta=read_json(root/'cache_manifest.json',{})
            local_archive=root/'mineru_full.zip'
            if cached and not local_archive.exists():
                source_dir=cached.get('raw_payload',{}).get('source_run_dir','')
                if source_dir:local_archive=Path(source_dir)/'mineru_full.zip'
            if cached and meta.get('text_version',0)<2 and local_archive.exists():
                client=MinerUClient(self.settings,quiet=True)
                try:restored=client.blocks_from_cached_zip(local_archive)
                finally:client.session.close()
                if not restored:raise ValueError('Local MinerU archive contains no usable text')
                if not (root/'parsed_document.before_text_v2.json').exists():atomic_json(root/'parsed_document.before_text_v2.json',cached)
                cached={**cached,'blocks':[b.model_dump(mode='json') for b in restored]}
                self.save(path,cached)
            if not cached and require_cached:raise ValueError('No valid main-text parse cache. Run OCR or import a parse manifest first: '+path.name)
            if not cached:
                for attempt in range(3):
                    if self.stop.is_set():raise InterruptedError('Paused')
                    try:
                        client=MinerUClient(self.settings,quiet=True,should_abort=self.stop.is_set,resume_jobs=True,
                            progress_hook=lambda e:self.emit(path.name,e.get('state','')))
                        parsed=client.parse_pdf(path,root)
                        if not parsed.blocks:raise ValueError('MinerU returned no usable text blocks')
                        cached=parsed.model_dump(mode='json')
                        self.save(path,cached)
                        break
                    except InterruptedError:raise
                    except Exception:
                        if attempt==2:raise
                        self.stop.wait(3*(attempt+1))
            if not (root/'cache_manifest.json').exists():self.save(path,cached)
            blocks=[{'page':b['page_index'],'locator':'block:'+str(i),'text':b['text'],'block_type':b.get('block_type','')} for i,b in enumerate(cached['blocks'])]
            return source_blocks(path,blocks,'main')

    def seed(self,path,parsed_path):
        parsed=read_json(Path(parsed_path))
        if parsed and parsed.get('blocks'):
            self.save(path,parsed)

    def import_manifest(self,manifest_path):
        manifest_path=Path(manifest_path).resolve();manifest=read_json(manifest_path)
        if not isinstance(manifest,dict) or manifest.get('schema')!='medchem-parse-v1':raise ValueError('Not a workbench parse manifest')
        pending=[]
        for entry in manifest.get('entries',[]):
            if entry.get('status')!='completed':continue
            path=Path(entry['main']);parsed_path=Path(entry['parsed_document'])
            if not path.is_absolute():path=manifest_path.parent/path
            if not parsed_path.is_absolute():parsed_path=manifest_path.parent/parsed_path
            if file_hash(path)!=entry['source_sha256'] or file_hash(parsed_path)!=entry['parsed_sha256']:
                raise ValueError('Source or parse file checksum mismatch: '+path.name)
            parsed=self.validate_parsed(read_json(parsed_path));pending.append((path,parsed))
        if not pending:raise ValueError('The manifest contains no successful main-text parses')
        for path,parsed in pending:
            with parse_lock(self.location(path)/'parse.lock',self.stop):self.save(path,parsed)
        return len(pending)


def run_ocr(groups,cache,output,settings,workers=3,stop=None,emit=None):
    output=Path(output);lock=threading.Lock()
    store=OCRStore(cache,settings,stop,emit)
    unique={g['article_id']:g for g in groups}
    state={'status':'running','mode':'ocr','started':time.time(),'tasks':{}}
    for g in unique.values():state['tasks'][g['article_id']]={'name':g['name'],'dataset':g.get('dataset',''),'status':'queued' if g['status']=='ready' else g['status'],'main':g['main'],'stage':'Main-text OCR'}
    def save():
        atomic_json(output/'ocr_status.json',state);atomic_json(output/'state.json',state)
    save()
    def work(g):
        task=state['tasks'][g['article_id']]
        if g['status']!='ready':return
        try:
            with lock:task['status']='running';save()
            hit=store.cached(g['main']) is not None;blocks=store.parse(g['main']);parsed=store.cached(g['main'])
            with lock:task.update(status='completed',stage='Reusing parse' if hit else 'OCR completed',blocks=len(blocks),pages=parsed.get('pages',len({b['page'] for b in blocks})) if parsed else len({b['page'] for b in blocks}),cache=str(store.location(g['main']).resolve()));save()
        except Exception as exc:
            response=getattr(exc,'response',None)
            with lock:task.update(status='paused' if isinstance(exc,InterruptedError) else 'failed',error=type(exc).__name__,http_status=getattr(response,'status_code',None));save()
        if emit:emit(g['name'],task['status'])
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for f in as_completed([pool.submit(work,g) for g in unique.values()]):f.result()
    state['status']='paused' if stop and stop.is_set() else 'completed' if all(t['status']=='completed' for t in state['tasks'].values()) else 'needs_attention'
    entries=[]
    for g in groups:
        task=state['tasks'][g['article_id']];entry={**g,'status':task['status']}
        parsed_path=store.location(g['main'])/'parsed_document.json' if g['main'] else None
        if task['status']=='completed' and parsed_path and parsed_path.exists():
            entry.update(source_sha256=file_hash(Path(g['main'])),parsed_document=str(parsed_path.resolve()),parsed_sha256=file_hash(parsed_path))
        entries.append(entry)
    atomic_json(output/'parse_manifest.json',{'schema':'medchem-parse-v1','entries':entries})
    state['exports']={'generation':digest(entries)[:12],'files':{'parse_manifest.json':'parse_manifest.json','ocr_status.json':'ocr_status.json','input_manifest.json':'input_manifest.json'}}
    atomic_json(output/'export_manifest.json',state['exports'])
    state['finished']=time.time();save()
    return state
