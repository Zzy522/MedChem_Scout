"""Isolated job process. Secrets come from environment, not job snapshots."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import argparse,os,threading,time,traceback
from medchem_scout.config.settings import Settings
from medchem_scout.core.checkpoints import atomic_json,read_json,RunLock
from medchem_scout.general.workflow import GeneralWorkflow
from medchem_scout.scout.engine import full_article,article_result,export_all

def main(argv=None):
    p=argparse.ArgumentParser();p.add_argument('--run',required=True);a=p.parse_args(argv)
    root=Path(a.run).resolve();config=read_json(root/'config.json')
    settings=Settings();stop=threading.Event();lock=threading.RLock()
    state=read_json(root/'state.json',{})
    state.update(status='running',pid=os.getpid(),started=time.time(),tasks={})
    def watch():
        while not stop.wait(.2):
            if (root/'pause.request').exists():stop.set()
    threading.Thread(target=watch,daemon=True).start()
    def emit(g,stage,status='running',**extra):
        with lock:
            state['tasks'][g['article_id']]={**state['tasks'].get(g['article_id'],{}),'name':g['name'],'stage':stage,'status':status,**extra}
            atomic_json(root/'state.json',state)
    workflow=GeneralWorkflow(root/'fields',config,settings,stop) if config['workflow']=='custom' and not config.get('demo') else None
    def work(g):
        try:
            if stop.is_set():raise InterruptedError('Paused')
            if config.get('demo'):
                from medchem_scout.scout.demo import result
                emit(g,'Offline engineering demo (no model calls)');value=result(g,config)
            else:
                payload,parsed=full_article(g,root/'legacy'/g['article_id'],config,settings,stop,emit)
                if stop.is_set():raise InterruptedError('Paused')
                if workflow:emit(g,'Extracting custom fields and linking evidence')
                value=article_result(g,payload,parsed,root/'fields'/g['article_id'],workflow)
            atomic_json(root/'articles'/g['article_id']/'result.json',value)
            emit(g,'Completed',value['article']['status'],compounds=len(value['compounds']),observations=len(value['observations']))
            return value
        except InterruptedError:
            emit(g,'Completed checkpoints saved','paused');return None
        except Exception as exc:
            frames=[{'file':Path(f.filename).name,'line':f.lineno,'function':f.name} for f in traceback.extract_tb(exc.__traceback__)]
            atomic_json(root/'errors'/f"{g['article_id']}.json",{'type':type(exc).__name__,'frames':frames})
            emit(g,'Inspect developer traces for error details','failed',error=type(exc).__name__);return None
    with RunLock(root/'run.lock'):
        for g in config['groups']:emit(g,'Queued for scheduling','queued')
        results={}
        selected=set(config.get('selected_ids',[]))
        pending=[]
        for g in config['groups']:
            previous=read_json(root/'articles'/g['article_id']/'result.json')
            if previous:results[g['article_id']]=previous
            if previous and ((not selected and previous['article']['status'] in {'completed','completed_with_review'}) or (selected and g['article_id'] not in selected)):
                emit(g,'Reusing completed results',previous['article']['status'],compounds=len(previous['compounds']),observations=len(previous['observations']))
            else:pending.append(g)
        with ThreadPoolExecutor(max_workers=config['workers']) as pool:
            for future in as_completed([pool.submit(work,g) for g in pending]):
                value=future.result()
                if value:results[value['article']['article_id']]=value
                with lock:
                    state['exports']=export_all(root,list(results.values()),config['profile'],state)
                    atomic_json(root/'state.json',state)
        state['status']='paused' if stop.is_set() else 'needs_attention' if any(t['status']=='failed' for t in state['tasks'].values()) else 'completed'
        state['finished']=time.time()
        state['exports']=export_all(root,list(results.values()),config['profile'],state)
        atomic_json(root/'state.json',state)
    return 0

if __name__=='__main__':raise SystemExit(main())
