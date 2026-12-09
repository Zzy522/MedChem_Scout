"""Run a resumable research-article quota with the English workbench profile."""
from pathlib import Path
import argparse,json,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from medchem_scout.core.checkpoints import atomic_json,read_json
from medchem_scout.general.ingest import discover
from medchem_scout.general.service import normalize_groups
from medchem_scout.general.profiles import template,validate
from medchem_scout.general.workflow import GeneralWorkflow


def main():
    p=argparse.ArgumentParser()
    p.add_argument('input',nargs='?');p.add_argument('--output',required=True)
    p.add_argument('--cache',default='runs/general_cache');p.add_argument('--target',type=int,default=30)
    p.add_argument('--profile',choices=['inhibitor','degrader'],default='inhibitor')
    p.add_argument('--workers',type=int,default=2);p.add_argument('--llm-workers',type=int,default=3)
    p.add_argument('--resume',action='store_true');p.add_argument('--mode',choices=['extract','parsed'],default='parsed')
    p.add_argument('--all',action='store_true',help='Process every input article; reviews are skipped without a research quota')
    args=p.parse_args();root=Path(args.output).resolve();root.mkdir(parents=True,exist_ok=True)
    if args.resume:
        config=read_json(root/'config.json')
        if not config:p.error('No saved campaign config found')
        config['groups']=normalize_groups(config['groups'])
    else:
        if not args.input:p.error('input is required for a new campaign')
        if args.target<1 or not 1<=args.workers<=4 or not 1<=args.llm_workers<=8:p.error('Invalid quota or concurrency')
        groups=normalize_groups(discover(args.input,args.cache))
        for g in groups:g['dataset']=Path(args.input).name
        config={'groups':groups,'profile':validate(template(args.profile)),'target':args.target,
                'workers':args.workers,'llm_workers':args.llm_workers,'cache':str(Path(args.cache).resolve()),'mode':args.mode}
    if args.all:config.pop('target',None);config['all_papers']=True
    def emit(name,status):print(json.dumps({'article':name,'status':status}),flush=True)
    if config.get('all_papers'):
        for attempt in range(3):
            state=GeneralWorkflow(root,config,emit=emit).run()
            failed=[aid for aid,t in state['tasks'].items() if t['status']=='failed']
            if not failed:break
            config['selected_ids']=failed
        print(json.dumps({'status':state['status'],'valid_articles_processed':sum(t['status'] in {'completed','completed_with_review','skipped_review'} for t in state['tasks'].values())}),flush=True)
    else:
        state=GeneralWorkflow(root,config,emit=emit).run_quota(config['target'])
        print(json.dumps({'status':state['status'],'completed_research':state['completed_research'],'target':config['target']}),flush=True)
    return 0 if state['status']=='completed' else 2


if __name__=='__main__':raise SystemExit(main())
