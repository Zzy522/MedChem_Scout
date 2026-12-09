"""Recover one failed atomic property node by splitting its recorded input."""
from pathlib import Path
import argparse,json,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from medchem_scout.core.checkpoints import Checkpoints,read_json,digest
from medchem_scout.general.workflow import GeneralWorkflow,SAFETY,VERSION


def main():
    p=argparse.ArgumentParser();p.add_argument('--run',required=True);p.add_argument('--article',required=True)
    p.add_argument('--log',required=True);p.add_argument('--key',required=True);p.add_argument('--scratch',required=True)
    args=p.parse_args();root=Path(args.run).resolve();log=Path(args.log).resolve()
    if not log.is_relative_to(root/'requests'):p.error('Request log must belong to the run')
    config=read_json(root/'config.json');group=next(g for g in config['groups'] if g['name']==args.article)
    aid=group['article_id'];source=Checkpoints(root/'articles'/aid/'checkpoints')
    entries=[json.loads(line) for line in log.read_text('utf-8').splitlines()]
    entry=next(e for e in entries if e.get('event')=='ask_json_parse' and e.get('parse_error'))
    original=entry['user_prompt']
    if not original.startswith(SAFETY+'\n'):p.error('Recorded prompt does not match the current safety contract')
    instruction,text=original[len(SAFETY)+1:].split('\nDOCUMENT:\n',1);data=json.loads(text)
    scratch=Path(args.scratch).resolve()
    class RecoveryStore(Checkpoints):
        def get(self,key,signature):
            value=super().get(key,signature)
            return value if value is not None else source.get(key,signature)
    workflow=GeneralWorkflow(scratch,config);store=RecoveryStore(scratch/'checkpoints')
    signature=digest([VERSION,workflow.settings.llm_model_strong,workflow.settings.dashscope_base_url,workflow.settings.llm_temperature,original])
    if source.get(args.key,signature) is not None:
        print('Node already recovered; no provider request made',flush=True);return 0
    store.put('adaptive-split:'+args.key,signature,{'reason':'recorded_truncated_response','strategy':'split_input'})
    response=workflow.ask_property(store,args.key,instruction,data)
    status=read_json(root/'state.json')['tasks'][aid]['status']
    if status!='failed':raise RuntimeError('Article is no longer idle in failed state; recovery was retained only in scratch')
    if source.get(args.key,signature) is None:
        # Other article workers do not write this failed node. Publish complete
        # child checkpoints atomically before the campaign retries the article.
        for path in (scratch/'checkpoints').glob('*.json'):
            record=read_json(path);source.put(record['key'],record['signature'],record['payload'])
    print(json.dumps({'article':args.article,'node':args.key,'values':len(response['values']),
        'calls':workflow.state['calls'],'cache_hits':workflow.state['cache_hits'],'strategy':'adaptive_split'}),flush=True)
    return 0


if __name__=='__main__':raise SystemExit(main())
