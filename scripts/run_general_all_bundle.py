"""Run the finite, authorized all-paper batch and publish separate/merged tables."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse,json,subprocess,sys,time
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from medchem_scout.core.checkpoints import read_json,atomic_json,atomic_bytes,RunLock
from medchem_scout.general.audit import audit_run,publish_bundle
from medchem_scout.general.export import export_knowledge,table_bytes
from medchem_scout.general.profiles import template,validate
from medchem_scout.general.measurements import normalize_results


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--root',default='runs/general_validation/all_papers')
    parser.add_argument('--publish-only',action='store_true',help='Revalidate and publish stored results locally without provider requests')
    args=parser.parse_args();base=Path(args.root).resolve();out=base/'deliverables'
    atomic_json(out/'completion.json',{'status':'running','phase':'local_revalidation' if args.publish_only else 'all_paper_extraction'})
    def run(name):
        root=base/name
        command=[sys.executable,'-X','utf8','-B','-u',str(Path(__file__).with_name('run_general_campaign.py')),'--output',str(root),'--resume','--all']
        print(json.dumps({'dataset':name,'phase':'local_revalidation' if args.publish_only else 'extract_all'}),flush=True)
        if args.publish_only:
            with RunLock(root/'run.lock'):
                config=read_json(root/'config.json');state=read_json(root/'state.json')
                results=[read_json(root/'articles'/g['article_id']/'result.json') for g in config['groups']]
                results=normalize_results([r for r in results if r],config['profile'])
                for result in results:
                    article=result['article'];aid=article['article_id']
                    for field in config['profile']['fields']:
                        if field['enabled']:article.setdefault('field_status',{})[field['name']]='extracted' if any(v['field']==field['name'] for v in result['observations']) else 'not_reported_or_not_verified'
                    atomic_json(root/'articles'/aid/'result.json',result)
                    if aid in state.get('tasks',{}):state['tasks'][aid]['observations']=len(result['observations'])
                state['exports']=export_knowledge(root,results,config['profile'],state);atomic_json(root/'state.json',state)
            exit_code=0 if state['status']=='completed' else 2
        else:
            with (root/'console.log').open('w',encoding='utf-8') as log:
                process=subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=False)
            exit_code=process.returncode
        report=audit_run(root);report['process_exit_code']=exit_code
        atomic_json(root/'quality_audit.json',report);publish_bundle(root,out/name)
        print(json.dumps({'dataset':name,'phase':'audited','status':report['status'],'counts':report.get('counts',{})}),flush=True)
        return report
    with ThreadPoolExecutor(max_workers=2) as pool:reports=list(pool.map(run,['nlrp3','gspt1']))
    results=[];groups=[];tasks={};input_rows=[];seen=set()
    for name in ['nlrp3','gspt1']:
        root=base/name;config=read_json(root/'config.json');state=read_json(root/'state.json')
        for g in config['groups']:
            if g['article_id'] in seen:raise ValueError('Cross-dataset duplicate main requires an explicit merge')
            seen.add(g['article_id']);groups.append(g)
            result=read_json(root/'articles'/g['article_id']/'result.json')
            if result:results.append(result)
            task=state.get('tasks',{}).get(g['article_id'],{})
            tasks[g['article_id']]=task
            input_rows.append({'dataset':g.get('dataset',name),'article_id':g['article_id'],
                'source_groups':g.get('source_groups',[g['name']]),'main':g.get('main',''),
                'input_status':g['status'],'extraction_status':task.get('status','not_processed'),
                'document_type':result['article'].get('document_type','') if result else '',
                'reason':g.get('issues',[])})
    profile=template('inhibitor');profile['name']='all_pharmacology'
    fields={f['name']:f for kind in ['inhibitor','degrader'] for f in template(kind)['fields']}
    profile['fields']=[fields[n] for n in ['IC50','Ki','Kd','DC50','Dmax','SAR']];profile=validate(profile)
    root=base/'combined';root.mkdir(exist_ok=True)
    state={'status':'completed' if all(r['status']=='passed' for r in reports) else 'needs_attention','tasks':tasks}
    with RunLock(root/'run.lock'):
        atomic_json(root/'config.json',{'groups':groups,'profile':profile,'all_papers':True})
        atomic_json(root/'input_manifest.json',groups)
        state['exports']=export_knowledge(root,results,profile,state);atomic_json(root/'state.json',state)
        combined=audit_run(root);publish_bundle(root,out/'combined')
    columns=['dataset','article_id','source_groups','main','input_status','extraction_status','document_type','reason']
    atomic_bytes(out/'input_audit.csv',table_bytes(input_rows,columns))
    invalid=[r for r in input_rows if r['input_status']!='ready']
    summary={'status':('completed_with_input_issues' if invalid else 'completed') if all(r['status']=='passed' for r in reports+[combined]) else 'needs_attention',
        'finished_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'campaigns':reports,'combined':combined,
        'unique_inputs':len(input_rows),'valid_main_texts':sum(r['input_status']=='ready' for r in input_rows),
        'input_issues':invalid,'output':str(out)}
    atomic_json(out/'completion.json',summary)
    lines=['# All-paper extraction validation','',f"Status: {summary['status']}",'',
        '| Dataset | Research articles | Reviews skipped | Compounds | Accepted structures | SAR statements |',
        '| --- | ---: | ---: | ---: | ---: | ---: |']
    for name,r in zip(['NLRP3','GSPT1','Combined'],reports+[combined]):
        lines.append(f"| {name} | {r['research_articles']} | {r['skipped_reviews']} | {r['counts']['compounds']} | {r['accepted_structures']} | {r['metrics'].get('SAR',0)} |")
    lines+=['',f"Unique inputs: {len(input_rows)}. Valid main texts: {summary['valid_main_texts']}. Input issues: {len(invalid)}.",
        '', 'All generated knowledge uses English. Source quotations, identifiers and source paths are preserved. SI uses local text only; no SI OCR.',
        '', 'Each dataset and the combined folder contains six CSV tables plus JSON, SQLite and XLSX versions. input_audit.csv records all distinct main inputs, including skipped reviews and invalid inputs.',
        '', 'Observations contain all extracted properties, including SAR. sar_statements is the text-property subset and must not be added to observations when counting unique results.',
        '', 'Consistency checks do not establish expert-verified extraction precision or recall. Missing and conflicting structures and unsupported candidates remain visible in review_queue.csv.',
        '', 'Metrics: '+json.dumps(combined['metrics']), '', 'Input issues: '+json.dumps(invalid,ensure_ascii=False)]
    atomic_bytes(out/'VALIDATION_REPORT.md',('\n'.join(lines)+'\n').encode('utf-8'))
    print(json.dumps({'status':summary['status'],'output':str(out),'counts':combined['counts']}),flush=True)
    return 0 if summary['status'].startswith('completed') else 2


if __name__=='__main__':raise SystemExit(main())
