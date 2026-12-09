"""Finish active campaigns, revalidate saved responses, audit, and publish stable outputs."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse,json,sys,time,subprocess
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from medchem_scout.core.checkpoints import RunLock,read_json,atomic_json,atomic_bytes
from medchem_scout.general.audit import audit_run,publish_bundle
from medchem_scout.general.profiles import INSTRUCTIONS,COMMON


def main():
    p=argparse.ArgumentParser();p.add_argument('--runs',nargs='+',required=True);p.add_argument('--output',required=True);p.add_argument('--ocr-run')
    args=p.parse_args();output=Path(args.output).resolve();output.mkdir(parents=True,exist_ok=True)
    def finish(path):
        root=Path(path).resolve();deadline=time.time()+24*3600
        print(json.dumps({'dataset':root.name,'phase':'waiting_for_campaign'}),flush=True)
        while True:
            try:
                with RunLock(root/'run.lock'):
                    config=read_json(root/'config.json')
                    if not config:raise ValueError('Missing campaign config')
                    addition=' Do not substitute a Ymin/Ymax value defined as residual or remaining protein, or calculate Dmax by subtracting it from 100.'
                    old=INSTRUCTIONS['Dmax'].replace(addition,'')+COMMON
                    for field in config['profile']['fields']:
                        if field['name']=='Dmax' and field['instruction']==old:field['instruction']=INSTRUCTIONS['Dmax']+COMMON
                    atomic_json(root/'config.json',config)
                break
            except RuntimeError:
                if time.time()>deadline:raise TimeoutError('Campaign still running after 24 hours')
                time.sleep(30)
        print(json.dumps({'dataset':root.name,'phase':'final_validation'}),flush=True)
        # Re-run locally checked steps against the final code. Identical prompts
        # reuse LLM checkpoints; newly recoverable IUPAC names use local OPSIN.
        command=[sys.executable,'-X','utf8','-B','-u',str(Path(__file__).with_name('run_general_campaign.py')),'--output',str(root),'--resume']
        with (root/'final_validation_console.log').open('w',encoding='utf-8') as log:
            process=subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=False)
        report=audit_run(root)
        if process.returncode:
            report['status']='needs_attention';report.setdefault('issues',[]).append('Final validation process exited with code '+str(process.returncode))
            atomic_json(root/'quality_audit.json',report)
        publish_bundle(root,output/root.name)
        print(json.dumps({'dataset':root.name,**{k:report[k] for k in ['status','research_articles','accepted_structures','metrics']}}),flush=True)
        return report
    def safe_finish(path):
        try:return finish(path)
        except Exception as exc:
            root=Path(path).resolve()
            report={'status':'failed','run':str(root),'issues':['Final validation failed: '+type(exc).__name__],
                    'research_articles':0,'accepted_structures':0,'skipped_reviews':0,'metrics':{},
                    'counts':{'compounds':0},'selected_article_names':[]}
            atomic_json(output/root.name/'quality_audit.json',report)
            print(json.dumps({'dataset':root.name,'phase':'failed','error':type(exc).__name__}),flush=True)
            return report
    atomic_json(output/'completion.json',{'status':'running','phase':'waiting_for_campaigns_then_final_validation'})
    with ThreadPoolExecutor(max_workers=len(args.runs)) as pool:reports=list(pool.map(safe_finish,args.runs))
    ocr={}
    if args.ocr_run:
        deadline=time.time()+24*3600
        while True:
            ocr=read_json(Path(args.ocr_run)/'ocr_status.json',{})
            if ocr.get('status')!='running':break
            if time.time()>deadline:raise TimeoutError('OCR still running after 24 hours')
            time.sleep(30)
    summary={'status':'completed' if all(r['status']=='passed' for r in reports) and (not args.ocr_run or ocr.get('status')=='completed') else 'needs_attention',
             'finished_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'campaigns':reports,
             'ocr':{'status':ocr.get('status'),'completed':sum(t.get('status')=='completed' for t in ocr.get('tasks',{}).values()),'total':len(ocr.get('tasks',{})),
                    'issues':[{'article_id':aid,**t} for aid,t in ocr.get('tasks',{}).items() if t.get('status')!='completed']}}
    atomic_json(output/'completion.json',summary)
    lines=['# MedChem extraction validation','',f"Status: {summary['status']}",'','| Dataset | Research articles | Reviews skipped | Compounds | Accepted structures | SAR statements |','| --- | ---: | ---: | ---: | ---: | ---: |']
    for r in reports:lines.append(f"| {Path(r['run']).name} | {r['research_articles']} | {r['skipped_reviews']} | {r['counts']['compounds']} | {r['accepted_structures']} | {r['metrics'].get('SAR',0)} |")
    lines+=['','Main-text OCR: '+str(summary['ocr']), '', 'All prompts and generated knowledge descriptions use English. Reviews are skipped before structure/activity/SAR extraction. SI is local text only, with no OCR.', '', 'The audit checks schema, referential integrity, evidence links, language, review exclusion and export row counts. It does not establish expert-verified precision or recall. Missing structures and unverified values remain visible in the review queue.']
    for r in reports:
        lines+=['',f"## {Path(r['run']).name}",'','Article folders: '+', '.join(r['selected_article_names']),'','Metrics: '+json.dumps(r['metrics']), '', 'Issues: '+json.dumps(r['issues'])]
    atomic_bytes(output/'VALIDATION_REPORT.md',('\n'.join(lines)+'\n').encode('utf-8'))
    return 0 if summary['status']=='completed' else 2


if __name__=='__main__':raise SystemExit(main())
