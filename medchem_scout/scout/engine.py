"""Original full extraction plus configurable fields over the same structures."""
from pathlib import Path
from copy import deepcopy
from concurrent.futures import ThreadPoolExecutor,as_completed
import csv,io,json,os,subprocess,sys,time
from medchem_scout.core.checkpoints import atomic_json,atomic_bytes,read_json,digest,Checkpoints
from medchem_scout.general.ingest import local_text,source_blocks
from medchem_scout.general.ocr import OCRStore
from medchem_scout.general.workflow import GeneralWorkflow
from medchem_scout.general.tables import prepare_tables
from medchem_scout.general.export import export_knowledge
from medchem_scout.scout.provenance import canonical,reconcile,add_candidate,apply_csv
from medchem_scout.core.evidence import contains_quote

def parse_main(g,root,config,settings,stop):
    store=OCRStore(config['cache'],settings,stop)
    main=Path(g['main'])
    if config.get('parse_manifest'):store.import_manifest(config['parse_manifest'])
    if main.suffix.lower()=='.pdf' and config.get('parser')!='local':
        store.parse(main,require_cached=config.get('parser')=='cached')
        parsed=store.cached(main)
    else:
        blocks=local_text(main)
        parsed={'parser_backend':'local','pages':len(blocks),'blocks':[
            {'block_id':str(i),'page_index':b.get('page') or 1,'block_type':'paragraph','text':b['text'],
             'raw_payload':{'file':str(main),'locator':b.get('locator','')}} for i,b in enumerate(blocks)]}
    if not parsed or not any(b.get('text','').strip() for b in parsed.get('blocks',[])):
        raise ValueError('No readable main text; select OCR for image-only PDF')
    parsed['raw_payload']={**parsed.get('raw_payload',{}),'source_pdf':str(main)}
    asset_root=parsed.get('raw_payload',{}).get('source_run_dir')
    if asset_root:
        from medchem_scout.core.shared_utils import sync_parse_assets
        atomic_json(root/'asset_import.json',sync_parse_assets(Path(asset_root),root))
    artifact={'parsed_document':parsed,'parse_artifact':{'source_pdf':str(main)}}
    atomic_json(root/'parse.json',artifact)
    atomic_json(root/'steps/02_parse_layout_output.json',artifact)
    si=[]
    for f in g['files']:
        if f['role']!='si':continue
        from medchem_scout.general.si_text import read_si
        for b in read_si(f['path'],Path(config['cache'])):
            si.append({'block_id':str(len(si)),'page_index':b.get('page') or 1,'block_type':b.get('block_type','paragraph'),
                'text':b['text'],'raw_payload':{'file':f['name'],'source_id':b.get('source_id','')}})
    atomic_json(root/'si_blocks.json',{'blocks':si})
    return parsed

def full_article(g,root,config,settings,stop,emit):
    root=Path(root);root.mkdir(parents=True,exist_ok=True)
    final=root/'result.json';receipt=read_json(root/'complete.json',{})
    signature=digest([config['signature'],g])
    if receipt.get('signature')==signature and final.exists():
        emit(g,'Reusing the complete extraction checkpoint');return read_json(final),read_json(root/'parse.json')['parsed_document']
    if stop.is_set():raise InterruptedError('Paused')
    emit(g,'Parsing main text and SI');parsed=parse_main(g,root,config,settings,stop)
    args=[sys.executable,'-m','medchem_scout.pipelines.full_from_parse',str(root/'steps/02_parse_layout_output.json'),
        '--output',str(final),'--run-dir',str(root),'--si-blocks',str(root/'si_blocks.json'),
        '--structure-llm-concurrency',str(config['llm_workers']),
        '--opsin-jar-path',settings.opsin_jar_path,'--table-boost' if config['table_boost'] else '--no-table-boost']
    if config.get('java_path'):args+=['--java-path',config['java_path']]
    table_group,table_reports=prepare_tables(g,Path(config['cache']),config['profile']['fields'])
    atomic_json(root/'table_mapping.json',table_reports)
    for f in table_group['files']:
        if f['role']=='table' and Path(f['path']).suffix.lower()=='.csv':args+=['--csv-file',f['path']]
    if not config.get('pubchem',True):args.append('--skip-pubchem')
    if not config.get('structure_ocr',False):args.append('--disable-structure-ocr')
    env=dict(os.environ,SCOUT_RUN_SIGNATURE=signature)
    emit(g,'Original multi-source structure and activity extraction')
    with (root/'process.log').open('a',encoding='utf-8') as log:
        process=subprocess.Popen(args,stdout=log,stderr=subprocess.STDOUT,env=env,
            creationflags=subprocess.CREATE_NO_WINDOW if os.name=='nt' else 0)
        latest=''
        while process.poll() is None:
            files=list((root/'steps').rglob('*.json')) if (root/'steps').exists() else []
            if files:
                name=max(files,key=lambda p:p.stat().st_mtime).name
                if name!=latest:emit(g,('Pausing; waiting for active requests: ' if stop.is_set() else '')+name);latest=name
            time.sleep(.5)
    if stop.is_set():raise InterruptedError('Paused')
    if process.returncode:raise RuntimeError('Original extraction process failed; see process.log')
    payload=read_json(final,{})
    if 'compounds' not in payload or payload.get('interrupted_at'):raise RuntimeError('Incomplete original extraction')
    atomic_json(root/'complete.json',{'signature':signature})
    return payload,parsed

def as_compound(c,aid):
    label=str(c.get('compound_id') or c.get('compound_name') or 'UNASSIGNED')
    names=[c.get('compound_name','')]
    row={**deepcopy(c),'compound_id':digest([aid,label])[:24],'label':label,'name':c.get('compound_name',''),
        'aliases':[x for x in names if x and x!=label],'role':'original_pipeline','iupac':'','evidence':[],
        'review_flags':list(c.get('review_flags',[]))}
    row['legacy_compound_id']=label
    if not row.get('smiles'):row['review_flags']=sorted(set(row['review_flags']+['missing_structure']))
    return row


def legacy_citations(quote,blocks):
    """Link a retained legacy quote only when present in the parsed source."""
    if not quote:return []
    sources={b['source_id']:b for b in blocks}
    starts=[b for b in blocks if contains_quote(quote,b['text'])]
    if not starts:
        starts=[b for i,b in enumerate(blocks) if contains_quote(quote,'\n'.join(x['text'] for x in blocks[i:i+3]))]
    return GeneralWorkflow.citations({'evidence':[{'source_id':b['source_id'],'quote':quote} for b in starts]},sources)

def article_result(g,payload,parsed,root,workflow=None):
    aid=g['article_id'];compounds=[as_compound(c,aid) for c in payload.get('compounds',[])]
    article={'article_id':aid,'name':g['name'],'main':g['main'],'dataset':g.get('dataset',''),
        'title':'','doi':'','document_type':payload.get('article_type','unknown'),
        'status':'completed_with_review' if any(c['review_flags'] for c in compounds) else 'completed',
        'si_status':[],'field_status':{},'coverage':{},'review_flags':[],
        'classification_confidence':payload.get('classification_confidence'),
        'classification_evidence':payload.get('classification_evidence',{}),
        'legacy_warnings':deepcopy(payload.get('warnings',[]))}
    main=source_blocks(g['main'],[{'page':b.get('page_index'), 'locator':'block:'+str(i),
        'text':b['text'],'block_type':b.get('block_type','paragraph')} for i,b in enumerate(parsed['blocks'])],'main')
    observations=[];rejects=[];tables=[];unmatched=[]
    if workflow:
        store=Checkpoints(Path(root)/'checkpoints')
        inventory,excluded,_=workflow.inventory(main,store)
        # Keep original bindings and preserve unmatched generalized candidates for review.
        existing={c['label']:c for c in compounds}
        for c in inventory:
            matches=[v for v in compounds if c['label'] in [v['label']]+v['aliases']]
            if len(matches)==1:
                matches[0]['evidence']=c['evidence'];matches[0]['role']=c['role']
                matches[0]['aliases']=sorted(set(matches[0]['aliases']+c['aliases']))
            elif not matches:
                c.update(compound_id=digest([aid,c['label']])[:24],smiles='',iupac='',structure_candidates=[],smiles_by_source={},smiles_status='missing')
                c['review_flags'].append('missing_multisource_structure');compounds.append(c)
            else:unmatched.append({'label':c['label'],'reason':'ambiguous_structure_binding'})
        grouped,sheets=prepare_tables(g,workflow.cache,workflow.profile['fields'])
        activity,tables=workflow.tables(grouped);tables+=sheets
        # Spreadsheets are normalized to CSV by the inherited table mapper.
        from medchem_scout.molglue.compound_csv import read_compounds
        for f in grouped['files']:
            if f['role']!='table' or not f.get('sheet'):continue
            try:rows=read_compounds(f['path'])
            except ValueError:continue
            for record in rows:
                candidates=[c for c in compounds if record['compound_id'] in [c['label']]+c['aliases'] or record['name'] in [c['label']]+c['aliases']]
                if len(candidates)==1:
                    c=candidates[0];updated=reconcile(c,[{'source':'csv','origin':'spreadsheet','smiles':record['smiles'],
                        'canonical_smiles':record['canonical_smiles'],'file':f['name'],'sheet':f['sheet'],'row':record['csv_record']}])
                    c.clear();c.update(updated)
        enabled=[f for f in workflow.profile['fields'] if f['enabled']]
        with ThreadPoolExecutor(max_workers=min(len(enabled),workflow.config['llm_workers'])) as pool:
            futures={pool.submit(workflow.properties,deepcopy(compounds),
                (main if 'main' in f['sources'] else [])+(activity if 'activity_csv' in f['sources'] else []),store,f):f for f in enabled}
            for future in as_completed(futures):
                workflow.check();field=futures[future];values,bad,coverage=future.result()
                observations+=values;rejects +=[{**r,'field':field['name']} for r in bad];article['coverage'][field['name']]=coverage
        article['field_status']={f['name']:'reported' if any(r['field']==f['name'] for r in observations) else 'not_reported_or_not_verified' for f in enabled}
    else:
        for c in compounds:
            for i,a in enumerate(c.get('activities',[])):
                quote=a.get('original_sentence','') or a.get('context','')
                evidence=legacy_citations(quote,main)
                observations.append({'observation_id':digest([aid,c['compound_id'],i,a])[:24],
                    'article_id':aid,'compound_ids':[c['compound_id']],'labels':[c['label']],'field':a.get('header',''),
                    'scope':'compound','series':'','value':a.get('extracted_value',''),'unit':a.get('unit',''),
                    'target':a.get('target',''),'system':a.get('cell_type',''),'time':'','method':a.get('metric_name',''),
                    'statement':quote,'design_summary':'','derivation':'original_pipeline',
                    'evidence':evidence,'review_flags':[] if evidence else ['legacy_quote_not_located_in_parsed_main'],
                    'original_activity':a})
    for value in observations:
        value['article_id']=aid
        value['compound_ids']=[c['compound_id'] for c in compounds if c['label'] in value['labels']]
        value.setdefault('observation_id',digest([aid,{k:v for k,v in value.items() if k!='evidence'}])[:24])
        value['evidence']=list({e['evidence_id']:e for e in value['evidence']}.values())
    if any(c['review_flags'] for c in compounds) or any(v['review_flags'] for v in observations):article['status']='completed_with_review'
    return {'article':article,'compounds':compounds,'observations':observations,'rejected':rejects,'unmatched_names':unmatched,'tables':tables}

def export_all(root,results,profile,state):
    manifest=export_knowledge(root,results,profile,state)
    rows=[]
    for result in results:
        for c in result['compounds']:
            for v in c.get('structure_candidates',[]):
                rows.append({'article_id':result['article']['article_id'],'compound_id':c['compound_id'],'label':c['label'],
                    'final_smiles':c.get('smiles',''),'smiles_status':c.get('smiles_status',''),**v})
    columns=['article_id','compound_id','label','source','smiles','canonical_smiles','final_smiles','smiles_status','file','sheet','row','page','iupac','validation','confidence']
    output=io.StringIO(newline='');writer=csv.DictWriter(output,fieldnames=columns,extrasaction='ignore');writer.writeheader()
    for row in rows:writer.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list)) else v for k,v in row.items()})
    relative=f"exports/{manifest['generation']}/structure_sources.csv"
    atomic_bytes(Path(root)/relative,output.getvalue().encode('utf-8-sig'))
    manifest['files']['structure_sources.csv']=relative
    atomic_json(Path(root)/'export_manifest.json',manifest)
    return manifest
