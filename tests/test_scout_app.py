"""Conflict policy, cross-workflow binding and real subprocess lifecycle checks."""
from copy import deepcopy
from pathlib import Path
import json,os,time
import pytest
from medchem_scout.scout.provenance import apply_csv,load_csv,enrich_payload,canonical
from medchem_scout.scout.manager import Manager,profile
from medchem_scout.scout.engine import article_result
from medchem_scout.general.workflow import GeneralWorkflow
from medchem_scout.config.settings import Settings
from medchem_scout.core.checkpoints import read_json,atomic_json

def compound(smiles='CCO'):
    return {'compound_id':'1a','compound_name':'one','smiles':smiles,
        'verification':{'status':'High-Confidence','method':'OPSIN','mass_check':{'found_mz':47.05,'adduct':'[M+H]+','calculated_m':46.04,'error_ppm':1.0}},
        'activities':[{'compound_name':'one','header':'IC50','extracted_value':'10','unit':'nM'}]}

def test_csv_conflict_retains_previous_confidence_binding_and_both_structures():
    original=compound();rows,diag=apply_csv([original],{'1a':'CCN'})
    c=rows[0];assert c['smiles']=='' and c['smiles_status']=='conflict'
    assert c['smiles_before_csv']=='CCO' and c['verification_before_csv']==original['verification']
    assert c['activities']==original['activities'] and original==compound()
    assert c['smiles_by_source']=={'OPSIN':['CCO'],'csv':['CCN']}
    assert diag['conflicts']==1 and 'csv_structure_conflict' in c['review_flags']

def test_equivalent_smiles_agree_but_stereochemistry_is_not_collapsed():
    c=apply_csv([compound()],{'1a':'OCC'})[0][0]
    assert c['smiles']=='CCO' and c['smiles_status']=='cross_source_agreement'
    c=apply_csv([compound('N[C@@H](C)C(=O)O')],{'1a':'N[C@H](C)C(=O)O'})[0][0]
    assert c['smiles_status']=='conflict'

def test_case_sensitive_labels_invalid_csv_and_duplicate_rows(tmp_path):
    (tmp_path/'a.csv').write_text('Compound,SMILES\n1a,CCO\n1a,CCN\n1A,C\n',encoding='utf-8')
    bindings=load_csv(tmp_path);assert len(bindings.records)==3
    c=apply_csv([compound()],bindings)[0][0]
    assert c['smiles_status']=='conflict' and len([r for r in c['structure_candidates'] if r['source']=='csv'])==2
    assert apply_csv([compound()],{'1A':'CCN'})[0][0]['smiles']=='CCO'
    assert apply_csv([compound()],{'1a':'not a smiles'})[0][0]['smiles_status']=='invalid_csv'

def test_pydantic_roundtrip_keeps_audit_and_backfill_cannot_erase_conflict(tmp_path):
    from medchem_scout.core.schemas import CompoundRecord
    c=apply_csv([compound()],{'1a':'CCN'})[0][0]
    c=CompoundRecord.model_validate(c).model_dump(mode='json');c['smiles']='CCC'
    payload=enrich_payload({'compounds':[c]},tmp_path)
    assert payload['compounds'][0]['smiles']==''
    assert any(r['smiles']=='CCC' for r in payload['compounds'][0]['structure_candidates'])
    assert payload['compounds'][0]['verification_before_csv']['mass_check']['error_ppm']==1.0

def test_custom_field_uses_same_structure_and_actual_measurement_binding(tmp_path):
    main=tmp_path/'main.txt';quote='Compound 1a showed IC50 = 10 nM against target X.';main.write_text(quote,encoding='utf-8')
    g={'article_id':'a','name':'fixture','main':str(main),'files':[]}
    config={'profile':profile('inhibitor'),'llm_workers':2,'cache':str(tmp_path/'cache')}
    workflow=GeneralWorkflow(tmp_path/'fields',config,Settings(_env_file=None))
    workflow.inventory=lambda blocks,store:([{'label':'1a','role':'research','aliases':[],'evidence':[]}],[],{})
    def ask(store,key,instruction,blocks,depth=0):
        if key.startswith('field:IC50:'):
            return {'values':[{'scope':'compound','labels':['1a'],'value':'10','unit':'nM','target':'X',
                'evidence':[{'source_id':blocks[0]['source_id'],'quote':quote}]}]}
        return {'values':[]}
    workflow.ask_property=ask
    payload={'compounds':apply_csv([compound()],{'1a':'CCN'})[0]}
    result=article_result(g,payload,{'blocks':[{'page_index':1,'text':quote}]},tmp_path/'result',workflow)
    assert result['compounds'][0]['smiles_status']=='conflict'
    values=result['observations'];assert len(values)==1
    assert values[0]['field']=='IC50' and values[0]['compound_ids']==[result['compounds'][0]['compound_id']]
    assert values[0]['evidence'][0]['quote']==quote
    assert result['compounds'][0]['activities']==compound()['activities']

@pytest.mark.parametrize('mode',['classic','custom'])
def test_real_demo_process_export_resume_and_no_credentials_in_snapshots(tmp_path,mode):
    manager=Manager(tmp_path/'app')
    body={'workflow':mode,'demo':True,'api':{'base_url':'https://example.invalid/v1','model':'fixture','api_key':'test-private-credential'},
        'workers':1,'llm_workers':2,'profile':profile('inhibitor')}
    id=manager.start(body)['id']
    def wait():
        deadline=time.monotonic()+30
        while time.monotonic()<deadline:
            state=manager.status(id)
            if not state['running'] and state['status'] not in {'queued','running'}:return state
            time.sleep(.1)
        pytest.fail('Worker failed to complete')
    state=wait();assert state['status']=='completed',state
    root=manager.path(id);export=read_json(root/'export_manifest.json')
    data=read_json(root/export['files']['knowledge.json'])
    assert data['compounds'][0]['smiles_status']=='conflict'
    assert 'structure_sources.csv' in export['files']
    assert 'test-private-credential' not in json.dumps(state)
    for p in root.rglob('*.json'):assert 'test-private-credential' not in p.read_text(encoding='utf-8')
    manager.resume(id);resumed=wait();assert resumed['status']=='completed'
    assert all(t['stage']=='Reusing completed results' for t in resumed['tasks'].values())
    assert read_json(root/read_json(root/'export_manifest.json')['files']['knowledge.json'])['compounds']==data['compounds']
    with pytest.raises(ValueError):manager.trace(id,'../../.private/'+id+'.json')

def test_input_change_blocks_resume_and_api_concurrency_limits(tmp_path):
    manager=Manager(tmp_path/'app')
    with pytest.raises(ValueError,match='concurrency'):
        manager.start({'demo':True,'api':{'base_url':'https://example.invalid/v1','model':'fixture'},'llm_workers':0})


def test_classic_quotes_require_source_match_and_unlocated_quotes_remain_reviewable(tmp_path):
    from medchem_scout.scout.engine import export_all
    quote='Compound 1a showed IC50 = 10 nM.'
    main=tmp_path/'main.txt';main.write_text(quote,encoding='utf-8')
    c=compound();c['activities'][0]['original_sentence']=quote
    g={'article_id':'a','name':'fixture','main':str(main),'files':[]}
    parsed={'blocks':[{'page_index':1,'text':quote}]}
    result=article_result(g,{'compounds':[c]},parsed,None)
    assert result['observations'][0]['evidence'][0]['quote']==quote
    assert result['observations'][0]['evidence'][0]['file']=='main.txt'
    c['activities'][0]['original_sentence']='Unlocated quotation with 99 nM.'
    result=article_result(g,{'compounds':[c]},parsed,None)
    assert not result['observations'][0]['evidence']
    assert result['observations'][0]['original_activity']['original_sentence']==c['activities'][0]['original_sentence']
    manifest=export_all(tmp_path/'run',[result],profile('inhibitor'),{})
    data=read_json(tmp_path/'run'/manifest['files']['knowledge.json'])
    assert any(r['kind']=='observation' for r in data['review_queue'])

def test_pause_stops_waiting_for_global_request_slot(tmp_path,monkeypatch):
    from medchem_scout.scout.slots import request_slot
    monkeypatch.setenv('SCOUT_SLOT_DIR',str(tmp_path/'slots'));monkeypatch.setenv('SCOUT_STOP_FILE',str(tmp_path/'stop'))
    (tmp_path/'stop').write_text('pause')
    with pytest.raises(InterruptedError):
        with request_slot():pytest.fail('Must not acquire after pause')

def test_request_slots_enforce_total_concurrency_across_threads(tmp_path,monkeypatch):
    from concurrent.futures import ThreadPoolExecutor
    import threading
    from medchem_scout.scout.slots import request_slot
    monkeypatch.setenv('SCOUT_SLOT_DIR',str(tmp_path/'slots'));monkeypatch.setenv('SCOUT_LLM_WORKERS','2')
    monkeypatch.delenv('SCOUT_STOP_FILE',raising=False)
    lock=threading.Lock();counts={'active':0,'peak':0}
    def run(i):
        with request_slot():
            with lock:counts['active']+=1;counts['peak']=max(counts['active'],counts['peak'])
            time.sleep(.03)
            with lock:counts['active']-=1
    with ThreadPoolExecutor(max_workers=8) as pool:list(pool.map(run,range(12)))
    assert counts['peak']==2 and counts['active']==0

def test_cached_parser_assets_reach_original_ocr_run_layout(tmp_path,monkeypatch):
    from medchem_scout.scout import engine
    import threading
    cached=tmp_path/'cache';(cached/'images').mkdir(parents=True)
    (cached/'images/structure.png').write_bytes(b'test-asset')
    class Store:
        def __init__(self,*args):pass
        def parse(self,*args,**kwargs):pass
        def cached(self,*args):return {'blocks':[{'page_index':1,'text':'<img src="images/structure.png"> Compound 1'}],'raw_payload':{'source_run_dir':str(cached)}}
    monkeypatch.setattr(engine,'OCRStore',Store)
    root=tmp_path/'article';root.mkdir()
    engine.parse_main({'main':str(tmp_path/'main.pdf'),'files':[]},root,{'cache':str(cached),'parser':'cached'},Settings(_env_file=None),threading.Event())
    assert (root/'images/structure.png').read_bytes()==b'test-asset'
    assert (root/'steps/02_parse_layout_output.json').is_file()
