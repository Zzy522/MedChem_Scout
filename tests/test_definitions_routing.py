import csv
import io
import json
import tempfile
import threading
import unittest
from copy import deepcopy
from pathlib import Path
from unittest.mock import patch
from urllib.request import Request, urlopen

from medchem_scout.molglue.definitions import default_bundle, export_definitions, import_definitions
from medchem_scout.molglue.engine import Workflow
from medchem_scout.molglue.jobs import prepare_config, JobManager
from medchem_scout.web.server import make_server


class DefinitionTests(unittest.TestCase):
    def test_json_csv_roundtrip_including_multiline_and_empty_branch(self):
        bundle = default_bundle()
        bundle['profile']['fields']['CustomEffect'] = {'enabled': True, 'instruction': '中文, "引号"\n第二行'}
        for fmt in ['json', 'csv']:
            result = import_definitions(export_definitions(bundle, fmt), fmt, default_bundle())
            self.assertEqual(result, bundle)

    def test_simple_csv_targets_selected_branch_and_rejects_duplicates(self):
        result = import_definitions('field,enabled,instruction\nBindingEffect,true,保留描述\n', 'csv', default_bundle(), 'non_degrader')
        self.assertIn('BindingEffect', result['routing']['non_degrader_profile']['fields'])
        self.assertNotIn('BindingEffect', result['profile']['fields'])
        with self.assertRaises(ValueError):
            import_definitions('field,instruction\nBindingEffect,a\nBindingEffect,b\n', 'csv', default_bundle())
        with self.assertRaises(ValueError):
            import_definitions('field,instruction\nSMILES,generate\n', 'csv', default_bundle())

    def test_save_reload_definitions_api(self):
        with tempfile.TemporaryDirectory() as tmp:
            bundle = default_bundle()
            bundle['routing']['instruction'] = 'test saved prompt'
            for save in [True, False]:
                server = make_server(tmp, 0)
                thread = threading.Thread(target=server.serve_forever, daemon=True); thread.start()
                try:
                    url = f'http://127.0.0.1:{server.server_port}'
                    with urlopen(url + '/api/config') as r: config = json.load(r)
                    if save:
                        request = Request(url + '/api/save-definitions', data=json.dumps(bundle).encode(), headers={'X-Session-Token':config['token'], 'Content-Type':'application/json'})
                        with urlopen(request) as r: self.assertTrue(json.load(r)['ok'])
                    else:
                        self.assertEqual(config['routing']['instruction'], 'test saved prompt')
                finally:
                    server.shutdown(); server.server_close(); thread.join()


class RouteClient:
    def __init__(self, route=None): self.route = route; self.calls = []
    def ask_json(self, prompt):
        kind = prompt.splitlines()[0].split(': ')[1]; self.calls.append(kind)
        if kind == 'SCREEN': return {'document_type': 'original_research'}
        if kind == 'GLUE_ROUTE':
            return {'route': self.route or ('non_degrader' if 'NONDEGRADER' in prompt else 'degrader'), 'reason': 'offline fixture'}
        blocks = json.loads(prompt.split('\nDOCUMENT:\n')[1]); sid = blocks[0]['source_id']
        values = {'Name':'1','SMILES':'CCO'} if kind == 'IDENTITY' else (
            {'BindingEffect':'stabilizes interaction'} if 'BindingEffect' in prompt else {'PrimaryTargetDegInfo':'70% degradation'})
        quotes = {'Name':'Compound 1','SMILES':'CCO','BindingEffect':'stabilizes interaction','PrimaryTargetDegInfo':'70% degradation'}
        return {'records':[{'label':'1','fields':values,'evidence':[{'field':k,'quote':quotes[k],'source_id':sid} for k in values]}]}


class RoutingTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(); self.root=Path(self.tmp.name)
        self.paper=self.root/'paper.txt'
        self.paper.write_text('Original Research NONDEGRADER Compound 1 CCO stabilizes interaction. ' * 5, encoding='utf-8')
        self.bundle=default_bundle()
        self.bundle['profile']['fields']={'PrimaryTargetDegInfo':{'enabled':True,'instruction':'degradation'}}
        self.bundle['routing']['non_degrader_profile']['fields']={'BindingEffect':{'enabled':True,'instruction':'binding'}}
    def tearDown(self): self.tmp.cleanup()
    def config(self, root=None):
        return prepare_config({'input_path':str(self.paper),**self.bundle,'resolve_iupac':False,'merge_aliases':False,'backend':'local_text'}, root or self.root/'run')
    def test_route_uses_custom_fields_and_export_keeps_them(self):
        c=self.config(); fake=RouteClient(); w=Workflow(self.root/'run',c,llm_factory=lambda:fake)
        state=w.run(); self.assertEqual(state['status'],'completed')
        with (self.root/'run'/state['exports']['files']['molgluedb_import.csv']).open(encoding='utf-8-sig',newline='') as f: rows=list(csv.DictReader(f))
        self.assertEqual(rows[0]['BindingEffect'],'stabilizes interaction'); self.assertEqual(rows[0]['PrimaryTargetDegInfo'],'')
        before=list(fake.calls); w=Workflow(self.root/'run',c,llm_factory=lambda:fake); w.run(); self.assertEqual(fake.calls,before)
    def test_unknown_route_waits_before_extraction(self):
        fake=RouteClient('uncertain'); state=Workflow(self.root/'run',self.config(),llm_factory=lambda:fake).run()
        self.assertEqual(state['status'],'needs_attention'); self.assertNotIn('FIELDS',fake.calls)
    def test_empty_non_degrader_fields_wait_for_configuration(self):
        self.bundle['routing']['non_degrader_profile']['fields']={}; fake=RouteClient()
        state=Workflow(self.root/'run',self.config(),llm_factory=lambda:fake).run()
        self.assertEqual(next(iter(state['tasks'].values()))['status'],'needs_configuration'); self.assertNotIn('IDENTITY',fake.calls)
    def test_parallel_branches_do_not_share_profiles(self):
        directory=self.root/'papers'; (directory/'a').mkdir(parents=True); (directory/'b').mkdir()
        (directory/'a'/'main.txt').write_text('Original Research DEGRADER Compound 1 CCO 70% degradation. '*5,encoding='utf-8')
        (directory/'b'/'main.txt').write_text(self.paper.read_text(encoding='utf-8'),encoding='utf-8')
        c=prepare_config({'input_path':str(directory),**self.bundle,'resolve_iupac':False,'merge_aliases':False,'backend':'local_text'},self.root/'run')
        fake=RouteClient(); state=Workflow(self.root/'run',c,llm_factory=lambda:fake).run()
        evidence=json.loads((self.root/'run'/state['exports']['files']['extraction_evidence.json']).read_text(encoding='utf-8'))['records']
        self.assertEqual(len(evidence),2)
        for r in evidence:
            if r['glue_route']=='degrader': self.assertEqual(r['fields']['PrimaryTargetDegInfo'],'70% degradation'); self.assertNotIn('BindingEffect',r['fields'])
            else: self.assertEqual(r['fields']['BindingEffect'],'stabilizes interaction'); self.assertEqual(r['fields']['PrimaryTargetDegInfo'],'')
    def test_register_complete_run_does_not_launch(self):
        path=self.root/'external'/('a'*32); c=self.config(path); (path/'tasks').mkdir()
        manager=JobManager(self.root/'managed')
        self.assertEqual(manager.register_run(str(path)),'a'*32); self.assertFalse(manager.active)
        self.assertEqual(JobManager(self.root/'managed').run_path('a'*32),path)
        with self.assertRaises(ValueError): manager.register_run(str(path/'config.json'))

    def test_disabled_branch_skips_and_can_resume_when_enabled(self):
        self.bundle['routing']['branches']['non_degrader']=False
        fake=RouteClient(); c=self.config()
        state=Workflow(self.root/'run',c,llm_factory=lambda:fake).run()
        self.assertEqual(state['status'],'completed')
        self.assertEqual(next(iter(state['tasks'].values()))['status'],'skipped_branch')
        self.assertNotIn('IDENTITY',fake.calls)
        c['routing']['branches']['non_degrader']=True
        state=Workflow(self.root/'run',c,llm_factory=lambda:fake).run()
        self.assertEqual(state['record_count'],1)
        self.assertEqual(fake.calls.count('GLUE_ROUTE'),1)

    def test_fixed_non_degrader_never_calls_router(self):
        self.bundle['routing'].update(enabled=False,fixed_route='non_degrader')
        fake=RouteClient('degrader')
        state=Workflow(self.root/'run',self.config(),llm_factory=lambda:fake).run()
        self.assertNotIn('GLUE_ROUTE',fake.calls)
        self.assertIn('SCREEN',fake.calls)
        evidence=json.loads((self.root/'run'/state['exports']['files']['extraction_evidence.json']).read_text(encoding='utf-8'))['records']
        self.assertEqual(evidence[0]['fields']['BindingEffect'],'stabilizes interaction')

    def test_missing_fixed_selection_rejected_before_start(self):
        self.bundle['routing'].update(enabled=False,fixed_route='')
        with self.assertRaisesRegex(ValueError,'fixed category'): self.config()
        self.bundle['routing'].pop('fixed_route')
        with self.assertRaisesRegex(ValueError,'fixed category'): self.config()

    def test_branch_csv_roundtrip(self):
        self.bundle['routing'].update(enabled=False,fixed_route='non_degrader')
        self.bundle['routing']['branches']['degrader']=False
        for fmt in ('csv','json'):
            self.assertEqual(import_definitions(export_definitions(self.bundle,fmt),fmt,default_bundle()),self.bundle)
