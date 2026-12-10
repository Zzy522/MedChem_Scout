import tempfile
import unittest
import threading
import json
from urllib.request import urlopen, Request
from pathlib import Path
from unittest.mock import patch
from medchem_scout.core.checkpoints import atomic_bytes, Checkpoints, read_json, file_hash
from medchem_scout.molglue.compound_csv import read_compounds, validate_mapping, attach_compounds
from medchem_scout.molglue.engine import Workflow
from medchem_scout.molglue.jobs import JobManager, prepare_config
from medchem_scout.molglue.profile import load_profile


class MappingStorageTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.csv = self.root / 'structures.csv'
        atomic_bytes(self.csv, b'CCT,structure,Activity\n36,CCO,70%\n37,CCC,40%\n')
        self.mapping = {'status': 'mapped', 'name_column': 'CCT', 'id_column': None,
                        'smiles_column': 'structure', 'reason': 'Name and SMILES sample values'}
        self.calls = []
        owner = self
        class Fake:
            def ask_json(inner, prompt):
                owner.calls.append(prompt)
                return dict(owner.mapping)
        self.workflow = Workflow(self.root/'run', {'profile': load_profile()}, llm_factory=Fake)
        self.store = Checkpoints(self.root/'run'/'checkpoints')

    def tearDown(self):
        self.tmp.cleanup()

    def read(self):
        return self.workflow.csv_compounds(self.csv, self.store, self.root/'run', 'doc')

    def test_mapping_reads_original_cells_and_caches(self):
        before = file_hash(self.csv)
        rows = self.read()
        self.assertEqual([r['name'] for r in rows], ['36', '37'])
        self.assertEqual([r['smiles'] for r in rows], ['CCO', 'CCC'])
        self.assertEqual(rows[0]['raw_row']['Activity'], '70%')
        self.assertEqual(self.read(), rows)
        self.assertEqual(len(self.calls), 1)
        self.assertEqual(file_hash(self.csv), before)
        self.assertTrue(list((self.root/'run'/'csv_mappings').glob('*.json')))
        records = attach_compounds([], rows, 'doc', '')
        self.assertIn('csv_llm_column_mapping_requires_review', records[0]['review_flags'])

    def test_standard_headers_do_not_call_model(self):
        atomic_bytes(self.csv, b'Name,SMILES\n36,CCO\n')
        self.assertEqual(self.read()[0]['name'], '36')
        self.assertEqual(self.calls, [])

    def test_mapping_change_on_csv_change(self):
        self.read()
        atomic_bytes(self.csv, b'CCT,structure,Activity\n36,OCC,80%\n')
        self.assertEqual(self.read()[0]['smiles'], 'OCC')
        self.assertEqual(len(self.calls), 2)

    def test_invented_columns_and_uncertainty_rejected_without_cache(self):
        self.mapping['name_column'] = 'invented'
        with self.assertRaises(ValueError):
            self.read()
        self.mapping['name_column'] = 'CCT'
        self.mapping['status'] = 'uncertain'
        with self.assertRaises(ValueError):
            self.read()
        self.assertEqual(len(self.calls), 2)

    def test_invalid_structure_mapping_is_not_cached(self):
        self.mapping['smiles_column'] = 'Activity'
        with self.assertRaises(ValueError):
            self.read()
        self.mapping['smiles_column'] = 'structure'
        self.assertEqual(self.read()[0]['smiles'], 'CCO')
        self.assertEqual(len(self.calls), 2)

    def test_same_identity_and_smiles_column_rejected(self):
        self.mapping['name_column'] = 'structure'
        with self.assertRaises(ValueError):
            validate_mapping(self.mapping, ['CCT', 'structure'])

    def test_custom_directory_survives_manager_restart(self):
        paper = self.root/'paper.txt'
        atomic_bytes(paper, b'Original Research')
        manager = JobManager(self.root/'default')
        chosen = self.root/'chosen destination'
        with patch.object(manager, 'launch'):
            run_id = manager.create({'input_path': str(paper), 'storage_directory': str(chosen)})
        self.assertEqual(manager.run_path(run_id), chosen/run_id)
        config = read_json(chosen/run_id/'config.json')
        self.assertEqual(config['storage_directory'], str(chosen))
        reloaded = JobManager(self.root/'default')
        self.assertEqual(reloaded.run_path(run_id), chosen/run_id)
        self.assertEqual(reloaded.list_runs()[0]['run_id'], run_id)
        self.assertEqual(reloaded.status(run_id)['storage_path'], str(chosen/run_id))
        with patch.object(reloaded, 'launch'):
            reloaded.resume(run_id, {'storage_directory': str(self.root/'other')})
        self.assertEqual(reloaded.run_path(run_id), chosen/run_id)

    def test_relative_storage_path_rejected(self):
        manager = JobManager(self.root/'default')
        with self.assertRaisesRegex(ValueError, 'absolute path'):
            manager.create({'storage_directory': 'relative/path'})

    def test_custom_output_and_mapping_work_through_web_download(self):
        from test_molglue import FakeLLM, TEXT
        from medchem_scout.web.server import make_server
        mapping = dict(self.mapping)
        class Fake(FakeLLM):
            def ask_json(inner, prompt):
                if prompt.startswith('TASK: CSV_MAPPING'):
                    return mapping
                return super().ask_json(prompt)
        fake = Fake()
        paper = self.root/'paper.txt'
        atomic_bytes(paper, TEXT.encode())
        server = make_server(self.root/'default', 0)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        url = f'http://127.0.0.1:{server.server_port}'
        def factory(root, config, stop=None):
            return Workflow(root, config, stop=stop, llm_factory=lambda: fake)
        try:
            with urlopen(url+'/api/config') as response:
                token = json.load(response)['token']
            body = {'groups': [{'main': str(paper), 'compound_csvs': [str(self.csv)]}],
                    'backend': 'local_text', 'resolve_iupac': False,
                    'storage_directory': str(self.root/'custom')}
            with patch('medchem_scout.molglue.jobs.Workflow', side_effect=factory):
                req = Request(url+'/api/start', data=json.dumps(body).encode(), headers={'X-Session-Token': token})
                with urlopen(req) as response:
                    run_id = json.load(response)['run_id']
                server.manager.active[run_id][0].join(15)
            with urlopen(url+'/api/status?id='+run_id) as response:
                state = json.load(response)
            self.assertEqual(state['status'], 'completed')
            self.assertEqual(state['record_count'], 2)
            self.assertEqual(state['storage_path'], str(self.root/'custom'/run_id))
            with urlopen(url+'/api/download?id='+run_id+'&name=extraction_evidence.json') as response:
                records = json.load(response)['records']
            self.assertTrue(any('csv_llm_column_mapping_requires_review' in r['review_flags'] for r in records))
        finally:
            server.shutdown()
            server.server_close()
            thread.join()
