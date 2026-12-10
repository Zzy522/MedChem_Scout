"""Offline CSV reconciliation, accession association and concurrency regressions."""
import copy
import tempfile
import threading
import time
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest.mock import patch

from medchem_scout.core.checkpoints import Checkpoints, atomic_bytes
from medchem_scout.molglue.compound_csv import read_compounds, attach_compounds
from medchem_scout.molglue.article_annotations import associate_article_accessions
from medchem_scout.molglue.engine import Workflow, discover
from medchem_scout.molglue.jobs import prepare_config, migrate_concurrency
from medchem_scout.molglue.profile import COLUMNS, validate_profile


def record(label, smiles='', iupac=''):
    fields = dict.fromkeys(COLUMNS, '')
    fields.update(Name=label, SMILES=smiles, IUPAC=iupac)
    return dict(label=label, record_id=label, document_id='doc', fields=fields, evidence=[], review_flags=[])


class SourceTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.paper = self.root / 'paper.txt'
        atomic_bytes(self.paper, b'Original Research')
        self.csv = self.root / 'structures.csv'
        self.config = prepare_config({'input_path': str(self.paper), 'backend': 'local_text',
            'profile': validate_profile({'fields': {'PDB': {'instruction': 'Explicit codes only.'},
                                                 'CryoEM': {'instruction': 'Explicit codes only.'}}}),
            'resolve_iupac': False}, self.root / 'run')

    def tearDown(self):
        self.tmp.cleanup()

    def rows(self, text):
        atomic_bytes(self.csv, text.encode())
        return read_compounds(self.csv)

    def resolve(self, records, resolve_iupac=False):
        config = {**self.config, 'resolve_iupac': resolve_iupac}
        workflow = Workflow(self.root / 'run', config)
        with patch('medchem_scout.molglue.engine.OpsinClient.iupac_to_smiles', return_value='CCO') as opsin:
            workflow.resolve(records, Checkpoints(self.root / 'checkpoints'), 'doc')
        return opsin

    def test_shuffled_rows_join_identifiers_not_positions(self):
        rows = self.rows('compound_id,Name,SMILES\n2,Two,CCC\n1,One,CCO\n')
        records = [record('Compound 1'), record('2')]
        attach_compounds(records, rows, 'doc', '')
        self.assertEqual([r['csv_candidates'][0]['smiles'] for r in records], ['CCO', 'CCC'])

    def test_missing_identity_header_rejected(self):
        with self.assertRaisesRegex(ValueError, 'row-position matching is not allowed'):
            self.rows('SMILES,activity\nCCO,70%\n')

    def test_discover_csv_and_preflight(self):
        self.rows('compound_id,SMILES\n1,CCO\n')
        self.assertEqual(discover(self.root)[0]['compound_csvs'], [str(self.csv)])
        atomic_bytes(self.csv, b'activity\n70%\n')
        # Nonstandard semantic columns are deferred to the model, not rejected at creation.
        config = prepare_config({'input_path': str(self.root)}, self.root / 'unknown_schema_run')
        self.assertEqual(config['groups'][0]['compound_csvs'], [str(self.csv)])
        atomic_bytes(self.csv, b'Name,SMILES\n1,CCO,extra\n')
        with self.assertRaises(ValueError):
            prepare_config({'input_path': str(self.root)}, self.root / 'invalid_run')

    def test_csv_only_candidate_is_not_silently_bound(self):
        records = [record('36', 'CCO')]
        attach_compounds(records, self.rows('Name,SMILES\nUnknown,CCC\n'), 'doc', '')
        self.assertEqual(len(records), 2)
        self.assertNotIn('csv_candidates', records[0])
        self.assertIn('csv_only_no_article_match', records[1]['review_flags'])

    def test_ambiguous_identifier_name_match(self):
        records = [record('36', 'CCO'), record('DrugA', 'CCO')]
        attach_compounds(records, self.rows('compound_id,Name,SMILES\n36,DrugA,CCO\n'), 'doc', '')
        self.resolve(records)
        for rec in records:
            self.assertIn('ambiguous_csv_compound_match', rec['review_flags'])
            self.assertEqual(rec['fields']['SMILES'], '')

    def test_iupac_is_checked_even_with_csv_smiles(self):
        records = [record('36', iupac='ethanol')]
        attach_compounds(records, self.rows('Name,SMILES\n36,CCC\n'), 'doc', '')
        mock = self.resolve(records, True)
        mock.assert_called_once_with('ethanol')
        self.assertEqual(records[0]['fields']['SMILES'], '')
        self.assertIn('structure_source_conflict', records[0]['review_flags'])
        self.assertEqual(len(records[0]['structure_provenance']['candidates']), 2)

    def test_equivalent_smiles_are_not_conflict(self):
        records = [record('36', 'CCO', 'ethanol')]
        attach_compounds(records, self.rows('Name,SMILES\n36,OCC\n'), 'doc', '')
        self.resolve(records, True)
        self.assertEqual(records[0]['fields']['SMILES'], 'CCO')
        self.assertNotIn('structure_source_conflict', records[0]['review_flags'])

    def test_stereo_difference_and_duplicate_id_conflict(self):
        records = [record('36', 'C[C@H](O)F')]
        attach_compounds(records, self.rows('Name,SMILES\n36,C[C@@H](O)F\n36,CCO\n'), 'doc', '')
        self.resolve(records)
        self.assertEqual(records[0]['fields']['SMILES'], '')
        self.assertIn('structure_source_conflict', records[0]['review_flags'])

    def test_multiple_source_smiles_not_overridden_by_csv(self):
        records = [record('36', 'CCO\nCCC')]
        attach_compounds(records, self.rows('Name,SMILES\n36,CCO\n'), 'doc', '')
        self.resolve(records)
        self.assertIn('structure_source_conflict', records[0]['review_flags'])

    def test_article_accessions_spread_only_to_resolved_structures(self):
        records = [record('1', 'CCO'), record('2', 'CCC'), record('3')]
        annotations = [{'fields': {'PDB': '1ABC', 'CryoEM': 'EMD-12345'}, 'evidence': []}]
        associate_article_accessions(records, annotations)
        for rec in records[:2]:
            self.assertEqual(rec['fields']['PDB'], '1ABC')
            self.assertEqual(rec['fields']['CryoEM'], 'EMD-12345')
            self.assertTrue(rec['article_associations'][0]['not_confirmed_compound_binding'])
            self.assertIn('article_level_association:PDB', rec['review_flags'])
        self.assertEqual(records[2]['fields']['PDB'], '')

    def test_known_compound_binding_takes_precedence(self):
        records = [record('1', 'CCO'), record('2', 'CCC')]
        records[0]['fields']['PDB'] = '1ABC'
        associate_article_accessions(records, [{'fields': {'PDB': '1ABC'}, 'evidence': []}])
        self.assertEqual(records[1]['fields']['PDB'], '')

    def test_unverified_accession_is_not_accepted(self):
        class Fake:
            def ask_json(self, prompt):
                return {'records': [], 'document_records': [{'fields': {'PDB': '2ABC'},
                    'evidence': [{'field': 'PDB', 'source_id': 'src', 'quote': 'PDB 1ABC'}]}]}
        workflow = Workflow(self.root / 'run', self.config, llm_factory=Fake)
        result = workflow.extract_chunk(Checkpoints(self.root / 'chunks'),
            [{'source_id': 'src', 'text': 'PDB 1ABC', 'file': 'paper.txt', 'page_index': 1}], 'fields', 0)
        self.assertEqual(result[0]['fields'], {})
        self.assertIn('unverified_accession:PDB', result[0]['review_flags'])

    def test_per_article_and_global_slots(self):
        config = {**self.config, 'agent_workers': 1, 'global_llm_workers': 2}
        workflow = Workflow(self.root / 'run', config)
        lock = threading.Lock()
        active, peaks = {}, {}
        total = [0, 0]
        def work(doc):
            with workflow.request_slot(Checkpoints(self.root / doc)):
                with lock:
                    active[doc] = active.get(doc, 0) + 1
                    peaks[doc] = max(peaks.get(doc, 0), active[doc])
                    total[0] += 1
                    total[1] = max(total)
                time.sleep(0.03)
                with lock:
                    active[doc] -= 1
                    total[0] -= 1
        with ThreadPoolExecutor(max_workers=8) as pool:
            list(pool.map(work, ['a', 'b'] * 4))
        self.assertEqual(peaks, {'a': 1, 'b': 1})
        self.assertEqual(total[1], 2)

    def test_legacy_concurrency_preserves_global_cap(self):
        self.assertEqual(migrate_concurrency({'agent_workers': 3})['global_llm_workers'], 3)

    def test_local_only_opsin_never_calls_http(self):
        from medchem_scout.clients.opsin_client import OpsinClient
        with patch.object(OpsinClient, '_iupac_to_smiles_local', return_value=''), patch('medchem_scout.clients.opsin_client.requests.get') as http:
            self.assertEqual(OpsinClient(allow_remote=False).iupac_to_smiles('bad name'), '')
            http.assert_not_called()

    def test_remote_opsin_requires_explicit_permission(self):
        from medchem_scout.clients.opsin_client import OpsinClient
        with patch.object(OpsinClient, '_iupac_to_smiles_local', return_value=''), patch('medchem_scout.clients.opsin_client.requests.get') as http:
            http.return_value.status_code = 200
            http.return_value.text = 'CCO'
            self.assertEqual(OpsinClient(allow_remote=True).iupac_to_smiles('ethanol'), 'CCO')
            http.assert_called_once()

    def test_default_failure_does_not_query_pubchem_or_repair_name(self):
        records = [record('36', iupac='original failed name')]
        workflow = Workflow(self.root / 'run', {**self.config, 'resolve_iupac': True},
                            llm_factory=lambda: self.fail('Structure resolution must not invoke LLM'))
        with patch('medchem_scout.molglue.engine.OpsinClient.iupac_to_smiles', return_value='') as opsin, patch('medchem_scout.molglue.engine.PubChemClient.iupac_to_smiles') as pubchem:
            workflow.resolve(records, Checkpoints(self.root / 'checkpoints'), 'doc')
            opsin.assert_called_once_with('original failed name')
            pubchem.assert_not_called()
        self.assertEqual(records[0]['fields']['IUPAC'], 'original failed name')
        self.assertIn('iupac_resolution_unavailable', records[0]['review_flags'])
        self.assertEqual(workflow.state['tasks']['doc']['steps']['pubchem']['message'], 'Disabled')

    def test_pubchem_fallback_is_optional_and_preserves_both_attempts(self):
        records = [record('36', iupac='ethanol')]
        workflow = Workflow(self.root / 'run', {**self.config, 'resolve_iupac': True, 'pubchem_fallback': True})
        with patch('medchem_scout.molglue.engine.OpsinClient.iupac_to_smiles', return_value=''), patch('medchem_scout.molglue.engine.PubChemClient.iupac_to_smiles', return_value='CCO') as pubchem:
            workflow.resolve(records, Checkpoints(self.root / 'checkpoints'), 'doc')
            pubchem.assert_called_once_with('ethanol')
        self.assertIn('pubchem_structure_requires_review', records[0]['review_flags'])
        self.assertEqual(len(records[0]['structure_provenance']['candidates']), 2)

    def test_master_switch_disables_both_services(self):
        workflow = Workflow(self.root / 'run', {**self.config, 'resolve_iupac': False, 'pubchem_fallback': True, 'opsin_remote_fallback': True})
        with patch('medchem_scout.molglue.engine.OpsinClient.iupac_to_smiles') as opsin, patch('medchem_scout.molglue.engine.PubChemClient.iupac_to_smiles') as pubchem:
            workflow.resolve([record('36', iupac='ethanol')], Checkpoints(self.root / 'checkpoints'), 'doc')
            opsin.assert_not_called()
            pubchem.assert_not_called()

    def test_resume_persists_structure_switches(self):
        from medchem_scout.molglue.jobs import JobManager
        from medchem_scout.core.checkpoints import read_json
        manager = JobManager(self.root / 'jobs')
        run_id = 'a' * 32
        prepare_config({'input_path': str(self.paper)}, manager.root / run_id)
        with patch.object(manager, 'launch') as launch:
            manager.resume(run_id, {'resolve_iupac': False, 'pubchem_fallback': True, 'opsin_remote_fallback': True})
            config = read_json(manager.root / run_id / 'config.json')
            self.assertFalse(config['resolve_iupac'])
            self.assertTrue(config['pubchem_fallback'])
            self.assertTrue(config['opsin_remote_fallback'])
            launch.assert_called_once()
            with self.assertRaises(ValueError):
                manager.resume(run_id, {'pubchem_fallback': 'false'})

    def test_structure_policy_change_invalidates_structure_cache(self):
        records = [record('36', 'CCO', 'ethanol')]
        self.resolve(records, True)
        workflow = Workflow(self.root / 'run', {**self.config, 'resolve_iupac': True, 'pubchem_fallback': True})
        with patch('medchem_scout.molglue.engine.OpsinClient.iupac_to_smiles', return_value='CCO') as opsin:
            workflow.resolve([record('36', 'CCO', 'ethanol')], Checkpoints(self.root / 'checkpoints'), 'doc')
            opsin.assert_called_once()

    def test_end_to_end_csv_change_reuses_model_checkpoints(self):
        from test_molglue import TEXT, FakeLLM
        from medchem_scout.core.checkpoints import read_json
        atomic_bytes(self.paper, TEXT.encode())
        self.rows('Name,SMILES\n36,CCC\n')
        config = prepare_config({'input_path': str(self.root), 'backend': 'local_text',
                                 'resolve_iupac': True}, self.root / 'run')
        def execute():
            fake = FakeLLM()
            with patch('medchem_scout.molglue.engine.OpsinClient.iupac_to_smiles', return_value='CCO'):
                state = Workflow(self.root / 'run', config, llm_factory=lambda: fake).run()
            self.assertEqual(state['status'], 'completed')
            records = read_json(self.root / 'run' / state['exports']['files']['extraction_evidence.json'])['records']
            return records, fake.calls
        records, _ = execute()
        self.assertIn('structure_source_conflict', records[0]['review_flags'])
        self.rows('Name,SMILES\n36,OCC\n')
        records, calls = execute()
        self.assertEqual(calls, [])
        self.assertEqual(records[0]['fields']['SMILES'], 'CCO')
        self.assertNotIn('structure_source_conflict', records[0]['review_flags'])

    def test_parallel_branches_respect_individual_limits(self):
        from test_molglue import TEXT, FakeLLM
        atomic_bytes(self.paper, (TEXT * 20).encode())
        profile = copy.deepcopy(self.config['profile'])
        profile['chunk_chars'] = 2000
        config = {**self.config, 'profile': profile, 'iupac_workers': 2, 'auto_llm_concurrency': False,
                  'field_workers': 1, 'agent_workers': 3, 'global_llm_workers': 3}
        lock = threading.Lock()
        active, peaks = {'IDENTITY': 0, 'FIELDS': 0}, {'IDENTITY': 0, 'FIELDS': 0}
        fake = FakeLLM()
        original = fake.ask_json
        def ask(prompt):
            kind = prompt.splitlines()[0].split(': ')[1]
            if kind == 'SCREEN':
                return original(prompt)
            with lock:
                active[kind] += 1
                peaks[kind] = max(peaks[kind], active[kind])
            try:
                time.sleep(0.04)
                return original(prompt)
            finally:
                with lock:
                    active[kind] -= 1
        fake.ask_json = ask
        state = Workflow(self.root / 'run', config, llm_factory=lambda: fake).run()
        self.assertEqual(state['status'], 'completed')
        self.assertEqual(peaks, {'IDENTITY': 2, 'FIELDS': 1})

    def test_parallel_parsing_has_distinct_file_provenance(self):
        from test_molglue import TEXT, FakeLLM
        from medchem_scout.molglue.engine import local_blocks
        atomic_bytes(self.paper, TEXT.encode())
        si = self.root / 'si.txt'
        atomic_bytes(si, (TEXT + '\nDistinct SI text.').encode())
        config = prepare_config({'input_path': str(self.root), 'backend': 'local_text',
                                 'parse_workers': 2, 'resolve_iupac': False}, self.root / 'run')
        lock = threading.Lock()
        active = [0, 0]
        def parse(path, max_pages=None):
            if max_pages is not None:
                return local_blocks(path, max_pages)
            with lock:
                active[0] += 1
                active[1] = max(active)
            try:
                time.sleep(0.05)
                return local_blocks(path)
            finally:
                with lock:
                    active[0] -= 1
        workflow = Workflow(self.root / 'run', config, llm_factory=FakeLLM)
        with patch('medchem_scout.molglue.engine.local_blocks', side_effect=parse):
            state = workflow.run()
        self.assertEqual(state['status'], 'completed')
        self.assertEqual(active[1], 2)
        store = Checkpoints(self.root / 'run' / 'tasks' / config['groups'][0]['id'] / 'checkpoints')
        main_blocks = workflow.parse(self.paper, self.root, store, 'doc')
        si_blocks = workflow.parse(si, self.root, store, 'doc')
        self.assertNotEqual(main_blocks[0]['source_id'], si_blocks[0]['source_id'])
