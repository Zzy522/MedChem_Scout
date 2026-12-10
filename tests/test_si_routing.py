"""Routing tests with mocked document readers; no PDF/OCR/model requests."""
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
from medchem_scout.core.checkpoints import atomic_bytes, Checkpoints
from medchem_scout.molglue.engine import Workflow
from medchem_scout.molglue.jobs import prepare_config


class SIRoutingTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.main = self.root / 'main.pdf'
        self.si = [self.root / 'si1.pdf', self.root / 'si2.pdf']
        for path in [self.main] + self.si:
            atomic_bytes(path, path.name.encode())  # Opaque fixture: all readers are mocked.
        self.run = self.root / 'run'
        self.config = prepare_config({'groups': [{'main': str(self.main), 'si': list(map(str, self.si))}],
                                      'backend': 'mineru', 'resolve_iupac': False}, self.run)

    def tearDown(self):
        self.tmp.cleanup()

    def test_multiple_si_local_only_and_fields_main_only(self):
        remote_calls, extracted = [], {'identity': [], 'fields': []}
        class Parser:
            def run(inner, path, backend, output):
                remote_calls.append((Path(path).name, backend))
                return SimpleNamespace(blocks=[SimpleNamespace(page_index=1, text='MAIN_ACTIVITY', block_id='main')])
        workflow = Workflow(self.run, self.config, parser_factory=lambda callback: Parser())
        def local(path, pages=None):
            return [{'page_index': 1, 'text': 'SI_ONLY_'+Path(path).name if Path(path) in self.si else 'DOI 10.1234/test', 'block_id': 'local'}]
        def extract(store, chunk, kind, index):
            extracted[kind].extend(b['text'] for b in chunk)
            return []
        with patch.object(workflow, 'screen', return_value={'document_type': 'original_research', 'reason': 'test'}), patch('medchem_scout.molglue.engine.local_blocks', side_effect=local), patch.object(workflow, 'extract_chunk', side_effect=extract):
            workflow.run()
        self.assertEqual(remote_calls, [('main.pdf', 'mineru')])
        self.assertEqual(extracted['fields'], ['MAIN_ACTIVITY'])
        self.assertCountEqual(extracted['identity'], ['MAIN_ACTIVITY', 'SI_ONLY_si1.pdf', 'SI_ONLY_si2.pdf'])

    def test_empty_si_skips_and_checkpoints_without_ocr_fallback(self):
        workflow = Workflow(self.run, self.config, parser_factory=lambda callback: self.fail('SI must not invoke OCR'))
        store = Checkpoints(self.run/'checkpoints')
        with patch('medchem_scout.molglue.engine.local_blocks', return_value=[{'text': '  ', 'page_index': 1}]) as reader:
            self.assertEqual(workflow.parse(self.si[0], self.run, store, 'doc', role='si'), [])
            self.assertEqual(workflow.parse(self.si[0], self.run, store, 'doc', role='si'), [])
            reader.assert_called_once()
        self.assertEqual(len(workflow.state['tasks']['doc']['skipped_si']), 1)
        fresh = Workflow(self.run, self.config, parser_factory=lambda callback: self.fail('No OCR'))
        with patch('medchem_scout.molglue.engine.local_blocks', side_effect=AssertionError('shared cache expected')):
            self.assertEqual(fresh.parse(self.si[0], self.run, Checkpoints(self.run/'other'), 'doc', role='si'), [])
        self.assertEqual(fresh.state['tasks']['doc']['skipped_si'][0]['reason'], 'no_local_text')

    def test_empty_si_cache_cannot_hide_empty_main(self):
        workflow = Workflow(self.run, {**self.config, 'backend':'local_text'})
        store = Checkpoints(self.run/'checkpoints')
        with patch('medchem_scout.molglue.engine.local_blocks', return_value=[]):
            self.assertEqual(workflow.parse(self.si[0], self.run, store, 'doc', role='si'), [])
            with self.assertRaisesRegex(ValueError, 'No usable text'):
                workflow.parse(self.si[0], self.run, store, 'doc', role='main')

    def test_empty_si_does_not_block_other_si_or_fields(self):
        workflow = Workflow(self.run, {**self.config, 'backend':'local_text'})
        extracted = {'identity':[], 'fields':[]}
        def local(path, pages=None):
            return [{'page_index':1,'text':'' if Path(path)==self.si[1] else Path(path).name,'block_id':'p1'}]
        def extract(store, chunk, kind, index):
            extracted[kind].extend(b['text'] for b in chunk)
            return []
        with patch.object(workflow, 'screen', return_value={'document_type':'original_research','reason':'test'}), patch('medchem_scout.molglue.engine.local_blocks', side_effect=local), patch.object(workflow,'extract_chunk',side_effect=extract):
            workflow.run()
        self.assertEqual(extracted['fields'], ['main.pdf'])
        self.assertCountEqual(extracted['identity'], ['main.pdf','si1.pdf'])
        task = workflow.state['tasks'][self.config['groups'][0]['id']]
        self.assertNotEqual(task['status'], 'failed')
        self.assertIn('si2.pdf', task['steps']['parse']['message'])

    def test_si_reader_error_not_silently_skipped(self):
        workflow = Workflow(self.run, self.config)
        with patch('medchem_scout.molglue.engine.local_blocks', side_effect=PermissionError('locked')):
            with self.assertRaises(PermissionError):
                workflow.parse(self.si[0], self.run, Checkpoints(self.run/'checkpoints'), 'doc', role='si')

    def test_old_remote_si_cache_not_reused_by_local_route(self):
        remote_calls = []
        class Parser:
            def run(inner, path, backend, output):
                remote_calls.append(backend)
                return SimpleNamespace(blocks=[SimpleNamespace(page_index=1, text='OLD_OCR', block_id='old')])
        workflow = Workflow(self.run, self.config, parser_factory=lambda callback: Parser())
        store = Checkpoints(self.run/'checkpoints')
        workflow.parse(self.si[0], self.run, store, 'doc')  # Previous remote route.
        with patch('medchem_scout.molglue.engine.local_blocks', return_value=[{'text': 'LOCAL_SI', 'page_index': 1, 'block_id': 'local'}]) as reader:
            first = workflow.parse(self.si[0], self.run, store, 'doc', role='si')
            second = workflow.parse(self.si[0], self.run, store, 'doc', role='si')
        self.assertEqual(remote_calls, ['mineru'])
        reader.assert_called_once()
        self.assertEqual(first, second)
        self.assertEqual(first[0]['text'], 'LOCAL_SI')
