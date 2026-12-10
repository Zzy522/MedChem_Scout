"""Offline regression tests; never call paid/model/OCR services."""
import ast
import copy
import csv
import io
import json
import tempfile
import threading
import time
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import Mock, patch
from urllib.error import HTTPError
from urllib.request import Request, urlopen

from medchem_scout.molglue.engine import Workflow, discover
from medchem_scout.molglue.jobs import prepare_config
from medchem_scout.molglue.profile import COLUMNS, load_profile, validate_profile
from medchem_scout.molglue.review import annotate, canonical_smiles, csv_bytes, audit_csv
from medchem_scout.core.checkpoints import Checkpoints, RunLock, atomic_bytes, atomic_json, digest, file_hash, read_json
from medchem_scout.web.server import make_server

TEXT = 'Original Research\nDOI: 10.1234/test.123\nCompound 36: ethanol; SMILES CCO.\n70% degradation at 100 nM\n' + 'We performed experiments. ' * 8


class FakeLLM:
    def __init__(self, screen='original_research', stop=None, fail=False, bad_quote=False):
        self.calls = []
        self.screen = screen
        self.stop = stop
        self.fail = fail
        self.bad_quote = bad_quote

    def ask_json(self, prompt):
        kind = prompt.splitlines()[0].split(': ')[1]
        self.calls.append(kind)
        if kind == 'SCREEN':
            return {'document_type': self.screen, 'reason': 'offline test', 'quote': 'Original Research'}
        if self.fail:
            return {'records': 'invalid'}
        chunks = json.loads(prompt.split('\nDOCUMENT:\n', 1)[1])
        source = chunks[0]['source_id']
        values = {'Name': '36', 'IUPAC': 'ethanol', 'SMILES': 'CCO'} if kind == 'IDENTITY' else {'PrimaryTargetDegInfo': '70% degradation at 100 nM'}
        quotes = {'Name': 'Compound 36', 'IUPAC': 'ethanol', 'SMILES': 'SMILES CCO', 'PrimaryTargetDegInfo': '70% degradation at 100 nM'}
        result = {'records': [{'label': '36', 'fields': values, 'evidence': [
            {'field': k, 'source_id': source, 'quote': 'NOT IN ARTICLE' if self.bad_quote else quotes[k]} for k in values]}]}
        if self.stop:
            self.stop.set()
        return result


class PipelineTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.paper = self.root / 'paper.txt'
        atomic_bytes(self.paper, TEXT.encode())
        self.profile = validate_profile({'fields': {'PrimaryTargetDegInfo': {'enabled': True, 'instruction': 'Keep source wording.'}}})
        self.run_dir = self.root / 'run'
        self.config = prepare_config({'input_path': str(self.paper), 'profile': self.profile,
                                      'backend': 'local_text', 'resolve_iupac': False,
                                      'document_workers': 1, 'agent_workers': 1}, self.run_dir)

    def tearDown(self):
        self.tmp.cleanup()

    def test_fulltext_fields_once_preserves_tail_order_and_excludes_si(self):
        si=self.root/'si.txt'; atomic_bytes(si,b'SI_ONLY_SENTINEL')
        config=copy.deepcopy(self.config)
        config['groups'][0]['si']=[str(si)]
        config['profile']['chunk_chars']=2000
        config['merge_aliases']=False
        blocks=[{'text':TEXT,'file':self.paper.name,'page_index':1,'source_id':'main-1'},
                {'text':'Middle '*6000,'file':self.paper.name,'page_index':2,'source_id':'main-2'},
                {'text':'TAIL_SENTINEL PDB 1ABC','file':self.paper.name,'page_index':20,'source_id':'main-20'}]
        siblocks=[{'text':'SI_ONLY_SENTINEL','file':si.name,'page_index':1,'source_id':'si-1'}]
        fake=FakeLLM(); original=fake.ask_json; received=[]
        def ask(prompt):
            if prompt.startswith('TASK: FIELDS'):
                received.append(json.loads(prompt.split('\nDOCUMENT:\n',1)[1]))
            return original(prompt)
        fake.ask_json=ask
        def parse(path,*args,**kwargs): return siblocks if str(path)==str(si) else blocks
        with patch.object(Workflow,'parse',side_effect=parse):
            state=Workflow(self.run_dir,config,llm_factory=lambda:fake).run()
            self.assertEqual(received,[blocks])
            self.assertEqual(state['tasks'][config['groups'][0]['id']]['steps']['fields']['total'],1)
            self.assertGreater(fake.calls.count('IDENTITY'),1)
            before=list(fake.calls)
            Workflow(self.run_dir,config,llm_factory=lambda:fake).run()
            self.assertEqual(before,fake.calls)

    def test_fulltext_context_error_is_explicit_and_not_cached(self):
        workflow=Workflow(self.run_dir,self.config,llm_factory=lambda:FakeLLM())
        blocks=[{'text':TEXT,'file':'main.txt','page_index':1,'source_id':'main-1'}]
        store=Checkpoints(self.run_dir/'test-context')
        with patch.object(workflow,'ask',side_effect=RuntimeError('maximum context length exceeded')):
            with self.assertRaisesRegex(ValueError,'no truncation or chunking fallback'):
                workflow.extract_chunk(store,blocks,'fields',0)

    def run_work(self, fake=None, config=None, stop=None):
        fake = fake or FakeLLM()
        result = Workflow(self.run_dir, config or self.config, llm_factory=lambda: fake, stop=stop).run()
        evidence = read_json(self.run_dir / result['exports']['files']['extraction_evidence.json'])
        return result, evidence['records'], fake

    def test_exact_columns_and_original_description(self):
        result, records, fake = self.run_work()
        self.assertEqual(result['status'], 'completed')
        self.assertEqual(len(records), 1)
        self.assertEqual(records[0]['fields']['PrimaryTargetDegInfo'], '70% degradation at 100 nM')
        self.assertEqual(records[0]['fields']['SMILES'], 'CCO')
        self.assertEqual(records[0]['fields']['logS'], '')
        self.assertEqual(records[0]['fields']['Pharmacophore'], 'miscellaneous')
        self.assertEqual(records[0]['fields']['Core'], 'Non-domideType')
        self.assertEqual(records[0]['fields']['ResearchStage'], '')
        self.assertEqual(records[0]['fields']['TherapeuticUsage'], '')
        self.assertEqual(records[0]['fields']['DATAID'], '')
        self.assertEqual(records[0]['review_flags'], ['iupac_crosscheck_unavailable'])
        path = self.run_dir / result['exports']['files']['molgluedb_import.csv']
        with path.open(encoding='utf-8-sig', newline='') as stream:
            self.assertEqual(next(csv.reader(stream)), COLUMNS + ['ArticleID', 'DocumentID'])
        self.assertEqual(len(COLUMNS), 53)
        self.assertTrue(all((self.run_dir / p).exists() for p in result['exports']['files'].values()))

    def test_resume_uses_cache_and_prompt_change_is_selective(self):
        self.run_work()
        _, _, fake = self.run_work()
        self.assertEqual(fake.calls, [])
        changed = copy.deepcopy(self.config)
        changed['profile']['fields']['PrimaryTargetDegInfo']['instruction'] += ' Include concentration.'
        _, _, fake = self.run_work(config=changed)
        self.assertEqual(fake.calls, ['FIELDS'])

    def test_changed_input_invalidates_related_cache(self):
        self.run_work()
        atomic_bytes(self.paper, (TEXT + '\nNew result.').encode())
        _, _, fake = self.run_work()
        self.assertEqual(Counter(fake.calls), Counter(['SCREEN', 'IDENTITY', 'FIELDS']))

    def test_structure_rule_changes_reclassify_without_llm_calls(self):
        from medchem_scout.molglue.structure_labels import StructureLabels
        self.run_work()
        rules = StructureLabels().rules
        rules['fields']['Core']['fallback'] = 'UpdatedFallback'
        path = self.root / 'rules.yaml'
        atomic_json(path, rules)
        with patch('medchem_scout.molglue.structure_labels.RULE_PATH', path):
            _, records, fake = self.run_work()
        self.assertEqual(fake.calls, [])
        self.assertEqual(records[0]['fields']['Core'], 'UpdatedFallback')

    def test_failed_responses_not_committed_and_resume_recovers(self):
        result, _, _ = self.run_work(FakeLLM(fail=True))
        self.assertEqual(result['status'], 'completed_with_errors')
        result, records, fake = self.run_work()
        self.assertEqual(result['status'], 'completed')
        self.assertEqual(len(records), 1)
        self.assertNotIn('SCREEN', fake.calls)
        self.assertIn('FIELDS', fake.calls)

    def test_pause_keeps_completed_chunk(self):
        stop = threading.Event()
        first = FakeLLM(stop=stop)
        result, _, _ = self.run_work(first, stop=stop)
        self.assertEqual(result['status'], 'paused')
        self.assertIn('IDENTITY', first.calls)
        result, records, resumed = self.run_work()
        self.assertEqual(result['status'], 'completed')
        self.assertEqual(len(records), 1)
        self.assertNotIn('IDENTITY', resumed.calls)

    def test_review_skips_main_and_si_extraction(self):
        self.config['groups'][0]['si'] = [str(self.root / 'does_not_exist.pdf')]
        result, records, fake = self.run_work(FakeLLM(screen='review'))
        self.assertEqual(records, [])
        self.assertEqual(fake.calls, ['SCREEN'])
        self.assertEqual(next(iter(result['tasks'].values()))['status'], 'skipped_review')
        self.assertFalse((self.run_dir / 'tasks' / self.config['groups'][0]['id'] / 'parser').exists())

    def test_uncertain_stops_and_manual_override_continues(self):
        result, records, fake = self.run_work(FakeLLM(screen='uncertain'))
        self.assertEqual(records, [])
        self.assertEqual(result['documents_needing_review'], 1)
        self.config['screening_decisions'] = {self.config['groups'][0]['id']: 'original_research'}
        _, records, fake = self.run_work()
        self.assertEqual(len(records), 1)
        self.assertNotIn('SCREEN', fake.calls)
        atomic_bytes(self.paper, (TEXT + ' Changed.').encode())
        _, _, fake = self.run_work()
        self.assertIn('SCREEN', fake.calls)

    def test_unverifiable_quotes_omitted_and_flagged(self):
        _, records, _ = self.run_work(FakeLLM(bad_quote=True))
        self.assertEqual(records[0]['fields']['PrimaryTargetDegInfo'], '')
        self.assertIn('unverified_evidence:PrimaryTargetDegInfo', records[0]['review_flags'])
        self.assertIn('missing_smiles', records[0]['review_flags'])

    def test_screen_reads_only_first_then_three_pages(self):
        import fitz
        pdf = self.root / 'pages.pdf'
        with fitz.open() as doc:
            for i in range(5):
                page = doc.new_page()
                page.insert_text((30, 40), f'PAGE_{i+1} ' + ('Original Research ' * 5))
            doc.save(pdf)
        workflow = Workflow(self.run_dir, self.config)
        prompts = []
        def fake_ask(store, key, prompt):
            prompts.append(prompt)
            return {'document_type': 'uncertain', 'reason': 'uncertain', 'quote': ''}
        with patch.object(workflow, 'ask', side_effect=fake_ask):
            result = workflow.screen(pdf, self.run_dir, Checkpoints(self.root/'cp'), 'one')
        self.assertEqual(result['document_type'], 'uncertain')
        self.assertNotIn('PAGE_2', prompts[0])
        self.assertIn('PAGE_3', prompts[1])
        self.assertNotIn('PAGE_4', prompts[1])

    def test_chunks_keep_tail(self):
        workflow = Workflow(self.run_dir, self.config)
        chunks = workflow.chunks([{'text': 'X' * 50000 + 'TAIL_SENTINEL', 'source_id': 'source'}])
        self.assertIn('TAIL_SENTINEL', json.dumps(chunks))
        self.assertGreater(len(chunks), 3)

    def test_scanned_screening_crops_ocr_input(self):
        import fitz
        from medchem_scout.core.schemas import ParsedDocument, DocumentBlock
        pdf = self.root / 'scanned.pdf'
        with fitz.open() as doc:
            for _ in range(5):
                doc.new_page()
            doc.save(pdf)
        pages_seen = []
        parser = Mock()
        def parse(path, backend, directory):
            with fitz.open(path) as doc:
                pages_seen.append(len(doc))
            return ParsedDocument(parser_backend='mineru', pages=pages_seen[-1], blocks=[
                DocumentBlock(page_index=1, block_type='text', text=TEXT, source_backend='mineru')])
        parser.run.side_effect = parse
        config = {**self.config, 'backend': 'mineru'}
        fake = FakeLLM(screen='uncertain')
        workflow = Workflow(self.run_dir, config, llm_factory=lambda: fake, parser_factory=lambda callback: parser)
        workflow.screen(pdf, self.run_dir, Checkpoints(self.root / 'screen_cp'), 'screened')
        self.assertEqual(pages_seen, [1, 3])

    def test_reference_snapshot_and_matching(self):
        reference = self.root / 'reference.csv'
        atomic_bytes(reference, csv_bytes([{'SMILES': 'OCC', 'Name': 'Ethanol', 'DATAID': 'MG001'}], COLUMNS))
        original_hash = file_hash(reference)
        config = prepare_config({'input_path': str(self.paper), 'reference_csv': str(reference),
                                 'profile': self.profile, 'backend': 'local_text', 'resolve_iupac': False}, self.run_dir)
        _, records, _ = self.run_work(config=config)
        self.assertEqual(records[0]['fields']['DATAID'], 'MG001')
        self.assertIn('same_smiles_different_names', records[0]['review_flags'])
        self.assertEqual(original_hash, file_hash(reference))
        self.assertNotEqual(config['reference_csv'], str(reference))

    def test_parallel_documents_respect_global_llm_limit(self):
        other = self.root / 'other.txt'
        atomic_bytes(other, TEXT.encode())
        config = prepare_config({'groups': [{'main': str(p)} for p in [self.paper, other]],
                                 'profile': self.profile, 'backend': 'local_text', 'resolve_iupac': False,
                                 'document_workers': 2, 'agent_workers': 1, 'global_llm_workers': 1}, self.run_dir)
        lock = threading.Lock()
        active = [0, 0]
        fake = FakeLLM()
        original = fake.ask_json
        def ask(prompt):
            with lock:
                active[0] += 1
                active[1] = max(active)
            try:
                time.sleep(0.01)
                return original(prompt)
            finally:
                with lock:
                    active[0] -= 1
        fake.ask_json = ask
        _, records, _ = self.run_work(fake, config)
        self.assertEqual(len(records), 2)
        self.assertEqual(active[1], 1)


class StorageAndReviewTests(unittest.TestCase):
    def test_only_degrader_activity_templates_remain(self):
        from medchem_scout.core.prompt_loader import PromptLoader
        from medchem_scout.agents.activity_extractor_agent import ActivityExtractorAgent
        from medchem_scout.config.settings import Settings
        path = Path(__file__).resolve().parents[1] / 'medchem_scout/prompts/extraction_prompts.yaml'
        loader = PromptLoader(path)
        self.assertFalse(any(key.endswith(('_INHIBITOR', '_DUALTARGET', '_AGONIST', '_GENERIC')) for key in loader._prompts))
        self.assertNotIn('ACTIVITY_EXTRACT_PROMPT', loader._prompts)
        agent = ActivityExtractorAgent(None, loader, Settings())
        for kind in ('degrader', 'unknown'):
            self.assertIn('degraders', agent._resolve_prompt_template(kind))
        for kind in ('inhibitor', 'agonist', 'dualtarget'):
            with self.assertRaises(ValueError):
                agent.run([], article_type=kind)

    def test_legacy_classifier_is_degrader_scoped(self):
        from medchem_scout.agents.literature_classifier_agent import LiteratureClassifierAgent
        from medchem_scout.core.prompt_loader import PromptLoader
        from medchem_scout.config.settings import Settings
        settings = Settings().model_copy(update={'article_type_labels_csv': 'degrader,inhibitor,agonist,unknown'})
        agent = LiteratureClassifierAgent(None, PromptLoader(Path('not-present.yaml')), settings)
        self.assertEqual(settings.article_type_labels, ['degrader', 'unknown'])
        self.assertEqual(agent._rule_classify('potent inhibitor inhibition kinase inhibitor')[0], 'unknown')
        self.assertEqual(agent._rule_classify('molecular glue')[0], 'unknown')
        self.assertEqual(agent._rule_classify('PROTAC degrader induces degradation DC50 Dmax')[0], 'degrader')

    def test_structure_and_deferred_fields_are_not_llm_fields(self):
        fields = load_profile()['fields']
        blocked = {'Pharmacophore', 'Core', 'ResearchStage', 'TherapeuticUsage'}
        self.assertTrue(blocked.isdisjoint(fields))
        old = load_profile()
        for key in blocked:
            old['fields'][key] = {'enabled': True, 'instruction': 'old text'}
        self.assertTrue(blocked.isdisjoint(validate_profile(old)['fields']))

    def test_structure_labels(self):
        from medchem_scout.molglue.structure_labels import StructureLabels
        rules = StructureLabels()
        for field, queries in rules.queries.items():
            for pattern, query in queries:
                values, flags, evidence = rules.classify(pattern['smiles'])
                self.assertEqual(values[field], pattern['label'])
                self.assertIn(pattern['label'], evidence['matches'][field])
        values, flags, _ = rules.classify('CCO')
        self.assertEqual(values, {'Pharmacophore': 'miscellaneous', 'Core': 'Non-domideType'})
        self.assertEqual(flags, [])
        for text in ('', 'invalid', 'CCO\nCCC'):
            values, flags, _ = rules.classify(text)
            self.assertEqual(values, {'Pharmacophore': '', 'Core': ''})
            self.assertIn('structure_classification_unavailable', flags)
        values, flags, _ = rules.classify('O=C(N(C1=O)C2CCC(NC2=O)=O)C3=C1C=CC=C3')
        self.assertEqual(values['Core'], 'ThalidomideType')
        self.assertIn('multiple_structure_matches:Core', flags)

    def test_atomic_replace_failure_preserves_previous(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / 'state.json'
            atomic_json(p, {'old': True})
            with patch('medchem_scout.core.checkpoints.os.replace', side_effect=OSError('fault')):
                with self.assertRaises(OSError):
                    atomic_json(p, {'new': True})
            self.assertEqual(read_json(p), {'old': True})
            self.assertEqual(list(Path(tmp).glob('*.tmp')), [])

    def test_checksum_and_signature_reject_stale_data(self):
        with tempfile.TemporaryDirectory() as tmp:
            cp = Checkpoints(Path(tmp))
            cp.put('k', 's', {'a': 1})
            self.assertEqual(cp.get('k', 's'), {'a': 1})
            self.assertIsNone(cp.get('k', 'other'))
            data = read_json(cp.path('k'))
            data['payload']['a'] = 2
            atomic_json(cp.path('k'), data)
            self.assertIsNone(cp.get('k', 's'))

    def test_run_lock_rejects_duplicate_and_releases(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'run.lock'
            with RunLock(path):
                with self.assertRaises(RuntimeError):
                    with RunLock(path):
                        pass
            with RunLock(path):
                pass

    def test_same_smiles_names_marked_without_deduplication(self):
        records = [{'fields': {'SMILES': smi, 'Name': name}} for smi, name in [('CCO', 'A'), ('OCC', 'B')]]
        annotate(records)
        self.assertEqual(len(records), 2)
        self.assertTrue(all('same_smiles_different_names' in r['review_flags'] for r in records))
        self.assertNotEqual(canonical_smiles('F[C@H](Cl)Br'), canonical_smiles('F[C@@H](Cl)Br'))

    def test_ambiguous_database_ids_not_assigned(self):
        records = [{'fields': {'SMILES': 'CCO', 'Name': 'A'}}]
        annotate(records, [{'SMILES': 'CCO', 'Name': 'A', 'DATAID': i} for i in ['1', '2']])
        self.assertIn('multiple_database_ids', records[0]['review_flags'])
        self.assertFalse(records[0]['fields'].get('DATAID'))

    def test_profile_validation(self):
        self.assertEqual(len(load_profile()['fields']), 24)
        for invalid in [{'fields': {}}, {'fields': {'SMILES': {'instruction': 'x'}}},
                        {'fields': {'PK': {'instruction': 'x', 'enabled': 'yes'}}}]:
            with self.assertRaises(ValueError):
                validate_profile(invalid)

    def test_audit_keeps_original_values(self):
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / 'source.csv'
            rows = [{'SMILES': 'CCO', 'Name': 'A', 'DATAID': 'MG1'}, {'SMILES': 'OCC', 'Name': 'B', 'DATAID': ''}]
            atomic_bytes(source, csv_bytes(rows, COLUMNS))
            before = file_hash(source)
            manifest = audit_csv(source, Path(tmp) / 'out')
            path = Path(tmp) / 'out' / manifest['files']['molgluedb_import.csv']
            with path.open(encoding='utf-8-sig', newline='') as stream:
                exported = list(csv.DictReader(stream))
            self.assertEqual(exported[1]['DATAID'], '')
            self.assertEqual(file_hash(source), before)
            with source.open(encoding='utf-8-sig', newline='') as stream:
                original = list(csv.DictReader(stream))
            self.assertEqual([{k:r[k] for k in COLUMNS} for r in exported], original)
            self.assertTrue(all('ArticleID' in r and 'DocumentID' in r for r in exported))

    def test_identity_inconsistencies_are_flagged(self):
        records = [{'fields': {'SMILES': smi, 'Name': 'A', 'DATAID': 'MG1', 'StdInChIKey': 'wrong'}}
                   for smi in ['CCO', 'CCC']]
        annotate(records)
        self.assertTrue(all('database_id_multiple_structures' in r['review_flags'] for r in records))
        self.assertTrue(all('inchikey_smiles_mismatch' in r['review_flags'] for r in records))

    def test_no_reverse_imports(self):
        root = Path(__file__).resolve().parents[1]
        for path in (root / 'medchem_scout').rglob('*.py'):
            tree = ast.parse(path.read_text(encoding='utf-8-sig'))
            for node in ast.walk(tree):
                names = [node.module or ''] if isinstance(node, ast.ImportFrom) else ([a.name for a in node.names] if isinstance(node, ast.Import) else [])
                self.assertFalse(any(n.split('.')[0] in {'scripts', 'examples'} for n in names), str(path))


class WebTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.server = make_server(self.tmp.name, 0)
        self.thread = threading.Thread(target=self.server.serve_forever, daemon=True)
        self.thread.start()
        self.url = f'http://127.0.0.1:{self.server.server_port}'

    def tearDown(self):
        self.server.shutdown()
        self.server.server_close()
        self.thread.join()
        self.tmp.cleanup()

    def test_home_config_and_csrf(self):
        with urlopen(self.url) as response:
            self.assertIn('MolGlueDB'.encode(), response.read())
        with urlopen(self.url + '/api/config') as response:
            config = json.load(response)
        self.assertEqual(len(config['columns']), 53)
        self.assertNotIn('dashscope_api_key', config)
        body = json.dumps({'profile': config['profile']}).encode()
        with self.assertRaises(HTTPError) as error:
            urlopen(Request(self.url + '/api/validate-profile', data=body))
        self.assertEqual(error.exception.code, 403)
        request = Request(self.url + '/api/validate-profile', data=body, headers={'X-Session-Token': config['token']})
        with urlopen(request) as response:
            self.assertIn('profile', json.load(response))
        request.add_header('Origin', 'https://evil.example')
        with self.assertRaises(HTTPError) as error:
            urlopen(request)
        self.assertEqual(error.exception.code, 403)

    def test_invalid_run_paths_rejected(self):
        with self.assertRaises(HTTPError) as error:
            urlopen(self.url + '/api/status?id=../../secret')
        self.assertEqual(error.exception.code, 400)

    def test_start_download_and_resume_offline(self):
        from medchem_scout.molglue import jobs
        with urlopen(self.url + '/api/config') as response:
            config = json.load(response)
        def post(path, body):
            req = Request(self.url + path, data=json.dumps(body).encode(), headers={'X-Session-Token': config['token']})
            with urlopen(req) as response:
                return json.load(response)
        source = Path(self.tmp.name) / 'paper.txt'
        atomic_bytes(source, TEXT.encode())
        profile = validate_profile({'fields': {'PrimaryTargetDegInfo': {'instruction': 'Keep wording.'}}})
        fake = FakeLLM()
        def factory(root, conf, stop=None):
            return Workflow(root, conf, stop=stop, llm_factory=lambda: fake)
        with patch.object(jobs, 'Workflow', side_effect=factory):
            run = post('/api/start', {'input_path': str(source), 'profile': profile,
                                      'backend': 'local_text', 'resolve_iupac': False})['run_id']
            self.server.manager.active[run][0].join(10)
            with urlopen(self.url + '/api/status?id=' + run) as response:
                status = json.load(response)
            self.assertEqual(status['status'], 'completed')
            with urlopen(self.url + '/api/download?id=' + run + '&name=molgluedb_import.csv') as response:
                rows = list(csv.DictReader(io.StringIO(response.read().decode('utf-8-sig'))))
            self.assertEqual(rows[0]['PrimaryTargetDegInfo'], '70% degradation at 100 nM')
            calls = len(fake.calls)
            post('/api/resume', {'run_id': run})
            self.server.manager.active[run][0].join(10)
            self.assertEqual(len(fake.calls), calls)


class ParserResumeTests(unittest.TestCase):
    def test_opsin_finds_java_in_python_environment(self):
        from medchem_scout.clients.opsin_client import OpsinClient
        with tempfile.TemporaryDirectory() as tmp:
            candidate = Path(tmp) / 'Library/bin/java.exe'
            atomic_bytes(candidate, b'test placeholder, not executed')
            with patch('medchem_scout.clients.opsin_client.shutil.which', return_value=None), patch('medchem_scout.clients.opsin_client.sys.prefix', tmp):
                self.assertEqual(OpsinClient._resolve_java_cmd(), str(candidate))
                self.assertEqual(OpsinClient._resolve_java_cmd('custom-java'), 'custom-java')

    def test_mineru_existing_job_resumed_and_expired_job_cleared(self):
        from medchem_scout.clients.mineru_client import MinerUClient
        from medchem_scout.config.settings import Settings
        settings = Settings().model_copy(update={'mineru_api_key': 'test-only'})
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pdf = root / 'test.pdf'
            atomic_bytes(pdf, b'fake pdf for mocked service')
            signature = digest([file_hash(pdf), [settings.mineru_upload_url, settings.mineru_model_version]])
            atomic_json(root / 'remote_job.json', {'signature': signature, 'batch_id': 'existing'})
            events = []
            client = MinerUClient(settings, quiet=True, resume_jobs=True, progress_hook=events.append)
            response = Mock(status_code=200)
            response.json.return_value = {'data': {'state': 'done', 'blocks': [{'type': 'text', 'text': 'hello', 'page': 1}]}}
            with patch.object(client.session, 'get', return_value=response), patch.object(client.session, 'post') as post:
                result = client.parse_pdf(pdf, root)
            post.assert_not_called()
            self.assertTrue(result.blocks)
            self.assertEqual(events[0]['state'], 'resuming')
            response.status_code = 404
            with patch.object(client.session, 'get', return_value=response):
                client.parse_pdf(pdf, root)
            self.assertEqual(read_json(root / 'remote_job.json'), {})


if __name__ == '__main__':
    unittest.main()
