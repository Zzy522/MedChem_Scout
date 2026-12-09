import json
import tempfile
import threading
import time
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
from urllib.request import urlopen, Request
from urllib.parse import urlencode

from medchem_scout.molglue.rate_limit import AdaptiveLimit
from medchem_scout.web.server import folder_target, make_server
from medchem_scout.clients.llm_client import QwenLLMClient
from medchem_scout.config.settings import Settings
from medchem_scout.molglue.engine import discover, Workflow
from medchem_scout.molglue.profile import validate_profile
from medchem_scout.core.checkpoints import atomic_bytes, Checkpoints


class RateAndFolderTests(unittest.TestCase):
    def test_rate_limit_halves_and_honors_retry_after(self):
        gate = AdaptiveLimit(8, threading.Event())
        error = SimpleNamespace(response=SimpleNamespace(headers={'Retry-After': '30'}))
        before = time.time()
        result = gate.throttled(error)
        self.assertEqual(result['effective'], 4)
        self.assertGreaterEqual(result['cooldown_until'], before + 30)
        for _ in range(5):
            gate.throttled(error)
        self.assertEqual(gate.limit, 1)

    def test_paused_cooldown_exits_without_request(self):
        stop = threading.Event()
        gate = AdaptiveLimit(2, stop)
        gate.throttled(Exception())
        stop.set()
        with self.assertRaises(InterruptedError):
            with gate.slot():
                self.fail('must not enter')
        self.assertEqual(gate.active, 0)

    def test_cooldown_blocks_other_requests(self):
        gate = AdaptiveLimit(2, threading.Event())
        gate.until = time.monotonic() + 0.2
        entered = threading.Event()
        def work():
            with gate.slot():
                entered.set()
        thread = threading.Thread(target=work)
        thread.start()
        self.assertFalse(entered.wait(0.03))
        thread.join(1)
        self.assertTrue(entered.is_set())

    def test_client_retries_429_and_reports_each_attempt(self):
        settings = Settings().model_copy(update={'dashscope_api_key': 'offline-test', 'llm_log_enabled': False,
                                                'llm_max_retries': 1})
        class Limited(Exception):
            status_code = 429
        observed = []
        client = QwenLLMClient(settings, on_rate_limit=lambda exc: observed.append(exc))
        try:
            with patch.object(client, 'chat', side_effect=[Limited(), 'ok']) as chat:
                self.assertEqual(client.chat_with_retry('test'), 'ok')
                self.assertEqual(chat.call_count, 2)
                self.assertEqual(len(observed), 1)
            with patch.object(client, 'chat', side_effect=Limited()) as chat:
                with self.assertRaises(RuntimeError):
                    client.chat_with_retry('test', max_retries=0)
                self.assertEqual(chat.call_count, 1)
        finally:
            client.client.close()

    def test_folder_path_traversal_and_windows_names_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            for path in ['../paper.pdf', 'root/../paper.pdf', '/root/paper.pdf', 'C:/x.pdf',
                         'root/a\\b.pdf', 'root/CON.txt', 'root/a.txt:stream', 'root/a./b.pdf']:
                with self.subTest(path=path), self.assertRaises(ValueError):
                    folder_target(tmp, 'a'*32, path)
            target, root = folder_target(tmp, 'a'*32, 'papers/article/si1.pdf')
            self.assertTrue(target.is_relative_to(Path(tmp)))
            self.assertEqual(root.name, 'papers')

    def test_folder_upload_preserves_hierarchy(self):
        with tempfile.TemporaryDirectory() as tmp:
            server = make_server(tmp, 0)
            thread = threading.Thread(target=server.serve_forever, daemon=True)
            thread.start()
            try:
                url = f'http://127.0.0.1:{server.server_port}'
                with urlopen(url+'/api/config') as response:
                    config = json.load(response)
                self.assertEqual(config['reference_csv'], '')
                for path in ['papers/A/paper.txt', 'papers/A/si1.txt', 'papers/B/paper.txt']:
                    query = urlencode({'batch': 'a'*32, 'relative': path, 'cache_directory': str(Path(tmp)/'custom-cache')})
                    req = Request(url+'/api/upload-folder?'+query, data=b'Offline paper text', headers={'X-Session-Token': config['token']})
                    with urlopen(req) as response:
                        result = json.load(response)
                groups = discover(result['input_root'])
                self.assertEqual(len(groups), 2)
                self.assertEqual(len(groups[0]['si']), 1)
                self.assertTrue(Path(result['input_root']).is_relative_to(Path(tmp)/'custom-cache'))
                self.assertEqual(len(list((Path(tmp)/'custom-cache'/'objects').iterdir())),1)
                self.assertFalse((Path(tmp)/'uploads').exists())
            finally:
                server.shutdown()
                server.server_close()
                thread.join()

    def test_ambiguous_directory_does_not_silently_omit_articles(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            atomic_bytes(root/'readme.txt', b'readme')
            atomic_bytes(root/'article'/'paper.txt', b'paper')
            with self.assertRaises(ValueError):
                discover(root)

    def test_disabled_fields_do_not_call_model(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError):
                validate_profile({'fields': {'PDB': {'enabled': False, 'instruction': 'test'}}})
            profile = validate_profile({'fields': {'PDB': {'enabled': True, 'instruction': 'test'}}})
            workflow = Workflow(tmp, {'profile': profile}, llm_factory=lambda: self.fail('No empty requests'))
            workflow.profile['fields']['PDB']['enabled'] = False  # Defensive runtime guard.
            self.assertEqual(workflow.extract_chunk(Checkpoints(Path(tmp)/'checkpoints'), [], 'fields', 0), [])
