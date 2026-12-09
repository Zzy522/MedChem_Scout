import tempfile
import threading
import time
import unittest
from pathlib import Path
from unittest.mock import patch

from medchem_scout.config.settings import Settings
from medchem_scout.clients.llm_client import QwenLLMClient
from medchem_scout.clients.mineru_client import MinerUClient
from medchem_scout.core.checkpoints import atomic_bytes
from medchem_scout.molglue.engine import Workflow
from medchem_scout.molglue.jobs import prepare_config


class ProxyAutoTests(unittest.TestCase):
    def test_llm_explicitly_bypasses_system_proxy(self):
        s = Settings().model_copy(update={'bypass_system_proxy': True, 'dashscope_api_key': 'offline', 'llm_log_enabled': False})
        with patch('medchem_scout.clients.llm_client.DefaultHttpxClient') as http, patch('medchem_scout.clients.llm_client.OpenAI') as sdk:
            QwenLLMClient(s)
            http.assert_called_once_with(trust_env=False)
            self.assertIs(sdk.call_args.kwargs['http_client'], http.return_value)

    def test_mineru_uses_proxy_free_session_and_closes_on_failure(self):
        s = Settings().model_copy(update={'bypass_system_proxy': True})
        client = MinerUClient(s)
        self.assertFalse(client.session.trust_env)
        with patch.object(client, '_parse_batch_upload', side_effect=RuntimeError('offline')), patch.object(client.session, 'close') as close:
            with self.assertRaises(RuntimeError):
                client.parse_pdf(Path('test.pdf'), Path('output'))
            close.assert_called_once()

    def exercise(self, identities, cap, expected):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            main = root/'paper.txt'
            atomic_bytes(main, b'Original Research DOI 10.1234/test')
            config = prepare_config({'input_path': str(main), 'backend': 'local_text',
                'agent_workers': cap, 'global_llm_workers': 32, 'auto_llm_concurrency': True,
                'iupac_workers': 1, 'field_workers': 1}, root/'run')
            workflow = Workflow(root/'run', config)
            lock, release = threading.Lock(), threading.Event()
            active, peak, seen = 0, 0, set()
            def extract(store, chunk, kind, index):
                nonlocal active, peak
                with workflow.request_slot(store):
                    with lock:
                        active += 1
                        peak = max(peak, active)
                        seen.add(kind)
                        if active == expected:
                            release.set()
                    try:
                        if not release.wait(4):
                            raise AssertionError('Automatic pool did not fill the shared slots')
                        time.sleep(0.01)
                    finally:
                        with lock:
                            active -= 1
                return []
            blocks = [{'text': 'Original Research', 'file': main.name, 'page_index': 1, 'source_id': 'test'}]
            with patch.object(workflow, 'screen', return_value={'document_type': 'original_research', 'reason': 'test'}), patch.object(workflow, 'parse', return_value=blocks), patch.object(workflow, 'chunks', return_value=[blocks]*identities), patch.object(workflow, 'extract_chunk', side_effect=extract):
                state = workflow.run()
            # The mock deliberately extracts no records; this needs review even in fixed mode.
            self.assertEqual(state['status'], 'needs_attention')
            self.assertEqual(next(iter(state['tasks'].values()))['status'], 'needs_review')
            self.assertEqual(peak, expected)
            self.assertEqual(seen, {'identity', 'fields'})

    def test_ten_identity_one_activity_runs_eleven(self):
        self.exercise(10, 16, 11)

    def test_more_than_sixteen_requests_are_capped(self):
        self.exercise(20, 16, 16)
