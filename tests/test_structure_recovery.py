import tempfile
import os
import threading
import unittest
from pathlib import Path
from unittest.mock import patch

from medchem_scout.core.checkpoints import atomic_json, read_json
from medchem_scout.molglue.engine import Workflow
from medchem_scout.molglue.jobs import prepare_config


class StructureRecoveryTests(unittest.TestCase):
    @unittest.skipUnless(os.name == 'nt', 'Windows file-sharing regression')
    def test_windows_open_reader_releases_for_atomic_replace(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / 'state.json'
            atomic_json(p, {'old': True})
            reader = p.open('rb')
            release = threading.Timer(0.2, reader.close)
            release.start()
            try:
                with patch('medchem_scout.core.checkpoints.os.replace', wraps=os.replace) as replace:
                    atomic_json(p, {'new': True})
                    self.assertGreater(replace.call_count, 1)
                self.assertEqual(read_json(p), {'new': True})
            finally:
                release.join()
                reader.close()

    def test_transient_replace_permission_is_retried(self):
        import os
        replace = os.replace
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / 'state.json'
            atomic_json(p, {'old': True})
            def replace_second(source, target):
                if mocked.call_count == 1:
                    raise PermissionError(13, 'busy', str(target))
                replace(source, target)
            with patch('medchem_scout.core.checkpoints.os.replace', side_effect=replace_second) as mocked, patch('medchem_scout.core.checkpoints.time.sleep'):
                atomic_json(p, {'new': True})
                self.assertEqual(mocked.call_count, 2)
            self.assertEqual(read_json(p), {'new': True})

    def test_permanent_permission_is_bounded_and_preserves_checkpoint(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / 'state.json'
            atomic_json(p, {'old': True})
            with patch('medchem_scout.core.checkpoints.os.replace', side_effect=PermissionError(13, 'busy')) as mocked, patch('medchem_scout.core.checkpoints.time.sleep'):
                with self.assertRaises(PermissionError):
                    atomic_json(p, {'new': True})
                self.assertEqual(mocked.call_count, 6)
            self.assertEqual(read_json(p), {'old': True})
            self.assertEqual(list(Path(tmp).glob('*.tmp')), [])

    def test_numbered_name_keeps_original_and_iupac(self):
        record = {'label': '11a', 'fields': {'Name': 'Long systematic name (11a)', 'IUPAC': 'Long systematic name'}, 'evidence': [], 'review_flags': []}
        result = Workflow.merge(None, [[record]], 'paper', '')[0]
        self.assertEqual(result['fields']['Name'], '11a')
        self.assertEqual(result['fields']['IUPAC'], 'Long systematic name')
        self.assertEqual(result['name_candidates'], ['Long systematic name (11a)'])
        record['label'] = 'Ribociclib'
        record['fields']['Name'] = 'Ribociclib'
        self.assertEqual(Workflow.merge(None, [[record]], 'paper', '')[0]['fields']['Name'], 'Ribociclib')

    def test_permission_diagnostic_excludes_exception_secret(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            main = root / 'main.txt'
            main.write_text('Original research', encoding='utf-8')
            config = prepare_config({'input_path': str(main), 'backend': 'local_text'}, root / 'run')
            workflow = Workflow(root / 'run', config)
            group = config['groups'][0]
            with patch.object(workflow, 'screen', side_effect=PermissionError(13, 'SECRET_PROVIDER_TOKEN', 'state.json')):
                self.assertEqual(workflow.document(group), [])
            diagnostic = root / 'run' / 'tasks' / group['id'] / 'error_diagnostic.json'
            text = diagnostic.read_text(encoding='utf-8')
            self.assertNotIn('SECRET_PROVIDER_TOKEN', text)
            self.assertEqual(read_json(diagnostic)['errno'], 13)
            self.assertEqual(workflow.state['tasks'][group['id']]['status'], 'failed')


if __name__ == '__main__':
    unittest.main()
