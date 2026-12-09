import json
import tempfile
import threading
import unittest
from pathlib import Path
from urllib.request import Request, urlopen

from medchem_scout.molglue.discovery import inspect_names, is_si
from medchem_scout.molglue.engine import discover
from medchem_scout.web.server import make_server


class FilenameTests(unittest.TestCase):
    def test_supplied_filename(self):
        si = '待核对SI_fca71ac9f789_ange202505053-sup-0001-suppmat.pdf'
        report = inspect_names(['10.1002_ange.202505053/正文.pdf', '10.1002_ange.202505053/' + si])
        self.assertTrue(report['ok'])
        self.assertEqual(len(report['groups'][0]['main']), 1)
        self.assertEqual(len(report['groups'][0]['si']), 1)

    def test_si_markers_and_false_positives(self):
        for name in ['待核对SI_abc.pdf', 'ange-sup-0001.pdf', 'ange-suppmat.pdf', '补充材料1.pdf',
                     'paper-mmc1.pdf', 'paper_moesm1.pdf', 'SI.pdf', 'supporting information.pdf']:
            self.assertTrue(is_si(name), name)
        for name in ['正文.pdf', 'simulation.pdf', 'supremacy.pdf', 'discussion.pdf', 'main.pdf']:
            self.assertFalse(is_si(name), name)

    def test_all_groups_reported(self):
        report = inspect_names(['a/main.pdf', 'a/unknown.pdf', 'b/SI.pdf', 'c/main.pdf'])
        self.assertFalse(report['ok'])
        self.assertEqual(len(report['errors']), 2)
        self.assertIn('unknown.pdf', report['errors'][0])
        self.assertEqual(len(report['groups']), 3)

    def test_optional_si_csv_and_deep_directories(self):
        self.assertTrue(inspect_names(['正文.pdf'])['ok'])
        self.assertFalse(inspect_names(['a/b/main.pdf'])['ok'])
        self.assertFalse(inspect_names(['main.pdf', 'a/main.pdf'])['ok'])

    def test_discovery_uses_same_rules_without_reading_pdf(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / '正文.pdf').touch()
            (root / '待核对SI_ange-sup-0001-suppmat.pdf').touch()
            groups = discover(root)
            self.assertEqual(Path(groups[0]['main']).name, '正文.pdf')
            self.assertEqual(len(groups[0]['si']), 1)

    def test_filename_only_endpoint_no_upload_and_multiple_invalid_names(self):
        with tempfile.TemporaryDirectory() as tmp:
            server = make_server(tmp, 0)
            thread = threading.Thread(target=server.serve_forever, daemon=True)
            thread.start()
            try:
                url = f'http://127.0.0.1:{server.server_port}'
                with urlopen(url + '/api/config') as response:
                    token = json.load(response)['token']
                data = {'names': ['batch/a/main.pdf', 'batch/a/unknown.pdf', 'batch/b/SI.pdf',
                                  'batch/c/CON.pdf', 'batch/d/NUL.pdf']}
                request = Request(url + '/api/check-filenames', data=json.dumps(data).encode(),
                                  headers={'Content-Type': 'application/json', 'X-Session-Token': token})
                with urlopen(request) as response:
                    report = json.load(response)
                self.assertFalse(report['ok'])
                self.assertEqual(len(report['errors']), 4)
                self.assertFalse((Path(tmp) / 'uploads').exists())
                self.assertFalse(server.manager.list_runs())
            finally:
                server.shutdown()
                server.server_close()
                thread.join()
