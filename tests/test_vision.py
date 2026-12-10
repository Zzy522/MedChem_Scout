import io
import json
import tempfile
import unittest
import zipfile
from pathlib import Path
from types import SimpleNamespace

from PIL import Image
from medchem_scout.core.checkpoints import atomic_json, file_hash, read_json
from medchem_scout.vision.assets import inventory, prepare, safe_name
from medchem_scout.vision.pipeline import export_article, extract, match_compound
from medchem_scout.agents.figure_extractor_agent import FigureExtractorAgent, bbox
from medchem_scout.vision.client import VisionClient


def png(color='white'):
    stream = io.BytesIO()
    Image.new('RGB', (200, 100), color).save(stream, format='PNG')
    return stream.getvalue()


class FakeVLM:
    def __init__(self, correction=False, fail=False):
        self.calls = []
        self.correction = correction
        self.fail = fail

    def ask(self, root, stage, prompt, images, force=False):
        self.calls.append(stage)
        if self.fail:
            raise RuntimeError('fake failure')
        if stage.endswith('crop_verify'):
            if self.correction:
                self.correction = False
                return {'complete': False, 'needs_page': False, 'corrected_bbox': [0, 0, 1, 1]}
            return {'complete': True, 'needs_page': False, 'corrected_bbox': None}
        return {'figure_number': 'Fig. 2', 'panels': [{
            'kind': 'WB', 'panel_label': 'b', 'bbox': [0.1, 0.1, 0.8, 0.8],
            'boundary_certain': True, 'needs_page': False,
            'compounds': [{'label': '7', 'basis': 'visible lane label'}]}]}


class VisionTests(unittest.TestCase):
    def make_inventory(self, root, version=1):
        archive = root / 'test.zip'
        if version == 1:
            name = 'nested/x_content_list.json'
            data = [{'type': 'image', 'img_path': 'images/a.png', 'page_idx': 0, 'image_caption': ['Fig. 2. Western blot']},
                    {'type': 'text', 'page_idx': 0, 'text': 'Fig. 2. Other candidate caption'},
                    {'type': 'text', 'page_idx': 2, 'text': 'Compound 7 decreased BRD4 (Figure 2b).'}]
        else:
            name = 'nested/x_content_list_v2.json'
            data = [[{'type': 'image', 'content': {'image_source': {'path': 'images/a.png'},
                                                  'image_caption': [{'type': 'text', 'content': 'Fig. 2. WB'}]}}],
                    [{'type': 'paragraph', 'content': {'paragraph_content': [{'type': 'text', 'content': 'See Fig. 2b.'}]}}]]
        with zipfile.ZipFile(archive, 'w') as z:
            z.writestr(name, json.dumps(data))
            z.writestr('nested/images/a.png', png())
            z.writestr('x_origin.pdf', b'original PDF fixture')
        return archive, inventory(archive, root / 'paper')

    def test_inventory_v1_v2_and_context(self):
        for version in (1, 2):
            with self.subTest(version=version), tempfile.TemporaryDirectory() as temp:
                root = Path(temp)
                _, figures = self.make_inventory(root, version)
                self.assertEqual(len(figures), 1)
                self.assertEqual(figures[0]['page'], 1)
                self.assertEqual(len(figures[0]['references']), 2 if version == 1 else 1)
                self.assertTrue((root / 'paper' / figures[0]['source']).exists())

    def test_reject_path_traversal(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            archive = root / 'bad.zip'
            with zipfile.ZipFile(archive, 'w') as z:
                z.writestr('content_list.json', json.dumps([{'type': 'image', 'img_path': '../a.png'}]))
                z.writestr('../a.png', png())
            with self.assertRaises(ValueError):
                inventory(archive, root)

    def test_prepare_matches_pdf_content_and_preserves_names(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            archive, _ = self.make_inventory(root)
            cached = root / 'cache/parser/hash'
            cached.mkdir(parents=True)
            archive.rename(cached / 'mineru_full.zip')
            pdf = root / 'paper.pdf'
            pdf.write_bytes(b'original PDF fixture')
            config = root / 'config.json'
            atomic_json(config, {'cache_directory': str(root / 'cache'), 'groups': [
                {'id': 'id1', 'name': '文章117', 'main': str(pdf)}]})
            result = prepare(config, root / 'out', ['文章117'])
            self.assertEqual(result['articles'][0]['folder'], '文章117')
            self.assertEqual(result['articles'][0]['status'], 'prepared')
            with self.assertRaises(ValueError):
                prepare(config, root / 'out', ['不存在'])

    def test_bbox_validation(self):
        for value in ([0, 0, 0, 1], [-1, 0, 1, 1], [0, 0, 2, 1], [0, 0, float('nan'), 1], [False, 0, 1, 1]):
            with self.assertRaises(ValueError):
                bbox(value)

    def test_crop_correction_and_shared_export_overflow(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            _, figures = self.make_inventory(root)
            article = {'name': '117', 'folder': 'paper', 'id': 'a', 'status': 'prepared'}
            work = root / 'paper'
            atomic_json(work / 'compounds.json', [{'id': 'c7', 'name': 'Ponatinib', 'aliases': ['7']},
                                                 {'id': 'c9', 'name': 'Other', 'aliases': ['9']}])
            client = FakeVLM(correction=True)
            state = FigureExtractorAgent(client).run(article, work, figures[0], [])
            self.assertEqual(state['observations'][0]['crop_bbox'], [0, 0, 1, 1])
            observations = []
            for index in range(6):
                path = work / f'crop{index}.png'
                path.write_bytes(png((index, 0, 0)))
                observations.append({**state['observations'][0], 'temporary_crop': path.name, 'panel_index': index,
                                     'compounds': [{'label': '7', 'basis': 'label'}, {'label': '9', 'basis': 'label'}]})
            state['observations'] = observations
            atomic_json(work / 'results' / (figures[0]['figure_id']+'.json'), state)
            rows = export_article(work, article, figures)
            self.assertEqual(rows[0]['WB_1'], rows[1]['WB_1'])
            self.assertEqual(rows[0]['WB_id_1'], '7')
            self.assertEqual(rows[0]['CompoundName'], 'Ponatinib')
            self.assertIn('6 WB images', rows[0]['ReviewNotes'])
            self.assertEqual(len(list((work / 'WB').glob('*.png'))), 6)
            self.assertEqual(rows, export_article(work, article, figures))
            self.assertEqual(len(read_json(work / 'compound_figure_links.json')), 12)

    def test_errors_do_not_export_stale_success(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            _, figures = self.make_inventory(root)
            atomic_json(root / 'manifest.json', {'articles': [{'id': 'a', 'name': 'paper', 'folder': 'paper', 'status': 'prepared'}]})
            self.assertEqual(extract(root, FakeVLM()), [])
            self.assertTrue(read_json(root / 'paper/observations.json'))
            self.assertTrue(extract(root, FakeVLM(fail=True), force=True))
            self.assertEqual(read_json(root / 'paper/observations.json'), [])

    def test_multiple_proteomics_paths_and_unassigned_panel_are_retained(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            _, figures = self.make_inventory(root)
            work = root / 'paper'
            article = {'name': 'paper', 'folder': 'paper'}
            state = FigureExtractorAgent(FakeVLM()).run(article, work, figures[0], [])
            base = state['observations'][0]
            observations = []
            for index in range(3):
                path = work / f'proteomic{index}.png'
                path.write_bytes(png((index, 50, 0)))
                observations.append({**base, 'kind': 'Proteomic', 'panel_index': index,
                                     'temporary_crop': path.name, 'compounds': base['compounds'] if index < 2 else []})
            state['observations'] = observations
            atomic_json(work / 'results' / (figures[0]['figure_id']+'.json'), state)
            rows = export_article(work, article, figures)
            self.assertEqual(rows[0]['ProteomicsFolderName'], 'paper/Proteomic/1.png;paper/Proteomic/2.png')
            self.assertIn('unmatched_compound_label', rows[0]['ReviewNotes'])
            self.assertEqual(len(read_json(work / 'observations.json')), 3)

    def test_pdf_page_fallback_keeps_coordinate_provenance(self):
        import fitz
        class PageVLM(FakeVLM):
            def ask(self, root, stage, prompt, images, force=False):
                if stage.endswith('page_locate'):
                    return {'certain': True, 'bbox': [0.1, 0.1, 0.9, 0.9]}
                result = super().ask(root, stage, prompt, images, force)
                if stage.endswith('extract'):
                    result['panels'][0]['needs_page'] = True
                return result
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            _, figures = self.make_inventory(root)
            pdf = root / 'main.pdf'
            with fitz.open() as doc:
                doc.new_page(width=200, height=100)
                doc.save(pdf)
            article = {'name': 'paper', 'pdf': str(pdf), 'pdf_sha256': file_hash(pdf)}
            state = FigureExtractorAgent(PageVLM()).run(article, root/'paper', figures[0], [])
            panel = state['observations'][0]
            self.assertEqual(panel['crop_source'], 'logs/pages/page-1.png')
            self.assertEqual(panel['crop_pixels'], [40, 20, 360, 180])

    def test_ambiguous_alias_and_safe_names(self):
        self.assertTrue(safe_name('CON').startswith('article_'))
        self.assertEqual(match_compound('7', [{'id': 'a', 'name': 'X', 'aliases': ['7']},
                                            {'id': 'b', 'name': 'Y', 'aliases': ['7']}])[2], 'ambiguous_compound')

    def test_transport_logs_and_cache(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source = root / 'source.png'
            source.write_bytes(png())
            fake_response = SimpleNamespace(choices=[SimpleNamespace(message=SimpleNamespace(content='{"panels":[]}'))],
                                            model_dump=lambda **kw: {'choices': [{'message': {'content': '{"panels":[]}'}}], 'usage': {'total_tokens': 5}})
            settings = SimpleNamespace(dashscope_base_url='https://api.deepseek.com', llm_max_retries=0,
                                       llm_timeout_seconds=30, vlm_model='deepseek-flash')
            client = VisionClient.__new__(VisionClient)
            client.settings, client.model, client.max_side = settings, 'deepseek-flash', 2400
            from unittest.mock import MagicMock
            client.client = MagicMock()
            client.client.chat.completions.create.return_value = fake_response
            result = client.ask(root, 'extract', 'prompt', [source])
            self.assertEqual(result, client.ask(root, 'extract', 'prompt', [source]))
            self.assertEqual(client.client.chat.completions.create.call_count, 1)
            request = read_json(next((root / 'logs/requests').glob('*.json')))
            self.assertEqual(request['prompt'], 'prompt')
            self.assertTrue((root / request['images'][0]['path']).exists())
            self.assertNotIn('base64', json.dumps(request))
            source.write_bytes(png('red'))
            client.ask(root, 'extract', 'prompt', [source])
            self.assertEqual(client.client.chat.completions.create.call_count, 2)


if __name__ == '__main__':
    unittest.main()
