import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from medchem_scout.core.checkpoints import Checkpoints, digest
from medchem_scout.molglue.engine import Workflow
from medchem_scout.molglue.jobs import prepare_config


class ScreenThreeClassTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.main = self.root / 'paper.txt'
        self.main.write_text('Original Research. ' * 50, encoding='utf-8')
        self.config = prepare_config({'input_path': str(self.main)}, self.root / 'run')
        self.cp = Checkpoints(self.root / 'cp')
        self.pages = []

    def tearDown(self):
        self.tmp.cleanup()

    def screen(self, responses, old_cache=False):
        class Client:
            def ask_json(inner, prompt):
                return responses.pop(0)
        w = Workflow(self.root / 'run', self.config, llm_factory=Client)
        if old_cache:
            self.cp.put('screen:1', digest([w.model_sig, 'old quote prompt', None]),
                        {'document_type': 'uncertain', 'quote': 'bad ... quote'})
        def blocks(main, pages):
            self.pages.append(pages)
            return [{'text': 'Research paper abstract. ' * 30}]
        with patch('medchem_scout.molglue.engine.local_blocks', side_effect=blocks):
            return w.screen(self.main, self.root / 'task', self.cp, 'paper')

    def test_research_requires_no_reason_or_quote(self):
        result = self.screen([{'document_type': 'original_research'}])
        self.assertEqual(result['document_type'], 'original_research')
        self.assertEqual(self.pages, [1])

    def test_bad_extra_quote_cannot_block_research(self):
        result = self.screen([{'document_type': 'original_research', 'quote': 'RESEARCH ARTICLE ... unrelated'}])
        self.assertEqual(result['document_type'], 'original_research')
        self.assertEqual(self.pages, [1])

    def test_nonresearch_stops_at_first_page(self):
        result = self.screen([{'document_type': 'non_research'}])
        self.assertEqual(result['document_type'], 'non_research')
        self.assertEqual(self.pages, [1])

    def test_only_uncertain_expands_to_three(self):
        result = self.screen([{'document_type': 'uncertain'}, {'document_type': 'original_research'}])
        self.assertEqual(result['document_type'], 'original_research')
        self.assertEqual(self.pages, [1, 3])

    def test_twice_uncertain_needs_manual(self):
        result = self.screen([{'document_type': 'uncertain'}, {'document_type': 'uncertain'}])
        self.assertEqual(result['document_type'], 'uncertain')
        self.assertIn('manually', result['reason'])
        self.assertEqual(self.pages, [1, 3])

    def test_old_quote_cache_not_used(self):
        result = self.screen([{'document_type': 'original_research'}], old_cache=True)
        self.assertEqual(result['document_type'], 'original_research')

    def test_new_cache_reused(self):
        self.screen([{'document_type': 'original_research'}])
        result = self.screen([])
        self.assertEqual(result['document_type'], 'original_research')

    def test_invalid_label_is_not_silently_accepted_or_cached(self):
        with self.assertRaises(ValueError):
            self.screen([{'document_type': 'anything'}])
        self.assertFalse(self.cp.path('screen:1').exists())
