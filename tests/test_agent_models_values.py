import tempfile
import unittest
import threading
from types import SimpleNamespace
from pathlib import Path
from unittest.mock import patch, Mock

from medchem_scout.config.settings import Settings
from medchem_scout.molglue.models import validate_models, node_settings
from medchem_scout.molglue.value_merge import merge_value, flag_similar_values
from medchem_scout.molglue.engine import Workflow
from medchem_scout.molglue.profile import load_profile, COLUMNS
from medchem_scout.core.checkpoints import Checkpoints


class ModelValueTests(unittest.TestCase):
    def test_provider_cooldown_does_not_hold_global_slots(self):
        with tempfile.TemporaryDirectory() as tmp:
            w=Workflow(tmp,{'profile':load_profile(),'global_llm_workers':2})
            w.rate_limited(SimpleNamespace(response=None),'glm','screen','GLM')
            self.assertEqual(w.provider_limits['glm'].limit,1)
            self.assertEqual(w.provider_limits['default'].limit,2)
            self.assertEqual(w.provider_limits['default'].until,0)
            entered=threading.Event()
            def waiting_glm():
                try:
                    with w.provider_attempt('glm',Checkpoints(Path(tmp)/'glm')): entered.set()
                except InterruptedError: pass
            worker=threading.Thread(target=waiting_glm); worker.start()
            try:
                with w.provider_attempt('default',Checkpoints(Path(tmp)/'default')):
                    self.assertFalse(entered.is_set())
                self.assertTrue(w.agent_slots.acquire(blocking=False)); w.agent_slots.release()
                self.assertIn('glm',w.state['llm_limits'])
                self.assertNotIn('default',w.state['llm_limits'])
            finally:
                w.stop.set(); worker.join(2)
            self.assertFalse(worker.is_alive())

    def test_provider_selection(self):
        s = Settings().model_copy(update={'glm_api_key':'test-only', 'glm_base_url':'https://example.invalid/v1', 'glm_llm_model':'GLM-4.7-flash'})
        choices = validate_models()
        self.assertEqual(node_settings(s, choices, 'screen').dashscope_api_key, 'test-only')
        self.assertIs(node_settings(s, choices, 'identity'), s)
        s=s.model_copy(update={'glm_base_url':'https://example.invalid/v4/chat/completions','glm_llm_model':'GLM-5.3-Flash,GLM-4.7-Flash'})
        selected=node_settings(s,choices,'screen')
        self.assertEqual(selected.dashscope_base_url,'https://example.invalid/v4')
        self.assertEqual(selected.llm_model_strong,'GLM-4.7-Flash')
        with self.assertRaises(ValueError): validate_models({'screen':'arbitrary'})

    def test_value_dedup_and_preserve_conflicts(self):
        self.assertEqual(merge_value('(3S,5R)-5-Methylpiperidin-3-ol&#x20;\n', '(3S,5R)-5-methylpiperidin-3-ol', 'IUPAC'), '(3S,5R)-5-Methylpiperidin-3-ol')
        self.assertEqual(merge_value('a\nb', 'a\nb', 'PK'), 'a\nb')
        self.assertEqual(merge_value('CC', 'cc', 'SMILES'), 'CC\ncc')
        self.assertEqual(merge_value('(3R)-name', '(3r)-name', 'IUPAC'), '(3R)-name\n(3r)-name')
        a='MSD degrader assay [OCI-Ly1] DC50 2.7 nM [Dmax 83%]'
        b='MSD degrader assay [OCI-Ly1] DC50 2.7 nM [83%]'
        r={'fields':{'PrimaryTargetDegInfo':merge_value(a,b,'PrimaryTargetDegInfo')},'review_flags':[]}
        flag_similar_values(r)
        self.assertEqual(len(r['fields']['PrimaryTargetDegInfo'].splitlines()), 2)
        self.assertIn('possible_duplicate_values:PrimaryTargetDegInfo', r['review_flags'])

    def test_multiname_resolution(self):
        for outputs, expected, flag in [(['CCO','OCC'],'CCO',None), (['CCO','CCC'],'','structure_source_conflict'), (['CCO',''],'CCO','multiple_iupac_unresolved'), (['','CCO'],'CCO','multiple_iupac_unresolved'), (['',''],'','missing_smiles')]:
            with self.subTest(outputs=outputs), tempfile.TemporaryDirectory() as tmp:
                w=Workflow(tmp,{'profile':load_profile()})
                r={'record_id':'r','label':'37','fields':{k:'' for k in COLUMNS}, 'review_flags':[]}
                r['fields']['IUPAC']='candidate A\ncandidate B'
                with patch('medchem_scout.molglue.engine.OpsinClient') as opsin:
                    opsin.return_value.iupac_to_smiles.side_effect=outputs
                    w.resolve([r],Checkpoints(Path(tmp)/'checkpoints'),'paper')
                    self.assertEqual(opsin.return_value.iupac_to_smiles.call_count,2)
                self.assertEqual(r['fields']['SMILES'],expected)
                self.assertEqual(len(r['structure_provenance']['candidates']),2)
                if expected:
                    self.assertNotIn('missing_smiles',r['review_flags'])
                if flag: self.assertIn(flag,r['review_flags'])

    def test_node_model_cache_isolation(self):
        with tempfile.TemporaryDirectory() as tmp:
            w=Workflow(tmp,{'profile':load_profile()})
            w.settings=w.settings.model_copy(update={'glm_api_key':'test-only','glm_base_url':'https://example.invalid/v1'})
            client=Mock()
            client.ask_json.return_value={'document_type':'original_research'}
            store=Checkpoints(Path(tmp)/'cache')
            with patch.object(w,'llm',return_value=client):
                w.ask(store,'screen:1','same')
                w.agent_models['fields']='glm'
                w.ask(store,'screen:1','same')
                self.assertEqual(client.ask_json.call_count,1)
                w.agent_models['screen']='default'
                w.ask(store,'screen:1','same')
                self.assertEqual(client.ask_json.call_count,2)
