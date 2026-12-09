"""Regression tests for the strict joint evaluation; no network access."""
import importlib.util
from pathlib import Path
import unittest

P = Path(__file__).resolve().parents[1] / 'auxiliary_scripts/evaluate_joint_structure_activity.py'
spec = importlib.util.spec_from_file_location('joint_eval', P)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)


def pred(s):
    iso, conn = m.canonical(s)
    return {'smiles': s, '_iso': iso, '_conn': conn}


class JointTests(unittest.TestCase):
    def test_case_sensitive_compound_ids(self):
        self.assertNotEqual(m.label('1a', 'JMC_AGONIST_02'), m.label('1A', 'JMC_AGONIST_02'))

    def test_date_repair_is_paper_specific(self):
        self.assertEqual(m.label('4月13日', 'EJMC_AGONIST_03'), '4-13')
        self.assertEqual(m.label('4月13日', 'JMC_AGONIST_03'), '4月13日')

    def test_no_other_id_structure_backfill(self):
        self.assertEqual(m.resolve({'1A'}, [{'_labels': {'1a'}}], 'JMC_AGONIST_02'), [])

    def test_equivalent_representation(self):
        self.assertEqual(m.structure_state([pred('OCC')], pred('CCO'), 'stereo_sensitive'), 'CORRECT')

    def test_stereo_aware(self):
        a, b = pred('N[C@H](C)C(=O)O'), pred('N[C@@H](C)C(=O)O')
        self.assertEqual(m.structure_state([a], b, 'stereo_sensitive'), 'STEREO_ONLY_ERROR')
        self.assertEqual(m.structure_state([a], b, 'connectivity_only'), 'CORRECT')

    def test_same_formula_different_structure(self):
        self.assertEqual(m.structure_state([pred('CCO')], pred('COC'), 'stereo_sensitive'), 'WRONG_CONNECTIVITY')

    def test_conflict_not_correct(self):
        self.assertEqual(m.structure_state([pred('CCO'), pred('COC')], pred('CCO'), 'stereo_sensitive'), 'CONFLICTING_STRUCTURES')

    def test_mixed_invalid_not_hidden(self):
        self.assertEqual(m.structure_state([pred('CCO'), {'smiles': 'invalid', '_iso': '', '_conn': ''}], pred('CCO'), 'stereo_sensitive'), 'INVALID_OR_MIXED_INVALID_SMILES')

    def test_missing_smiles(self):
        self.assertEqual(m.structure_state([], pred('CCO'), 'stereo_sensitive'), 'MISSING_SMILES')

    def test_denominators(self):
        c = dict.fromkeys(m.COUNTS, 0)
        c.update(confirmed_complete=8, potential_complete=1, submitted_triplets=9, emitted_records=10, paired_gold_compounds=10, activity_gold_compounds=12)
        r = m.metrics(c)
        self.assertAlmostEqual(r['joint_precision_lower'], 8/9)
        self.assertAlmostEqual(r['joint_recall_lower'], .8)
        self.assertAlmostEqual(r['joint_f1_lower'], 16/19)
        self.assertAlmostEqual(r['joint_precision_upper'], 1)
        c['evaluation_gold_compounds'] = 12
        full = m.metrics(c)
        self.assertAlmostEqual(full['joint_recall_lower'], 8/12)
        self.assertAlmostEqual(full['paired_gold_coverage'], 10/12)

    def test_empty_denominator_is_unavailable(self):
        self.assertIsNone(m.metrics(dict.fromkeys(m.COUNTS, 0))['joint_precision_lower'])

    def test_saved_export_reconciles(self):
        out = P.parents[1] / 'outputs/joint_structure_activity_evaluation_20260905'
        if not out.exists():
            self.skipTest('No saved run')
        rows = m.read(out / 'complete_correct_compounds.csv')
        acts = m.read(out / 'complete_correct_activity_rows.csv')
        self.assertEqual(len(rows), len({(r['article_uid'], r['compound_key']) for r in rows}))
        self.assertEqual(sum(int(r['gold_activity_rows']) for r in rows), len(acts))
        self.assertTrue(all(r['activity_fp'] == '0' and r['activity_fn'] == '0' and r['structure_state'] == 'CORRECT' for r in rows))
        self.assertTrue(all(r['status'] == 'TP' and r['canonical_isomeric_smiles'] for r in acts))
        full = next(r for r in m.read(out / 'full_gold_summary_metrics.csv') if r['level'] == 'overall' and r['equivalence'] == 'stereo_sensitive')
        self.assertEqual(int(full['evaluation_gold_compounds']), int(full['confirmed_complete']) + int(full['potential_complete']) + int(full['known_incomplete']))
        self.assertAlmostEqual(float(full['joint_precision_lower']), int(full['confirmed_complete']) / int(full['submitted_triplets']))
        detail = m.read(out / 'compound_joint_audit.csv')
        same_name = [r for r in detail if r['article_uid'] == 'JMC_AGONIST_23' and r['compound_key'] == 'danuglipron']
        states = {r['equivalence']: r['structure_state'] for r in same_name}
        self.assertEqual(states['stereo_sensitive'], 'AMBIGUOUS_STRUCTURE_GOLD')
        self.assertEqual(states['connectivity_only'], 'AMBIGUOUS_STRUCTURE_GOLD')


if __name__ == '__main__':
    unittest.main()
