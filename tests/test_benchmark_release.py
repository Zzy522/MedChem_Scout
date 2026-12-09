"""Offline regression tests for the frozen benchmark scoring contract."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'auxiliary_scripts'))
from evaluate_benchmark_release import canon, state, primary_match, labelset, outcome, counts, metrics, norm, usable
from audit_benchmark_release import read, DEV
OUT = Path(__file__).resolve().parent / "fixtures/benchmark"


class ScoringContract(unittest.TestCase):
    def test_chirality(self):
        g={'_canon':canon('C[C@H](O)F')}
        self.assertEqual(state([{'smiles':'C[C@@H](O)F'}],g,'stereo_sensitive'),'STEREO_ERROR')
        self.assertEqual(state([{'smiles':'C[C@@H](O)F'}],g,'connectivity_only'),'CORRECT')

    def test_missing_invalid_conflict(self):
        g={'_canon':canon('CCO')}
        self.assertEqual(state([],g,'stereo_sensitive'),'MISSING')
        self.assertEqual(state([{'smiles':'CCO'},{'smiles':'NOT_SMILES'}],g,'stereo_sensitive'),'INVALID')
        self.assertEqual(state([{'smiles':'CCO'},{'smiles':'CCC'}],g,'stereo_sensitive'),'CONFLICT')

    def test_identity_is_not_structure_hit(self):
        g={'compound_id':'D49aa','duplicate_compound_ids':'D49'}
        p={'compound_id':'D49'}
        self.assertFalse(primary_match(g,p,''))
        self.assertTrue(labelset(g,'',True)&labelset(p,''))
        self.assertNotEqual(norm('10'),norm('10&'))
        self.assertFalse(usable('UNASSIGNED'))
        self.assertEqual(labelset({'compound_id':'UNASSIGNED'},'',True),set())

    def test_counts_and_outcomes(self):
        self.assertEqual(counts(8,10,12),{'n_gold':12,'n_pred_scored':10,'tp':8,'fp':2,'fn':4})
        self.assertAlmostEqual(metrics(counts(8,10,12))['f1'],16/22)
        self.assertIsNone(metrics(counts(0,0,0))['f1'])
        self.assertEqual(outcome('CONNECTIVITY_ERROR','CORRECT'),'corrected_error')
        self.assertEqual(outcome('CORRECT','STEREO_ERROR'),'introduced_error')

    def test_release_split(self):
        rr=read(OUT/'split_manifest.csv')
        self.assertEqual(len(rr),60)
        self.assertEqual(sum(r['split']=='test' for r in rr),48)
        for dataset,ids in DEV.items():
            self.assertEqual({int(r['sample_id']) for r in rr if r['benchmark_group']==dataset and r['split']=='development'},ids)
            self.assertEqual(sum(r['benchmark_group']==dataset and r['split']=='test' for r in rr),8)

    def test_published_count_invariants(self):
        for f in ['structure/article_metrics.csv','activity/article_metrics.csv','joint/article_metrics.csv','harness/article_metrics.csv']:
            for r in read(OUT/f):
                tp,fp,fn,ng,npred=[int(r[k]) for k in ['tp','fp','fn','n_gold','n_pred_scored']]
                self.assertEqual(tp+fp,npred)
                self.assertEqual(tp+fn,ng)
                self.assertGreaterEqual(tp,0)

    def test_transitions_telescope(self):
        for r in read(OUT/'cp/contribution_summary.csv'):
            self.assertEqual(int(r['net_correct_gain']),int(r['correct_fill'])+int(r['corrected_error'])-int(r['introduced_error'])-int(r['correct_to_missing']))


if __name__=='__main__':unittest.main()
