import tempfile
import unittest
from copy import deepcopy
from pathlib import Path
from unittest.mock import patch

from medchem_scout.core.checkpoints import Checkpoints, atomic_json
from medchem_scout.molglue.aliases import apply_proposal, reconcile, validate_proposal
from medchem_scout.molglue.engine import Workflow
from medchem_scout.molglue.jobs import prepare_config
from medchem_scout.molglue.profile import COLUMNS
from medchem_scout.molglue.review import export_generation


def record(label, smiles='', activity=''):
    return {'record_id': label, 'document_id': 'paper', 'label': label,
            'fields': {**dict.fromkeys(COLUMNS, ''), 'Name': label, 'SMILES': smiles, 'PrimaryTargetDegInfo': activity},
            'evidence': [], 'review_flags': []}


class AliasTests(unittest.TestCase):
    def proposal(self, records):
        return {'groups': [{'record_ids': [r['record_id'] for r in records], 'reason': 'Explicit 12a alias'}]}

    def test_merge_complementary_data_and_keep_originals(self):
        rows = [record('CCT373566 (12a)', 'CCO'), record('12a', activity='70% degradation at 100 nM')]
        originals = deepcopy(rows)
        result = apply_proposal(rows, self.proposal(rows))
        self.assertEqual(len(result), 1)
        self.assertEqual(result[0]['fields']['Name'], '12a')
        self.assertEqual(result[0]['fields']['SMILES'], 'CCO')
        self.assertEqual(result[0]['fields']['PrimaryTargetDegInfo'], '70% degradation at 100 nM')
        self.assertEqual(result[0]['merged_records'], originals)
        self.assertEqual(rows, originals)

    def test_stereo_conflict_in_candidates_blocks_merge_even_with_blank_final(self):
        rows = [record('12a'), record('CCT373566 (12a)')]
        rows[0]['structure_provenance'] = {'candidates': [{'canonical_smiles': 'C[C@H](O)F'}]}
        rows[1]['structure_provenance'] = {'candidates': [{'canonical_smiles': 'C[C@@H](O)F'}]}
        result = apply_proposal(rows, self.proposal(rows))
        self.assertEqual(len(result), 2)
        self.assertTrue(all('alias_structure_conflict' in r['review_flags'] for r in result))

    def test_different_structures_and_failed_checks_block_merge(self):
        rows = [record('12a', 'CCO'), record('CCT373566 (12a)', 'CCN')]
        self.assertEqual(len(apply_proposal(rows, self.proposal(rows))), 2)
        rows[1]['fields']['SMILES'] = ''
        rows[1]['review_flags'] = ['structure_processing_failed']
        self.assertEqual(len(apply_proposal(rows, self.proposal(rows))), 2)

    def test_cross_paper_and_overlapping_ids_rejected(self):
        rows = [record('12a'), record('CCT373566 (12a)')]
        rows[1]['document_id'] = 'other'
        with self.assertRaises(ValueError):
            apply_proposal(rows, self.proposal(rows))
        proposal = self.proposal(rows)
        proposal['groups'] *= 2
        with self.assertRaises(ValueError):
            validate_proposal(proposal, [r['record_id'] for r in rows])

    def test_multiple_activities_retained_and_flagged(self):
        rows = [record('12a', 'CCO', 'DC50 1 nM'), record('12a CCT373566', 'OCC', 'DC50 2 nM')]
        result = apply_proposal(rows, self.proposal(rows))[0]
        self.assertEqual(result['fields']['PrimaryTargetDegInfo'], 'DC50 1 nM\nDC50 2 nM')
        self.assertIn('alias_multiple_values:PrimaryTargetDegInfo', result['review_flags'])

    def test_single_record_failure_continues_and_exports_candidates(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            main = root / 'main.txt'
            main.write_text('Original Research', encoding='utf-8')
            config = prepare_config({'input_path': str(main), 'resolve_iupac': False}, root / 'run')
            workflow = Workflow(root / 'run', config)
            rows = [record('bad', 'CCO'), record('good', 'CCN')]
            from medchem_scout.molglue.review import calculate
            def fail_one(smi):
                if smi == 'CCO':
                    raise PermissionError(13, 'offline simulated record error')
                return calculate(smi)
            with patch('medchem_scout.molglue.engine.calculate', side_effect=fail_one):
                workflow.resolve(rows, Checkpoints(root / 'cp'), 'paper')
            self.assertIn('structure_processing_failed', rows[0]['review_flags'])
            self.assertEqual(rows[0]['fields']['SMILES'], '')
            self.assertEqual(rows[1]['fields']['SMILES'], 'CCN')
            manifest = export_generation(root / 'export', rows, {})
            candidates = (root / 'export' / manifest['files']['structure_candidates.csv']).read_text(encoding='utf-8-sig')
            self.assertIn('CCO', candidates)
            self.assertIn('CCN', candidates)

    def test_agent_proposal_checkpoint_reused(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            main = root / 'main.txt'
            main.write_text('Original Research', encoding='utf-8')
            config = prepare_config({'input_path': str(main)}, root / 'run')
            rows = [record('12a'), record('CCT373566 (12a)', 'CCO')]
            class Fake:
                calls = 0
                def ask_json(inner, prompt):
                    inner.calls += 1
                    return self.proposal(rows)
            fake = Fake()
            workflow = Workflow(root / 'run', config, llm_factory=lambda: fake)
            cp = Checkpoints(root / 'cp')
            self.assertEqual(len(reconcile(workflow, rows, cp, 'paper')), 1)
            self.assertEqual(len(reconcile(workflow, rows, cp, 'paper')), 1)
            self.assertEqual(fake.calls, 1)

    def test_pause_not_swallowed(self):
        with tempfile.TemporaryDirectory() as tmp:
            main = Path(tmp) / 'main.txt'
            main.write_text('Original Research', encoding='utf-8')
            config = prepare_config({'input_path': str(main)}, Path(tmp) / 'run')
            workflow = Workflow(Path(tmp) / 'run', config)
            rows = [record('12a'), record('other')]
            with patch.object(workflow, 'ask', side_effect=InterruptedError):
                with self.assertRaises(InterruptedError):
                    reconcile(workflow, rows, Checkpoints(Path(tmp) / 'cp'), 'paper')


if __name__ == '__main__':
    unittest.main()
