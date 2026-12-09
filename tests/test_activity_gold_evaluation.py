"""Boundary tests for the Gold comparison, without extraction/API dependencies."""
import unittest
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auxiliary_scripts.evaluate_activity_gold import alias_map, field_context, values_equal


class EvaluationBoundaries(unittest.TestCase):
    def row(self, value, unit=''):
        return {'metric': 'dc50', 'value': value, 'unit': unit}

    def test_unit_equivalence(self):
        self.assertTrue(values_equal(self.row('0.98 µM'), self.row('980', 'nM'))[0])

    def test_comparator_is_not_discarded(self):
        self.assertFalse(values_equal(self.row('10 µM'), self.row('>10 µM'))[0])
        self.assertFalse(values_equal(self.row('>10 µM'), self.row('≥10 µM'))[0])

    def test_sd_omission_is_directional(self):
        self.assertTrue(values_equal(self.row('15.64 nM'), self.row('15.64 ± 1.8 nM'))[0])
        self.assertFalse(values_equal(self.row('15.64 ± 2.8 nM'), self.row('15.64 ± 1.8 nM'))[0])
        self.assertFalse(values_equal(self.row('15.6 nM'), self.row('15.64 ± 1.8 nM'))[0])

    def test_cell_semicolon_is_not_a_field_separator(self):
        self.assertEqual(field_context({'assay_context': 'cell_type=RS4;11; recruiting_protein=CRBN'}, 'cell_type'), 'rs4;11')

    def test_explicit_alias_not_stereoisomer_merge(self):
        predictions = [{'article_uid':'A', 'row_uid':'A:P:2', 'compound_id':'43', 'compound_name':'ERD-12310'}]
        gold = [{'article_uid':'A', 'row_uid':'A:G:2', 'compound_id':'ERD-12310', 'compound_name':''},
                {'article_uid':'A', 'row_uid':'A:G:3', 'compound_id':'ERD-12310A', 'compound_name':''}]
        alias_map(gold, predictions)
        self.assertEqual(predictions[0]['compound_key'], gold[0]['compound_key'])
        self.assertNotEqual(predictions[0]['compound_key'], gold[1]['compound_key'])

    def test_prediction_alias_chain_cannot_merge_gold_compounds(self):
        predictions = [
            {'article_uid':'A', 'row_uid':'A:P:2', 'compound_id':'1', 'compound_name':'4'},
            {'article_uid':'A', 'row_uid':'A:P:3', 'compound_id':'4', 'compound_name':'4-1rr'},
        ]
        gold = [
            {'article_uid':'A', 'row_uid':'A:G:2', 'compound_id':'4', 'compound_name':''},
            {'article_uid':'A', 'row_uid':'A:G:3', 'compound_id':'4-1rr', 'compound_name':''},
        ]
        alias_map(gold, predictions)
        self.assertNotEqual(gold[0]['compound_key'], gold[1]['compound_key'])
        self.assertEqual(predictions[0]['compound_key'], gold[0]['compound_key'])
        self.assertEqual(predictions[1]['compound_key'], gold[1]['compound_key'])

    def test_unambiguous_prediction_alias_propagates_to_id_only_rows(self):
        predictions = [
            {'article_uid':'A', 'row_uid':'A:P:2', 'compound_id':'43', 'compound_name':'ERD-12310'},
            {'article_uid':'A', 'row_uid':'A:P:3', 'compound_id':'43', 'compound_name':''},
        ]
        gold = [
            {'article_uid':'A', 'row_uid':'A:G:2', 'compound_id':'ERD-12310', 'compound_name':''},
        ]
        alias_map(gold, predictions)
        self.assertEqual(predictions[0]['compound_key'], gold[0]['compound_key'])
        self.assertEqual(predictions[1]['compound_key'], gold[0]['compound_key'])

    def test_partial_pk_cannot_pass_as_equal(self):
        a={'metric':'pk','value':'[Rat, IP] T1/2 = 10.5 h','unit':''}
        b={**a,'value':a['value']+'; [Rat, PO] T1/2 = 0.306 h'}
        self.assertFalse(values_equal(a,b)[0])


if __name__ == '__main__':
    unittest.main()
