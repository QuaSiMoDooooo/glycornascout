#!/usr/bin/env python3
# Purpose: Check type-specific recovery with missing, additional, reclassified and duplicate RNA sequences
# Created: 2026-11-06
# Creator: Quasimodo
# Last modified: 2026-11-06
import importlib.util
from pathlib import Path
import unittest

import pandas as pd

SPEC = importlib.util.spec_from_file_location('pmn_reanalysis', Path(__file__).with_name('reanalyze-pmn-glycorna.py'))
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class TypeComparisonTests(unittest.TestCase):
    def test_reclassification_is_recovery_not_loss(self):
        reference = pd.DataFrame({'RNAtype': ['rRNA', 'miRNA']}, index=['AAAA', 'CCCC'])
        query = pd.DataFrame({'RNAtype': ['miRNA', 'sRNA']}, index=['AAAA', 'GGGG'])
        result = MODULE.compare_types(reference, query).set_index('RNAtype')
        self.assertEqual(result.at['rRNA', 'recovered_sequences'], 1)
        self.assertEqual(result.at['rRNA', 'same_type_recovered'], 0)
        self.assertEqual(result.at['rRNA', 'reclassified_recovered'], 1)
        self.assertEqual(result.at['rRNA', 'missed_reference'], 0)
        self.assertEqual(result.at['miRNA', 'missed_reference'], 1)
        self.assertEqual(result.at['sRNA', 'current_only_native_type'], 1)
        self.assertTrue(pd.isna(result.at['sRNA', 'sequence_recall_pct']))
        self.assertEqual(result.recovered_sequences.sum(), 1)

    def test_duplicate_sequences_rejected(self):
        repeated = pd.DataFrame({'RNAtype': ['rRNA', 'miRNA']}, index=['AAAA', 'AAAA'])
        with self.assertRaisesRegex(ValueError, 'unique'):
            MODULE.compare_types(repeated, repeated)


if __name__ == '__main__':
    unittest.main()
