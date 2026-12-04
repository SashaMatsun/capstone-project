import sys
import unittest
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare_paired_expression import compare


class PairedTests(unittest.TestCase):
    def setUp(self):
        self.config = dict(control_condition="ctrl", stimulated_condition="stim",
                           gene="G", cell_types=["Mono"])
        self.donors = pd.DataFrame({
            "cell_type": "Mono", "gene": "G", "patient": ["b", "a", "a", "b"],
            "condition": ["ctrl", "stim", "ctrl", "stim"], "cpm": [3, 8, 2, 3],
            "n_cells": [12, 13, 11, 14],
        })
        self.qc = pd.DataFrame({
            "patient": ["a", "b"], "cell_type": "Mono", "complete_pair": True,
            "n_cells_control": [11, 12], "n_cells_stimulated": [13, 14],
        })

    def test_pairs_by_id_and_excludes_ties_from_test(self):
        pairs, summary = compare(self.donors, self.qc, self.config)
        self.assertEqual(dict(zip(pairs.patient, pairs.log2_fold_change)), {"a": 2, "b": 0})
        self.assertEqual(summary.iloc[0].n_tied, 1)
        self.assertEqual(summary.iloc[0].p_value, 1)

    def test_missing_or_duplicate_condition(self):
        for donors in [self.donors.iloc[1:], pd.concat([self.donors, self.donors.iloc[:1]])]:
            with self.assertRaises(ValueError):
                compare(donors, self.qc, self.config)
