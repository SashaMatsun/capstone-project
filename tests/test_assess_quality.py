import sys
import unittest
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from assess_quality import assess_quality


class QualityTests(unittest.TestCase):
    def setUp(self):
        self.config = {
            "donor_column": "patient", "condition_column": "condition",
            "cell_type_column": "cell_type", "cell_types": ["Mono"],
            "control_condition": "ctrl", "stimulated_condition": "stim",
            "qc": {"mitochondrial_prefix": "MT-"},
        }
        self.data = ad.AnnData(
            obs=pd.DataFrame({
                "patient": ["p1", "p1", "p2"],
                "condition": ["ctrl", "stim", "ctrl"],
                "cell_type": ["Mono"] * 3,
                "nCount_RNA": [10, 0, 20], "nFeature_RNA": [2, 0, 2],
            }, index=["a", "b", "c"]),
            var=pd.DataFrame(index=["GENE", "MT-X"]),
        )
        self.data.layers["counts"] = sparse.csr_matrix([[8, 2], [0, 0], [10, 10]])

    def test_metrics_missing_sample_and_zero_library(self):
        cells, summary, pairs, consistency, report = assess_quality(self.data, self.config)
        np.testing.assert_array_equal(cells.total_counts, [10, 0, 20])
        np.testing.assert_array_equal(cells.n_genes_detected, [2, 0, 2])
        np.testing.assert_allclose(cells.pct_counts_mt, [20, np.nan, 50], equal_nan=True)
        self.assertEqual(report["n_zero_total_count_cells"], 1)
        self.assertTrue((consistency.status == "match").all())
        missing = summary[(summary.patient == "p2") & (summary.condition == "stim")]
        self.assertEqual(missing.n_cells.item(), 0)
        self.assertTrue(np.isnan(missing.median_total_counts.item()))
        self.assertFalse(pairs.loc[pairs.patient == "p2", "complete_pair"].item())

    def test_missing_mito_and_metadata_disagreement(self):
        self.data.var_names = ["GENE1", "GENE2"]
        self.data.layers["counts"] = self.data.layers["counts"].toarray()
        self.data.obs.loc["a", "nCount_RNA"] = 12
        cells, _, _, consistency, report = assess_quality(self.data, self.config)
        self.assertTrue(cells.pct_counts_mt.isna().all())
        self.assertEqual(report["mitochondrial_fraction_status"], "unavailable_no_matching_genes")
        match = consistency[consistency.stored_column == "nCount_RNA"].iloc[0]
        self.assertEqual(match.n_mismatched, 1)
        self.assertEqual(match.max_abs_difference, 2)
        self.assertEqual(match.status, "review")

    def test_explicit_sparse_zeros_and_invalid_counts(self):
        self.data.layers["counts"] = sparse.csr_matrix(
            (np.array([8., 2., 0., 10., 10.]),
             np.array([0, 1, 0, 0, 1]), np.array([0, 2, 3, 5])), shape=(3, 2))
        cells, *_ = assess_quality(self.data, self.config)
        self.assertEqual(cells.n_genes_detected.iloc[1], 0)
        self.data.layers["counts"].data[0] = -1
        with self.assertRaises(ValueError):
            assess_quality(self.data, self.config)


if __name__ == "__main__":
    unittest.main()
