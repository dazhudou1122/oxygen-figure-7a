"""Run with python -m unittest -v after python reproduce.py."""
from itertools import permutations
from pathlib import Path
import unittest

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, rankdata

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT / "reference"
ORIG = ROOT / "build" / "original"
PAPER = ROOT / "build" / "manuscript"


class FigureTests(unittest.TestCase):
    def test_original_statistics_and_inputs(self):
        for name in ("O2_architecture_statistics.tsv", "O2_architecture_statistics_input.tsv"):
            pd.testing.assert_frame_equal(
                pd.read_table(ORIG / name), pd.read_table(REFERENCE / "original" / name),
                check_exact=False, atol=1e-12, rtol=1e-12)

    def test_original_phylogeny_and_order(self):
        for name in ("final_phylogeny_species_order.txt", "O2_9taxa_309SCO.rooted.nwk"):
            self.assertEqual((ORIG / name).read_text(encoding="utf-8"),
                             (REFERENCE / "original" / name).read_text(encoding="utf-8"))

    def test_only_one_numeric_input_differs(self):
        a, b = [pd.read_table(p / "O2_architecture_statistics_input.tsv",
                              index_col="species") for p in (ORIG, PAPER)]
        cols = ["O2_max_percent", "log10_O2_max_percent"]
        pd.testing.assert_frame_equal(a.drop(columns=cols), b.drop(columns=cols))
        self.assertEqual(a.index[a.O2_max_percent != b.O2_max_percent].tolist(), ["B. fragilis"])
        self.assertAlmostEqual(a.at["B. fragilis", "O2_max_percent"], 0.10)
        self.assertAlmostEqual(b.at["B. fragilis", "O2_max_percent"], 0.14)
        for table in (a, b):
            np.testing.assert_allclose(table.log10_O2_max_percent, np.log10(table.O2_max_percent))

    def test_primary_with_all_labeled_permutations(self):
        # Independent verification using integer midranks, untransformed
        # percentages, and all 7! permutations including tied values.
        for folder, extreme in ((ORIG, 118), (PAPER, 114)):
            inputs = pd.read_table(folder / "O2_architecture_statistics_input.tsv")
            stats = pd.read_table(folder / "O2_architecture_statistics.tsv", index_col="predictor")
            row = stats.loc["O2_sensitive_score"]
            self.assertEqual((len(inputs), row.n_taxa, row.unique_permutations), (7, 7, 2520))
            a, b = [(2 * rankdata(column) - 8).astype(int)
                    for column in (inputs.O2_sensitive_score, inputs.O2_max_percent)]
            obs = a @ b
            null = np.array(list(permutations(b))) @ a
            count = np.sum(np.abs(null) >= abs(obs))
            self.assertEqual((len(null), count), (5040, extreme))
            self.assertAlmostEqual(row.rho, obs / np.sqrt((a @ a) * (b @ b)), places=12)
            self.assertAlmostEqual(row.exact_permutation_P, count / len(null), places=12)

    def test_secondary_results(self):
        for folder in (ORIG, PAPER):
            stats = pd.read_table(folder / "O2_architecture_statistics.tsv")
            tests = stats.loc[stats.test_family == "individual_feature"].dropna(subset=["exact_permutation_P"])
            self.assertEqual(len(tests), 6)
            np.testing.assert_allclose(tests.BH_FDR_q, false_discovery_control(tests.exact_permutation_P))
            self.assertEqual(len(pd.read_table(folder / "leave_one_out.tsv")), 7)

    def test_manuscript_artwork(self):
        self.assertEqual((PAPER / "Fig7A.svg").read_text(encoding="utf-8"),
                         (REFERENCE / "manuscript" / "Fig7A.svg").read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
