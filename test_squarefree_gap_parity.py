"""Tests for squarefree_gap_parity. Stdlib only; no file or network access.

Two kinds of check:

1.  The *method* is validated from scratch: the exact permutation-null mean and
    variance are re-derived by brute-force enumeration over all permutations of small
    fixed +-1 multisets and compared to the closed form actually used, and the
    base-b digit-sum-parity map is spot-checked. (These reuse the module's own
    self-tests, which run in the sandbox before the heavy computation.)

2.  The *published numbers* are checked for internal consistency and then used to
    reproduce the headline result end-to-end: the observed gap histogram must sum to
    the reported gap count; the base-2 odd-digit-sum gap values must partition that
    count to give exactly the reported marginal sum s; and feeding the reported
    (n_eff, s, S) for base 2, lag 1 at 10^8 through the module's null formula must
    reproduce the reported z = -502.36. Every constant below is copied from
    data/results.json (the sealed-sandbox output of 2026-10-17) and is also present
    in data/squarefree_gap_parity.csv.
"""

import math
import unittest
from fractions import Fraction

import squarefree_gap_parity as m


# ---- observed constants from data/results.json (sealed sandbox, 2026-10-17) --------
N = 10 ** 8
SQUAREFREE_COUNT = 60792694
N_GAPS = 60792693           # = SQUAREFREE_COUNT - 1
GAP_HISTOGRAM = {
    1: 32263377, 2: 19714718, 3: 7166120, 4: 1497706, 5: 93929,
    6: 50034, 7: 6347, 8: 441, 9: 16, 10: 5,
}
# base-2: full-N marginal and the base-2 / base-4 lag-1 records at the 1e8 cutoff
S_BASE2_1E8 = -46172485
S_BASE4_1E8 = -21161813
HEADLINE = {  # (base, n_eff, s, lag, S_observed, z_reported)
    (2, N_GAPS, S_BASE2_1E8, 1, 33410900, -502.3619),
    (2, N_GAPS, S_BASE2_1E8, 2, 35044851, -7.1167),
    (2, N_GAPS, S_BASE2_1E8, 3, 33432650, -495.7692),
    (4, N_GAPS, S_BASE4_1E8, 1, 6553620, -118.6136),
    (4, N_GAPS, S_BASE4_1E8, 2, -5593751, -1891.3853),
}
PRIME_BASE2_LAG1_Z_1E8 = -120.6   # anchor from prime-digit-parity


class TestMethodFromScratch(unittest.TestCase):
    def test_digit_sum_parity_map(self):
        m.test_digit_parity()  # raises on failure

    def test_null_formula_vs_brute_force(self):
        m.test_null_formula()  # brute-force enumeration vs closed form

    def test_digit_parity_known_values(self):
        # base-2 digit sum = popcount; parity of 1..10
        popcount_parity = {v: bin(v).count("1") & 1 for v in range(1, 11)}
        for v, p in popcount_parity.items():
            self.assertEqual(m.digit_sum_parity(v, 2), p, msg=f"gap {v} base 2")


class TestObservedConsistency(unittest.TestCase):
    def test_histogram_sums_to_gap_count(self):
        self.assertEqual(sum(GAP_HISTOGRAM.values()), N_GAPS)
        self.assertEqual(SQUAREFREE_COUNT - 1, N_GAPS)

    def test_squarefree_density_gate(self):
        expected = N * 6.0 / (math.pi ** 2)
        rel = abs(SQUAREFREE_COUNT - expected) / expected
        self.assertLess(rel, 1e-3)              # same gate the sandbox used

    def test_base2_marginal_sum_from_histogram(self):
        # base-2 digit sum is popcount; odd-popcount gap values among 1..10 are
        # {1, 2, 4, 7, 8}. s = (#even-parity) - (#odd-parity).
        odd_vals = {v for v in GAP_HISTOGRAM if bin(v).count("1") & 1}
        self.assertEqual(odd_vals, {1, 2, 4, 7, 8})
        n_odd = sum(c for v, c in GAP_HISTOGRAM.items() if v in odd_vals)
        n_even = N_GAPS - n_odd
        self.assertEqual(n_odd, 53482589)
        self.assertEqual(n_even, 7310104)
        self.assertEqual(n_even - n_odd, S_BASE2_1E8)

    def test_marginal_frac_odd_matches(self):
        frac_odd = (N_GAPS - S_BASE2_1E8) / (2 * N_GAPS)
        self.assertAlmostEqual(frac_odd, 0.8797535749896784, places=12)


class TestHeadlineReproduced(unittest.TestCase):
    def test_null_z_reproduces_reported(self):
        for base, n_eff, s, lag, S_obs, z_rep in HEADLINE:
            eS, var, z = m.null_z(n_eff, s, S_obs, lag)
            self.assertGreater(var, 0.0)
            self.assertAlmostEqual(
                z, z_rep, places=3,
                msg=f"base {base} lag {lag}: got z={z}, reported {z_rep}",
            )
            # S must lie in [-(n_eff-lag), (n_eff-lag)] and give integer disagreements
            M = n_eff - lag
            self.assertLessEqual(abs(S_obs), M)
            self.assertEqual((M - S_obs) % 2, 0)

    def test_pvalue_is_astronomically_small(self):
        # base-2 lag-1 at 1e8: z = -502 => a two-sided p-value far below any threshold.
        # Just assert |z| is enormous (the finding), and much larger than the prime
        # anchor -- i.e. NOT prime-specific.
        _, _, z = m.null_z(N_GAPS, S_BASE2_1E8, 33410900, 1)
        self.assertLess(z, -400.0)
        self.assertGreater(abs(z), 3.0 * abs(PRIME_BASE2_LAG1_Z_1E8))

    def test_exact_mean_is_rational_and_small_relative_to_fluctuation(self):
        # The null mean E[S] is a clean rational; sanity-check it is positive and
        # of the expected magnitude M * rho2 for the base-2 1e8 record.
        n_eff, s, lag = N_GAPS, S_BASE2_1E8, 1
        M = n_eff - lag
        rho2 = Fraction(s * s - n_eff, n_eff * (n_eff - 1))
        eS_exact = M * rho2
        eS_float, _, _ = m.null_z(n_eff, s, 0, lag)
        self.assertAlmostEqual(float(eS_exact), eS_float, places=3)
        self.assertGreater(float(eS_exact), 0.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
