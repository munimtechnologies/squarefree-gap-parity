#!/usr/bin/env python3
"""Self-contained verification for the sums-of-two-squares gap digit-sum-parity control.

Standard library only, no network. Re-derives every baked number three ways:

  1. the exact permutation-null closed form, brute-forced over ALL permutations of
     small +-1 multisets (E[S^(1)], E[(S^(1))^2], E[S^(2)]);
  2. the sum-of-two-squares sieve, against direct factorisation for all n <= 20000,
     plus the first 12 terms of OEIS A001481;
  3. the shipped result (data/sumsq_results.json + data/sumsq_gap_parity.csv): for every
     cutoff/base/lag it recomputes E[S], Var and z from the stored (n_eff, s, S) and
     checks they match, checks s is consistent with marginal_frac_odd, checks the two
     files agree, and checks the headline numbers reported in SUMSQ-RESULTS.md
     (max |lag-1 z| over power-of-two bases at 1e8, and base 2 being the quietest).

Work by Munim, Inc., produced with AI (MV2 of Munim, Inc.).
"""
import csv
import json
import math
import os
import unittest
from fractions import Fraction
from itertools import permutations

HERE = os.path.dirname(os.path.abspath(__file__))


# ------------------------------------------------- reference implementations
def digit_sum_parity(n, b):
    s = 0
    while n:
        s += n % b
        n //= b
    return s & 1


def null_moments(n_eff, s, k):
    """Exact E[S^(k)] and Var[S^(k)] under the marginal-preserving permutation null."""
    N_ = n_eff
    M = N_ - k
    n_shared = max(0, N_ - 2 * k)
    n_disjoint = M * (M - 1) // 2 - n_shared
    rho2 = Fraction(s * s - N_, N_ * (N_ - 1))
    rho4 = Fraction(
        s ** 4 - 6 * N_ * s * s + 8 * s * s + 3 * N_ * N_ - 6 * N_,
        N_ * (N_ - 1) * (N_ - 2) * (N_ - 3),
    )
    eS = M * rho2
    eS2 = M + 2 * n_shared * rho2 + 2 * n_disjoint * rho4
    var = eS2 - eS * eS
    return eS, var


def build_bad(limit):
    """bad[n] == 1 iff n is NOT a sum of two squares (same logic as the job sieve)."""
    root = int(limit ** 0.5)
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, root + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    bad = bytearray(limit + 1)
    scratch = bytearray(limit + 1)
    for p in range(3, limit + 1):
        if not sieve[p] or p % 4 != 3:
            continue
        if p > root:
            bad[p::p] = b"\x01" * (limit // p)
        else:
            pk = p
            while pk <= limit:
                for n in range(pk, limit + 1, pk):
                    scratch[n] ^= 1
                pk *= p
            for n in range(p, limit + 1, p):
                if scratch[n]:
                    bad[n] = 1
                    scratch[n] = 0
    return bad


def _sum2sq_brute(n):
    m = n
    d = 2
    while d * d <= m:
        if m % d == 0:
            e = 0
            while m % d == 0:
                m //= d
                e += 1
            if d % 4 == 3 and e % 2 == 1:
                return False
        d += 1
    if m > 1 and m % 4 == 3:
        return False
    return True


# ------------------------------------------------- tests
class TestDigitParity(unittest.TestCase):
    def test_spot(self):
        self.assertEqual(digit_sum_parity(19, 10), 0)
        self.assertEqual(digit_sum_parity(7, 2), 1)
        self.assertEqual(digit_sum_parity(8, 8), 1)
        self.assertEqual(digit_sum_parity(255, 16), 0)
        self.assertEqual(digit_sum_parity(0, 10), 0)


class TestNullFormula(unittest.TestCase):
    def test_brute_vs_closed_form(self):
        for seq in ([1, 1, 1, -1, -1, -1, 1, -1], [1, 1, 1, 1, -1, -1, 1]):
            N_ = len(seq)
            s = sum(seq)
            for k in (1, 2):
                tot = tot2 = cnt = 0
                for perm in permutations(seq):
                    Sk = sum(perm[i] * perm[i + k] for i in range(N_ - k))
                    tot += Sk
                    tot2 += Sk * Sk
                    cnt += 1
                emp_mean = Fraction(tot, cnt)
                emp_m2 = Fraction(tot2, cnt)
                eS, var = null_moments(N_, s, k)
                self.assertEqual(emp_mean, eS)
                self.assertEqual(emp_m2, var + eS * eS)


class TestSieve(unittest.TestCase):
    def test_vs_brute_factorisation(self):
        limit = 20000
        bad = build_bad(limit)
        for n in range(1, limit + 1):
            self.assertEqual(bad[n] == 0, _sum2sq_brute(n), f"n={n}")

    def test_first_terms_A001481(self):
        bad = build_bad(60)
        first = [n for n in range(1, 30) if bad[n] == 0]
        self.assertEqual(first[:12], [1, 2, 4, 5, 8, 9, 10, 13, 16, 17, 18, 20])


class TestShippedResults(unittest.TestCase):
    def setUp(self):
        with open(os.path.join(HERE, "data", "sumsq_results.json")) as f:
            self.res = json.load(f)

    def test_null_recomputed_from_stored_S(self):
        """For every cell, recompute E, Var, z from (n_eff, s, S) and match the file."""
        checked = 0
        for cut, per_base in self.res["cutoffs"].items():
            for b, rec in per_base.items():
                n_eff, s = rec["n_eff"], rec["s"]
                # marginal: frac_odd = (n_eff - s) / (2 n_eff)
                self.assertAlmostEqual(
                    rec["marginal_frac_odd"], (n_eff - s) / (2 * n_eff), places=9)
                for k_str, lr in rec["lags"].items():
                    k = int(k_str)
                    eS, var = null_moments(n_eff, s, k)
                    self.assertAlmostEqual(float(eS), lr["E"], delta=1e-3)
                    self.assertAlmostEqual(
                        float(var), lr["var"], delta=abs(lr["var"]) * 1e-9 + 1e-3)
                    z = (lr["S"] - float(eS)) / math.sqrt(float(var))
                    self.assertAlmostEqual(z, lr["z"], places=4)
                    checked += 1
        self.assertEqual(checked, 3 * 6 * 5)  # 3 cutoffs x 6 bases x 5 lags

    def test_csv_matches_json(self):
        with open(os.path.join(HERE, "data", "sumsq_gap_parity.csv")) as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 3 * 6 * 5)
        for r in rows:
            cell = self.res["cutoffs"][r["cutoff"]][r["base"]]["lags"][r["lag"]]
            self.assertEqual(int(r["S"]), cell["S"])
            self.assertAlmostEqual(float(r["z"]), cell["z"], places=3)

    def test_headline_claims(self):
        """The specific numbers stated in SUMSQ-RESULTS.md."""
        final = self.res["cutoffs"]["100000000"]
        pow2 = {b: abs(final[b]["lags"]["1"]["z"]) for b in ("2", "4", "8", "16")}
        # headline: max |lag-1 z| over power-of-two bases = 278.6 (base 4)
        self.assertAlmostEqual(max(pow2.values()), 278.61, places=1)
        self.assertEqual(max(pow2, key=pow2.get), "4")
        # P2 FALSIFIED: this far exceeds the predicted <~8, and the prime base-2 |z|=120.6
        self.assertGreater(max(pow2.values()), 100.0)
        # new observation: base 2 is the QUIETEST power-of-two base here (opposite to
        # primes and squarefree, where base 2 dominates)
        self.assertEqual(min(pow2, key=pow2.get), "2")
        self.assertLess(pow2["2"], 30.0)
        # P4 (addendum) CONFIRMED: max over power-of-two bases < squarefree's 502.4
        self.assertLess(max(pow2.values()), 502.4)
        # P1: every base's |s|/n_eff is nonzero, order-1, and below the squarefree value
        sf = {"2": 0.76, "4": 0.348, "8": 0.30, "16": 0.30}
        for b in ("2", "4", "8", "16"):
            marg = abs(final[b]["s"]) / final[b]["n_eff"]
            self.assertGreater(marg, 0.0)
            self.assertLess(marg, 1.0)
            self.assertLess(marg, sf[b] + 1e-9)

    def test_count_and_gaps(self):
        self.assertEqual(self.res["sum_of_two_squares_count"], 18457847)
        self.assertEqual(self.res["n_gaps"], 18457846)
        self.assertEqual(self.res["max_gap"], 60)
        self.assertEqual(sum(self.res["gap_histogram"].values()), self.res["n_gaps"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
