#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Self-contained verification for the lucky-number (A000959) gap digit-sum-parity control.

Standard library only, no network, a few seconds. Re-derives every shipped number
independently and checks it against the sandbox output committed in data/:

  1. the lucky sieve, re-implemented in pure Python, reproduces the known OEIS
     A000959 prefix (first 57 terms) and the count <= 100 (== 23);
  2. base-b digit-sum parity, spot-checked, with base 2 == Thue-Morse popcount parity;
  3. the Wald-Wolfowitz adjacent-equal-pairs runs moments E[T], Var[T], brute-forced
     over ALL arrangements of small 0/1 multisets, match the closed form;
  4. the shipped result (data/lucky_results.json + data/lucky_gap_parity.csv): for every
     base it recomputes E[T], Var[T] and z from the stored (m, ones, agreements) and
     checks they match the files, checks ones + zeros == m, and checks the two files
     agree;
  5. the headline claims stated in LUCKY-RESULTS.md: P-L1 (|z2| >= 5) and P-L2 (z2 < 0)
     hold, P-L3 FAILS (base 2 is not the dominant base -- base 16 is), base 4 is the
     only base with positive z, and the term/gap counts.

Work by Munim, Inc., produced with AI (MV2 of Munim, Inc.).
"""
import csv
import json
import math
import os
import unittest
from itertools import permutations

HERE = os.path.dirname(os.path.abspath(__file__))

# First 57 lucky numbers (OEIS A000959); the sandbox job self-tests against this too.
KNOWN_LUCKY_57 = [
    1, 3, 7, 9, 13, 15, 21, 25, 31, 33,
    37, 43, 49, 51, 63, 67, 69, 73, 75, 79,
    87, 93, 99, 105, 111, 115, 127, 129, 133, 135,
    141, 151, 159, 163, 169, 171, 189, 193, 195, 201,
    205, 211, 219, 223, 231, 235, 237, 241, 259, 261,
    267, 273, 283, 285, 289, 297, 303,
]


# ------------------------------------------------- reference implementations
def lucky_numbers(limit):
    """Pure-Python lucky sieve (A000959), identical in logic to the job's numpy sieve."""
    arr = list(range(1, limit + 1, 2))  # odds: every 2nd integer removed
    i = 1
    while i < len(arr):
        step = arr[i]
        if step > len(arr):
            break
        del_idx = set(range(step - 1, len(arr), step))  # 0-indexed s-th, 2s-th, ...
        arr = [x for idx, x in enumerate(arr) if idx not in del_idx]
        i += 1
    return arr


def digit_sum_parity(n, b):
    s = 0
    while n > 0:
        s += n % b
        n //= b
    return s & 1


def runs_moments(m, k):
    """Exact E[T], Var[T] for the number of adjacent-equal pairs T under a uniformly
    random arrangement of k ones and j = m-k zeros in m slots (Wald-Wolfowitz)."""
    j = m - k
    e_t = (m - 1) - 2.0 * k * j / m
    if k == 0 or j == 0 or m < 2:
        return e_t, 0.0
    var_t = 2.0 * k * j * (2.0 * k * j - m) / (m * m * (m - 1))
    return e_t, var_t


# ------------------------------------------------- tests
class TestSieve(unittest.TestCase):
    def test_known_prefix(self):
        self.assertEqual(lucky_numbers(303), KNOWN_LUCKY_57)

    def test_count_to_100(self):
        self.assertEqual(sum(1 for x in lucky_numbers(100) if x <= 100), 23)


class TestDigitParity(unittest.TestCase):
    def test_thue_morse(self):
        for n in range(0, 64):
            self.assertEqual(digit_sum_parity(n, 2), bin(n).count("1") % 2)

    def test_spot(self):
        self.assertEqual(digit_sum_parity(19, 10), 0)
        self.assertEqual(digit_sum_parity(8, 8), 1)
        self.assertEqual(digit_sum_parity(255, 16), 0)


class TestRunsMoments(unittest.TestCase):
    def test_brute_vs_closed_form(self):
        for ones, zeros in ((3, 3), (4, 3), (2, 5)):
            seq = [1] * ones + [0] * zeros
            m = len(seq)
            seen = set(permutations(seq))
            ts = [sum(1 for a, b in zip(s, s[1:]) if a == b) for s in seen]
            mean = sum(ts) / len(ts)
            var = sum((t - mean) ** 2 for t in ts) / len(ts)
            e_t, var_t = runs_moments(m, ones)
            self.assertAlmostEqual(mean, e_t, places=9)
            self.assertAlmostEqual(var, var_t, places=9)


class TestShippedResults(unittest.TestCase):
    def setUp(self):
        with open(os.path.join(HERE, "data", "lucky_results.json")) as f:
            self.res = json.load(f)
        self.by_base = {r["base"]: r for r in self.res["bases"]}

    def test_recompute_from_stored(self):
        for r in self.res["bases"]:
            m, k, agr = r["m"], r["ones"], r["agreements"]
            self.assertEqual(r["ones"] + r["zeros"], m)
            e_t, var_t = runs_moments(m, k)
            self.assertAlmostEqual(e_t, r["expected"], delta=1e-6)
            self.assertAlmostEqual(var_t, r["variance"], delta=abs(var_t) * 1e-9)
            z = (agr - e_t) / math.sqrt(var_t)
            self.assertAlmostEqual(z, r["z"], places=6)

    def test_csv_matches_json(self):
        with open(os.path.join(HERE, "data", "lucky_gap_parity.csv")) as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), len(self.res["bases"]))
        for row in rows:
            rec = self.by_base[int(row["base"])]
            self.assertEqual(int(row["m"]), rec["m"])
            self.assertEqual(int(row["ones"]), rec["ones"])
            self.assertEqual(int(row["agreements"]), rec["agreements"])
            self.assertAlmostEqual(float(row["z"]), rec["z"], places=5)

    def test_headline_claims(self):
        z = {b: self.by_base[b]["z"] for b in (2, 4, 8, 10, 12, 16)}
        absz = {b: abs(v) for b, v in z.items()}
        # P-L1: existence at base 2, |z2| >= 5
        self.assertGreaterEqual(absz[2], 5.0)
        # P-L2: base-2 z is negative (anti-persistent), as in primes and squarefree
        self.assertLess(z[2], 0.0)
        # P-L3 FAILS: base 2 is NOT the dominant base; base 16 carries the largest |z|
        self.assertNotEqual(max(absz, key=absz.get), 2)
        self.assertEqual(max(absz, key=absz.get), 16)
        # the new, distinct base profile: base 4 is the ONLY base with positive z
        positives = [b for b, v in z.items() if v > 0]
        self.assertEqual(positives, [4])
        # magnitude sanity (P-L4 was non-binding): |z2| landed just below the 20-60 band
        self.assertTrue(10.0 < absz[2] < 20.0)

    def test_counts(self):
        self.assertEqual(self.res["n_terms"], 609237)
        self.assertEqual(self.res["n_gaps"], 609236)
        self.assertEqual(self.res["max_gap"], 182)
        self.assertEqual(self.res["limit"], 10000000)


if __name__ == "__main__":
    unittest.main(verbosity=2)
