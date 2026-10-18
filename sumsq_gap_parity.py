#!/usr/bin/env python3
"""Serial memory in the digit-sum parity of sums-of-two-squares gaps.

Second control for the digit-sum-parity serial-memory observable first measured on PRIME
gaps (munimtechnologies/prime-digit-parity). The first control, squarefree gaps
(this repo's squarefree_gap_parity.py), came back LOUD (base-2 lag-1 z = -502 at 1e8),
falsifying its "quiet control" prediction. This control uses a DENSITY-ZERO, GROWING-GAP
sieve (sums of two squares), the opposite structural regime from squarefree gaps.

n is a sum of two squares iff every prime p = 3 (mod 4) divides n to an EVEN power
(classical; OEIS A001481). Pure stdlib. Writes /out/results.json and
/out/sumsq_gap_parity.csv. See PREREG-sumsq-control.md and PREREG-sumsq-ADDENDUM.md,
and SUMSQ-RESULTS.md for the graded result.

Work by Munim, Inc., produced with AI (MV2 of Munim, Inc.).

The null + observable (digit_sum_parity, parity/lag XOR-popcount, null_z, and the two
self-tests) are byte-for-byte the code validated in prime-digit-parity and run in
squarefree_gap_parity.py. The ONLY new, bug-prone part is build_bad(): the
sum-of-two-squares sieve. It is hard-gated against a brute-force factorisation at 1e5
before the big run (self-contained -- no external count landmark is trusted).
"""
import json
import math
import os
from array import array
from fractions import Fraction
from itertools import permutations

N = 10 ** 8                      # upper limit (value); direct compare to prime anchors
CUTOFFS = [10 ** 6, 10 ** 7, 10 ** 8]
BASES = [2, 4, 8, 10, 12, 16]
LAGS = [1, 2, 3, 4, 5]
OUT = os.environ.get("OUT_DIR", "/out")
K_LR = 0.76422365358922066299  # Landau-Ramanujan constant (soft estimate only)


# ------------------------------------------------- observable + null (verbatim)
def digit_sum_parity(n, b):
    s = 0
    while n:
        s += n % b
        n //= b
    return s & 1


def parity_bits(gaps_arr, b, max_gap):
    """0/1 byte per gap: 1 iff base-b digit sum of that gap value is odd.
    gaps_arr is an array('H'); table covers 0..max_gap so no 255 cap is needed."""
    tbl = bytes(digit_sum_parity(v, b) for v in range(max_gap + 1))
    return bytes(tbl[g] for g in gaps_arr)


def lag_stats(pb):
    """From a 0/1 byte string pb (one byte per term), compute N_eff, s, and
    S^(k)=M-2*D_k for k in LAGS using XOR-popcount."""
    n_eff = len(pb)
    ones = pb.count(1)
    s = n_eff - 2 * ones                       # sum of chi = (#0) - (#1)
    out = {}
    for k in LAGS:
        if k >= n_eff:
            out[k] = None
            continue
        a = int.from_bytes(pb[: n_eff - k], "big")
        c = int.from_bytes(pb[k:], "big")
        d_k = (a ^ c).bit_count()              # 0/1 bytes -> popcount == disagreements
        m = n_eff - k
        out[k] = m - 2 * d_k
    return n_eff, s, out


def null_z(n_eff, s, S, k):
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
    varf = float(var)
    z = (S - float(eS)) / math.sqrt(varf) if varf > 0 else 0.0
    return float(eS), varf, z


# ------------------------------------------------- the new, bug-prone sieve
def build_bad(limit):
    """bad[n] == 1 iff n is NOT a sum of two squares, for n in 0..limit.
    n not in S iff some prime p = 3 (mod 4) divides n to an odd power.

    Large primes p > sqrt(limit): p^2 > limit so v_p(n) in {0,1}; a multiple of p
    always has v_p odd -> bad. Marked at C speed via slice assignment.
    Small primes p <= sqrt(limit): v_p can exceed 1, so the exact exponent PARITY is
    computed by XOR-toggling multiples of p, p^2, p^3, ... into a reused scratch
    (each n is toggled v_p(n) times), then OR-ed into bad over the multiples of p.
    NEVER a single XOR across all primes (that gives parity of the total count, not OR).
    """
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
            cnt = limit // p                   # count of multiples p,2p,...,<=limit
            bad[p::p] = b"\x01" * cnt
        else:
            pk = p
            while pk <= limit:
                for n in range(pk, limit + 1, pk):
                    scratch[n] ^= 1
                pk *= p
            for n in range(p, limit + 1, p):   # nonzero scratch lives only on these
                if scratch[n]:
                    bad[n] = 1
                    scratch[n] = 0
    del sieve, scratch
    return bad


# ------------------------------------------------- self tests
def test_digit_parity():
    assert digit_sum_parity(19, 10) == 0      # 1+9=10 -> even
    assert digit_sum_parity(7, 2) == 1        # 111 -> 3 -> odd
    assert digit_sum_parity(8, 8) == 1        # "10" -> 1 -> odd
    assert digit_sum_parity(255, 16) == 0     # ff -> 30 -> even
    assert digit_sum_parity(0, 10) == 0


def _sum2sq_brute(n):
    """True iff n is a sum of two squares, by direct factorisation."""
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
    if m > 1 and m % 4 == 3:                   # leftover prime factor, exponent 1
        return False
    return True


def test_sieve_small():
    """Hard gate: the segmented sieve must agree with brute factorisation up to 1e5."""
    limit = 10 ** 5
    bad = build_bad(limit)
    mism = 0
    for n in range(1, limit + 1):
        if (bad[n] == 0) != _sum2sq_brute(n):
            mism += 1
            if mism <= 5:
                print(f"  [sieve mismatch] n={n} sieve={'S' if bad[n]==0 else '-'} "
                      f"brute={_sum2sq_brute(n)}", flush=True)
    assert mism == 0, f"sieve disagreed with brute factorisation at {mism} values <=1e5"
    cnt = sum(1 for n in range(1, limit + 1) if bad[n] == 0)
    # first sums of two squares (A001481, from 1): 1,2,4,5,8,9,10,13,16,17,18,20,25,...
    first = [n for n in range(1, 30) if bad[n] == 0]
    assert first[:12] == [1, 2, 4, 5, 8, 9, 10, 13, 16, 17, 18, 20], first[:12]
    return cnt


def test_null_formula():
    """Brute-force average over all permutations of a fixed +-1 multiset vs formula."""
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
            M = N_ - k
            n_shared = max(0, N_ - 2 * k)
            n_disjoint = M * (M - 1) // 2 - n_shared
            rho2 = Fraction(s * s - N_, N_ * (N_ - 1))
            rho4 = Fraction(
                s ** 4 - 6 * N_ * s * s + 8 * s * s + 3 * N_ * N_ - 6 * N_,
                N_ * (N_ - 1) * (N_ - 2) * (N_ - 3),
            )
            assert emp_mean == M * rho2, (k, emp_mean, M * rho2)
            assert emp_m2 == M + 2 * n_shared * rho2 + 2 * n_disjoint * rho4


# ------------------------------------------------- main
def main():
    os.makedirs(OUT, exist_ok=True)
    print("[self-test] digit parity + null formula + sieve vs brute @1e5 ...", flush=True)
    test_digit_parity()
    test_null_formula()
    small_count = test_sieve_small()
    print(f"[self-test] passed; sums of two squares <= 1e5: {small_count}", flush=True)

    print(f"[sieve] building sum-of-two-squares indicator up to {N} ...", flush=True)
    bad = build_bad(N)

    gaps = array("H")
    cutoff_idx = {c: None for c in CUTOFFS}
    s2_count = 0
    prev = None
    max_gap = 0
    for n in range(1, N + 1):
        if bad[n] == 0:
            s2_count += 1
            if prev is not None:
                g = n - prev
                if g > max_gap:
                    max_gap = g
                gaps.append(g)
                gi = len(gaps)
                for c in CUTOFFS:
                    if cutoff_idx[c] is None and n > c:
                        cutoff_idx[c] = gi - 1
            prev = n
    for c in CUTOFFS:
        if cutoff_idx[c] is None:
            cutoff_idx[c] = len(gaps)
    del bad
    print(f"[sieve] sums of two squares <= {N}: {s2_count}; gaps: {len(gaps)}; "
          f"max_gap: {max_gap}", flush=True)

    # soft Landau-Ramanujan sanity (NOT a gate: the L-R asymptotic converges slowly)
    lr_est = K_LR * N / math.sqrt(math.log(N))
    print(f"[info] Landau-Ramanujan estimate K*N/sqrt(ln N) = {lr_est:.0f} "
          f"(ratio count/est = {s2_count / lr_est:.4f}; slow convergence expected)",
          flush=True)

    hist = {}
    for g in gaps:
        hist[g] = hist.get(g, 0) + 1

    results = {
        "sequence": "sums of two squares (OEIS A001481), gaps A256435",
        "membership_rule": "every prime p=3 mod 4 divides n to an even power",
        "N": N,
        "sum_of_two_squares_count": s2_count,
        "landau_ramanujan_estimate": lr_est,
        "count_over_lr_estimate": s2_count / lr_est,
        "n_gaps": len(gaps),
        "max_gap": max_gap,
        "gap_histogram": {str(k): v for k, v in sorted(hist.items())},
        "bases": BASES,
        "lags": LAGS,
        "cutoffs": {},
        "prime_anchor_z_lag1_at_1e8": {"2": -120.6, "4": 18.1, "8": -33.3, "16": -58.1},
        "squarefree_anchor_z_lag1_at_1e8": {"2": -502.4, "4": -118.6, "8": -144.2,
                                            "16": -144.2},
    }

    full_pb = {b: parity_bits(gaps, b, max_gap) for b in BASES}

    csv_rows = ["cutoff,base,n_eff,s,marginal_frac_odd,lag,S,E_null,var_null,z"]
    for c in CUTOFFS:
        idx = cutoff_idx[c]
        per_base = {}
        for b in BASES:
            pb = full_pb[b][:idx]
            n_eff, s, S = lag_stats(pb)
            frac_odd = (n_eff - s) / 2 / n_eff if n_eff else 0.0
            zrec = {}
            for k in LAGS:
                if S[k] is None:
                    continue
                eS, var, z = null_z(n_eff, s, S[k], k)
                zrec[k] = {"S": S[k], "E": eS, "var": var, "z": z}
                csv_rows.append(
                    f"{c},{b},{n_eff},{s},{frac_odd:.6f},{k},{S[k]},"
                    f"{eS:.3f},{var:.3f},{z:.4f}"
                )
            per_base[b] = {"n_eff": n_eff, "s": s,
                           "marginal_frac_odd": frac_odd, "lags": zrec}
        results["cutoffs"][str(c)] = per_base
        z1 = {b: per_base[b]["lags"].get(1, {}).get("z") for b in BASES}
        print(f"[cutoff {c}] lag-1 z by base: "
              + ", ".join(f"{b}:{z1[b]:+.1f}" for b in BASES if z1[b] is not None),
              flush=True)

    with open(os.path.join(OUT, "results.json"), "w") as f:
        json.dump(results, f, indent=1)
    with open(os.path.join(OUT, "sumsq_gap_parity.csv"), "w") as f:
        f.write("\n".join(csv_rows) + "\n")

    final = results["cutoffs"][str(10 ** 8)]
    pow2_z1 = [abs(final[b]["lags"][1]["z"]) for b in (2, 4, 8, 16)
               if 1 in final[b]["lags"]]
    max_pow2_z1 = max(pow2_z1) if pow2_z1 else None
    print(f"[verdict] max |lag-1 z| over power-of-two bases at 1e8: {max_pow2_z1:.2f}",
          flush=True)
    print("[verdict] prime base-2 lag-1 z at 1e8 was -120.6; squarefree max was 502.4; "
          "registered P2 predicted max_b|z| <~ 8.", flush=True)
    print("[done] wrote results.json and sumsq_gap_parity.csv", flush=True)


if __name__ == "__main__":
    main()
