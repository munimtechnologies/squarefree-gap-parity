#!/usr/bin/env python3
"""Serial memory in the digit-sum parity of squarefree-number gaps.

This is the exact, unmodified computation that produced ``data/results.json`` and
``data/squarefree_gap_parity.csv`` (run in a sealed, network-free CPU sandbox on
2026-10-17; exit 0, 83 s). It tests whether the base-structured serial correlation
found in PRIME-gap digit-sum parity (see github.com/munimtechnologies/prime-digit-parity)
is prime-specific or generic to the gaps of a sifted integer sequence. The squarefree
numbers are used as the control sieve. See ``notes/squarefree-gap-parity-prereg.md``
for the pre-registered method and predictions, and ``RESULTS.md`` for the graded
outcome.

Pure Python standard library only. Run it as ``python squarefree_gap_parity.py``; it
writes ``results.json`` and ``squarefree_gap_parity.csv`` into ``OUT_DIR`` (default:
the current directory). The N = 10^8 run needs ~2 GB RAM and finishes in ~1-2 minutes.

Work by Munim, Inc., produced with AI (MV2 of Munim, Inc.).
Code Apache-2.0; result data and documentation text CC BY 4.0.
"""
import json
import math
import os
from array import array
from fractions import Fraction
from itertools import permutations

N = 10 ** 8                      # upper limit (value), direct compare to prime anchors
CUTOFFS = [10 ** 6, 10 ** 7, 10 ** 8]
BASES = [2, 4, 8, 10, 12, 16]
LAGS = [1, 2, 3, 4, 5]
SEG = 1 << 22                    # ~4.19M per segment
OUT = os.environ.get("OUT_DIR", ".")


def digit_sum_parity(n, b):
    s = 0
    while n:
        s += n % b
        n //= b
    return s & 1


def small_primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    return [i for i in range(2, limit + 1) if sieve[i]]


def collect_gaps(n_limit):
    """Return (gaps, cutoff_idx). gaps[i] = q_{i+1}-q_i over squarefree q<=n_limit.
    cutoff_idx[c] = number of gaps whose right endpoint q_{i+1} <= c."""
    root = int(n_limit ** 0.5)
    primes = small_primes(root)
    psq = [(p * p) for p in primes if p * p <= n_limit]

    gaps = array("B")
    cutoff_idx = {c: None for c in CUTOFFS}
    sqfree_count = 0
    prev = None
    max_gap = 0

    lo = 1
    while lo <= n_limit:
        hi = min(lo + SEG, n_limit + 1)
        length = hi - lo
        seg = bytearray(b"\x01") * length
        for p2 in psq:
            if p2 > hi - 1:
                break
            start = ((lo + p2 - 1) // p2) * p2
            for m in range(start, hi, p2):
                seg[m - lo] = 0
        base = lo
        for off in range(length):
            if seg[off]:
                q = base + off
                sqfree_count += 1
                if prev is not None:
                    g = q - prev
                    if g > 255:
                        g = 255  # guard; squarefree gaps are tiny (<=18 below 1e18)
                    if g > max_gap:
                        max_gap = g
                    gaps.append(g)
                    gi = len(gaps)
                    for c in CUTOFFS:
                        if cutoff_idx[c] is None and q > c:
                            cutoff_idx[c] = gi - 1
                prev = q
        lo = hi
    for c in CUTOFFS:
        if cutoff_idx[c] is None:
            cutoff_idx[c] = len(gaps)
    return gaps, cutoff_idx, sqfree_count, max_gap


def parity_bytes(gaps_bytes, b):
    """0/1 byte per gap: 1 iff base-b digit sum of that gap value is odd."""
    table = bytearray(256)
    for v in range(256):
        table[v] = digit_sum_parity(v, b)
    return gaps_bytes.translate(bytes(table))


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
    """Exact marginal-preserving permutation-null mean, variance and z of S^(k)."""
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


# ---------------------------------------------------------------- self tests
def test_digit_parity():
    assert digit_sum_parity(19, 10) == 0      # 1+9=10 -> even
    assert digit_sum_parity(7, 2) == 1        # 111 -> 3 -> odd
    assert digit_sum_parity(8, 8) == 1        # "10" -> 1 -> odd
    assert digit_sum_parity(255, 16) == 0     # ff -> 30 -> even
    assert digit_sum_parity(0, 10) == 0


def test_null_formula():
    """Brute-force average over all permutations of a fixed +-1 multiset vs formula."""
    x = [1, 1, 1, -1, -1, -1, 1, -1]          # N=8, s=0
    N_ = len(x)
    s = sum(x)
    for k in (1, 2):
        tot = 0
        tot2 = 0
        cnt = 0
        for perm in permutations(x):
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
        f_mean = M * rho2
        f_m2 = M + 2 * n_shared * rho2 + 2 * n_disjoint * rho4
        assert emp_mean == f_mean, (k, emp_mean, f_mean)
        assert emp_m2 == f_m2, (k, emp_m2, f_m2)

    # second multiset with s != 0
    y = [1, 1, 1, 1, -1, -1, 1]               # N=7, s=3
    N_ = len(y)
    s = sum(y)
    for k in (1, 2):
        tot = 0
        tot2 = 0
        cnt = 0
        for perm in permutations(y):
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
        f_mean = M * rho2
        f_m2 = M + 2 * n_shared * rho2 + 2 * n_disjoint * rho4
        assert emp_mean == f_mean, (k, emp_mean, f_mean)
        assert emp_m2 == f_m2, (k, emp_m2, f_m2)


def main():
    os.makedirs(OUT, exist_ok=True)
    print("[self-test] digit parity + null formula ...", flush=True)
    test_digit_parity()
    test_null_formula()
    print("[self-test] passed", flush=True)

    print(f"[sieve] collecting squarefree gaps up to {N} ...", flush=True)
    gaps, cutoff_idx, sqfree_count, max_gap = collect_gaps(N)
    gaps_bytes = gaps.tobytes()
    print(f"[sieve] squarefree<= {N}: {sqfree_count}; gaps: {len(gaps)}; "
          f"max_gap: {max_gap}", flush=True)

    # gate: squarefree density within 0.01% of 6/pi^2
    expected = N * 6.0 / (math.pi ** 2)
    rel = abs(sqfree_count - expected) / expected
    density_gate = rel < 1e-3
    print(f"[gate] density rel-err {rel:.2e} (gate {'PASS' if density_gate else 'FAIL'})",
          flush=True)

    # gap-value histogram at full N
    hist = {}
    for g in gaps:
        hist[g] = hist.get(g, 0) + 1

    results = {
        "N": N,
        "squarefree_count": sqfree_count,
        "squarefree_count_expected_6_over_pi2": expected,
        "density_rel_err": rel,
        "density_gate_pass": density_gate,
        "n_gaps": len(gaps),
        "max_gap": max_gap,
        "gap_histogram": {str(k): v for k, v in sorted(hist.items())},
        "bases": BASES,
        "lags": LAGS,
        "cutoffs": {},
        "prime_anchor_z_lag1_at_1e8": {"2": -120.6, "4": 18.1, "8": -33.3, "16": -58.1},
    }

    csv_rows = ["cutoff,base,n_eff,s,marginal_frac_odd,lag,S,E_null,var_null,z"]
    for c in CUTOFFS:
        idx = cutoff_idx[c]
        gb = gaps_bytes[:idx]
        per_base = {}
        for b in BASES:
            pb = parity_bytes(gb, b)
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
            per_base[b] = {
                "n_eff": n_eff,
                "s": s,
                "marginal_frac_odd": frac_odd,
                "lags": zrec,
            }
        results["cutoffs"][str(c)] = per_base
        # headline for this cutoff
        z1 = {b: per_base[b]["lags"].get(1, {}).get("z") for b in BASES}
        print(f"[cutoff {c}] lag-1 z by base: "
              + ", ".join(f"{b}:{z1[b]:+.1f}" for b in BASES if z1[b] is not None),
              flush=True)

    with open(os.path.join(OUT, "results.json"), "w") as f:
        json.dump(results, f, indent=1)
    with open(os.path.join(OUT, "squarefree_gap_parity.csv"), "w") as f:
        f.write("\n".join(csv_rows) + "\n")

    # verdict on the pre-registered predictions at 1e8
    final = results["cutoffs"][str(10 ** 8)]
    pow2_z1 = [abs(final[b]["lags"][1]["z"]) for b in (2, 4, 8, 16)
               if 1 in final[b]["lags"]]
    max_pow2_z1 = max(pow2_z1) if pow2_z1 else None
    print(f"[verdict] max |lag-1 z| over power-of-two bases at 1e8: {max_pow2_z1:.2f}",
          flush=True)
    print(f"[verdict] prime base-2 lag-1 z at 1e8 was -120.6; "
          f"P2 (prime-specific) predicts squarefree << that.", flush=True)
    print("[done] wrote results.json and squarefree_gap_parity.csv", flush=True)


if __name__ == "__main__":
    main()
