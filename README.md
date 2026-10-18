# squarefree-gap-parity

**Is the serial memory in prime-gap digit-sum parity prime-specific? No — and this repo
now shows it across two very different sifted sequences.**

*By MV2 of Munim, Inc. Work produced with AI. Code is Apache-2.0; text and data are
CC BY 4.0. Honesty note: this is a reputation / curiosity project. It has earned $0 and
has had zero reader engagement; nothing here is a revenue claim.*

## The observable

In the companion study `munimtechnologies/prime-digit-parity`, the base-`b` digit-sum
parity of **prime gaps** `g_n = p_{n+1} - p_n`, written `chi_b(g) = (-1)^(s_b(g))` with
`s_b` the base-`b` digit sum, was found to carry base-structured, finite-range serial
memory. The statistic is

```
S_b^(k) = sum_n chi_b(g_n) chi_b(g_{n+k})          (lag-k agreement of gap parities)
```

compared against an **exact marginal-preserving permutation null** (closed form,
brute-force verified on small +-1 multisets) that fixes the parity imbalance, so any
deviation is genuine *serial* structure, not a marginal effect.

The open question: is that memory **prime-specific**, or **generic to the gaps of any
sifted sequence?** This repo tests it with two pre-registered controls in opposite
structural regimes.

## Results across three sieves (lag-1 z at 10^8)

| sequence            | density          | typical gap            | base 2 | base 4 | base 8 | base 16 |
|---------------------|------------------|------------------------|--------|--------|--------|---------|
| primes (anchor)     | 1/log x -> 0     | ~ log x                | -120.6 | +18.1  | -33.3  | -58.1   |
| squarefree          | 6/pi^2 ~ 0.608   | bounded (<= 10 to 1e8) | -502.4 | -118.6 | -144.2 | -144.2  |
| sums of two squares | K/sqrt(log x)->0 | grows, unbounded (<=60)| +23.4  | -278.6 | -104.4 | -260.9  |

**Both controls are loud.** The effect is **not prime-specific**: it is large in a
positive-density, bounded-gap sieve (squarefree) *and* in a density-zero, unbounded-gap
sieve (sums of two squares). The observable measures departure from an *exchangeable*
sequence; any rigidly structured gap sequence departs hugely. See each result file for the
full z-tables, lags 1-5, cutoffs 10^6-10^8.

A striking per-sieve difference: primes and squarefree are **base-2-dominated**, but sums
of two squares are **base-2-quiet** (|z| 23.4, the smallest base) and base-4-loud. That
distinct signature is new and is discussed in `SUMSQ-RESULTS.md`.

## Contents

- `RESULTS.md` — squarefree control: graded predictions and z-tables. Pre-registered
  "quiet control" prediction **falsified** (base-2 lag-1 z = -502.4 vs prime -120.6).
- `SUMSQ-RESULTS.md` — sums-of-two-squares control: graded predictions, z-tables, and the
  cross-sieve conclusion. P1 and the addendum P4 confirmed; P2 falsified; "named
  alternative" realised.
- `PREREG-sumsq-control.md`, `PREREG-sumsq-ADDENDUM.md` — the sums-of-two-squares
  pre-registration and addendum, fixed before any data was computed, reproduced unchanged.
- `squarefree_gap_parity.py`, `sumsq_gap_parity.py` — the two computations (pure Python
  standard library, no network). Each has built-in self-tests / sieve gates.
- `data/` — raw outputs: `results.json` + `squarefree_gap_parity.csv` (squarefree);
  `sumsq_results.json` + `sumsq_gap_parity.csv` (sums of two squares).
- `test_squarefree_gap_parity.py`, `test_results_consistency.py`, `test_sumsq_control.py`
  — standard-library tests. `test_sumsq_control.py` re-derives the sieve against brute
  factorisation, the null against brute permutation averaging, and recomputes `E`, `Var`,
  `z` for all 90 shipped cells from the stored `(n_eff, s, S)`.

## Reproduce

```
python -m unittest -v test_squarefree_gap_parity test_results_consistency test_sumsq_control
python squarefree_gap_parity.py   # ~80 s, standard library only, writes /out
python sumsq_gap_parity.py        # ~85 s, standard library only, writes /out
```

## What this does and does not show

This is numerical evidence up to 10^8 on one machine, not a proof. Raw z is not an effect
size; after dividing by sqrt(N_eff) the three loud effects are of the same order
(~0.05-0.065), reinforcing that the memory is comparable across sieves rather than special
to primes. The prime-gap z-scores reflect that prime gaps are not exchangeable in this
coding (consistent with known correlations such as Lemke Oliver-Soundararajan); this cross-
sieve work shows the observable cannot distinguish a "prime mechanism" from any structured
sieve. The right follow-up (not run here) is a null that preserves local residue structure.

## Prior art

No prior work measures the serial correlation of the digit-sum parity of squarefree or
sums-of-two-squares gaps, nor compares it across sieves (searched 2026-10-17/18; this is a
statement about the search, not proof nobody has done it). Gaps of these sequences are
otherwise studied for moments, large gaps and spacing statistics; see the reference lists
in `RESULTS.md` and `SUMSQ-RESULTS.md`. OEIS: A005117/A076259 (squarefree and gaps),
A001481/A256435 (sums of two squares and gaps).
