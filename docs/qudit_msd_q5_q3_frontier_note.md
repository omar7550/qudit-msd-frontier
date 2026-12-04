# Punctured Reed-Muller triorthogonal codes for ququints and qutrits: exact distances and lower overhead exponents

This note records 11 triorthogonal codes obtained by puncturing `RM_5(5,4)`, `RM_5(3,3)` and `RM_3(3,5)`,
each with an exact distance established by two independently written exact programs, together with
reproductions of the published codes they are compared with.  All numbers below are generated from the
certificate files in `data/msd/qudit_q5_q3/` by `scripts/qudit_msd/note.py`.

The construction, the definitions and the comparison codes are those of Tanay Saha and Shiroman Prakash,
"Sublogarithmic Distillation in all Prime Dimensions using Punctured Reed-Muller Codes", arXiv:2510.10852v1 (Definition 1, Section 2, Theorem 3, Table 3, Appendix C), and of the
public repository `hlammiv/qudit_msd_search` (commit `2e8f6dcd2c46`, 2026-12-03), which re-implements and
extends that paper.  Both are credited for the framework; the puncture sets below are new.

## Summary

- Ququints.  The lowest overhead exponent among the new codes is that of `[[526,99,7]]_5`:
  γ ≤ 0.8584.  Among the ququint codes of length at most 625 in the two sources the lowest exponent is
  that of `[[519,106,5]]_5`, γ ≥ 0.986968.
  2 of the new codes have γ < 0.9: `[[526,99,7]]_5`, `[[527,98,7]]_5`.
- Qutrits.  The lowest exponent among the new codes is that of `[[204,39,4]]_3`: γ ≤ 1.1936; among the
  qutrit codes of length at most 243 in the two sources the lowest is that of `[[206,37,4]]_3`,
  γ ≥ 1.238523 (a distance-2 family outside these sources has lower exponents, see "Limits").
- All 11 of the 11 distances are exact: both engines list no word of weight below `d` in `G_0^perp`, and both
  find a word of weight `d`, which is verified to be a nontrivial logical operator.
- For 11 of the 11 codes, neither source names a code on the same Reed-Muller space with at least the same `k`
  and at least the same distance.
- Scope of the comparison: codes on the same three Reed-Muller spaces (length at most 625 for ququints, 243 for
  qutrits) in Table 3 of the paper and in the repository files listed in `prior_art.json`, read on 2026-12-04.
  See "Limits" for what is not claimed.

## Setting

For a prime `p`, `RM_p(r, m)` is spanned by the evaluations on `F_p^m` of the monomials of total degree at most `r`.
When `3 r < m (p - 1)` it is a classical triorthogonal space in the sense of Definition 1 of the paper: all pair sums
and all triple sums of its words vanish modulo `p`.  Puncturing `k` coordinates `S` on which the generator matrix has
rank `k` gives the punctured matrix `G'` and the shortened matrix `G_0` (the words vanishing on `S`), and the code
`CSS(X: G_0, Z: G'^perp)` with `n = p^m - k` qudits and `k` logical qudits.  Following Section 2 and Theorem 3 of the
paper, the distance is `d = d(G_0^perp)`, the smallest number of linearly dependent columns of `G_0`; it is the order
of error suppression in Eq. (38) of the paper, and `A_d` counts the words of weight `d`.  The overhead exponent is
`γ = ln(n / k) / ln(d)`.  Column `c` (counted from 1, as in Appendix C) is the point with
`c - 1 = x_1 + x_2 p + x_3 p^2 + ...`.

| space | points | dimension | pair sums checked | triple sums checked | dual degree | d(dual) | d(space) |
|---|---|---|---|---|---|---|---|
| `RM_5(5,4)` | 625 | 122 | 7503 | 310124 | 10 | 15 | 100 |
| `RM_5(3,3)` | 125 | 20 | 210 | 1540 | 8 | 5 | 50 |
| `RM_3(3,5)` | 243 | 51 | 1326 | 23426 | 6 | 9 | 54 |

"d(dual)" is the minimum distance of `RM_p(r, m)^perp = RM_p(m (p - 1) - r - 1, m)`.  The Z stabilizers `G'^perp` are the
words of that dual code which vanish on `S`, so their weight is at least d(dual).  Every distance below is smaller,
so no word of weight `d` in `G_0^perp` is a stabilizer: each acts nontrivially on the logical qudits.  This is also
checked directly for each stored word (`G_1 v != 0`, with `G_1` the logical rows).

## What a certificate contains

For each code, `certify.py` computes from the raw generator matrix, in exact integer arithmetic:

1. the rank of the Reed-Muller generator matrix and all pair and triple sums of its rows (counts above);
2. the rank on the puncture set (must be `k`) and the rank of `G_0`;
3. the triorthogonal-matrix conditions of `G' = [G_1; G_0]`: every pair sum and every triple sum of rows is 0, except
   that the sum of squares and the sum of cubes of each logical row are `-1`;
4. with engine 1 (`engine_hash.c`) and engine 2 (`engine_sort.c`), every word of weight at most `enumerate_to` in
   `G_0^perp`; the two sorted word lists must be identical (SHA-256 of the list is stored for each engine);
5. a word of weight `d`, checked by `G_0 v = 0` and `G_1 v != 0`; when the enumeration reaches `d`, all words of weight
   `d` are stored and checked this way, and `A_d` is their number times `p - 1`;
6. a rational enclosure of `γ`, printed with 12 decimals rounded outwards.

The engines are separate C11 programs built with
`-std=c11 -O3 -Wall -Wextra -Werror -fsanitize=undefined -fno-sanitize-recover=all -pthread`.  Both rebuild `G_0` from
`(p, m, r, S)` on their own and run a meet in the middle on column combinations with exact base-`p` keys.  Engine 1
packs digits four bits apiece, scales a sum by its first nonzero digit, partitions by the first digits and uses a
table keyed by the exact key; engine 2 obtains `G_0` from a left kernel in a different basis, keeps one digit per byte,
scales by the last nonzero digit, partitions by the last digits and finds equal keys by sorting.  Every word either
engine reports is rebuilt and re-verified digit by digit before it is printed.  The engines accept `p` in {3, 5, 7},
at most 48 rows of `G_0` and weights up to 8.  A third, slow implementation in Python
(`qc_lab.msd.qudit_rm.low_weight_words`) and a brute-force kernel enumeration are used in the tests on small inputs.

## New codes

Ququints (`RM_5(5,4)` and `RM_5(3,3)`):

| certificate | code | γ (digits cut) | γ ≤ | A_d | largest published k at distance ≥ d | seconds (engine 1 / engine 2) |
|---|---|---|---|---|---|---|
| `q5-111-14-3` | `[[111,14,3]]_5` | 1.884625… | 1.8847 | 1080 | 13 | 0.07 / 0.01 |
| `q5-526-99-7` | `[[526,99,7]]_5` | 0.858303… | 0.8584 | 5700 | 15 | 4821.36 / 3836.32 |
| `q5-527-98-7` | `[[527,98,7]]_5` | 0.864496… | 0.8645 | not counted (enumeration to weight 6) | 15 | 20.53 / 92.0 |
| `q5-522-103-6` | `[[522,103,6]]_5` | 0.905779… | 0.9058 | 6620 | 35 | 32.39 / 50.13 |
| `q5-525-100-6` | `[[525,100,6]]_5` | 0.925474… | 0.9255 | 188 | 35 | 41.14 / 56.38 |
| `q5-518-107-5-a` | `[[518,107,5]]_5` | 0.979936… | 0.9800 | 10332 | 106 | 13.74 / 17.61 |
| `q5-518-107-5-b` | `[[518,107,5]]_5` | 0.979936… | 0.9800 | 10124 | 106 | 7.29 / 13.45 |

Qutrits (`RM_3(3,5)`):

| certificate | code | γ (digits cut) | γ ≤ | A_d | largest published k at distance ≥ d | seconds (engine 1 / engine 2) |
|---|---|---|---|---|---|---|
| `q3-212-31-5` | `[[212,31,5]]_3` | 1.194577… | 1.1946 | 2184 | 28 | 0.52 / 0.55 |
| `q3-204-39-4` | `[[204,39,4]]_3` | 1.193511… | 1.1936 | 2964 | 37 | 0.2 / 0.02 |
| `q3-205-38-4` | `[[205,38,4]]_3` | 1.215776… | 1.2158 | 1706 | 37 | 0.02 / 0.02 |
| `q3-199-44-3` | `[[199,44,3]]_3` | 1.373655… | 1.3737 | 4770 | 43 | 0.01 / 0.04 |

"γ (digits cut)" shows the first six decimals of the certified lower end, "γ ≤" the certified upper end rounded up.
"Largest published k at distance ≥ d" is the largest `k` of a code on the same space, in the two sources, whose
distance is at least `d`.  Times are wall-clock seconds for the enumeration to `enumerate_to` with 3 threads at
`nice -n 15` on a shared 24-core host; they vary with the load.

The ququint codes of the paper's analytic scheme that the repository lists with distance at least 6 are `[[590,35,6]]_5`, `[[610,15,9]]_5`, `[[620,5,12]]_5`, `[[624,1,14]]_5`; their
`k` is the comparison value for the `d = 6` and `d = 7` rows.

X distance.  Since `G_0` is orthogonal to `G'`, every X-type logical operator (a word of `G'` outside `G_0`) lies in
`G_0^perp` and so has weight at least `d`; a word of `G'` is also a Reed-Muller word with at most `k` coordinates
removed, so its weight is at least `d(space) - k`.  The table lists the larger of the two bounds; the exact X distance
is not computed.

| certificate | code | d | d_X ≥ |
|---|---|---|---|
| `q5-111-14-3` | `[[111,14,3]]_5` | 3 | 36 |
| `q5-526-99-7` | `[[526,99,7]]_5` | 7 | 7 |
| `q5-527-98-7` | `[[527,98,7]]_5` | 7 | 7 |
| `q5-522-103-6` | `[[522,103,6]]_5` | 6 | 6 |
| `q5-525-100-6` | `[[525,100,6]]_5` | 6 | 6 |
| `q5-518-107-5-a` | `[[518,107,5]]_5` | 5 | 5 |
| `q5-518-107-5-b` | `[[518,107,5]]_5` | 5 | 5 |
| `q3-212-31-5` | `[[212,31,5]]_3` | 5 | 23 |
| `q3-204-39-4` | `[[204,39,4]]_3` | 4 | 15 |
| `q3-205-38-4` | `[[205,38,4]]_3` | 4 | 16 |
| `q3-199-44-3` | `[[199,44,3]]_3` | 3 | 10 |

## Published codes reproduced

| certificate | code | published A_d | A_d from both engines | match |
|---|---|---|---|---|
| `sp-519-106-5-q5` | `[[519,106,5]]_5` | 2180 | 2180 | yes |
| `sp-112-13-3-q5` | `[[112,13,3]]_5` | 512 | 512 | yes |
| `sp-230-13-6-q3` | `[[230,13,6]]_3` | 572 | 572 | yes |
| `sp-215-28-5-q3` | `[[215,28,5]]_3` | 1104 | 1104 | yes |
| `sp-206-37-4-q3` | `[[206,37,4]]_3` | 880 | 880 | yes |
| `sp-200-43-3-q3` | `[[200,43,3]]_3` | 1700 | 1700 | yes |
| `repo-519-106-5-q5` | `[[519,106,5]]_5` | 1904 | 1904 | yes |

The counts agree with Table 3 of the paper and, for the repository's own puncture set, with the value in
`flagship_p5_d5_Ad.json`.

## Controls

- A set that fails: `[[523,102,5]]_5` (`control-523-102-5-q5`) was built for distance 6; both engines find the same
  8 words of weight 5 (2 up to scalars).
- Thread creation: with `pthread_create` replaced by a function returning `EAGAIN` (`fail_pthread.c`, `LD_PRELOAD`)

| engine | exit status, normal run | exit status with failing pthread_create | RESULT line printed |
|---|---|---|---|
| `engine_hash` | 0 | 3 | no |
| `engine_sort` | 0 | 3 | no |

- The tests compare both engines with a brute-force enumeration of the kernel on random matrices over `F_3`, `F_5`
  and `F_7`, including inputs with zero and proportional columns, at several forced partition sizes and thread counts.

## Limits

- No optimality is claimed, for `k` at a given distance or for `γ`.
- The comparison covers the two sources above on the same three spaces.  The paper's analytic puncturing scheme reaches
  `γ < 1` only at lengths far above these (its Table 2).  No other literature on ququint codes was searched for this
  note.
- The qutrit codes here do not have the lowest exponent among published qutrit triorthogonal codes of comparable
  length: the distance-2 family `[[9m - k, k, 2]]_3` of Shiroman Prakash and Tanay Saha, arXiv:2403.06228v3, has
  `γ = log_2(2 + 6 / (3m - 2))` at `k = 3m - 2`, which is below every qutrit exponent in this note from `m = 8`
  on (`[[50,22,2]]_3`, γ ≤ 1.1845).  What the qutrit codes here improve is `k` at
  distances 3, 4 and 5 on `RM_3(3,5)`.
- The distance is `d(G_0^perp)`, the paper's convention; the X distance is only bounded from below.
- `A_d` is not counted for 1 of the 11 codes (`[[527,98,7]]_5`); there the enumeration stops at weight `d - 1`, and a word of weight `d` found by each engine gives the upper bound on the distance.

## How the sets were found

`search_frontier.py` is the search program; nothing it prints is used as evidence, and the origin of each set is
recorded in `inputs.json`.  For `RM_5(5,4)` the words of the dual code supported on an affine plane (the plane
indicator times a quadratic function) are listed exactly; `q5-527-98-7` and `q5-522-103-6` come from a local search
that keeps every such word at least `d` points outside the puncture set, and `q5-526-99-7` adds one point to
`q5-527-98-7`.  The three qutrit sets `q3-212-31-5`, `q3-204-39-4` and `q3-199-44-3` come from a swap search in which
the complete list of words of weight at most `d` gives the exact number of words below `d` after every single swap.

## Reproduction

```
uv run --python 3.12 python scripts/qudit_msd/certify.py check
uv run --python 3.12 python scripts/qudit_msd/certify.py check --replay --only sp-112-13-3-q5 sp-206-37-4-q3 q5-111-14-3 q3-205-38-4
uv run --python 3.12 python scripts/qudit_msd/certify.py fault
uv run --python 3.12 python scripts/qudit_msd/note.py --check
uv run --python 3.12 pytest -q -W error tests/test_qudit_msd_q5_q3.py
```

The first line recomputes every Python check of every certificate; the second rebuilds both engines and replays four
small codes.  `certify.py check --replay` without `--only` replays everything.  The longest stored enumeration is that of `q5-526-99-7` (4821 seconds for the slower engine with 3 threads).  None of these commands
writes into the repository.
