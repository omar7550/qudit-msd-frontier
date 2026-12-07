# Qudit punctured Reed-Muller triorthogonal codes (Phase 2): exact dual-engine frontier across `p in {5, 7, 11, 13}`

This note documents 10 new unit-charge punctured Reed-Muller triorthogonal codes across
`RM_5(5,4)`, `RM_7(5,3)`, `RM_11(6,2)`, and `RM_13(7,2)`, each certified with an exact distance
by two independently written strict-UBSan C11 engines together with exact `GF(p)` algebra checks
and live reproductions of the comparison baselines.  All numbers below are generated deterministically
from `data/msd/qudit_phase2/` by `scripts/qudit_msd_phase2/note.py`.

## Prior art and attribution

The punctured Reed-Muller triorthogonal framework, Definition 1, and distance convention (`d = d(G_0^perp)`)
are due to Tanay Saha and Shiroman Prakash, "Sublogarithmic Distillation in all Prime Dimensions using Punctured Reed-Muller Codes", arXiv:2510.10852v1 (Phys. Rev. A 113, 042405 (2026)).
Finite-block comparison baselines across `p in {5, 7, 11, 13}` are pinned to `hlammiv/qudit_msd_search` at commit
`2e8f6dcd2c46` (2026-12-03, blob SHAs recorded in `data/msd/qudit_phase2/prior_art.json`),
together with Phase 1 (`0e6287e5`, `docs/qudit_msd_q5_q3_frontier_note.md`).  For the complementary asymptotic
regime (`n -> infinity` with constant rate and linear distance), see Louis Golowich and Venkatesan Guruswami
(arXiv:2408.09254) and Shiroman Prakash (arXiv:2612.00419v1).

## Summary

- `p = 5` (`RM_5(5,4)`, `N = 625`): `[[525,100,7]]_5` achieves γ ≤ 0.8522 vs. published same-space best `[[519,106,5]]_5` (γ ≥ 0.986968) (improving over Phase 1's `[[526,99,7]]_5`, γ ≥ 0.858303).
- `p = 7` (`RM_7(5,3)`, `N = 343`): `[[296,47,4]]_7` achieves γ ≤ 1.3275 vs. published same-space best `[[319,24,5]]_7` (γ ≥ 1.607478).
- `p = 11` (`RM_11(6,2)`, `N = 121`): `[[102,19,5]]_11` achieves γ ≤ 1.0442 vs. published same-space best `[[100,21,4]]_11` (γ ≥ 1.125769).
- `p = 13` (`RM_13(7,2)`, `N = 169`): `[[142,27,5]]_13` achieves γ ≤ 1.0315 vs. published same-space best `[[145,24,5]]_13` (γ ≥ 1.117582).
- Exact distances: all 10 of 10 new codes have exact distance `d(G_0^perp)` proved by exact agreement
  of two independent C11 engines (`engine_hash.c` and `engine_sort.c`) plus verified logical nontriviality
  (`G_0 v = 0`, `G_1 v != 0`, and `d < d(RM_p(r, m)^perp)`).
- Pareto dominance: all 10 of 10 new codes are strictly undominated in `(k, d)` by any code on
  the same Reed-Muller space in Saha-Prakash Table 3, `hlammiv/qudit_msd_search`, or Phase 1.  Within the Phase 2
  batch itself, `[[142,27,5]]_13` dominates `[[143,26,5]]_13` and `[[147,22,6]]_13` dominates
  `[[148,21,6]]_13`; thus 8 of the 10 codes form the strict within-batch Pareto frontier, while
  `[[143,26,5]]_13` and `[[148,21,6]]_13` are retained as explicit certified constructions (with
  `[[143,26,5]]_13` directly resolving the open item in `RESULTS.md` Section 9).
- Open item resolved: `hlammiv/qudit_msd_search` (`RESULTS.md` Section 9) listed `[[143,26,5]]_13` (γ ≈ 1.059) as an
  unrealised prediction after 600 + 3,000 flat-spread trials yielded `d = 4`.  Here we certify both
  `[[143,26,5]]_13` and the stronger `[[142,27,5]]_13`, as well as `d = 6` up to `k = 22` (`[[147,22,6]]_13`)
  and `d = 7` up to the oval ceiling `k = 14` (`[[155,14,7]]_13`).
- Oval ceilings for `p = 11` and `p = 13`: both `[[109,12,6]]_11` (`RM_11(6,2)`, `d = r = 6`, `k = 12`) and
  `[[155,14,7]]_13` (`RM_13(7,2)`, `d = r = 7`, `k = 14`) attain the sharp `k <= p + 1` ceiling at `d = r`.
  Restricting degree-`r` polynomials on `F_p^2` to an affine line has dimension `r + 1`, so any `r + 2`
  distinct points on a line support an ambient dual word whose `r + 2` entries are all nonzero (by Vandermonde
  rank of every `r + 1` columns).  Full rank on punctures forbids `r + 2` collinear punctures; if a line held
  `>= 3` punctures, an `(r + 2)`-subset containing them would yield a nonzero shortened dual word of weight
  `<= r - 1`, contradicting `d >= r`.  Therefore the puncture set is an arc in `PG(2, p)` (at most 2 points
  per line).  Counting lines through one arc point bounds `k <= p + 2`, and `k = p + 2` is impossible for odd
  `p` because every projective line would meet the arc in 0 or 2 points, partitioning the odd total `p + 2`
  into pairs through any point off the arc.  Hence `k <= p + 1`, achieved by both `k = 12` (`p = 11`) and
  `k = 14` (`p = 13`).

## Spaces checked

Every ambient space satisfies `3 r < m (p - 1)` and has zero pair-sum and zero triple-sum defects over `GF(p)`
(verified exhaustively across all basis pairs and multisets of triples, weights `c_i = 1`):

| space | points | dimension | pair sums checked | triple sums checked | dual degree | d(dual) | d(space) |
|---|---|---|---|---|---|---|---|
| `RM_5(5,4)` | 625 | 122 | 7503 | 310124 | 10 | 15 | 100 |
| `RM_7(5,3)` | 343 | 56 | 1596 | 30856 | 12 | 7 | 98 |
| `RM_11(6,2)` | 121 | 28 | 406 | 4060 | 13 | 8 | 55 |
| `RM_13(7,2)` | 169 | 36 | 666 | 8436 | 16 | 9 | 78 |

## New certified codes

| certificate | code | space | γ (digits cut) | γ ≤ | A_d | max prior k at distance ≥ d | seconds (engine 1 / engine 2) |
|---|---|---|---|---|---|---|---|
| `q5-525-100-7` | `[[525,100,7]]_5` | `RM_5(5,4)` | 0.852160… | 0.8522 | not counted (enumeration to weight 6) | 15 (Phase 1: 99) | 16.26 / 24.77 |
| `q7-313-30-5` | `[[313,30,5]]_7` | `RM_7(5,3)` | 1.457034… | 1.4571 | 2826 | 24 | 4.46 / 11.04 |
| `q7-296-47-4` | `[[296,47,4]]_7` | `RM_7(5,3)` | 1.327432… | 1.3275 | 11352 | 24 | 0.01 / 0.02 |
| `q11-109-12-6` | `[[109,12,6]]_11` | `RM_11(6,2)` | 1.231438… | 1.2315 | 75960 | 10 | 0.53 / 0.94 |
| `q11-102-19-5` | `[[102,19,5]]_11` | `RM_11(6,2)` | 1.044174… | 1.0442 | 30140 | 14 | 0.27 / 0.22 |
| `q13-155-14-7` | `[[155,14,7]]_13` | `RM_13(7,2)` | 1.235600… | 1.2357 | not counted (enumeration to weight 6) | 3 | 2.5 / 4.04 |
| `q13-147-22-6` | `[[147,22,6]]_13` | `RM_13(7,2)` | 1.060069… | 1.0601 | 153732 | 6 | 2.03 / 3.6 |
| `q13-148-21-6` | `[[148,21,6]]_13` | `RM_13(7,2)` | 1.089816… | 1.0899 | 141120 | 6 | 1.99 / 3.66 |
| `q13-142-27-5` | `[[142,27,5]]_13` | `RM_13(7,2)` | 1.031409… | 1.0315 | 57144 | 24 | 1.02 / 0.8 |
| `q13-143-26-5` | `[[143,26,5]]_13` | `RM_13(7,2)` | 1.059219… | 1.0593 | 44952 | 24 | 1.03 / 0.83 |

`γ (digits cut)` gives the first six decimal digits of the certified rational lower bound; `γ ≤` is the certified
upper bound rounded upward.  Every certificate also records a 100-digit `Decimal` value verified to lie inside the
rational enclosure.  Timings are wall-clock seconds at 3 threads (`nice -n 15`).

### X-distance lower bounds

Every X-type logical operator lies in `G' \ G_0 subset G_0^perp`, giving `d_X >= d`, and is also a punctured
codeword of `RM_p(r, m)`, giving `d_X >= d(space) - k`:

| certificate | code | d | d_X ≥ |
|---|---|---|---|
| `q5-525-100-7` | `[[525,100,7]]_5` | 7 | 7 |
| `q7-313-30-5` | `[[313,30,5]]_7` | 5 | 68 |
| `q7-296-47-4` | `[[296,47,4]]_7` | 4 | 51 |
| `q11-109-12-6` | `[[109,12,6]]_11` | 6 | 43 |
| `q11-102-19-5` | `[[102,19,5]]_11` | 5 | 36 |
| `q13-155-14-7` | `[[155,14,7]]_13` | 7 | 64 |
| `q13-147-22-6` | `[[147,22,6]]_13` | 6 | 56 |
| `q13-148-21-6` | `[[148,21,6]]_13` | 6 | 57 |
| `q13-142-27-5` | `[[142,27,5]]_13` | 5 | 51 |
| `q13-143-26-5` | `[[143,26,5]]_13` | 5 | 52 |

## Baseline reproductions

All comparison baselines are re-verified live with both Phase 2 engines:

| certificate | code | space | source | A_d (both engines) | expected A_d | exact |
|---|---|---|---|---|---|---|
| `sp-519-106-5-q5` | `[[519,106,5]]_5` | `RM_5(5,4)` | Saha-Prakash arXiv:2510.10852v1 Table 3 & Appendix C Eq. 79 | 2180 | 2180 | yes |
| `p1-526-99-7-q5` | `[[526,99,7]]_5` | `RM_5(5,4)` | Phase 1 commit 0e6287e5 (q5-526-99-7) | enum to 6 | n/a | yes |
| `hlammiv-319-24-5-q7` | `[[319,24,5]]_7` | `RM_7(5,3)` | hlammiv/qudit_msd_search 2e8f6dcd2c46 runs/weighted/p7_m3_scores_2026-10-26.json (unit) | 1656 | n/a | yes |
| `hlammiv-100-21-4-q11` | `[[100,21,4]]_11` | `RM_11(6,2)` | hlammiv/qudit_msd_search 2e8f6dcd2c46 catalog imported-p11-n100-k21-20afd92fd535 | 7360 | n/a | yes |
| `hlammiv-145-24-5-q13` | `[[145,24,5]]_13` | `RM_13(7,2)` | hlammiv/qudit_msd_search 2e8f6dcd2c46 catalog imported-p13-n145-k24-74cc1dfb13cd | 24192 | n/a | yes |

## Dual-engine architecture and negative controls

Both engines are compiled with
`-std=c11 -O3 -Wall -Wextra -Werror -pedantic-errors -DNDEBUG -fsanitize=undefined -fno-sanitize-recover=all -pthread`
and support `p in {3, 5, 7, 11, 13}`, `rho <= 48`, `n <= 1023`, and `w <= 8`:

- `engine_hash.c`: forward Gauss-Jordan shortening on `S`, 5-bit-per-digit SWAR limbs (12 digits per 64-bit word),
  scaling by the first nonzero digit, prefix-class partitioning, open-addressing exact-key hash table (up to three
  64-bit exact base-`p` words), and `pair + single` triples.
- `engine_sort.c`: left-kernel `[H_S | I]` shortening followed by backward-pivot RREF (distinct row basis),
  1-byte-per-digit SWAR addition, scaling by the last nonzero digit, suffix-class partitioning, radix/qsort +
  bucket-directory matching (no hash table), and `single + pair` triples.

Negative controls:
- Failing candidate control `control-143-26-4-q13` (`[[143,26,4]]_13`): both engines agree on `A_4 = 12`
  words of weight `4` below the targeted distance.
- Thread-creation fault injection (`fail_pthread.c` via `LD_PRELOAD`, forcing `pthread_create` to return `EAGAIN`):

| engine | exit status (normal) | exit status (failing pthread_create) | RESULT line printed |
|---|---|---|---|
| `engine_hash` | 0 | 3 | no |
| `engine_sort` | 0 | 3 | no |

## Limits and honest scope

- No optimality is claimed for `k` at fixed `d` or for `γ`.
- The comparisons in this note are restricted to **unit-charge punctured Reed-Muller codes on the exact same
  finite-block ambient spaces** (`RM_5(5,4)` `N = 625`, `RM_7(5,3)` `N = 343`, `RM_11(6,2)` `N = 121`, and
  `RM_13(7,2)` `N = 169`).
- At larger blocklengths or with weighted (multi-species) supports, `hlammiv/qudit_msd_search` reports lower exponents
  for `p in {7, 11, 13}`: for `p = 7`, weighted sphere-charge `[[1745,271,7]]_7` (`γ ≈ 0.957`, multi-species
  `U, U^2, U^3`) and unit-charge `m = 4` `[[2093,308,5]]_7` (`γ ≈ 1.19`, `N = 2401`); for `p = 11`, cubic
  level-set `[[13332,1309,22]]_11` (`γ ≈ 0.751`); for `p = 13`, quartic level-set `[[26287,2274,>=13]]_13`
  (`γ <= 0.9543`).  Asymptotically good families (`arXiv:2408.09254`, `arXiv:2612.00419v1`) achieve constant rate
  and linear distance in the `n -> infinity` limit.
- Distance is `d = d(G_0^perp)` (Z-error suppression order); `d_X` is bounded below only.
- `A_d` is not counted for 2 of the 10 new codes (`[[525,100,7]]_5`, `[[155,14,7]]_13`); there both engines exhaustively exclude every word of weight at most `d - 1`, and each engine independently finds and verifies a weight-`d` logical word.

## Reproduction

```
uv run --python 3.12 python scripts/qudit_msd_phase2/certify.py check
uv run --python 3.12 python scripts/qudit_msd_phase2/certify.py check --replay --only hlammiv-100-21-4-q11 hlammiv-145-24-5-q13 control-143-26-4-q13 q7-296-47-4 q11-109-12-6 q11-102-19-5
uv run --python 3.12 python scripts/qudit_msd_phase2/certify.py fault
uv run --python 3.12 python scripts/qudit_msd_phase2/note.py --check
uv run --python 3.12 pytest -v -W error tests/test_qudit_msd_phase2.py
```
