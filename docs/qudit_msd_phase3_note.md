# Qudit Magic-State Distillation Frontier (Phase 3): Exact Symmetry-Reduced Punctured Reed-Muller Factories

## Summary

This note documents exact dual-engine certified punctured Reed-Muller triorthogonal qudit magic-state distillation (MSD) codes `[[n, k, d]]_p` across prime dimensions `p in {3, 5, 7}`, built on `RM_p(r, m)` (`3r < m(p - 1)`) using affine symmetry subgroups `G <= AGL(m, p)` for orbit-reduced meet-in-the-middle distance certification.

Every certificate is verified independently by two strict-UBSan C11 engines with distinct data structures and matrix canonicalizations (`engine_hash.c` using forward lex monomials, forward Gauss-Jordan shortening, open-addressing hash tables, and Bloom prefilters; `engine_sort.c` using reverse-degree monomials, augmented `[H_S | I]` row-transform shortening with backward-pivot RREF, exact base-`p` integer radix sorting, and zero hash tables or Bloom filters), plus exact Python `GF(p)` triorthogonality, symmetry-group `rowspace(G_0)` invariance, and logical witness checks.

### Headline Certified Records

- **Qutrit (`p = 3`)**: `[[5699, 862, >=7]]_3` on `RM_3(5,8)` (`q3-5699-862-7`), certified lower bound `d >= 7` with verified weight-`10` logical witness, `gamma` enclosure `0.970646424804 .. 0.970646424805` (exact integer proof: `gamma < 1`, `gamma < 1.184424`).
- **Ququint (`p = 5`)**: `[[532, 93, 8]]_5` on `RM_5(5,4)` (`q5-532-93-8`), exact `d = 8`, `gamma` enclosure `0.838707874797 .. 0.838707874798` (exact integer proof: `gamma < 1`, `gamma < 0.84`).
- **Septenary (`p = 7`)**: `[[2100, 301, >=6]]_7` on `RM_7(7,4)` (`q7-2100-301-6`), certified lower bound `d >= 6` with verified weight-`9` logical witness, `gamma` enclosure `1.084175857488 .. 1.084175857489` (exact integer proof: `gamma < 1.20`).

## Certified Record Table

| ID | Prime `p` | Space | Code | Symmetry `G` (`|G|`, orbits on `K`) | `d` Cert | `d_X >=` | `gamma` (12-dec upper) | Dual-Engine |
|---|---:|---|---|---|---|---:|---:|---|
| `q3-1953-234-6` | 3 | `RM_3(4,7)` | `[[1953, 234, 6]]_3` | `C_7 x| C_3` (21, 107) | exact `6` | 9 | `1.184199582567` | hash 108.45s / sort 314.32s |
| `q3-5699-862-7` | 3 | `RM_3(5,8)` | `[[5699, 862, >=7]]_3` | `C_41 x| C_8` (328, 28) | `7 <= d <= 10` | 7 | `<= 0.970646424805` | hash 1922.37s / sort 9162.0s |
| `q5-535-90-8` | 5 | `RM_5(5,4)` | `[[535, 90, 8]]_5` | `twisted affine C_5 x| C_2` (10, 65) | exact `8` | 10 | `0.857180661653` | hash 320.58s / sort 2320.62s |
| `q5-532-93-8` | 5 | `RM_5(5,4)` | `[[532, 93, 8]]_5` | `C_3 x| C_2` (6, 93) | exact `8` | 8 | `0.838707874798` | hash 905.14s / sort 3091.28s |
| `q7-2100-301-6` | 7 | `RM_7(7,4)` | `[[2100, 301, >=6]]_7` | `C_25 x| C_4` (100, 33) | `6 <= d <= 9` | 6 | `<= 1.084175857489` | hash 63.05s / sort 128.29s |

## Published Baselines Reproduced Verbatim

Published finite-block baselines across `p in {3, 5, 7}` are re-certified with both Phase 3 engines without symmetry reduction:

| ID | Prime `p` | Space | Code | Published Metric | Certified Census | Source |
|---|---:|---|---|---|---|---|
| `sp-206-37-4-q3` | 3 | `RM_3(3,5)` | `[[206, 37, 4]]_3` | `A_4 = 880` | `A_4 = 880` | Saha-Prakash arXiv:2510.10852v1 Table 3 & Appendix C Eq. 73 |
| `sp-112-13-3-q5` | 5 | `RM_5(3,3)` | `[[112, 13, 3]]_5` | `A_3 = 512` | `A_3 = 512` | Saha-Prakash arXiv:2510.10852v1 Table 3 & Appendix C Eq. 78 |
| `sp-519-106-5-q5` | 5 | `RM_5(5,4)` | `[[519, 106, 5]]_5` | `A_5 = 2180` | `A_5 = 2180` | Saha-Prakash arXiv:2510.10852v1 Table 3 & Appendix C Eq. 79 |
| `hlammiv-319-24-5-q7` | 7 | `RM_7(5,3)` | `[[319, 24, 5]]_7` | `L_5 = 138` | `L_5 = 138`; Phase 3 census `A_5 = 1656` | hlammiv/qudit_msd_search 2e8f6dcd2c46 runs/weighted/p7_m3_scores_2026-10-26.json (unit; published L_d = 138) |

For `sp-206-37-4-q3`, `sp-112-13-3-q5` (Appendix C Eq. 78), and `sp-519-106-5-q5`, Saha-Prakash Table 3 publishes `A_d` (`880`, `512`, `2180`), which both engines reproduce verbatim. For `hlammiv-319-24-5-q7`, the upstream `p7_m3_scores_2026-10-26.json` file publishes the punctures, `(n, k, d) = (319, 24, 5)`, and per-output average `L_5 = 138` (reproduced verbatim from 276 canonical weight-5 words with 2 nonzero logical components each: `(276 * 6 * 2) / 24 = 138`), while `A_5 = 1656` is our Phase 3 dual-engine full-weight census.

## Prior Art & Honest Scope

Prior-art snapshot verified on `2026-12-06` (see `data/msd/qudit_phase3/prior_art.json`):

- **Tanay Saha and Shiroman Prakash** (`arXiv:2510.10852v1`, Phys. Rev. A 113, 042405 (2026)): unit-charge punctured Reed-Muller Table 3 baselines `[[206, 37, 4]]_3` (`A_4 = 880`, `gamma ~ 1.24`), `[[112, 13, 3]]_5` (`A_3 = 512`, Appendix C Eq. 78), and `[[519, 106, 5]]_5` (`A_5 = 2180`, `gamma ~ 0.99`), plus Table 2 explicit finite-block Manhattan qutrit code `[[1852445880782154, 574308069687, 3510]]_3` (`n ~ 1.85e15`, `d * k = 2015821324601370 > n`, proving finite-block `gamma < 1`).
- **Shiroman Prakash and Tanay Saha** (`arXiv:2403.06228v3`, Quantum 9, 1768 (2025)): [[9m - k, k, 2]]_3 for positive integers m and k <= 3m - 2; at m = 8, [[50, 22, 2]]_3 achieves gamma = log_2(50/22) = 1.184424571... (~1.184425 rounded to six decimals) and approaches 1 from above as m -> infinity at fixed distance d = 2.
- **Louis Golowich and Venkatesan Guruswami** (`arXiv:2408.09254`): Asymptotically good quantum codes with transversal non-Clifford gates (constant rate and linear distance as n -> infinity, complementary to explicit finite-block punctured Reed-Muller factories).
- **Shiroman Prakash** (`arXiv:2612.00419v1`): Asymptotically good qutrit CSS codes via algebraic geometry codes over F_81 mapped by an F_3-linear map phi: F_81 -> F_3^9, achieving rate R and relative Z-distance delta_Z >= 1/54 - 5R/12 (constant overhead gamma -> 0 asymptotically as n -> infinity; asymptotic construction rather than an explicit small finite-block punctured RM factory).
- **`hlammiv/qudit_msd_search`** (commit `2e8f6dcd2c46`): unit-charge baselines `[[206, 37, 4]]_3` (`gamma ~ 1.239`), `[[519, 106, 5]]_5` (`gamma ~ 0.987`), `[[319, 24, 5]]_7` (`gamma ~ 1.6075`), and `[[2093, 308, 5]]_7` (`gamma ~ 1.1906`). QUTRIT_PARETO.md states a sublogarithmic (gamma < 1) qutrit code is out of reach at small sizes, citing analytic Manhattan crossover n >= 10^8.
- **Phase 1 (`main` @ `0e6287e5`)**: certified `[[204, 39, 4]]_3` (`gamma` `1.193511`) and `[[526, 99, 7]]_5` (`gamma` `0.858303`).

### Scope Boundaries

1. **Compact finite-block vs. large finite-block and asymptotic constructions (`p = 3`)**: Saha-Prakash (`arXiv:2510.10852v1` Table 2) already exhibits an explicit finite-block Manhattan punctured RM qutrit code `[[1852445880782154, 574308069687, 3510]]_3` (`n ~ 1.85e15`, exact integer proof `d * k = 2015821324601370 > n`) achieving `gamma < 1`, and Prakash (`arXiv:2612.00419v1`) establishes an asymptotic family of algebraic-geometry qutrit triorthogonal codes over `F_81` mapped to `F_3^9` with rate-distance trade-off `delta_Z >= 1/54 - 5R/12` (constant overhead asymptotically). Separately, `hlammiv/qudit_msd_search` (`QUTRIT_PARETO.md`) cites an analytic Manhattan crossover `n >= 10^8` for sub-1.00 punctured RM qutrits. The `RM_3(5, 8)` code `q3-5699-862-7` (`[[5699, 862, >=7]]_3`) certified here is an explicit, compact `n = 5,699` finite-block sub-1.00 qutrit factory (roughly 11 orders of magnitude shorter than Saha-Prakash Table 2's Manhattan code, with dual-engine exact `d >= 7` and exact integer-proved `gamma < 1`), with no competing explicit single-species `gamma < 1` qutrit code found at `n <= 5,699` in checked sources through `2026-12-06`.
2. **Unit-charge vs. multi-species weighted codes (`p = 7`)**: All codes in this note are unit-charge punctured Reed-Muller triorthogonal codes (`G_1` columns on `S` equal `I_k`, standard single-species magic-state distillation with equal phase weight). Multi-species weighted sphere-charge supports on `F_7^4` reported in `hlammiv/qudit_msd_search` (requiring `U, U^2, U^3` raw input species, reaching `[[1745, 271, 7]]_7` at `gamma = 0.957` or `U`-count exponent `1.35` when only raw `U` is available) belong to a different resource model; among single-species unit-charge `p = 7` factories, our `RM_7(7, 4)` code breaks below `1.10`, beating the `[[2093, 308, 5]]_7` (`gamma ~ 1.1906`) unit-charge benchmark.
3. **Exact distance vs. certified lower bound + witness**: Whenever exact enumeration reaches `w = d`, `distance_exact` is `true` and `d_lower == d_upper == d`. For large high-distance codes (`RM_3(5, 8)` `n = 5699` and `RM_7(7, 4)` `n = 2100`), both engines exhaustively certify `d >= d_lower` (zero words of weight `<= d_lower - 1`), and an explicit verified logical witness `v` (`G_0 v = 0, G_1 v != 0`) of weight `d_upper` provides the upper bound `d <= d_upper`. Because `gamma = ln(n/k)/ln(d)` is strictly decreasing in `d`, certifying `d >= d_lower` rigorously proves `gamma <= ln(n/k)/ln(d_lower)`.

## Symmetry Reduction, Obstructions & Negative Controls

- **Eigenspace rank obstruction (`-I in G`)**: Whenever `-I in G <= GL(m, p)` for odd `p`, `RM_p(r, m)` splits into even- and odd-degree eigenspaces. For any `G`-invariant puncture set `S` with full column rank (`rank(RM_p(r, m)|_S) = |S|`), decomposing `S` into `t` two-point orbits and `e in {0, 1}` fixed points forces `t <= dim_odd` and `t + e <= dim_even`, capping `|S| <= 2 * min(dim_even, dim_odd) + 1` (e.g., `<= 607` on `RM_3(5, 8)`, `<= 169` on `RM_3(4, 7)`, `<= 93` on `RM_5(5, 4)`, `<= 261` on `RM_7(7, 4)`). Choosing zero-defect subgroups avoiding `-I` (such as `C_41 x| C_8` on `F_3^8`, `C_7 x| C_3` on `F_3^7`, `C_3 x| C_2` and twisted affine `C_5 x| C_2` with no common fixed point (fixed-point-free translation action) on `F_5^4`, and `C_25 x| C_4` on `F_7^4`) removes this obstruction.
- **Zero-self-match orbit split**: For `w = 6` (`3 + 3` MITM) with `G`-orbits on `K`, splitting codewords into Case 1 (at least one non-leader coordinate, excluding leaders from the first RHS index) and Case 2 (at least four distinct orbit leaders paired against `B_2`) preserves 100% completeness while eliminating all trivial `LHS == RHS` self-matches.
- **Thread-creation fault injection**: Preloading `scripts/qudit_msd_phase3/fail_pthread.c` (forcing `pthread_create -> EAGAIN`) causes both `engine_hash` and `engine_sort` to exit nonzero with no `RESULT` line (`fail_closed = True`).
- **Symmetry tamper & non-coplanar controls**: Tampering a group generator so it fails to preserve `S` or `rowspace(G_0)` causes both C engines to abort with nonzero status and no `RESULT` line (`all_rejected = True`). Additional negative controls in `data/msd/qudit_phase3/controls.json` document non-coplanar low-weight words missed by affine-plane heuristics alone, confirming why exact dual-engine certification is indispensable.

## Exact Integer Proofs of Headline Inequalities

Every headline bound `gamma = ln(n/k)/ln(d) < a/b` is equivalent to the exact integer inequality `n^b < d^a * k^b`:

- `q3-1953-234-6` (`[[1953, 234, 6]]_3`): `1953^1000000 < 6^1184424 * 234^1000000` (`gamma < 1.184424`).
- `q3-5699-862-7` (`[[5699, 862, >=7]]_3`): `5699 < 7 * 862 = 6034` (`gamma < 1`); `5699^1000000 < 7^1184424 * 862^1000000` (`gamma < 1.184424`).
- `q5-535-90-8` (`[[535, 90, 8]]_5`): `535 < 8 * 90 = 720` (`gamma < 1`).
- `q5-532-93-8` (`[[532, 93, 8]]_5`): `532 < 8 * 93 = 744` (`gamma < 1`); `532^100 < 8^84 * 93^100` (`gamma < 0.84`).
- `q7-2100-301-6` (`[[2100, 301, >=6]]_7`): `2100^100 < 6^120 * 301^100` (`gamma < 1.20`).

## Reproduction

```bash
uv run --python 3.12 python scripts/qudit_msd_phase3/certify.py check
uv run --python 3.12 python scripts/qudit_msd_phase3/certify.py fault
uv run --python 3.12 python scripts/qudit_msd_phase3/note.py --check
nice -n 15 uv run --python 3.12 pytest -v -W error tests/test_qudit_msd_phase3.py
```
