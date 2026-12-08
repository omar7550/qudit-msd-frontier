# Qudit Punctured Reed-Muller Magic-State Distillation Frontier

Dual-engine exact-certified punctured Reed-Muller triorthogonal magic-state distillation (MSD) codes over $\mathbb{F}_5$ (ququints) and $\mathbb{F}_3$ (qutrits), together with exact reproductions of published comparison codes, negative controls, and standalone C11 + Python verification tooling.

## Headline Certified Codes (11 New Punctured RM Codes)

All 11 distances $d = d_Z = d(G_0^\perp)$ are certified exactly by two independently written C11 meet-in-the-middle engines (`scripts/qudit_msd/engine_hash.c` and `scripts/qudit_msd/engine_sort.c`, compiled with `-std=c11 -O3 -Wall -Wextra -Werror -fsanitize=undefined -fno-sanitize-recover=all -pthread`) plus exact integer $\mathbb{F}_p$ checks in Python (`src/qc_lab/msd/qudit_rm.py`). Overhead exponents $\gamma = \ln(n/k) / \ln(d)$ are computed via certified rational enclosures (`qc_lab.msd_uuv.gamma_interval`).

### Ququints ($p = 5$: $\mathrm{RM}_5(5, 4)$ and $\mathrm{RM}_5(3, 3)$)

| Certificate | Code | Space | $\gamma$ (exact lower) | $\gamma \le$ | $A_d$ | $d_X \ge$ | Largest prior published $k$ at $d \ge d_{\text{code}}$ (same space) |
|---|---|---|---:|---:|---:|---:|---:|
| `q5-526-99-7` | `[[526, 99, 7]]_5` | `RM_5(5,4)` | `0.8583034...` | `0.8584` | `5,700` | `7` | `15` |
| `q5-527-98-7` | `[[527, 98, 7]]_5` | `RM_5(5,4)` | `0.8644967...` | `0.8645` | not counted (enum $\le 6$) | `7` | `15` |
| `q5-522-103-6` | `[[522, 103, 6]]_5` | `RM_5(5,4)` | `0.9057792...` | `0.9058` | `6,620` | `6` | `35` |
| `q5-525-100-6` | `[[525, 100, 6]]_5` | `RM_5(5,4)` | `0.9254747...` | `0.9255` | `188` | `6` | `35` |
| `q5-518-107-5-a` | `[[518, 107, 5]]_5` | `RM_5(5,4)` | `0.9799361...` | `0.9800` | `10,332` | `5` | `106` |
| `q5-518-107-5-b` | `[[518, 107, 5]]_5` | `RM_5(5,4)` | `0.9799361...` | `0.9800` | `10,124` | `5` | `106` |
| `q5-111-14-3` | `[[111, 14, 3]]_5` | `RM_5(3,3)` | `1.8846256...` | `1.8847` | `1,080` | `36` | `13` |

### Qutrits ($p = 3$: $\mathrm{RM}_3(3, 5)$)

| Certificate | Code | Space | $\gamma$ (exact lower) | $\gamma \le$ | $A_d$ | $d_X \ge$ | Largest prior published $k$ at $d \ge d_{\text{code}}$ (same space) |
|---|---|---|---:|---:|---:|---:|---:|
| `q3-212-31-5` | `[[212, 31, 5]]_3` | `RM_3(3,5)` | `1.1945779...` | `1.1946` | `2,184` | `23` | `28` |
| `q3-204-39-4` | `[[204, 39, 4]]_3` | `RM_3(3,5)` | `1.1935115...` | `1.1936` | `2,964` | `15` | `37` |
| `q3-205-38-4` | `[[205, 38, 4]]_3` | `RM_3(3,5)` | `1.2157762...` | `1.2158` | `1,706` | `16` | `37` |
| `q3-199-44-3` | `[[199, 44, 3]]_3` | `RM_3(3,5)` | `1.3736558...` | `1.3737` | `4,770` | `10` | `43` |

Full parameter details, baseline reproductions (matching all 6 Table 3 codes of Saha-Prakash and the repository `[[519, 106, 5]]_5` set), negative controls, and puncture sets are documented in [`docs/qudit_msd_q5_q3_frontier_note.pdf`](docs/qudit_msd_q5_q3_frontier_note.pdf) and stored as machine-checkable JSON certificates under [`data/msd/qudit_q5_q3/`](data/msd/qudit_q5_q3/).

## Literature Attribution and Exact Scope

The triorthogonal punctured Reed-Muller construction, distance convention $d = d(G_0^\perp)$, and finite-length comparison codes are due to:

- Tanay Saha and Shiroman Prakash, *"Sublogarithmic Distillation in all Prime Dimensions using Punctured Reed-Muller Codes"*, `arXiv:2510.10852v1` / *Phys. Rev. A* **113**, 042405 (2026).
- `hlammiv/qudit_msd_search` (commit `2e8f6dcd`, 2026-12-03), which re-implements and extends that framework.

Both sources are credited for the construction and comparison benchmarks; only the 11 puncture sets above are new. Claims are scoped strictly as follows:

- **Ququints ($p = 5$):** `[[526, 99, 7]]_5` ($\gamma = 0.8583034\ldots$, rational enclosure $[0.858303433698, 0.858303433699]$) is the lowest yield exponent $\gamma$ we found among published $p = 5$ triorthogonal MSD codes with $n \le 625$. Relative to the prior best $p = 5$ finite-length code `[[519, 106, 5]]_5` ($\gamma \approx 0.98697$), this lowers $\gamma$ by $-0.12867$ while increasing distance by $+2$, and we found no prior $p = 5$ code with $\gamma < 0.98697$ through $n = 10^4$. We explicitly note that asymptotic families achieve lower $\gamma$ at much larger block lengths: Saha-Prakash's analytic Manhattan puncturing scheme reaches $\gamma \approx 0.9796$ around $n \sim 1.52 \times 10^{11}$ and $\gamma \approx 0.8351$ at $m = 28$ ($n \sim 3.72 \times 10^{19}$), while Golowich-Guruswami (`arXiv:2408.09254`) achieves $\gamma \to 0$ asymptotically.
- **Qutrits ($p = 3$):** Improvements are scoped strictly to punctured $\mathrm{RM}_3(3, 5)$ codes at $d_Z \in \{3, 4, 5\}$ (increasing $k$ from $28 \to 31$ at $d = 5$, $37 \to 39$ at $d = 4$, and $43 \to 44$ at $d = 3$). They do **not** have the lowest $\gamma$ among all published qutrit triorthogonal codes of comparable length: Prakash and Saha's distance-2 family (*Quantum* **9**, 1768; `arXiv:2403.06228v3`) achieves lower $\gamma$ from $m = 8$ onward (`[[50, 22, 2]]_3`, $\gamma \approx 1.1844$), and Prakash's asymptotic algebraic-geometry family (`arXiv:2612.00419v1`) achieves lower exponents asymptotically.
- **No optimality claim:** Neither $k$ at a given distance nor $\gamma$ is claimed to be optimal. Exact $X$ distances are not computed; only the rigorous lower bound $d_X \ge \max(d_Z, d(\mathrm{RM}_p(r, m)) - k)$ is reported.

## Verification

### Requirements

- Linux / POSIX environment with `gcc` (C11, UBSan, pthreads), `sha256sum`, and `uv` (Python 3.12+).

### One-Command Verification

```bash
./verify.sh
```

`./verify.sh` runs four gates in sequence (`set -euo pipefail`):

1. `sha256sum -c CHECKSUMS` across all tracked repository files (excluding `CHECKSUMS` itself).
2. `uv run python scripts/qudit_msd/certify.py check` — recomputes all exact $\mathbb{F}_p$ ranks, full space and punctured triorthogonality sums, stored minimum-weight logical witnesses, digests, and rational $\gamma$ enclosures for all 19 certificates (11 new codes, 7 published baselines, 1 negative control).
3. `uv run python scripts/qudit_msd/note.py --check` — confirms `docs/qudit_msd_q5_q3_frontier_note.pdf` and `data/msd/qudit_q5_q3/summary.json` match deterministic generation from the JSON certificates verbatim.
4. `uv run pytest -v -W error tests/test_qudit_msd_q5_q3.py` — executes all 31 tests, including compiling both UBSan C11 engines from source, live dual-engine replays of published Table 3 baselines and `[[518, 107, 5]]_5`, `LD_PRELOAD` `pthread_create` `EAGAIN` fail-closed fault injection (`fail_pthread.c`) on both engines, malformed-input rejection, and random brute-force differential testing over $\mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$.

### Live Replay Timing Notes for `[[526, 99, 7]]_5`

- **Exact distance $d_Z = 7$ (`A_1..A_6 = 0` + explicit weight-7 witnesses):** Replays live in roughly **~40 seconds** on both engines (enumerating up to weight 6 proves $A_1 = \dots = A_6 = 0$, while any stored weight-7 word in `data/msd/qudit_q5_q3/certificates/q5-526-99-7.json` is verified directly in Python as a nontrivial logical operator).
- **Full weight-7 enumeration ($A_7 = 5,700$, 1,425 projective words):** Exhaustively scanning the weight-7 meet-in-the-middle space across ~202.2B combinations takes approximately **64–80 minutes per engine** at 3 threads (`nice -n 15`):

```bash
# Fast replay of four representative small codes (seconds)
uv run python scripts/qudit_msd/certify.py check --replay --only sp-112-13-3-q5 sp-206-37-4-q3 q5-111-14-3 q3-205-38-4

# Full dual-engine replay of all 19 certificates (includes ~64-80 min/engine for q5-526-99-7)
uv run python scripts/qudit_msd/certify.py check --replay
```

## Repository Layout

- `src/qc_lab/msd/qudit_rm.py` — exact integer $\mathbb{F}_p$ Reed-Muller generator, triorthogonality verifier, puncturing, and Python meet-in-the-middle reference.
- `src/qc_lab/msd_uuv.py` — exact rational logarithm and $\gamma$ interval enclosures (`fractions.Fraction`).
- `scripts/qudit_msd/engine_hash.c`, `scripts/qudit_msd/engine_sort.c` — two independent C11 exact meet-in-the-middle dual-weight enumerators.
- `scripts/qudit_msd/fail_pthread.c` — `LD_PRELOAD` `EAGAIN` shim verifying fail-closed thread error handling.
- `scripts/qudit_msd/certify.py` — certificate builder, verifier, replay harness, and fault-injection runner.
- `scripts/qudit_msd/note.py` — deterministic generator and checker for the summary JSON and technical note.
- `scripts/qudit_msd/search_frontier.py` — heuristic puncture-set search tool (search output is never used as evidence).
- `data/msd/qudit_q5_q3/` — 19 JSON certificates (`certificates/`), `inputs.json`, `prior_art.json`, `controls.json`, and `summary.json`.
- `docs/qudit_msd_q5_q3_frontier_note.pdf` — full technical note generated from the certificates.
- `tests/test_qudit_msd_q5_q3.py` — 31-test verification suite.
- `CHECKSUMS` — SHA-256 manifest of all tracked files (sorted with `LC_ALL=C`).

## License

MIT License — see [`LICENSE`](LICENSE).

## Phase 2 Frontier Extension (10 New Codes Across $p \in \{5, 7, 11, 13\}$)

Phase 2 extends the dual-engine exact-certified punctured Reed-Muller frontier across `RM_5(5,4)`, `RM_7(5,3)`, `RM_11(6,2)`, and `RM_13(7,2)` with **10 new unit-charge codes** (all strictly undominated by prior published same-space codes; within the Phase 2 batch, `[[142,27,5]]_13` dominates `[[143,26,5]]_13` and `[[147,22,6]]_13` dominates `[[148,21,6]]_13`), plus 5 baseline reproductions and 1 failing candidate control:

| Certificate | Code | Space | $\gamma$ (exact lower) | $\gamma \le$ | $A_d$ | $d_X \ge$ |
|---|---|---|---:|---:|---:|---:|
| `q5-525-100-7` | `[[525, 100, 7]]_5` | `RM_5(5,4)` | `0.852160...` | `0.8522` | not counted (enum $\le 6$) | `7` |
| `q7-313-30-5` | `[[313, 30, 5]]_7` | `RM_7(5,3)` | `1.457034...` | `1.4571` | `2,826` | `68` |
| `q7-296-47-4` | `[[296, 47, 4]]_7` | `RM_7(5,3)` | `1.327432...` | `1.3275` | `11,352` | `51` |
| `q11-109-12-6` | `[[109, 12, 6]]_11` | `RM_11(6,2)` | `1.231438...` | `1.2315` | `75,960` | `43` |
| `q11-102-19-5` | `[[102, 19, 5]]_11` | `RM_11(6,2)` | `1.044174...` | `1.0442` | `30,140` | `36` |
| `q13-155-14-7` | `[[155, 14, 7]]_13` | `RM_13(7,2)` | `1.235600...` | `1.2357` | not counted (enum $\le 6$) | `64` |
| `q13-147-22-6` | `[[147, 22, 6]]_13` | `RM_13(7,2)` | `1.060069...` | `1.0601` | `153,732` | `56` |
| `q13-148-21-6` | `[[148, 21, 6]]_13` | `RM_13(7,2)` | `1.089816...` | `1.0899` | `141,120` | `57` |
| `q13-142-27-5` | `[[142, 27, 5]]_13` | `RM_13(7,2)` | `1.031409...` | `1.0315` | `57,144` | `51` |
| `q13-143-26-5` | `[[143, 26, 5]]_13` | `RM_13(7,2)` | `1.059219...` | `1.0593` | `44,952` | `52` |

See [`docs/qudit_msd_phase2_note.pdf`](docs/qudit_msd_phase2_note.pdf) for the complete Phase 2 technical note, oval-ceiling proof ($k \le p + 1$ at $d = r$ for odd $p$), baseline reproductions, and scope notes.

## Phase 3 Frontier Extension (Symmetry-Reduced Sub-1.00 Qutrit, Sub-0.84 Ququint, Sub-1.09 Septenary)

Phase 3 certifies **5 new symmetry-reduced punctured Reed-Muller triorthogonal factories** across $p \in \{3, 5, 7\}$ (plus 4 verbatim published baselines):

| Certificate | Code | Space | Distance Cert | $\gamma \le$ | Symmetry |
|---|---|---|---|---:|---|
| `q3-5699-862-7` | `[[5699, 862, >=7]]_3` | `RM_3(5,8)` | $7 \le d \le 10$ | `0.9707` ($< 1.00$) | $C_{41} \rtimes C_8$ (order 328) |
| `q3-1953-234-6` | `[[1953, 234, 6]]_3` | `RM_3(4,7)` | exact $d = 6$ | `1.1842` | affine symmetry |
| `q5-532-93-8` | `[[532, 93, 8]]_5` | `RM_5(5,4)` | exact $d = 8$ | `0.8388` ($< 0.84$) | twisted affine $C_5 \rtimes C_2$ |
| `q5-535-90-8` | `[[535, 90, 8]]_5` | `RM_5(5,4)` | exact $d = 8$ | `0.8572` | twisted affine $C_5 \rtimes C_2$ |
| `q7-2100-301-6` | `[[2100, 301, >=6]]_7` | `RM_7(7,4)` | $6 \le d \le 9$ | `1.0842` | $C_{25} \rtimes C_4$ (order 100) |

Note on scope: `[[5699, 862, >=7]]_3` is an explicit compact $n = 5,699$ finite-block sub-1.00 qutrit factory (roughly 11 orders of magnitude shorter than Saha-Prakash `arXiv:2510.10852v1` Table 2's explicit $n \approx 1.85 \times 10^{15}$ Manhattan code `[[1852445880782154, 574308069687, 3510]]_3`). See [`docs/qudit_msd_phase3_note.pdf`](docs/qudit_msd_phase3_note.pdf) for full details.

## Phase 4 Frontier Extension (Finite-Block Sub-1.00 Across All Primes $p \in \{5, 7, 11, 13\}$)

Phase 4 certifies **4 new symmetry-reduced unit-charge punctured Reed-Muller triorthogonal factories achieving $\gamma < 1$ across every prime $p \in \{5, 7, 11, 13\}$** (plus 4 verbatim published baselines, one per prime), verified independently by two strict ISO C11 (`-std=c11 -pedantic-errors -fsanitize=undefined`) exact engines (`scripts/qudit_msd_phase4/engine_hash.c` and `scripts/qudit_msd_phase4/engine_sort.c`):

| Certificate | Code | Space | Distance Cert | $\gamma$ (12-dec upper) | Symmetry |
|---|---|---|---|---:|---|
| `q5-531-94-8` | `[[531, 94, 8]]_5` | `RM_5(5,4)` | exact $d = 8$ | `0.832659733043` ($< 0.84$) | $C_3 \rtimes C_2$ (order 6) |
| `q7-2100-301-7` | `[[2100, 301, >=7]]_7` | `RM_7(7,4)` | $7 \le d \le 10$ | `<= 0.998289854188` ($< 1.00$) | $C_{25} \rtimes C_4$ (order 100) |
| `q11-1127-204-6` | `[[1127, 204, 6]]_11` | `RM_11(9,3)` | exact $d = 6$ | `0.953919624565` ($< 0.954$) | $C_7 \rtimes C_3$ (order 21) |
| `q13-1860-337-6` | `[[1860, 337, 6]]_13` | `RM_13(11,3)` | exact $d = 6$ | `0.953391828364` ($< 0.954$) | $(C_4 \times C_4) \rtimes C_3$ (order 48) |

Scope summary: `[[2100, 301, >=7]]_7` is the first compact ($n \le 2,100$, $m = 4$) single-species unit-charge sub-1.00 factory at $p = 7$ ($45.9\text{M}\times$ shorter than Saha & Prakash Theorem 5 Table 2's $m = 13$ factory `[[96448935471, 440074936, 231]]_7`); `[[1127, 204, 6]]_11` and `[[1860, 337, 6]]_13` achieve $\gamma < 0.954$ in compact $m = 3$ blocks ($11.83\times$ and $14.13\times$ shorter than the published $m = 4$ level-set codes `n = 13,332` and `n = 26,287`, with `q13-1860-337-6` tightening the certified upper bound relative to `[[26287, 2274, >=13]]_13` at $d_{\text{lower}} = 13$). See [`docs/qudit_msd_phase4_note.pdf`](docs/qudit_msd_phase4_note.pdf) for full details.

## Phase 5 Frontier Extension (Compact $m = 2$, $n \le 400$ Sub-0.80 & Sub-0.79 Exact $d = 7$ Factories at $p \in \{17, 19\}$)

Phase 5 closes the previously uncertified compact $m = 2$ ($n \le 400$) single-species unit-charge frontier at $p \in \{17, 19\}$ with **5 new dual-engine exact-certified $d = 7$ factories** across four distinct scalar-free affine symmetry families (plus 4 verbatim published baselines over $p \in \{3, 5, 11, 13\}$ with zero symmetry reduction), independently verified by two source-staged C11+UBSan engines (`scripts/qudit_msd_phase5_engine_hash.c` and `scripts/qudit_msd_phase5_engine_sort.c`):

| Certificate | Code | Space | Distance Cert | $d_X \ge$ | $\gamma$ (12-dec upper) | Symmetry |
|---|---|---|---|---:|---:|---|
| `q19-297-64-7` | `[[297, 64, 7]]_19` | `RM_19(11,2)` | exact $d = 7$ | `88` | `0.788756385380` ($< 0.79$) | `diag(g^2, g^4)_C9` (order 9) |
| `q19-298-63-7-c9` | `[[298, 63, 7]]_19` | `RM_19(11,2)` | exact $d = 7$ | `89` | `0.798576830934` ($< 0.80$) | `diag(g^2, g^4)_C9` (order 9) |
| `q19-298-63-7-hyp` | `[[298, 63, 7]]_19` | `RM_19(11,2)` | exact $d = 7$ | `89` | `0.798576830934` ($< 0.80$) | `diag(g^2, g^16)_C9` (order 9) |
| `q17-238-51-7` | `[[238, 51, 7]]_17` | `RM_17(10,2)` | exact $d = 7$ | `68` | `0.791632153055` ($< 0.80$) | $C_3 \rtimes C_2$ (order 6) |
| `q17-240-49-7` | `[[240, 49, 7]]_17` | `RM_17(10,2)` | exact $d = 7$ | `70` | `0.816491257833` | `diag(g, g^6)_C16` (order 16) |

Scope summary: All 5 codes strictly beat the published compact $m = 2$ unit-charge records (`[[237, 52, 6]]_17` at `0.846551` and `[[296, 65, 6]]_19` at `0.846080`), with four of the five breaking cleanly below `0.80` (reaching `0.788756385380 < 0.79` at $p = 19$ and `0.791632153055 < 0.80` at $p = 17$) at $>300\times$ smaller block length than $m = 4$ level-set codes (`n = 78,455` and `n = 123,284`). See [`docs/qudit_msd_phase5_note.pdf`](docs/qudit_msd_phase5_note.pdf) for full details.
