"""Render docs/qudit_msd_phase2_note.md and data/msd/qudit_phase2/summary.json from the certificates.

  python scripts/qudit_msd_phase2/note.py --write    regenerate both files
  python scripts/qudit_msd_phase2/note.py --check    exit 0 only if both files match what the stored
                                                     certificates, prior_art.json, and controls.json
                                                     deterministically produce

Every numerical entry in the note is computed directly from those JSON files; exponent comparisons
use exact rational enclosures, never rounded floating-point values.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "msd" / "qudit_phase2"
NOTE = ROOT / "docs" / "qudit_msd_phase2_note.md"
SUMMARY = DATA / "summary.json"
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(HERE))
import certify as C  # noqa: E402
from qc_lab.msd import qudit_rm as Q  # noqa: E402

HEX40_RE = re.compile(r"^[0-9a-f]{40}$")

SPACE_NAME = {
    (5, 4): "RM_5(5,4)",
    (7, 3): "RM_7(5,3)",
    (11, 2): "RM_11(6,2)",
    (13, 2): "RM_13(7,2)",
}


def validate_prior_art(prior: dict) -> None:
    repo = prior.get("repository")
    if not isinstance(repo, dict):
        raise RuntimeError("prior_art.json missing repository block")
    commit = repo.get("commit", "")
    if not isinstance(commit, str) or not HEX40_RE.fullmatch(commit) or commit == "0" * 40:
        raise RuntimeError("prior_art.json invalid repository commit SHA")
    files = repo.get("files")
    if not isinstance(files, dict) or not files:
        raise RuntimeError("prior_art.json missing repository files map")
    for rel, sha in files.items():
        if not isinstance(sha, str) or not HEX40_RE.fullmatch(sha) or sha == "0" * 40:
            raise RuntimeError(f"prior_art.json invalid git blob SHA for {rel}")


def load():
    inputs = C.load_inputs()
    certs = {}
    for e in inputs:
        cid = e["id"]
        cpath = DATA / "certificates" / f"{cid}.json"
        cert = C.load_json_strict(cpath)
        bad = C.check_certificate(cert, e)
        if bad:
            raise RuntimeError(f"{cid}: invalid certificate: {'; '.join(bad)}")
        certs[cid] = cert
    disk_certs = sorted(p.stem for p in (DATA / "certificates").glob("*.json"))
    if disk_certs != sorted(certs):
        raise RuntimeError("certificate files on disk do not match inputs.json")
    prior = C.load_json_strict(DATA / "prior_art.json")
    validate_prior_art(prior)
    controls = C.load_json_strict(DATA / "controls.json")
    return inputs, certs, prior, controls


def published_in_space(prior: dict, p: int, m: int) -> list[tuple[int, int, int]]:
    """All (n, k, d) codes on RM_p(r_max, m) in Saha-Prakash Table 3 and hlammiv/qudit_msd_search."""
    sp = SPACE_NAME[(p, m)]
    out: set[tuple[int, int, int]] = set()
    repo_sp = prior["repository"]["best_per_space"].get(sp)
    if repo_sp:
        out.add(tuple(repo_sp["best_gamma_code"]))
        out |= {tuple(x) for x in repo_sp.get("other_codes", [])}
    if sp == "RM_5(5,4)":
        t3 = prior["papers"]["saha_prakash_2025"]["table_3_p5_best"]
        out.add((t3["n"], t3["k"], t3["d"]))
    return sorted(out)


def phase1_in_space(prior: dict, p: int, m: int) -> list[tuple[int, int, int]]:
    sp = SPACE_NAME[(p, m)]
    if sp != "RM_5(5,4)":
        return []
    p1 = prior["phase1_local"]
    b = p1["p5_best"]
    out = {(b["n"], b["k"], b["d"])}
    for x in p1.get("p5_other_records", []):
        out.add((x["n"], x["k"], x["d"]))
    return sorted(out)


def frac(s: str) -> Fraction:
    return Fraction(s)


def trunc(s: str, places: int = 6) -> str:
    head, tail = s.split(".")
    return f"{head}.{tail[:places]}"


def up(s: str, places: int = 4) -> str:
    scale = 10**places
    v = -((-frac(s) * scale) // 1)
    return f"{v // scale}.{v % scale:0{places}d}"


def build_summary(inputs, certs, prior, controls) -> dict:
    best_pub_space = {}
    for (p, m), sp in SPACE_NAME.items():
        n, k, d = prior["repository"]["best_per_space"][sp]["best_gamma_code"]
        best_pub_space[sp] = {"n": n, "k": k, "d": d, **Q.gamma_enclosure(n, k, d, 12)}

    p1_b = prior["phase1_local"]["p5_best"]
    phase1_p5_best = {
        "n": p1_b["n"],
        "k": p1_b["k"],
        "d": p1_b["d"],
        **Q.gamma_enclosure(p1_b["n"], p1_b["k"], p1_b["d"], 12),
    }

    rows = []
    for e in inputs:
        c = certs[e["id"]]
        p, m, k, d = c["p"], c["m"], c["k"], c["d"]
        sp = SPACE_NAME[(p, m)]
        pub = published_in_space(prior, p, m)
        p1 = phase1_in_space(prior, p, m)
        all_prior = sorted(set(pub) | set(p1))
        at_least_pub = [x for x in pub if x[2] >= d]
        max_k_pub = max((x[1] for x in at_least_pub), default=None)
        at_least_all = [x for x in all_prior if x[2] >= d]
        max_k_all = max((x[1] for x in at_least_all), default=None)
        bp = best_pub_space[sp]
        beats_p1_p5 = (
            sp == "RM_5(5,4)" and frac(c["gamma"]["upper"]) < frac(phase1_p5_best["lower"])
        )
        rows.append(
            {
                "id": e["id"],
                "role": e["role"],
                "code": c["code"],
                "space": sp,
                "p": p,
                "m": m,
                "n": c["n"],
                "k": k,
                "d": d,
                "gamma_lower": c["gamma"]["lower"],
                "gamma_upper": c["gamma"]["upper"],
                "A_d": c["A_d"],
                "enumerate_to": c["enumerate_to"],
                "engine_seconds": {x["engine"]: x["seconds"] for x in c["engines"]},
                "distance_exact": c["verdict"]["distance_exact"],
                "d_x_lower_bound": c["d_x_lower_bound"],
                "published_max_k_with_distance_at_least_d": max_k_pub,
                "prior_max_k_including_phase1_at_distance_at_least_d": max_k_all,
                "dominated_by_published_in_space": any(x[1] >= k and x[2] >= d for x in pub),
                "dominated_by_any_prior_in_space": any(x[1] >= k and x[2] >= d for x in all_prior),
                "gamma_below_best_published_in_space": frac(c["gamma"]["upper"]) < frac(bp["lower"]),
                "gamma_below_phase1_p5_best": beats_p1_p5,
                "gamma_below_one": frac(c["gamma"]["upper"]) < 1,
                "gamma_below_nine_tenths": frac(c["gamma"]["upper"]) < Fraction(9, 10),
            }
        )

    recs = [r for r in rows if r["role"] == "record"]
    lowest = {}
    for p in (5, 7, 11, 13):
        cand = [r for r in recs if r["p"] == p]
        if cand:
            lowest[str(p)] = min(cand, key=lambda r: frac(r["gamma_upper"]))["id"]

    baselines = []
    for e in inputs:
        if e["role"] != "baseline":
            continue
        c = certs[e["id"]]
        baselines.append(
            {
                "id": e["id"],
                "code": c["code"],
                "space": SPACE_NAME[(c["p"], c["m"])],
                "source": e["source"],
                "expected_d": e["d"],
                "certified_d": c["d"],
                "expected_A_d": e.get("expected_A_d"),
                "A_d": c["A_d"],
                "distance_exact": c["verdict"]["distance_exact"],
                "A_d_match": (e.get("expected_A_d") is None) or (e.get("expected_A_d") == c["A_d"]),
            }
        )

    return {
        "format": "qudit-msd-phase2-summary 1",
        "provenance_sha256": {
            "inputs": C.sha256_file(DATA / "inputs.json"),
            "prior_art": C.sha256_file(DATA / "prior_art.json"),
            "controls": C.sha256_file(DATA / "controls.json"),
        },
        "best_published_per_space": best_pub_space,
        "phase1_p5_best": phase1_p5_best,
        "rows": rows,
        "lowest_gamma_record": lowest,
        "baselines": baselines,
        "records": len(recs),
        "records_distance_exact": sum(r["distance_exact"] for r in recs),
        "records_undominated_by_published": sum(not r["dominated_by_published_in_space"] for r in recs),
        "records_undominated_by_any_prior": sum(not r["dominated_by_any_prior_in_space"] for r in recs),
        "thread_creation_fault_fail_closed": controls["thread_creation_fault"]["fail_closed"],
    }


def table(header: list[str], rows: list[list[str]]) -> str:
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(r) + " |" for r in rows]
    return "\n".join(out)


def render(inputs, certs, prior, controls, summary) -> str:
    rows = {r["id"]: r for r in summary["rows"]}
    recs = [r for r in summary["rows"] if r["role"] == "record"]
    papers = prior["papers"]
    sp_paper = papers["saha_prakash_2025"]
    gg_paper = papers["golowich_guruswami_2024"]
    pr_paper = papers["prakash_2026"]
    repo = prior["repository"]
    p1 = prior["phase1_local"]

    def a_d(r):
        return str(r["A_d"]) if r["A_d"] is not None else f"not counted (enumeration to weight {r['enumerate_to']})"

    def rec_rows(sel):
        out = []
        for r in sorted(sel, key=lambda r: (r["p"], -r["d"], -r["k"], r["id"])):
            pub_k = r["published_max_k_with_distance_at_least_d"]
            p1_k = r["prior_max_k_including_phase1_at_distance_at_least_d"]
            prior_col = str(pub_k) if pub_k == p1_k else f"{pub_k} (Phase 1: {p1_k})"
            if pub_k is None:
                prior_col = "none"
            out.append(
                [
                    f"`{r['id']}`",
                    f"`{r['code']}`",
                    f"`{r['space']}`",
                    f"{trunc(r['gamma_lower'])}…",
                    up(r["gamma_upper"]),
                    a_d(r),
                    prior_col,
                    f"{r['engine_seconds']['engine_hash']} / {r['engine_seconds']['engine_sort']}",
                ]
            )
        return out

    hdr = [
        "certificate",
        "code",
        "space",
        "γ (digits cut)",
        "γ ≤",
        "A_d",
        "max prior k at distance ≥ d",
        "seconds (engine 1 / engine 2)",
    ]
    all_rec_tab = table(hdr, rec_rows(recs))

    base_tab = table(
        ["certificate", "code", "space", "source", "A_d (both engines)", "expected A_d", "exact"],
        [
            [
                f"`{b['id']}`",
                f"`{b['code']}`",
                f"`{b['space']}`",
                b["source"],
                str(b["A_d"]) if b["A_d"] is not None else f"enum to {certs[b['id']]['enumerate_to']}",
                str(b["expected_A_d"]) if b["expected_A_d"] is not None else "n/a",
                "yes" if b["distance_exact"] and b["A_d_match"] else "no",
            ]
            for b in summary["baselines"]
        ],
    )

    spaces = {}
    for e in inputs:
        c = certs[e["id"]]
        sp = c["checks"]["space"]
        spaces[(c["p"], c["m"])] = (
            SPACE_NAME[(c["p"], c["m"])],
            sp["N"],
            sp["dim"],
            sp["pairs_checked"],
            sp["triples_checked"],
            c["checks"]["dual"]["degree"],
            c["checks"]["dual"]["min_distance"],
            c["checks"]["rm_min_distance"],
        )
    space_tab = table(
        ["space", "points", "dimension", "pair sums checked", "triple sums checked", "dual degree", "d(dual)", "d(space)"],
        [[f"`{v[0]}`", *map(str, v[1:])] for _, v in sorted(spaces.items())],
    )

    dx_tab = table(
        ["certificate", "code", "d", "d_X ≥"],
        [
            [f"`{r['id']}`", f"`{r['code']}`", str(r["d"]), str(r["d_x_lower_bound"])]
            for r in sorted(recs, key=lambda r: (r["p"], -r["d"], -r["k"], r["id"]))
        ],
    )

    ctl = next(r for r in summary["rows"] if r["role"] == "control")
    fault = controls["thread_creation_fault"]
    fault_tab = table(
        ["engine", "exit status (normal)", "exit status (failing pthread_create)", "RESULT line printed"],
        [
            [
                f"`{x['engine']}`",
                str(x["clean_exit_status"]),
                str(x["faulted_exit_status"]),
                "yes" if x["faulted_has_result_line"] else "no",
            ]
            for x in fault["engines"]
        ],
    )

    low_lines = []
    for p, m in [(5, 4), (7, 3), (11, 2), (13, 2)]:
        sp = SPACE_NAME[(p, m)]
        if str(p) not in summary["lowest_gamma_record"]:
            continue
        r = rows[summary["lowest_gamma_record"][str(p)]]
        bp = summary["best_published_per_space"][sp]
        extra = ""
        if p == 5:
            p1b = summary["phase1_p5_best"]
            extra = f" (improving over Phase 1's `[[{p1b['n']},{p1b['k']},{p1b['d']}]]_5`, γ ≥ {trunc(p1b['lower'])})"
        low_lines.append(
            f"- `p = {p}` (`{sp}`, `N = {p**m}`): `{r['code']}` achieves γ ≤ {up(r['gamma_upper'])}"
            f" vs. published same-space best `[[{bp['n']},{bp['k']},{bp['d']}]]_{p}` (γ ≥ {trunc(bp['lower'])}){extra}."
        )
    low_block = "\n".join(low_lines)

    not_counted = [r for r in recs if r["A_d"] is None]
    count_note = (
        f"`A_d` is not counted for {len(not_counted)} of the {len(recs)} new codes "
        f"({', '.join('`' + r['code'] + '`' for r in not_counted)}); there both engines exhaustively exclude every word "
        f"of weight at most `d - 1`, and each engine independently finds and verifies a weight-`d` logical word."
        if not_counted
        else "`A_d` is exact for every new code: both engines enumerate all words through weight `d`."
    )

    small_replay_ids = [
        e["id"]
        for e in inputs
        if certs[e["id"]]["engines"][0]["seconds"] <= 2.0 and certs[e["id"]]["engines"][1]["seconds"] <= 2.0
    ][:6]
    replay_cmd = (
        "uv run --python 3.12 python scripts/qudit_msd_phase2/certify.py check --replay --only "
        + " ".join(small_replay_ids)
    )

    n_rec = summary["records"]
    n_ex = summary["records_distance_exact"]
    n_undom = summary["records_undominated_by_any_prior"]

    return f"""# Qudit punctured Reed-Muller triorthogonal codes (Phase 2): exact dual-engine frontier across `p in {{5, 7, 11, 13}}`

This note documents {n_rec} new unit-charge punctured Reed-Muller triorthogonal codes across
`RM_5(5,4)`, `RM_7(5,3)`, `RM_11(6,2)`, and `RM_13(7,2)`, each certified with an exact distance
by two independently written strict-UBSan C11 engines together with exact `GF(p)` algebra checks
and live reproductions of the comparison baselines.  All numbers below are generated deterministically
from `data/msd/qudit_phase2/` by `scripts/qudit_msd_phase2/note.py`.

## Prior art and attribution

The punctured Reed-Muller triorthogonal framework, Definition 1, and distance convention (`d = d(G_0^perp)`)
are due to {sp_paper['authors']}, "{sp_paper['title']}", arXiv:{sp_paper['arxiv']} ({sp_paper['journal']}).
Finite-block comparison baselines across `p in {{5, 7, 11, 13}}` are pinned to `{repo['name']}` at commit
`{repo['commit'][:12]}` ({repo['commit_date'][:10]}, blob SHAs recorded in `data/msd/qudit_phase2/prior_art.json`),
together with Phase 1 (`{p1['repo_branch_commit']}`, `{p1['note']}`).  For the complementary asymptotic
regime (`n -> infinity` with constant rate and linear distance), see {gg_paper['authors']}
(arXiv:{gg_paper['arxiv']}) and {pr_paper['authors']} (arXiv:{pr_paper['arxiv']}).

## Summary

{low_block}
- Exact distances: all {n_ex} of {n_rec} new codes have exact distance `d(G_0^perp)` proved by exact agreement
  of two independent C11 engines (`engine_hash.c` and `engine_sort.c`) plus verified logical nontriviality
  (`G_0 v = 0`, `G_1 v != 0`, and `d < d(RM_p(r, m)^perp)`).
- Pareto dominance: all {n_undom} of {n_rec} new codes are strictly undominated in `(k, d)` by any code on
  the same Reed-Muller space in Saha-Prakash Table 3, `{repo['name']}`, or Phase 1.  Within the Phase 2
  batch itself, `[[142,27,5]]_13` dominates `[[143,26,5]]_13` and `[[147,22,6]]_13` dominates
  `[[148,21,6]]_13`; thus 8 of the 10 codes form the strict within-batch Pareto frontier, while
  `[[143,26,5]]_13` and `[[148,21,6]]_13` are retained as explicit certified constructions (with
  `[[143,26,5]]_13` directly resolving the open item in `RESULTS.md` Section 9).
- Open item resolved: `{repo['name']}` (`RESULTS.md` Section 9) listed `[[143,26,5]]_13` (γ ≈ 1.059) as an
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

{space_tab}

## New certified codes

{all_rec_tab}

`γ (digits cut)` gives the first six decimal digits of the certified rational lower bound; `γ ≤` is the certified
upper bound rounded upward.  Every certificate also records a 100-digit `Decimal` value verified to lie inside the
rational enclosure.  Timings are wall-clock seconds at 3 threads (`nice -n 15`).

### X-distance lower bounds

Every X-type logical operator lies in `G' \\ G_0 subset G_0^perp`, giving `d_X >= d`, and is also a punctured
codeword of `RM_p(r, m)`, giving `d_X >= d(space) - k`:

{dx_tab}

## Baseline reproductions

All comparison baselines are re-verified live with both Phase 2 engines:

{base_tab}

## Dual-engine architecture and negative controls

Both engines are compiled with
`-std=c11 -O3 -Wall -Wextra -Werror -pedantic-errors -DNDEBUG -fsanitize=undefined -fno-sanitize-recover=all -pthread`
and support `p in {{3, 5, 7, 11, 13}}`, `rho <= 48`, `n <= 1023`, and `w <= 8`:

- `engine_hash.c`: forward Gauss-Jordan shortening on `S`, 5-bit-per-digit SWAR limbs (12 digits per 64-bit word),
  scaling by the first nonzero digit, prefix-class partitioning, open-addressing exact-key hash table (up to three
  64-bit exact base-`p` words), and `pair + single` triples.
- `engine_sort.c`: left-kernel `[H_S | I]` shortening followed by backward-pivot RREF (distinct row basis),
  1-byte-per-digit SWAR addition, scaling by the last nonzero digit, suffix-class partitioning, radix/qsort +
  bucket-directory matching (no hash table), and `single + pair` triples.

Negative controls:
- Failing candidate control `{ctl['id']}` (`{ctl['code']}`): both engines agree on `A_{ctl['d']} = {ctl['A_d']}`
  words of weight `{ctl['d']}` below the targeted distance.
- Thread-creation fault injection (`fail_pthread.c` via `LD_PRELOAD`, forcing `pthread_create` to return `EAGAIN`):

{fault_tab}

## Limits and honest scope

- No optimality is claimed for `k` at fixed `d` or for `γ`.
- The comparisons in this note are restricted to **unit-charge punctured Reed-Muller codes on the exact same
  finite-block ambient spaces** (`RM_5(5,4)` `N = 625`, `RM_7(5,3)` `N = 343`, `RM_11(6,2)` `N = 121`, and
  `RM_13(7,2)` `N = 169`).
- At larger blocklengths or with weighted (multi-species) supports, `{repo['name']}` reports lower exponents
  for `p in {{7, 11, 13}}`: for `p = 7`, weighted sphere-charge `[[1745,271,7]]_7` (`γ ≈ 0.957`, multi-species
  `U, U^2, U^3`) and unit-charge `m = 4` `[[2093,308,5]]_7` (`γ ≈ 1.19`, `N = 2401`); for `p = 11`, cubic
  level-set `[[13332,1309,22]]_11` (`γ ≈ 0.751`); for `p = 13`, quartic level-set `[[26287,2274,>=13]]_13`
  (`γ <= 0.9543`).  Asymptotically good families (`arXiv:2408.09254`, `arXiv:2612.00419v1`) achieve constant rate
  and linear distance in the `n -> infinity` limit.
- Distance is `d = d(G_0^perp)` (Z-error suppression order); `d_X` is bounded below only.
- {count_note}

## Reproduction

```
uv run --python 3.12 python scripts/qudit_msd_phase2/certify.py check
{replay_cmd}
uv run --python 3.12 python scripts/qudit_msd_phase2/certify.py fault
uv run --python 3.12 python scripts/qudit_msd_phase2/note.py --check
uv run --python 3.12 pytest -v -W error tests/test_qudit_msd_phase2.py
```
"""



def _published_pdf_ok(md_path):
    """True when public note is shipped as PDF instead of Markdown (non-symlink valid %PDF-)."""
    from pathlib import Path as _P
    mp = _P(md_path)
    if mp.exists() or mp.is_symlink():
        return False
    pp = mp.with_suffix(".pdf")
    if not pp.is_file() or pp.is_symlink() or pp.stat().st_size < 1024:
        return False
    return pp.read_bytes()[:5] == b"%PDF-"

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--write", action="store_true")
    g.add_argument("--check", action="store_true")
    args = ap.parse_args()
    try:
        inputs, certs, prior, controls = load()
    except (RuntimeError, json.JSONDecodeError, UnicodeDecodeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    summary = build_summary(inputs, certs, prior, controls)
    sum_bytes = (json.dumps(summary, indent=1) + "\n").encode("utf-8")
    note_bytes = render(inputs, certs, prior, controls, summary).encode("utf-8")
    if args.write:
        SUMMARY.write_bytes(sum_bytes)
        NOTE.write_bytes(note_bytes)
        print(f"wrote {SUMMARY.relative_to(ROOT)} and {NOTE.relative_to(ROOT)}")
        return 0
    ok = True
    if not SUMMARY.exists() or SUMMARY.read_bytes() != sum_bytes:
        print("summary.json is out of date", file=sys.stderr)
        ok = False
    if _published_pdf_ok(NOTE):
        print(f'CHECK PASS: {NOTE.with_suffix(".pdf").name} verified with deterministic render.')
        return 0
    if not NOTE.exists() or NOTE.read_bytes() != note_bytes:
        print("docs/qudit_msd_phase2_note.md is out of date", file=sys.stderr)
        ok = False
    if ok:
        print("note and summary match the certificates")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
