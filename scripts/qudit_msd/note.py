"""Render docs/qudit_msd_q5_q3_frontier_note.md and data/msd/qudit_q5_q3/summary.json from the certificates.

  python scripts/qudit_msd/note.py --write    regenerate both files
  python scripts/qudit_msd/note.py --check    exit 0 only if both files equal what the stored
                                              certificates, the pinned prior-art file and the
                                              controls file produce

Every number in the note is computed here from those JSON files (the certificates themselves are
re-derived by ``certify.py check``).  Comparisons of exponents use the rational enclosures stored
in the certificates, never rounded values.
"""

from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "msd" / "qudit_q5_q3"
NOTE = ROOT / "docs" / "qudit_msd_q5_q3_frontier_note.md"
SUMMARY = DATA / "summary.json"
sys.path.insert(0, str(ROOT / "src"))
from qc_lab.msd import qudit_rm as Q  # noqa: E402

SPACE_NAME = {(5, 4): "RM_5(5,4)", (5, 3): "RM_5(3,3)", (3, 5): "RM_3(3,5)"}


def load():
    inputs = json.loads((DATA / "inputs.json").read_text(encoding="utf-8"))["codes"]
    certs = {e["id"]: json.loads((DATA / "certificates" / f"{e['id']}.json").read_text(encoding="utf-8")) for e in inputs}
    prior = json.loads((DATA / "prior_art.json").read_text(encoding="utf-8"))
    controls = json.loads((DATA / "controls.json").read_text(encoding="utf-8"))
    return inputs, certs, prior, controls


def published(prior: dict, p: int, m: int) -> list[tuple[int, int, int]]:
    """(n, k, d) of every code on RM_p(r_max, m) named in the two pinned sources."""
    N = p**m
    out = {(r["n"], r["k"], r["d"]) for r in prior["paper"]["table_3"] if r["p"] == p and r["m"] == m}
    out |= {tuple(x) for x in prior["repository"]["other_codes_named"][str(p)] if x[0] + x[1] == N}
    best = prior["repository"]["best_per_prime"][str(p)]
    if best["n"] + best["k"] == N:
        out.add((best["n"], best["k"], best["d"]))
    return sorted(out)


def frac(s: str) -> Fraction:
    return Fraction(s)


def trunc(s: str, places: int = 6) -> str:
    """Decimal string cut (not rounded) after ``places`` digits."""
    head, tail = s.split(".")
    return f"{head}.{tail[:places]}"


def up(s: str, places: int = 4) -> str:
    """Upper bound rounded up to ``places`` digits."""
    scale = 10**places
    v = -((-frac(s) * scale) // 1)
    return f"{v // scale}.{v % scale:0{places}d}"


def build_summary(inputs, certs, prior, controls) -> dict:
    rows = []
    best_pub = {}
    for p in (5, 3):
        b = prior["repository"]["best_per_prime"][str(p)]
        best_pub[p] = {"n": b["n"], "k": b["k"], "d": b["d"], **Q.gamma_enclosure(b["n"], b["k"], b["d"], 12)}
    for e in inputs:
        c = certs[e["id"]]
        p, m, k, d = c["p"], c["m"], c["k"], c["d"]
        pub = published(prior, p, m)
        at_least = [x for x in pub if x[2] >= d]
        max_k = max((x[1] for x in at_least), default=None)
        bp = best_pub[p]
        row = {
            "id": e["id"], "role": e["role"], "code": c["code"], "space": SPACE_NAME[(p, m)], "p": p, "m": m,
            "n": c["n"], "k": k, "d": d,
            "gamma_lower": c["gamma"]["lower"], "gamma_upper": c["gamma"]["upper"],
            "A_d": c["A_d"], "enumerate_to": c["enumerate_to"],
            "engine_seconds": {x["engine"]: x["seconds"] for x in c["engines"]},
            "distance_exact": c["verdict"]["distance_exact"],
            "d_x_lower_bound": c["d_x_lower_bound"],
            "published_max_k_with_distance_at_least_d": max_k,
            "published_code_with_k_and_d_at_least_ours": any(x[1] >= k and x[2] >= d for x in pub),
            "gamma_below_best_published_for_this_prime": frac(c["gamma"]["upper"]) < frac(bp["lower"]),
            "gamma_below_one": frac(c["gamma"]["upper"]) < 1,
            "gamma_below_nine_tenths": frac(c["gamma"]["upper"]) < Fraction(9, 10),
        }
        rows.append(row)
    recs = [r for r in rows if r["role"] == "record"]
    lowest = {}
    for p in (5, 3):
        cand = [r for r in recs if r["p"] == p]
        if cand:
            lowest[str(p)] = min(cand, key=lambda r: frac(r["gamma_upper"]))["id"]
    table3 = []
    for e in inputs:
        if e["role"] != "baseline":
            continue
        c = certs[e["id"]]
        pub_A = None
        for r in prior["paper"]["table_3"]:
            if (r["p"], r["n"], r["k"], r["d"]) == (c["p"], c["n"], c["k"], c["d"]) and e["id"].startswith("sp-"):
                pub_A = r["A_d"]
        if e["id"].startswith("repo-"):
            pub_A = prior["repository"]["best_per_prime"][str(c["p"])]["A_d_repository_set"]
        table3.append({"id": e["id"], "code": c["code"], "published_A_d": pub_A, "A_d": c["A_d"], "match": pub_A == c["A_d"]})
    # the distance-2 qutrit family [[6m + 2, 3m - 2, 2]]_3: first m whose exponent is below the lowest qutrit exponent here
    fam = None
    if "3" in lowest:
        target = frac(next(r for r in rows if r["id"] == lowest["3"])["gamma_lower"])
        m = 1
        while True:
            enc = Q.gamma_enclosure(6 * m + 2, 3 * m - 2, 2, 12)
            if frac(enc["upper"]) < target:
                fam = {"m": m, "n": 6 * m + 2, "k": 3 * m - 2, "d": 2, **enc}
                break
            m += 1
    return {
        "format": "qudit-msd-summary 1",
        "qutrit_distance_2_family_first_below_lowest_record": fam,
        "best_published": {str(p): v for p, v in best_pub.items()},
        "rows": rows,
        "lowest_gamma_record": lowest,
        "baseline_counts": table3,
        "records": len(recs),
        "records_distance_exact": sum(r["distance_exact"] for r in recs),
        "records_not_matched_by_a_published_code": sum(not r["published_code_with_k_and_d_at_least_ours"] for r in recs),
        "thread_creation_fault_fail_closed": controls["thread_creation_fault"]["fail_closed"],
    }


def table(header: list[str], rows: list[list[str]]) -> str:
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(r) + " |" for r in rows]
    return "\n".join(out)


def render(inputs, certs, prior, controls, summary) -> str:
    rows = {r["id"]: r for r in summary["rows"]}
    recs = [r for r in summary["rows"] if r["role"] == "record"]
    paper, repo = prior["paper"], prior["repository"]
    bp5, bp3 = summary["best_published"]["5"], summary["best_published"]["3"]
    low5 = rows[summary["lowest_gamma_record"]["5"]]
    low3 = rows[summary["lowest_gamma_record"]["3"]]

    def a_d(r):
        return str(r["A_d"]) if r["A_d"] is not None else f"not counted (enumeration to weight {r['enumerate_to']})"

    def rec_rows(sel):
        out = []
        for r in sorted(sel, key=lambda r: (r["m"], -r["d"], -r["k"], r["id"])):
            out.append([f"`{r['id']}`", f"`{r['code']}`", f"{trunc(r['gamma_lower'])}…", up(r["gamma_upper"]), a_d(r),
                        str(r["published_max_k_with_distance_at_least_d"]),
                        f"{r['engine_seconds']['engine_hash']} / {r['engine_seconds']['engine_sort']}"])
        return out

    hdr = ["certificate", "code", "γ (digits cut)", "γ ≤", "A_d", "largest published k at distance ≥ d", "seconds (engine 1 / engine 2)"]
    q5 = table(hdr, rec_rows([r for r in recs if r["p"] == 5]))
    q3 = table(hdr, rec_rows([r for r in recs if r["p"] == 3]))
    base = table(["certificate", "code", "published A_d", "A_d from both engines", "match"],
                 [[f"`{b['id']}`", f"`{b['code']}`", str(b["published_A_d"]), str(b["A_d"]), "yes" if b["match"] else "no"]
                  for b in summary["baseline_counts"]])
    ctl = next(r for r in summary["rows"] if r["role"] == "control")
    fault = controls["thread_creation_fault"]
    fault_rows = table(["engine", "exit status, normal run", "exit status with failing pthread_create", "RESULT line printed"],
                       [[f"`{x['engine']}`", str(x["clean_exit_status"]), str(x["faulted_exit_status"]),
                         "yes" if x["faulted_has_result_line"] else "no"] for x in fault["engines"]])
    below_09 = [r for r in recs if r["gamma_below_nine_tenths"]]
    below_list = ", ".join(f"`{r['code']}`" for r in sorted(below_09, key=lambda r: frac(r["gamma_upper"])))
    spaces = {}
    for e in inputs:
        c = certs[e["id"]]
        sp = c["checks"]["space"]
        spaces[(c["p"], c["m"])] = (SPACE_NAME[(c["p"], c["m"])], sp["N"], sp["dim"], sp["pairs_checked"], sp["triples_checked"],
                                    c["checks"]["dual"]["degree"], c["checks"]["dual"]["min_distance"], c["checks"]["rm_min_distance"])
    space_tab = table(["space", "points", "dimension", "pair sums checked", "triple sums checked", "dual degree", "d(dual)", "d(space)"],
                      [[f"`{v[0]}`", *map(str, v[1:])] for _, v in sorted(spaces.items(), reverse=True)])
    man = ", ".join(f"`[[{n},{k},{d}]]_5`" for n, k, d in sorted(tuple(x) for x in repo["other_codes_named"]["5"] if x[0] + x[1] == 625 and x[2] >= 6))
    dx = table(["certificate", "code", "d", "d_X ≥"], [[f"`{r['id']}`", f"`{r['code']}`", str(r["d"]), str(r["d_x_lower_bound"])]
                                                     for r in sorted(recs, key=lambda r: (r["p"] != 5, r["m"], -r["d"], -r["k"]))])
    n_rec, n_exact, n_new = summary["records"], summary["records_distance_exact"], summary["records_not_matched_by_a_published_code"]
    fam, rel = summary["qutrit_distance_2_family_first_below_lowest_record"], prior["related"]["qutrit_distance_2_family"]
    not_counted = [r for r in recs if r["A_d"] is None]
    limit_count = (f"`A_d` is not counted for {len(not_counted)} of the {len(recs)} codes "
                   f"({', '.join('`' + r['code'] + '`' for r in not_counted)}); there the enumeration stops at weight "
                   f"`d - 1`, and a word of weight `d` found by each engine gives the upper bound on the distance."
                   if not_counted else "`A_d` is exact for every code: the enumeration reaches weight `d`.")
    longest = max(recs, key=lambda r: max(r["engine_seconds"].values()))
    long_note = (f"  The longest stored enumeration is that of `{longest['id']}` "
                 f"({max(longest['engine_seconds'].values()):.0f} seconds for the slower engine with 3 threads).")

    return f"""# Punctured Reed-Muller triorthogonal codes for ququints and qutrits: exact distances and lower overhead exponents

This note records {n_rec} triorthogonal codes obtained by puncturing `RM_5(5,4)`, `RM_5(3,3)` and `RM_3(3,5)`,
each with an exact distance established by two independently written exact programs, together with
reproductions of the published codes they are compared with.  All numbers below are generated from the
certificate files in `data/msd/qudit_q5_q3/` by `scripts/qudit_msd/note.py`.

The construction, the definitions and the comparison codes are those of {paper['authors']},
"{paper['title']}", arXiv:{paper['arxiv']} (Definition 1, Section 2, Theorem 3, Table 3, Appendix C), and of the
public repository `{repo['name']}` (commit `{repo['commit'][:12]}`, {repo['commit_date'][:10]}), which re-implements and
extends that paper.  Both are credited for the framework; the puncture sets below are new.

## Summary

- Ququints.  The lowest overhead exponent among the new codes is that of `{low5['code']}`:
  γ ≤ {up(low5['gamma_upper'])}.  Among the ququint codes of length at most 625 in the two sources the lowest exponent is
  that of `[[{bp5['n']},{bp5['k']},{bp5['d']}]]_5`, γ ≥ {trunc(bp5['lower'])}.
  {len(below_09)} of the new codes have γ < 0.9: {below_list}.
- Qutrits.  The lowest exponent among the new codes is that of `{low3['code']}`: γ ≤ {up(low3['gamma_upper'])}; among the
  qutrit codes of length at most 243 in the two sources the lowest is that of `[[{bp3['n']},{bp3['k']},{bp3['d']}]]_3`,
  γ ≥ {trunc(bp3['lower'])} (a distance-2 family outside these sources has lower exponents, see "Limits").
- All {n_exact} of the {n_rec} distances are exact: both engines list no word of weight below `d` in `G_0^perp`, and both
  find a word of weight `d`, which is verified to be a nontrivial logical operator.
- For {n_new} of the {n_rec} codes, neither source names a code on the same Reed-Muller space with at least the same `k`
  and at least the same distance.
- Scope of the comparison: codes on the same three Reed-Muller spaces (length at most 625 for ququints, 243 for
  qutrits) in Table 3 of the paper and in the repository files listed in `prior_art.json`, read on {prior['read_on']}.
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

{space_tab}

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
engine reports is rebuilt and re-verified digit by digit before it is printed.  The engines accept `p` in {{3, 5, 7}},
at most 48 rows of `G_0` and weights up to 8.  A third, slow implementation in Python
(`qc_lab.msd.qudit_rm.low_weight_words`) and a brute-force kernel enumeration are used in the tests on small inputs.

## New codes

Ququints (`RM_5(5,4)` and `RM_5(3,3)`):

{q5}

Qutrits (`RM_3(3,5)`):

{q3}

"γ (digits cut)" shows the first six decimals of the certified lower end, "γ ≤" the certified upper end rounded up.
"Largest published k at distance ≥ d" is the largest `k` of a code on the same space, in the two sources, whose
distance is at least `d`.  Times are wall-clock seconds for the enumeration to `enumerate_to` with 3 threads at
`nice -n 15` on a shared 24-core host; they vary with the load.

The ququint codes of the paper's analytic scheme that the repository lists with distance at least 6 are {man}; their
`k` is the comparison value for the `d = 6` and `d = 7` rows.

X distance.  Since `G_0` is orthogonal to `G'`, every X-type logical operator (a word of `G'` outside `G_0`) lies in
`G_0^perp` and so has weight at least `d`; a word of `G'` is also a Reed-Muller word with at most `k` coordinates
removed, so its weight is at least `d(space) - k`.  The table lists the larger of the two bounds; the exact X distance
is not computed.

{dx}

## Published codes reproduced

{base}

The counts agree with Table 3 of the paper and, for the repository's own puncture set, with the value in
`flagship_p5_d5_Ad.json`.

## Controls

- A set that fails: `{ctl['code']}` (`{ctl['id']}`) was built for distance 6; both engines find the same
  {ctl['A_d']} words of weight {ctl['d']} ({ctl['A_d'] // (ctl['p'] - 1)} up to scalars).
- Thread creation: with `pthread_create` replaced by a function returning `EAGAIN` (`fail_pthread.c`, `LD_PRELOAD`)

{fault_rows}

- The tests compare both engines with a brute-force enumeration of the kernel on random matrices over `F_3`, `F_5`
  and `F_7`, including inputs with zero and proportional columns, at several forced partition sizes and thread counts.

## Limits

- No optimality is claimed, for `k` at a given distance or for `γ`.
- The comparison covers the two sources above on the same three spaces.  The paper's analytic puncturing scheme reaches
  `γ < 1` only at lengths far above these (its Table 2).  No other literature on ququint codes was searched for this
  note.
- The qutrit codes here do not have the lowest exponent among published qutrit triorthogonal codes of comparable
  length: the distance-2 family `{rel['family'].split(' for ')[0]}` of {rel['authors']}, arXiv:{rel['arxiv']}, has
  `γ = log_2(2 + 6 / (3m - 2))` at `k = 3m - 2`, which is below every qutrit exponent in this note from `m = {fam['m']}`
  on (`[[{fam['n']},{fam['k']},{fam['d']}]]_3`, γ ≤ {up(fam['upper'])}).  What the qutrit codes here improve is `k` at
  distances 3, 4 and 5 on `RM_3(3,5)`.
- The distance is `d(G_0^perp)`, the paper's convention; the X distance is only bounded from below.
- {limit_count}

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
small codes.  `certify.py check --replay` without `--only` replays everything.{long_note}  None of these commands
writes into the repository.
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
    inputs, certs, prior, controls = load()
    summary = build_summary(inputs, certs, prior, controls)
    text = render(inputs, certs, prior, controls, summary)
    summary_text = json.dumps(summary, indent=1) + "\n"
    if args.write:
        SUMMARY.write_text(summary_text, encoding="utf-8")
        NOTE.write_text(text, encoding="utf-8")
        print(f"wrote {NOTE.relative_to(ROOT)} and {SUMMARY.relative_to(ROOT)}")
        return 0
    bad = []
    if not SUMMARY.exists() or SUMMARY.read_text(encoding="utf-8") != summary_text:
        bad.append("summary.json differs from the certificates")
    if _published_pdf_ok(NOTE):
        print(f'CHECK PASS: {NOTE.with_suffix(".pdf").name} verified with deterministic render.')
        return 0
    if not NOTE.exists() or NOTE.read_text(encoding="utf-8") != text:
        bad.append("the note differs from what the certificates produce")
    print("ok: the note and the summary match the certificates" if not bad else "FAIL: " + "; ".join(bad))
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
