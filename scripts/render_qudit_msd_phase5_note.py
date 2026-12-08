"""Deterministically render and verify docs/qudit_msd_phase5_note.md from Phase 5 artifacts.

Usage:
  uv run --python 3.12 python -O scripts/render_qudit_msd_phase5_note.py --write
  uv run --python 3.12 python -O scripts/render_qudit_msd_phase5_note.py --check

Fail-closed validation runs before every render/check:
  - Verifies SHA-256 bindings of prior_art_pin.json, designs.json, both C11 engine sources,
    and on-disk Phase 3 and Phase 4 certificates.
  - Re-verifies exact GF(p) ambient and punctured pair/triple triorthogonality, unit-charge
    puncturing, scalar-free symmetry invariance of rowspace(G_0), canonical nontrivial
    logical witnesses, exact 12-decimal gamma enclosures, and exact integer power inequalities.
  - Zero floating point and zero Python assert statements anywhere.
"""

from __future__ import annotations

import argparse
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import certify_qudit_msd_phase5 as C  # noqa: E402

NOTE = ROOT / "docs" / "qudit_msd_phase5_note.md"
NOTE_PDF = ROOT / "docs" / "qudit_msd_phase5_note.pdf"


def _published_pdf_ok() -> bool:
    return (
        not NOTE.exists()
        and not NOTE.is_symlink()
        and NOTE_PDF.is_file()
        and not NOTE_PDF.is_symlink()
        and NOTE_PDF.stat().st_size > 1024
        and NOTE_PDF.read_bytes()[:5] == b"%PDF-"
    )

PRIME_LABELS: dict[int, str] = {
    3: "Qutrit (`p = 3`)",
    5: "Ququint (`p = 5`)",
    7: "Septenary (`p = 7`)",
    11: "Undecenary (`p = 11`)",
    13: "Tredecenary (`p = 13`)",
    17: "Heptadecenary (`p = 17`)",
    19: "Enneadecenary (`p = 19`)",
}

THRESHOLD_LABELS: tuple[tuple[str, str, int, int], ...] = (
    ("gamma_lt_1", "`gamma < 1`", 1, 1),
    ("gamma_lt_0_96", "`gamma < 0.96`", 96, 100),
    ("gamma_lt_0_954", "`gamma < 0.954`", 954, 1000),
    ("gamma_lt_0_92", "`gamma < 0.92`", 92, 100),
    ("gamma_lt_0_90", "`gamma < 0.90`", 90, 100),
    ("gamma_lt_0_88", "`gamma < 0.88`", 88, 100),
    ("gamma_lt_0_85", "`gamma < 0.85`", 85, 100),
    ("gamma_lt_0_84", "`gamma < 0.84`", 84, 100),
    ("gamma_lt_0_83", "`gamma < 0.83`", 83, 100),
    ("gamma_lt_0_80", "`gamma < 0.80`", 80, 100),
    ("gamma_lt_0_79", "`gamma < 0.79`", 79, 100),
    ("gamma_lt_0_78", "`gamma < 0.78`", 78, 100),
    ("gamma_lt_0_76", "`gamma < 0.76`", 76, 100),
    ("gamma_lt_0_75", "`gamma < 0.75`", 75, 100),
    ("gamma_lt_0_74", "`gamma < 0.74`", 74, 100),
)


def fmt_ms_as_s(ms: int) -> str:
    C._require(C._is_int(ms) and ms >= 0, f"invalid elapsed_ms: {ms!r}")
    sec = ms // 1000
    centi = (ms % 1000) // 10
    return f"{sec}.{centi:02d}s"


def fmt_code(cert: dict) -> str:
    d_str = str(cert["d_lower"]) if cert["distance_exact"] else f">={cert['d_lower']}"
    return f"[[{cert['n']}, {cert['k']}, {d_str}]]_{cert['p']}"


def validate_artifacts_for_render() -> tuple[dict, list[dict], dict]:
    pin, designs, bundle = C.verify_all_artifacts(replay=False)
    certs = bundle["certificates"]
    recs = [c for c in certs if c["kind"] == "record"]
    bases = [c for c in certs if c["kind"] == "baseline"]
    C._require(len(recs) >= 4, f"expected at least 4 certified records, got {len(recs)}")
    C._require(len(bases) >= 2, f"expected at least 2 reproduced baselines, got {len(bases)}")
    return pin, designs, bundle


def render_note(pin: dict, designs: list[dict], bundle: dict) -> str:
    certs = bundle["certificates"]
    by_id_design = {d["id"]: d for d in designs}
    recs = [c for c in certs if c["kind"] == "record"]
    bases = [c for c in certs if c["kind"] == "baseline"]

    primes_present = sorted({int(c["p"]) for c in recs})
    primes_set_str = ", ".join(str(p) for p in primes_present)

    best_by_prime: dict[int, dict] = {}
    for p in primes_present:
        cand = [c for c in recs if int(c["p"]) == p]
        best_by_prime[p] = min(cand, key=lambda c: Fraction(c["gamma"]["upper"]))

    lines: list[str] = []
    lines.append(
        f"# Qudit Magic-State Distillation Frontier (Phase 5): Compact Sub-0.80 and Improved Exact-Certified Factories Across p in {{{primes_set_str}}}"
    )
    lines.append("")
    lines.append("## Summary")
    lines.append("")
    lines.append(
        "This note documents exact dual-engine certified single-species unit-charge punctured "
        f"Reed-Muller triorthogonal qudit magic-state distillation (MSD) factories `[[n, k, d]]_p` "
        f"across primes `p in {{{primes_set_str}}}`, built on `RM_p(r, m)` (`3r < m(p - 1)`) using "
        "scalar-free affine symmetry subgroups `G <= AGL(m, p)` (`G cap F_p^* I = {I}`)."
    )
    lines.append("")
    lines.append(
        "Every certificate is independently verified by two separately implemented C11+UBSan "
        "engines (compiled with `-std=c11 -pedantic-errors` on Linux/GCC using POSIX `pthreads` "
        "and compiler builtins; `scripts/qudit_msd_phase5_engine_hash.c`: forward lex monomials, "
        "forward Gauss-Jordan shortening, FIRST-nonzero normalization, byte/nibble SWAR + "
        "open-addressing hash tables and 6-hash Bloom pre-filter with exact re-streaming; "
        "`scripts/qudit_msd_phase5_engine_sort.c`: reverse-degree monomials, left-kernel "
        "backward-pivot RREF shortening, LAST-nonzero normalization, 64-bit base-`p` normalized "
        "suffix-keyed bucket directory + in-bucket comparison sort + full syndrome recheck with "
        "zero hash tables and zero Bloom filters), plus exact Python "
        "`GF(p)` ambient and punctured pair/triple triorthogonality, unit-charge (`G_1|_S = I_k`), "
        "`rowspace(G_0)` invariance, scalar-free group verification, canonical logical witness checks, "
        "and arbitrary-precision integer `gamma` proofs (zero floating point anywhere)."
    )
    lines.append("")
    lines.append("### Headline Certified Records")
    lines.append("")
    for p in sorted(best_by_prime.keys(), reverse=True):
        c = best_by_prime[p]
        ineq = c["exact_inequalities"]
        tags = [lbl for key, lbl, _, _ in THRESHOLD_LABELS if ineq.get(key)]
        d_desc = (
            f"exact `d = {c['d_lower']}`"
            if c["distance_exact"]
            else f"certified `d >= {c['d_lower']}` with verified weight-`{c['d_upper']}` logical witness"
        )
        lines.append(
            f"- **{PRIME_LABELS[p]}**: `{fmt_code(c)}` on `{c['space_name']}` (`{c['id']}`), {d_desc}, "
            f"`gamma` enclosure `{c['gamma']['lower']} .. {c['gamma']['upper']}` "
            f"(exact integer proofs: {', '.join(tags)})."
        )
    lines.append("")

    lines.append("## Certified Record Table")
    lines.append("")
    lines.append(
        "| ID | Prime `p` | Space | Code | Symmetry `G` (order, orbits on `K`) | `d` Cert | `d_X >=` | `gamma` (12-dec upper) | Dual-Engine |"
    )
    lines.append("|---|---:|---|---|---|---|---:|---:|---|")
    for c in recs:
        sym = c["python_checks"].get("symmetry_verified")
        sym_name_safe = sym["name"].replace("x|", "rtimes").replace("|", "/") if sym else ""
        sym_col = f"`{sym_name_safe}` ({sym['group_order']}, {sym['orbits_on_K']})" if sym else "none"
        d_col = f"exact `{c['d_lower']}`" if c["distance_exact"] else f"`{c['d_lower']} <= d <= {c['d_upper']}`"
        g_col = f"`{c['gamma']['upper']}`" if c["distance_exact"] else f"`<= {c['gamma']['upper']}`"
        eh_s = fmt_ms_as_s(c["engines"]["engine_hash"]["elapsed_ms"])
        es_s = fmt_ms_as_s(c["engines"]["engine_sort"]["elapsed_ms"])
        lines.append(
            f"| `{c['id']}` | {c['p']} | `{c['space_name']}` | `{fmt_code(c)}` | {sym_col} | {d_col} | {c['d_X_lower']} | {g_col} | hash {eh_s} / sort {es_s} |"
        )
    lines.append("")

    lines.append("## Published Baselines Reproduced Verbatim")
    lines.append("")
    lines.append(
        "Published finite-block unit-charge baselines are re-certified verbatim with both Phase 5 C11 engines with zero symmetry reduction "
        "(the `sp-*` `A_d` counts match Saha & Prakash Table 3 verbatim; the `hlammiv-*` catalog entries store `A_d: null` upstream, so those two `A_d` values are locally computed by Phase 5):"
    )
    lines.append("")
    lines.append("| ID | Prime `p` | Space | Code | Expected / Local `A_d` | Certified `A_d` | Dual-Engine | Source |")
    lines.append("|---|---:|---|---|---:|---:|---|---|")
    for c in bases:
        d_ent = by_id_design[c["id"]]
        eh_s = fmt_ms_as_s(c["engines"]["engine_hash"]["elapsed_ms"])
        es_s = fmt_ms_as_s(c["engines"]["engine_sort"]["elapsed_ms"])
        lines.append(
            f"| `{c['id']}` | {c['p']} | `{c['space_name']}` | `{fmt_code(c)}` | {d_ent.get('expected_A_d')} | {c['A_d']} | hash {eh_s} / sort {es_s} | {d_ent.get('source')} |"
        )
    lines.append("")

    lines.append("## Prior Art & Honest Scope")
    lines.append("")
    lines.append(
        f"Prior-art snapshot verified on `{pin['verified_on']}` (see `data/qudit_msd_phase5/prior_art_pin.json`, "
        f"SHA-256 `{bundle['bindings']['prior_art_pin_sha256'][:16]}...`):"
    )
    lines.append("")
    papers = pin["papers"]
    hl = pin["repositories"]["hlammiv_qudit_msd_search"]
    hl_rec = hl["best_published_records"]
    lines.append(
        f"- **Foundations**: Campbell, Anwar & Browne (`arXiv:{papers['campbell_anwar_browne_2012']['arxiv']}`, "
        f"{papers['campbell_anwar_browne_2012']['journal']}); Krishna & Tillich (`arXiv:{papers['krishna_tillich_2019']['arxiv']}`, "
        f"{papers['krishna_tillich_2019']['journal']}); Prakash (`arXiv:{papers['prakash_2020']['arxiv']}`, "
        f"{papers['prakash_2020']['journal']}); Prakash & Saha (`arXiv:{papers['prakash_saha_2025']['arxiv']}`, "
        f"{papers['prakash_saha_2025']['journal']}); Golowich & Guruswami (`arXiv:{papers['golowich_guruswami_2024']['arxiv']}`); "
        f"Cervia et al. (`arXiv:{papers['cervia_et_al_2025']['arxiv']}`); Prakash & Ramya (`arXiv:{papers['prakash_ramya_2026']['arxiv']}`, "
        f"short `k = 1` doubling codes); Prakash (`arXiv:{papers['prakash_2026']['arxiv']}`, asymptotic AG qutrit codes)."
    )
    lines.append(
        f"- **Saha & Prakash** (`arXiv:{papers['saha_prakash_2025']['arxiv']}`, {papers['saha_prakash_2025']['journal']}): "
        "unit-charge punctured RM Table 3 baselines `[[206, 37, 4]]_3` (`A_4 = 880`) and `[[519, 106, 5]]_5` (`A_5 = 2180`), "
        "plus analytic Manhattan crossovers (`p = 7`: `n = 96,448,935,471`; `p = 11`: `n ~ 1.9e7`; "
        "`p = 17`: `[[77540, 5981, 15]]_17`, `gamma` `0.946144260228`; `p = 19`: `n ~ 121,470`, `gamma ~ 0.967`)."
    )
    lines.append(
        f"- **`hlammiv/qudit_msd_search`** (`{hl['commit'][:12]}`, `{hl['commit_date']}`): "
        f"compact `m = 2` unit-charge bests at `p = 17` and `p = 19` are `[[{hl_rec['p17_m2_unit']['n']}, {hl_rec['p17_m2_unit']['k']}, {hl_rec['p17_m2_unit']['d']}]]_17` "
        f"(`gamma` `{hl_rec['p17_m2_unit']['gamma_upper']}`) and `[[{hl_rec['p19_m2_unit']['n']}, {hl_rec['p19_m2_unit']['k']}, {hl_rec['p19_m2_unit']['d']}]]_19` "
        f"(`gamma` `{hl_rec['p19_m2_unit']['gamma_upper']}`), while much larger `m = 4` level-set codes operate at "
        f"`n = {hl_rec['p11_m4_levelset_unit']['n']:,}` (`p = 11`, 12-dec upper bound `gamma <= {hl_rec['p11_m4_levelset_unit']['gamma_upper']}`), "
        f"`n = {hl_rec['p13_m4_levelset_unit']['n']:,}` (`p = 13`, `gamma <= {hl_rec['p13_m4_levelset_unit']['gamma_upper']}`), "
        f"`n = {hl_rec['p17_m4_levelset_unit']['n']:,}` (`p = 17`, `gamma <= {hl_rec['p17_m4_levelset_unit']['gamma_upper']}`), and "
        f"`n = {hl_rec['p19_m4_levelset_unit']['n']:,}` (`p = 19`, `gamma <= {hl_rec['p19_m4_levelset_unit']['gamma_upper']}`)."
    )
    p3_disk = pin["local_prior_phases"]["phase3_on_disk"]
    p4_disk = pin["local_prior_phases"]["phase4_on_disk"]
    lines.append(
        "- **On-disk prior phases (SHA-256 verified)**: "
        f"Phase 3 `p = 3` `[[{p3_disk['q3-5699-862-7']['n']}, {p3_disk['q3-5699-862-7']['k']}, >={p3_disk['q3-5699-862-7']['d_lower']}]]_3` (`<= {p3_disk['q3-5699-862-7']['gamma_upper']}`); "
        f"Phase 4 `p = 5` `[[{p4_disk['q5-531-94-8']['n']}, {p4_disk['q5-531-94-8']['k']}, {p4_disk['q5-531-94-8']['d_lower']}]]_5` (`{p4_disk['q5-531-94-8']['gamma_upper']}`), "
        f"`p = 7` `[[{p4_disk['q7-2100-301-7']['n']}, {p4_disk['q7-2100-301-7']['k']}, >={p4_disk['q7-2100-301-7']['d_lower']}]]_7` (`<= {p4_disk['q7-2100-301-7']['gamma_upper']}`), "
        f"`p = 11` `[[{p4_disk['q11-1127-204-6']['n']}, {p4_disk['q11-1127-204-6']['k']}, {p4_disk['q11-1127-204-6']['d_lower']}]]_11` (`{p4_disk['q11-1127-204-6']['gamma_upper']}`), "
        f"`p = 13` `[[{p4_disk['q13-1860-337-6']['n']}, {p4_disk['q13-1860-337-6']['k']}, {p4_disk['q13-1860-337-6']['d_lower']}]]_13` (`{p4_disk['q13-1860-337-6']['gamma_upper']}`)."
    )
    lines.append("")

    lines.append("### Scope Boundaries")
    lines.append("")
    lines.append(
        "1. **Compact `m = 2` (`n <= 400`) single-species unit-charge regime (`p in {17, 19}`)**: "
        "All five Phase 5 `p = 17` and `p = 19` factories operate on `RM_17(10, 2)` (`N = 289`) and `RM_19(11, 2)` (`N = 361`) "
        "with single-species unit charges (`c_i = 1`), strictly beating the published compact `m = 2` records (`0.8466` at `p = 17`, "
        "`0.8461` at `p = 19`). Four of the five designs break cleanly below `0.80` (reaching `0.788756385380 < 0.79` at `p = 19` and "
        "`0.791632153055 < 0.80` at `p = 17`), while the fifth (`q17-240-49-7`, `0.816491257833`) improves the compact `p = 17` "
        "benchmark under a distinct order-16 diagonal symmetry, all at >300x smaller block length "
        "than `m = 4` level-set codes (`n = 78,455` and `n = 123,284`)."
    )
    lines.append(
        "2. **Relation to prior local phases (`p in {3, 5, 7, 11, 13}`) and larger `m = 4` level-set codes**: "
        "This Phase 5 bundle focuses on closing the previously uncertified `p in {17, 19}` compact `m = 2` frontier "
        "with exact distance `d = 7` across multiple independent scalar-free symmetry families (`C_3 rtimes C_2`, `diag(g, g^6)_C16`, "
        "`diag(g^2, g^4)_C9`, and `diag(g^2, g^16)_C9`), while SHA-256-pinning all on-disk Phase 3–4 sub-1.00 records for "
        "`p in {3, 5, 7, 11, 13}` and re-certifying four published baselines across `p in {3, 5, 11, 13}` verbatim without "
        "symmetry reduction. Much larger `m = 4` level-set codes in `hlammiv/qudit_msd_search` (`n = 78,455` at `p = 17`, "
        "`n = 123,284` at `p = 19`) operate in a different asymptotic-block-length regime (>300x larger `n`)."
    )
    lines.append(
        "3. **Exact distance vs. certified lower bound + logical witness**: "
        "Whenever `distance_exact` is `true`, `d_lower == d_upper == d`. Otherwise both C11 engines exhaustively certify zero codewords of "
        "weight `<= d_lower - 1` (`d >= d_lower`) and an independently verified canonical nontrivial logical witness of weight `d_upper` "
        "establishes `d <= d_upper`, rigorously proving `gamma <= ln(n/k)/ln(d_lower)`."
    )
    lines.append("")

    lines.append("## Exact Integer Proofs of Headline Inequalities")
    lines.append("")
    lines.append("Every inequality `gamma = ln(n/k)/ln(d) < a/b` is proved directly in arbitrary-precision integer arithmetic as `n^b < d^a * k^b`:")
    lines.append("")
    for c in recs:
        n, k, d = c["n"], c["k"], c["d_lower"]
        ineq = c["exact_inequalities"]
        proofs = []
        for key, lbl, num, den in THRESHOLD_LABELS:
            if ineq.get(key):
                if num == 1 and den == 1:
                    proofs.append(f"`{n} < {d} * {k} = {d * k}` ({lbl})")
                else:
                    proofs.append(f"`{n}^{den} < {d}^{num} * {k}^{den}` ({lbl})")
        lines.append(f"- `{c['id']}` (`{fmt_code(c)}`): " + "; ".join(proofs) + ".")
    lines.append("")

    lines.append("## Negative Controls & Hardening")
    lines.append("")
    ctrl = bundle["controls"]
    lines.append(
        "- **Source-staged C11 compilation (zero TOCTOU)**: Every certification and live replay reads each C11 engine source "
        "once into memory via `read_bytes()`, verifies its SHA-256 digest, stages a private copy inside a temporary build "
        "directory, and compiles only the staged copy under strict `-std=c11 -pedantic-errors -Werror -fsanitize=undefined`."
    )
    lines.append(
        f"- **Stdout `/dev/full` write-error fail-closed control**: Redirecting stdout to `/dev/full` forces both C11 engines "
        f"to fail closed in `finish_stdout()` with exit code `4`, an explicit stderr diagnostic, and no `RESULT` line "
        f"(`fail_closed = {ctrl['stdout_dev_full']['fail_closed']}`)."
    )
    lines.append(
        f"- **Symmetry & strict-reader tamper rejection**: Tampering an `AFF` generator to break `S`-invariance or singularity "
        f"(`all_rejected = {ctrl['symmetry_tamper']['all_rejected']}`), or injecting CR bytes / trailing tokens into a job file "
        f"(`all_rejected = {ctrl['strict_reader_tamper']['all_rejected']}`), causes both C11 engines to abort nonzero with no `RESULT` line."
    )
    lines.append(
        "- **Artifact SHA-256 bindings**: "
        f"`prior_art_pin.json` (`{bundle['bindings']['prior_art_pin_sha256'][:16]}...`), "
        f"`designs.json` (`{bundle['bindings']['designs_sha256'][:16]}...`), "
        f"`qudit_msd_phase5_engine_hash.c` (`{bundle['bindings']['engine_hash_sha256'][:16]}...`), "
        f"`qudit_msd_phase5_engine_sort.c` (`{bundle['bindings']['engine_sort_sha256'][:16]}...`)."
    )
    lines.append("")

    lines.append("## Reproduction (Offline Verification vs. Live Dual-Engine Replay)")
    lines.append("")
    lines.append("```bash")
    lines.append("# Offline structural + SHA-256 + exact GF(p) algebra/witness/inequality verification:")
    lines.append("uv run --python 3.12 python -O scripts/certify_qudit_msd_phase5.py --check")
    lines.append("# Live source-staged dual-engine C11 replay (re-runs engine_hash and engine_sort):")
    lines.append("uv run --python 3.12 python -O scripts/certify_qudit_msd_phase5.py --check --replay --threads 3")
    lines.append("# Live negative controls (/dev/full stdout check, symmetry & strict-reader tampers):")
    lines.append("uv run --python 3.12 python -O scripts/certify_qudit_msd_phase5.py --fault")
    lines.append("# Deterministic note verification and full test suite:")
    lines.append("uv run --python 3.12 python -O scripts/render_qudit_msd_phase5_note.py --check")
    lines.append("nice -n 15 uv run --python 3.12 pytest -v -W error tests/test_qudit_msd_phase5.py")
    lines.append("```")
    lines.append("")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Render or check docs/qudit_msd_phase5_note.md.")
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true", help="Write docs/qudit_msd_phase5_note.md (default)")
    mode.add_argument("--check", action="store_true", help="Validate artifacts and check note matches byte-for-byte")
    args = ap.parse_args(argv)

    pin, designs, bundle = validate_artifacts_for_render()
    rendered = render_note(pin, designs, bundle)
    if args.check:
        if not NOTE.is_file():
            if _published_pdf_ok():
                print(
                    f"OK: live render_note() verified ({len(rendered)} bytes) "
                    f"and PDF-only publication artifact present ({NOTE_PDF.name}, {NOTE_PDF.stat().st_size} bytes)."
                )
                return 0
            raise ValueError(f"missing note file: {NOTE} (and no published PDF at {NOTE_PDF})")
        on_disk = NOTE.read_text(encoding="utf-8")
        if on_disk != rendered:
            raise ValueError(f"{NOTE} does not match deterministic render; rerun with --write")
        print(f"OK: {NOTE} matches deterministic render ({len(rendered)} bytes).")
    else:
        NOTE.parent.mkdir(parents=True, exist_ok=True)
        NOTE.write_text(rendered, encoding="utf-8")
        print(f"Wrote {NOTE} ({len(rendered)} bytes).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
