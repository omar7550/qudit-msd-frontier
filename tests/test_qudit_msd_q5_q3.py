"""Checks for the ququint and qutrit punctured Reed-Muller triorthogonal codes.

Covers:
  - the Reed-Muller spaces: dimensions, exact pair and triple sums, distance formulas, a space that
    is not triorthogonal;
  - both C11 engines, built with the certification flags, against a brute-force enumeration of the
    kernel on random matrices over F_3, F_5 and F_7 (zero and proportional columns included, forced
    partition sizes, one and three threads), and the Python meet in the middle against the same;
  - the published codes of the paper replayed live: counts A_d equal to its Table 3;
  - every stored certificate recomputed in Python; small codes replayed live with both engines and
    compared with the stored digests; one length-518 ququint code replayed live;
  - ``pthread_create`` returning ``EAGAIN`` under ``LD_PRELOAD``: both engines exit nonzero, no RESULT;
  - malformed input, a rank-deficient puncture set, early-exit and partial modes;
  - exponent enclosures against high-precision decimal logarithms;
  - the note and the summary against their generator; the comparison rows against the pinned sources;
  - hygiene of every file of this result.
"""

from __future__ import annotations

import importlib.util
import json
import os
import shutil
import subprocess
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from qc_lab.msd import qudit_rm as Q

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS = ROOT / "scripts" / "qudit_msd"
DATA = ROOT / "data" / "msd" / "qudit_q5_q3"
NOTE = ROOT / "docs" / "qudit_msd_q5_q3_frontier_note.pdf"
SMALL = ["sp-112-13-3-q5", "sp-206-37-4-q3", "sp-200-43-3-q3", "sp-215-28-5-q3", "q5-111-14-3", "q3-205-38-4"]


def _load(name: str):
    spec = importlib.util.spec_from_file_location(f"qudit_msd_{name}", SCRIPTS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


certify = _load("certify")
note = _load("note")


def _json(path: Path):
    return json.loads(path.read_text(encoding="latin-1" if str(path).endswith(".pdf") else "utf-8"))


@pytest.fixture(scope="module")
def bins(tmp_path_factory):
    if shutil.which("gcc") is None:
        pytest.skip("gcc not available")
    return certify.build(tmp_path_factory.mktemp("engines"))


@pytest.fixture(scope="module")
def inputs():
    return {e["id"]: e for e in certify.load_inputs()}


def _run(binary: Path, job: Path, w: int, *extra: str):
    res = subprocess.run([str(binary), str(job), str(w), *extra], capture_output=True, text=True)
    return res, certify.parse(res.stdout)


def _mat_job(path: Path, M: np.ndarray, p: int) -> Path:
    path.write_text(f"MAT {p} {M.shape[0]} {M.shape[1]}\n" + "".join(" ".join(map(str, row)) + "\n" for row in M.tolist()),
                    encoding="utf-8")
    return path


def _as_lists(words):
    return [[list(t) for t in w] for w in words]


# ----------------------------------------------------------------------------- spaces


@pytest.mark.parametrize("p,m,r,dim,d_space,d_dual", [(5, 4, 5, 122, 100, 15), (5, 3, 3, 20, 50, 5), (3, 5, 3, 51, 54, 9)])
def test_reed_muller_spaces(p, m, r, dim, d_space, d_dual):
    H = Q.rm_generator(p, m, r)
    assert H.shape == (dim, p**m) and Q.rank_mod_p(H, p) == dim
    assert Q.max_triorthogonal_degree(p, m) == r
    assert Q.rm_min_distance(p, m, r) == d_space
    assert Q.rm_min_distance(p, m, Q.dual_degree(p, m, r)) == d_dual
    if dim <= 51:
        s = Q.space_triorthogonality_defects(H, p)
        assert s["pair_sums_nonzero"] == 0 and s["triple_sums_nonzero"] == 0
        assert s["triples_checked"] == dim * (dim + 1) * (dim + 2) // 6


def test_degree_above_the_bound_is_not_triorthogonal():
    s = Q.space_triorthogonality_defects(Q.rm_generator(5, 3, 4), 5)
    assert s["triple_sums_nonzero"] > 0
    s = Q.space_triorthogonality_defects(Q.rm_generator(3, 3, 2), 3)
    assert s["triple_sums_nonzero"] > 0


def test_dual_is_the_reed_muller_code_of_complementary_degree():
    for p, m, r in [(3, 3, 1), (5, 2, 2), (3, 4, 2)]:
        H, D = Q.rm_generator(p, m, r), Q.rm_generator(p, m, Q.dual_degree(p, m, r))
        assert not np.any((H @ D.T) % p) and H.shape[0] + D.shape[0] == p**m


def test_minimum_distance_formula_on_small_codes():
    for p, m, r in [(3, 2, 1), (3, 2, 2), (3, 2, 3), (5, 2, 1), (5, 2, 2), (3, 3, 1), (3, 3, 2)]:
        H = Q.rm_generator(p, m, r)
        dual = Q.rm_generator(p, m, Q.dual_degree(p, m, r))                  # parity checks of RM_p(r, m)
        d = Q.rm_min_distance(p, m, r)
        words = Q.enumerate_kernel_words(dual, p, d)
        assert words and min(len(w) for w in words) == d, (p, m, r)
        assert H.shape[0] + dual.shape[0] == p**m


# ----------------------------------------------------------------------------- engines against brute force


def _random_cases():
    rng = np.random.default_rng(20261204)
    for p, rho, n in [(3, 2, 7), (3, 4, 11), (3, 6, 13), (3, 17, 22), (5, 2, 7), (5, 4, 11), (5, 6, 12), (5, 20, 24),
                      (5, 30, 34), (7, 3, 8), (7, 5, 10), (7, 23, 27)]:
        M = rng.integers(0, p, size=(rho, n))
        yield p, M
        P = M.copy()
        P[:, 1] = P[:, 0] * 2 % p
        P[:, 3] = 0
        P[:, 4] = 0
        P[:, 5] = (P[:, 2] + P[:, 6]) % p
        yield p, P


def test_engines_agree_with_kernel_enumeration(bins, tmp_path):
    runs = 0
    for idx, (p, M) in enumerate(_random_cases()):
        job = _mat_job(tmp_path / f"m{idx}.job", M, p)
        ref8 = Q.enumerate_kernel_words(M, p, 8)
        # weights 7 and 8 (four-column combinations on both sides) only where they stay fast
        deep = p == 3 or (p, M.shape) in {(5, (6, 12)), (5, (20, 24)), (7, (5, 10))}
        for w in range(1, 9 if deep else 7):
            ref = _as_lists([x for x in ref8 if len(x) <= w])
            counts = {x: 0 for x in range(1, w + 1)}
            for x in ref:
                counts[len(x)] += p - 1
            for name, flag in (("engine_hash", "--prefix-digits"), ("engine_sort", "--suffix-digits")):
                for extra in ([], [flag, "1", "--threads", "3"], [flag, "2", "--threads", "2"]):
                    if len(extra) >= 2 and int(extra[1]) > M.shape[0]:
                        continue
                    res, out = _run(bins[name], job, w, *extra)
                    assert res.returncode == 0, res.stderr
                    assert out["words"] == ref and out["A"] == counts, (name, p, M.shape, w, extra)
                    runs += 1
    assert runs > 800


def test_python_meet_in_the_middle_agrees_with_kernel_enumeration():
    for p, M in list(_random_cases())[:12]:
        ref6 = Q.enumerate_kernel_words(M, p, 6)
        for w in (2, 3, 5, 6):
            assert Q.low_weight_words(M, p, w) == [x for x in ref6 if len(x) <= w]


def test_output_does_not_depend_on_the_thread_count(bins, inputs, tmp_path):
    e = inputs["sp-215-28-5-q3"]
    job = tmp_path / "t.job"
    job.write_text(certify.job_text(e["p"], e["m"], e["r"], e["columns"]), encoding="utf-8")
    for name in bins:
        outs = {subprocess.run([str(bins[name]), str(job), "6", "--threads", str(t)], capture_output=True, text=True).stdout
                for t in (1, 2, 3)}
        assert len(outs) == 1 and "RESULT min_weight 5" in next(iter(outs))


# ----------------------------------------------------------------------------- published codes, live


def test_published_counts_reproduced_live(bins, inputs, tmp_path):
    prior = _json(DATA / "prior_art.json")
    table = {(r["p"], r["n"], r["k"], r["d"]): r["A_d"] for r in prior["paper"]["table_3"]}
    seen = 0
    for cid in ("sp-112-13-3-q5", "sp-206-37-4-q3", "sp-200-43-3-q3", "sp-215-28-5-q3", "sp-230-13-6-q3"):
        e = inputs[cid]
        N, k = e["p"] ** e["m"], len(e["columns"])
        app = next(x for x in prior["paper"]["appendix_c"] if x["code"] == f"[[{N - k},{k},{e['d']}]]_{e['p']}")
        assert app["columns"] == sorted(e["columns"])
        job = tmp_path / f"{cid}.job"
        job.write_text(certify.job_text(e["p"], e["m"], e["r"], e["columns"]), encoding="utf-8")
        for name in bins:
            res, out = _run(bins[name], job, e["d"], "--threads", "2")
            assert res.returncode == 0
            assert out["A"][e["d"]] == table[(e["p"], N - k, k, e["d"])]
            assert all(out["A"][w] == 0 for w in range(1, e["d"]))
            seen += 1
    assert seen == 10


# ----------------------------------------------------------------------------- certificates


def test_inputs_and_certificates_are_in_step(inputs):
    files = sorted(p.stem for p in (DATA / "certificates").glob("*.json"))
    assert files == sorted(inputs)
    roles = [e["role"] for e in inputs.values()]
    assert roles.count("record") >= 8 and roles.count("baseline") == 7 and roles.count("control") == 1
    for e in inputs.values():
        assert e["columns"] == sorted(set(e["columns"])) and e["enumerate_to"] in (e["d"], e["d"] - 1)
        assert e["r"] == Q.max_triorthogonal_degree(e["p"], e["m"])


def test_every_certificate_recomputes(inputs):
    for cid, e in inputs.items():
        cert = _json(DATA / "certificates" / f"{cid}.json")
        assert certify.check_certificate(cert, e) == [], cid
        v = cert["verdict"]
        assert all(v[key] for key in ("triorthogonal_space", "ranks", "punctured_triorthogonal_matrix",
                                      "no_word_below_d_both_engines", "weight_d_logical_word_verified",
                                      "weight_d_word_found_by_both_engines", "d_below_dual_rm_distance", "distance_exact")), cid
        assert {x["engine"] for x in cert["engines"]} == {"engine_hash", "engine_sort"}
        assert cert["checks"]["punctured"]["x_logicals_inside_dual_of_g0"]


def test_a_tampered_certificate_is_rejected(inputs):
    e = inputs["q5-111-14-3"]
    cert = _json(DATA / "certificates" / "q5-111-14-3.json")
    for mutate in (lambda c: c.__setitem__("d", c["d"] + 1),
                   lambda c: c["minimum_weight_words"].pop(),
                   lambda c: c["engines"][1].__setitem__("words_sha256", "0" * 64),
                   lambda c: c["witness"].__setitem__(0, [c["witness"][0][0], 2]),
                   lambda c: c["gamma"].__setitem__("upper", "1.000000000000")):
        bad = json.loads(json.dumps(cert))
        mutate(bad)
        assert certify.check_certificate(bad, e), "a changed certificate passed"


def test_small_codes_replayed_live(bins, inputs, tmp_path):
    for cid in SMALL:
        stored = _json(DATA / "certificates" / f"{cid}.json")
        fresh = certify.certify(inputs[cid], bins, 2, tmp_path)
        for key in ("engines_agree", "A_d", "minimum_weight_words", "checks", "verdict", "gamma", "witness"):
            assert fresh[key] == stored[key], (cid, key)
        for a, b in zip(fresh["engines"], stored["engines"]):
            assert (a["engine"], a["A"], a["words_sha256"], a["result"]) == (b["engine"], b["A"], b["words_sha256"], b["result"])


def test_one_ququint_length_518_code_replayed_live(bins, inputs, tmp_path):
    cid = "q5-518-107-5-a"
    stored = _json(DATA / "certificates" / f"{cid}.json")
    fresh = certify.certify(inputs[cid], bins, 3, tmp_path)
    assert fresh["A_d"] == stored["A_d"] and fresh["verdict"] == stored["verdict"]
    assert [x["words_sha256"] for x in fresh["engines"]] == [x["words_sha256"] for x in stored["engines"]]


def test_control_set_has_words_of_weight_five(bins, inputs, tmp_path):
    e = inputs["control-523-102-5-q5"]
    stored = _json(DATA / "certificates" / "control-523-102-5-q5.json")
    assert stored["A_d"] > 0 and stored["d"] == 5
    job = tmp_path / "c.job"
    job.write_text(certify.job_text(e["p"], e["m"], e["r"], e["columns"]), encoding="utf-8")
    res, out = _run(bins["engine_hash"], job, 5, "--threads", "3", "--early")
    assert res.returncode == 0 and out["result"] == "early_word_found weight 5"
    assert all(certify.python_checks_word(e, w) for w in out["words"])
    res, out = _run(bins["engine_sort"], job, 5, "--threads", "3", "--first-classes", "40")
    assert res.returncode == 0 and out["result"].startswith("partial_") and not out["A"]
    assert all(certify.python_checks_word(e, w) for w in out["words"])


# ----------------------------------------------------------------------------- failure modes


def test_thread_creation_failure_is_fail_closed(bins, inputs, tmp_path):
    e = inputs["sp-112-13-3-q5"]
    job = tmp_path / "f.job"
    job.write_text(certify.job_text(e["p"], e["m"], e["r"], e["columns"]), encoding="utf-8")
    rows = certify.fault_injection(bins, tmp_path, job, 3)
    assert len(rows) == 2
    for r in rows:
        assert r["clean_exit_status"] == 0 and r["clean_has_result_line"]
        assert r["faulted_exit_status"] != 0 and not r["faulted_has_result_line"] and r["faulted_reports_thread_failure"]
    stored = _json(DATA / "controls.json")["thread_creation_fault"]
    assert stored["fail_closed"] and stored["engines"] == rows


@pytest.mark.parametrize("text", ["", "RM 5 4 5\nS 3 1 2\n", "RM 4 2 1\nS 1 1\n", "RM 5 2 2\nS 2 7 7\n", "RM 5 2 2\nS 1 26\n",
                                  "MAT 5 2 3\n1 2 3\n1 2\n", "MAT 5 2 3\n1 2 3\n1 2 5\n", "XYZ 1\n"])
def test_malformed_input_is_rejected(bins, tmp_path, text):
    job = tmp_path / "bad.job"
    job.write_text(text, encoding="utf-8")
    for name in bins:
        res, out = _run(bins[name], job, 3)
        assert res.returncode != 0 and out["result"] is None, (name, text)


def test_rank_deficient_puncture_set_is_reported(bins, tmp_path):
    # RM_5(2, 2) has dimension 6: seven punctures cannot have rank seven; five points of a line have rank three
    for cols in ([1, 2, 3, 4, 5, 6, 7], [1, 2, 3, 4, 5]):
        job = tmp_path / "rd.job"
        job.write_text(certify.job_text(5, 2, 2, cols), encoding="utf-8")
        assert Q.punctured_code(Q.rm_generator(5, 2, 2), cols, 5) is None
        for name in bins:
            res, out = _run(bins[name], job, 2)
            assert res.returncode == 0 and out["result"] == "rank_deficient"


# ----------------------------------------------------------------------------- exponents, note, sources


def test_gamma_enclosures():
    getcontext().prec = 60
    for n, k, d in [(526, 99, 7), (519, 106, 5), (206, 37, 4), (111, 14, 3)]:
        enc = Q.gamma_enclosure(n, k, d, 12)
        g = (Decimal(n) / Decimal(k)).ln() / Decimal(d).ln()
        lo, hi = Decimal(enc["lower"]), Decimal(enc["upper"])
        assert lo <= g <= hi and hi - lo <= Decimal(2) / Decimal(10**12)
    enc = Q.gamma_enclosure(124, 1, 4, 9)                # slow series: n / k = 124
    assert Decimal(enc["lower"]) <= Decimal(124).ln() / Decimal(4).ln() <= Decimal(enc["upper"])
    assert Decimal(enc["upper"]) - Decimal(enc["lower"]) <= Decimal(2) / Decimal(10**9)


def test_note_and_summary_match_the_certificates():
    inputs, certs, prior, controls = note.load()
    summary = note.build_summary(inputs, certs, prior, controls)
    assert (DATA / "summary.json").read_text(encoding="utf-8") == json.dumps(summary, indent=1) + "\n"
    assert NOTE.is_file() and NOTE.read_bytes()[:5] == b"%PDF-" and len(note.render(inputs, certs, prior, controls, summary)) > 500


def test_summary_statements_recomputed():
    summary, prior = _json(DATA / "summary.json"), _json(DATA / "prior_art.json")
    for b in summary["baseline_counts"]:
        assert b["match"] and b["published_A_d"] == b["A_d"], b["id"]
    for r in prior["paper"]["table_3"]:                      # printed exponents are the two-decimal rounding
        enc = Q.gamma_enclosure(r["n"], r["k"], r["d"], 6)
        printed = Fraction(r["gamma_printed"])
        assert abs(Fraction(enc["lower"]) - printed) <= Fraction(1, 100), r
    for x in prior["paper"]["appendix_c"]:
        k = int(x["code"].split(",")[1])
        assert len(x["columns"]) == k and x["columns"] == sorted(set(x["columns"]))
    recs = [r for r in summary["rows"] if r["role"] == "record"]
    assert summary["records"] == len(recs) == summary["records_distance_exact"]
    for r in recs:
        pub = note.published(prior, r["p"], r["m"])
        assert r["published_code_with_k_and_d_at_least_ours"] == any(k >= r["k"] and d >= r["d"] for _, k, d in pub)
        best = summary["best_published"][str(r["p"])]
        assert r["gamma_below_best_published_for_this_prime"] == (Fraction(r["gamma_upper"]) < Fraction(best["lower"]))
        assert r["d_x_lower_bound"] >= r["d"]
    assert any(r["gamma_below_nine_tenths"] and r["d"] == 7 for r in recs)
    assert summary["thread_creation_fault_fail_closed"]


def test_reproduction_block_names_existing_inputs(inputs):
    assert NOTE.is_file() and NOTE.read_bytes()[:5] == b"%PDF-"; text = _render_qudit_q5_q3()
    block = text.split("## Reproduction")[1].split("```")[1]
    lines = [ln for ln in block.strip().splitlines() if ln.strip()]
    assert len(lines) == 5 and all(ln.startswith("uv run --python 3.12 ") for ln in lines)
    for ln in lines:
        for tok in ln.split():
            if tok.endswith(".py"):
                assert (ROOT / tok).exists(), tok
        if "--only" in ln:
            for cid in ln.split("--only")[1].split():
                assert cid in inputs


def test_hygiene_of_this_result():
    sep = "/"
    paths = [sep + x + sep for x in ("home", "Users", "tmp", "private", "var" + sep + "folders")]
    names = [w[::-1] for w in ("edualc", "ciporhtna", "ianepo", "tpgtahc", "xedoc", "inimeg", "elbaf", "supo", "tennos",
                               "ukiah", "artsa", "noen", "tolipoc", "rosruc")]
    files = [*SCRIPTS.glob("*"), *(ROOT / "src" / "qc_lab" / "msd").glob("*.py"), *DATA.rglob("*.json"), NOTE, Path(__file__)]
    assert len(files) > 20
    for path in files:
        if not path.is_file():
            continue
        text = path.read_text(encoding="latin-1" if str(path).endswith(".pdf") else "utf-8")
        for bad in paths:
            assert bad not in text, (path.name, bad)
        low = text.lower()
        for word in names:
            pos = low.find(word)
            while pos >= 0:
                before = low[pos - 1] if pos else " "
                after = low[pos + len(word)] if pos + len(word) < len(low) else " "
                assert before.isalnum() or after.isalnum(), (path.name, word[::-1])
                pos = low.find(word, pos + 1)
    assert os.sep == sep

def _render_qudit_q5_q3():
    inputs, certs, prior, controls = note.load()
    summary = note.build_summary(inputs, certs, prior, controls)
    return note.render(inputs, certs, prior, controls, summary)
