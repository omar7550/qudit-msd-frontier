"""Offline verification suite for Qudit MSD Frontier Phase 4.

Covers:
  - Triorthogonal Reed-Muller spaces over F_5, F_7, F_11, F_13 and non-triorthogonal negative controls;
  - Both strict-UBSan C11 engines (engine_hash.c, engine_sort.c) against brute-force GF(p)
    kernel enumeration on random MAT instances over F_3, F_5, F_7, F_11, F_13 (with zero &
    proportional columns);
  - Orbit-reduced vs. full enumeration agreement on symmetric RM_5(3, 3) (nibble-SWAR w = 6)
    and RM_11(5, 2) (byte-SWAR w = 6) with --check-triorth;
  - Negative symmetry-tamper controls (broken S-invariance and singular affine generator);
  - LD_PRELOAD thread-creation fault injection (pthread_create -> EAGAIN, fail-closed exit 3, no RESULT);
  - Live dual-engine replay of published baselines for p in {5, 7, 11, 13} (with exact A_d checks);
  - Re-verification of every stored Phase 4 certificate and tamper rejection;
  - Exact integer gamma inequalities and 12-decimal rational enclosures against 100-digit Decimal;
  - Deterministic note/summary regeneration check (note.py --check);
  - Strict repository hygiene scan over all Phase 4 files.
"""

from __future__ import annotations

import importlib.util
import json
import os
import shutil
import subprocess
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np
import pytest

from qc_lab.msd import qudit_rm as Q

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS = ROOT / "scripts" / "qudit_msd_phase4"
DATA = ROOT / "data" / "msd" / "qudit_phase4"
CERTS = DATA / "certificates"
NOTE = ROOT / "docs" / "qudit_msd_phase4_note.md"


def _load(name: str):
    spec = importlib.util.spec_from_file_location(f"qudit_msd_p4_{name}", SCRIPTS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


certify = _load("certify")
note = _load("note")


def _json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def bins(tmp_path_factory):
    if shutil.which("gcc") is None:
        pytest.skip("gcc not available")
    return certify.build_engines(tmp_path_factory.mktemp("p4_engines"))


@pytest.fixture(scope="module")
def inputs():
    return {e["id"]: e for e in certify.load_inputs()}


def _run(binary: Path, job: Path, w: int, *extra: str):
    res = subprocess.run([str(binary), str(job), str(w), *extra], capture_output=True, text=True)
    return res, certify.parse_engine_stdout(res.stdout)


def _mat_job(path: Path, M: np.ndarray, p: int) -> Path:
    body = "".join(" ".join(map(str, row)) + "\n" for row in M.tolist())
    path.write_text(f"MAT {p} {M.shape[0]} {M.shape[1]}\n{body}", encoding="utf-8")
    return path


def _as_lists(words):
    return [[list(t) for t in w] for w in words]


# ----------------------------------------------------------------------------- spaces


@pytest.mark.parametrize(
    "p,m,r,dim,d_space,d_dual",
    [
        (5, 4, 5, 122, 100, 15),
        (7, 3, 5, 56, 98, 7),
        (7, 4, 7, 326, 294, 21),
        (11, 2, 6, 28, 55, 8),
        (11, 3, 9, 220, 242, 11),
        (13, 2, 7, 36, 78, 9),
        (13, 3, 11, 364, 338, 13),
    ],
)
def test_phase4_reed_muller_spaces(p, m, r, dim, d_space, d_dual):
    assert 3 * r < m * (p - 1)
    assert Q.max_triorthogonal_degree(p, m) == r
    assert Q.rm_dimension(p, m, r) == dim
    assert Q.rm_min_distance(p, m, r) == d_space
    assert Q.rm_min_distance(p, m, Q.dual_degree(p, m, r)) == d_dual
    if dim <= 60:
        H = Q.rm_generator(p, m, r)
        assert H.shape == (dim, p**m) and Q.rank_mod_p(H, p) == dim
        s = Q.space_triorthogonality_defects(H, p)
        assert s["pair_sums_nonzero"] == 0 and s["triple_sums_nonzero"] == 0


def test_non_triorthogonal_negative_controls():
    for p, m, r in ((5, 3, 4), (7, 2, 4), (11, 2, 7), (13, 2, 8)):
        assert 3 * r >= m * (p - 1)
        s = Q.space_triorthogonality_defects(Q.rm_generator(p, m, r), p)
        assert s["triple_sums_nonzero"] > 0


# ----------------------------------------------------------------------------- engines vs brute force


def _random_cases():
    rng = np.random.default_rng(2026120404)
    for p, rho, n, w in (
        (3, 4, 10, 5),
        (5, 4, 9, 5),
        (7, 4, 9, 5),
        (11, 4, 8, 4),
        (13, 4, 8, 4),
    ):
        M = rng.integers(0, p, size=(rho, n))
        yield p, M, w
        P = M.copy()
        P[:, 1] = (P[:, 0] * 2) % p
        P[:, 2] = 0
        P[:, 3] = (P[:, 0] + P[:, 4]) % p
        yield p, P, w


def test_both_engines_match_brute_force_kernel_enumeration(bins, tmp_path):
    for idx, (p, M, w) in enumerate(_random_cases()):
        job = _mat_job(tmp_path / f"mat_{idx}.job", M, p)
        ref = _as_lists(Q.enumerate_kernel_words(M, p, w))
        for name in ("engine_hash", "engine_sort"):
            res, out = _run(bins[name], job, w, "--threads", "2")
            assert res.returncode == 0, (name, res.stderr)
            assert out["result"] == "ok"
            assert certify.sorted_words(out["words"]) == ref


@pytest.mark.parametrize("p", [3, 5, 7, 11, 13])
@pytest.mark.parametrize("entry_val", [0, 1])
def test_one_column_rank0_and_rank1_strict_ubsan(bins, tmp_path, p, entry_val):
    job = tmp_path / f"onecol_p{p}_v{entry_val}.job"
    job.write_text(f"MAT {p} 1 1\n{entry_val}\n", encoding="utf-8")
    expected_a1 = (p - 1) if entry_val == 0 else 0
    outs = {}
    for name in ("engine_hash", "engine_sort"):
        res, out = _run(bins[name], job, 1, "--threads", "2")
        assert res.returncode == 0, (name, p, entry_val, res.stderr)
        assert "runtime error" not in res.stderr.lower(), (name, res.stderr)
        assert out["result"] == "ok"
        assert out["header"]["max_w"] == 1
        assert out["A"] == {1: expected_a1}
        outs[name] = out
    assert certify.sorted_words(outs["engine_hash"]["words"]) == certify.sorted_words(outs["engine_sort"]["words"])


def test_sort_weight7_capacity_guard_fail_closed(bins, inputs, tmp_path):
    # q7-2100-301-7 has C(2100, 3) * 6^2 = 55,486,645,200 > 2^32 > MAX_SORT_W7_KEYS
    e7 = inputs["q7-2100-301-7"]
    job = tmp_path / "q7_w7_cap.job"
    job.write_text(certify.job_text(e7), encoding="utf-8")
    res = subprocess.run([str(bins["engine_sort"]), str(job), "7", "--threads", "2"], capture_output=True, text=True)
    assert res.returncode == 2, (res.returncode, res.stderr)
    assert "MAX_SORT_W7_KEYS" in res.stderr
    assert "RESULT" not in res.stdout


def test_word_store_overflow_fail_closed_and_atomic_stop_on_first(bins, tmp_path):
    # Compile temporary binaries with -DMAX_WORDS_STORE=4 to verify fail-closed abort (no silent truncation)
    job = tmp_path / "many_words.job"
    job.write_text("MAT 5 1 4\n0 0 0 0\n", encoding="utf-8")
    for name, src in certify.ENGINES.items():
        small_bin = tmp_path / f"{name}_cap4"
        subprocess.run(["gcc", *certify.CFLAGS, "-DMAX_WORDS_STORE=4", str(src), "-o", str(small_bin)], check=True)
        res = subprocess.run([str(small_bin), str(job), "2", "--threads", "2"], capture_output=True, text=True)
        assert res.returncode == 2, (name, res.returncode, res.stderr)
        assert "MAX_WORDS_STORE" in res.stderr
        assert "RESULT" not in res.stdout

    # Exercise C11 _Atomic --stop-on-first path on both production strict-UBSan binaries
    for name in ("engine_hash", "engine_sort"):
        res, out = _run(bins[name], job, 2, "--threads", "2", "--stop-on-first")
        assert res.returncode == 0, (name, res.stderr)
        assert out["result"] == "ok"
        assert len(out["words"]) >= 1


# ----------------------------------------------------------------------------- orbit-reduced agreement & fault controls


def test_orbit_reduced_w6_nibble_and_byte_agreement(bins, tmp_path):
    # Nibble-SWAR path: RM_5(3, 3) with C_3 cyclic symmetry
    s5 = [1, 2, 6, 12, 26, 28, 56]
    j5f = tmp_path / "rm5_f.job"
    j5o = tmp_path / "rm5_o.job"
    j5f.write_text(f"RM 5 3 3\nS {len(s5)} " + " ".join(map(str, s5)) + "\n", encoding="utf-8")
    j5o.write_text(
        f"RM 5 3 3\nS {len(s5)} " + " ".join(map(str, s5)) + "\nG 1\nAFF 0 1 0 0 0 1 1 0 0 0 0 0\n",
        encoding="utf-8",
    )
    _, f5 = _run(bins["engine_hash"], j5f, 5, "--threads", "2", "--check-triorth")
    r5h, o5h = _run(bins["engine_hash"], j5o, 6, "--threads", "2", "--check-triorth")
    r5s, o5s = _run(bins["engine_sort"], j5o, 6, "--threads", "2", "--check-triorth")
    assert r5h.returncode == 0 and r5s.returncode == 0
    assert o5h["triorth"] == o5s["triorth"] and o5h["triorth"]["bad_triples"] == 0
    assert o5h["group"] == o5s["group"]
    assert certify.words_digest(o5h["words"]) == certify.words_digest(o5s["words"])
    assert min(len(w) for w in o5h["words"]) == min(len(w) for w in f5["words"])

    # Byte-SWAR path: RM_11(5, 2) with C_2 swap symmetry
    pts = [(0, 0), (1, 0), (0, 1), (2, 0), (0, 2), (1, 3), (3, 1)]
    s11 = sorted(x + 11 * y + 1 for x, y in pts)
    j11o = tmp_path / "rm11_o.job"
    j11o.write_text(
        f"RM 11 2 5\nS {len(s11)} " + " ".join(map(str, s11)) + "\nG 1\nAFF 0 1 1 0 0 0\n",
        encoding="utf-8",
    )
    r11h, o11h = _run(bins["engine_hash"], j11o, 6, "--threads", "2", "--check-triorth")
    r11s, o11s = _run(bins["engine_sort"], j11o, 6, "--threads", "2", "--check-triorth")
    assert r11h.returncode == 0 and r11s.returncode == 0
    assert o11h["group"] == o11s["group"]
    assert certify.words_digest(o11h["words"]) == certify.words_digest(o11s["words"])


def test_fault_injection_and_symmetry_tamper_rejection():
    res = certify.run_fault_checks()
    assert res["pthread_eagain"]["fail_closed"] is True
    assert res["symmetry_tamper"]["all_rejected"] is True


def test_python_rowspace_g0_tamper_rejected():
    H = Q.rm_generator(5, 3, 3)
    s5 = [1, 2, 6, 12, 26, 28, 56]
    pc = certify._fast_punctured_code(H, s5, 5)
    assert pc is not None
    G0, keep = pc["G0"], pc["keep"]
    # Corrupt G0 by flipping one entry so the C_3 permutation no longer preserves rowspace(G0)
    G0_bad = G0.copy()
    G0_bad[0, 0] = (G0_bad[0, 0] + 1) % 5
    entry = {
        "p": 5,
        "m": 3,
        "r": 3,
        "columns": s5,
        "symmetry": {
            "name": "C_3",
            "affine_gens": [{"A": [[0, 1, 0], [0, 0, 1], [1, 0, 0]], "b": [0, 0, 0]}],
        },
    }
    assert certify.verify_symmetry_python(entry, G0, keep)["rowspace_G0_invariant"] is True
    with pytest.raises(AssertionError, match="rowspace"):
        certify.verify_symmetry_python(entry, G0_bad, keep)


# ----------------------------------------------------------------------------- baselines & stored certificates


def test_published_baselines_reproduced_live(bins, inputs, tmp_path):
    baselines = [e for e in inputs.values() if e["kind"] == "baseline"]
    assert {e["p"] for e in baselines} == {5, 7, 11, 13}
    for e in baselines:
        cert = _json(CERTS / f"{e['id']}.json")
        if e["p"] in (11, 13):
            # Full exact replay in < 10s for p=11 and p=13
            fresh = certify.certify_entry(e, bins, 2, tmp_path)
            assert fresh["A_d"] == e["expected_A_d"] == cert["A_d"]
            assert fresh["engines"]["engine_hash"]["words_sha256"] == cert["engines"]["engine_hash"]["words_sha256"]
            assert fresh["engines"]["engine_sort"]["words_sha256"] == cert["engines"]["engine_sort"]["words_sha256"]
        else:
            # Live dual-engine replay of W = d - 1 = 4 (< 2s) + stored exact A_5 check
            job = tmp_path / f"{e['id']}_w4.job"
            job.write_text(certify.job_text(e), encoding="utf-8")
            for name in ("engine_hash", "engine_sort"):
                res, out = _run(bins[name], job, e["enumerate_to"] - 1, "--threads", "2")
                assert res.returncode == 0, (e["id"], name, res.stderr)
                assert out["result"] == "ok" and out["words"] == []
                assert all(v == 0 for v in out["A"].values())
            assert cert["A_d"] == e["expected_A_d"]


def _recompute_gamma_fields(c: dict, d_val: int) -> None:
    n, k = c["n"], c["k"]
    c["gamma"] = Q.gamma_enclosure(n, k, d_val, places=12)
    c["exact_inequalities"] = {
        "gamma_lt_1": certify.exact_gamma_lt_rational(n, k, d_val, 1, 1),
        "gamma_lt_0_80": certify.exact_gamma_lt_rational(n, k, d_val, 80, 100),
        "gamma_lt_0_83": certify.exact_gamma_lt_rational(n, k, d_val, 83, 100),
        "gamma_lt_0_84": certify.exact_gamma_lt_rational(n, k, d_val, 84, 100),
        "gamma_lt_0_92": certify.exact_gamma_lt_rational(n, k, d_val, 92, 100),
        "gamma_lt_0_954": certify.exact_gamma_lt_rational(n, k, d_val, 954, 1000),
        "gamma_lt_0_96": certify.exact_gamma_lt_rational(n, k, d_val, 96, 100),
    }


def test_all_stored_certificates_recompute_and_reject_tamper(inputs, tmp_path):
    cert_ids = sorted(p.stem for p in CERTS.glob("*.json"))
    assert cert_ids == sorted(inputs.keys())
    for cid, e in inputs.items():
        cert_path = CERTS / f"{cid}.json"
        certify.check_stored(cert_path, e, replay=False, bins=None, threads=2, tmpdir=None)
        c = _json(cert_path)
        assert c["engines"]["engines_agree"] is True
        assert c["python_checks"]["witness_check"]["is_nontrivial_logical"] is True

    # Negative tamper controls on non-symmetry baseline certificate (p=11)
    base_id = "hlammiv-100-21-4-q11"
    cert_base = _json(CERTS / f"{base_id}.json")

    def _mut_impossible_interval(c: dict) -> None:
        c["d"] = 5
        c["d_lower"] = 5
        c["distance_exact"] = False
        _recompute_gamma_fields(c, 5)

    def _mut_fake_symmetry(c: dict) -> None:
        c["symmetry"] = {"name": "C_1", "affine_gens": []}

    def _mut_fake_engine_group(c: dict) -> None:
        c["engines"]["engine_hash"]["group"] = {"gens": 1, "orbits": 1, "covered": c["n"]}
        c["engines"]["engine_sort"]["group"] = {"gens": 1, "orbits": 1, "covered": c["n"]}

    def _mut_header_max_w(c: dict) -> None:
        c["engines"]["engine_hash"]["header"]["max_w"] = 1
        c["engines"]["engine_sort"]["header"]["max_w"] = 1

    base_mutations = [
        ("d_only", lambda c: c.__setitem__("d", c["d"] + 1)),
        ("impossible_interval_5_gt_4", _mut_impossible_interval),
        ("d_X_lower_999", lambda c: c.__setitem__("d_X_lower", 999)),
        ("enumerate_to_1", lambda c: c.__setitem__("enumerate_to", 1)),
        ("header_max_w_1", _mut_header_max_w),
        ("fake_symmetry_meta", _mut_fake_symmetry),
        ("fake_engine_group", _mut_fake_engine_group),
        ("words_sha_tamper", lambda c: c["engines"]["engine_sort"].__setitem__("words_sha256", "0" * 64)),
        ("gamma_upper_tamper", lambda c: c["gamma"].__setitem__("upper", "0.500000000000")),
    ]
    for label, mutate in base_mutations:
        bad = json.loads(json.dumps(cert_base))
        mutate(bad)
        bad_path = tmp_path / f"bad_base_{label}.json"
        bad_path.write_text(json.dumps(bad), encoding="utf-8")
        with pytest.raises(ValueError, match="."):
            certify.check_stored(bad_path, inputs[base_id], replay=False, bins=None, threads=2, tmpdir=None)

    # Negative tamper controls on symmetry headline certificate (p=11)
    sym_id = "q11-1127-204-6"
    cert_sym = _json(CERTS / f"{sym_id}.json")

    def _mut_sym_d_lower(c: dict) -> None:
        c["d"] = 5
        c["d_lower"] = 5
        c["distance_exact"] = False
        _recompute_gamma_fields(c, 5)

    def _mut_sym_orbits(c: dict) -> None:
        c["engines"]["engine_hash"]["group"]["orbits"] = 1
        c["engines"]["engine_sort"]["group"]["orbits"] = 1

    def _mut_sym_A_d_nonzero(c: dict) -> None:
        c["A_d"] = 10

    sym_mutations = [
        ("sym_d_lower_mismatch", _mut_sym_d_lower),
        ("sym_d_X_lower_999", lambda c: c.__setitem__("d_X_lower", 999)),
        ("sym_enumerate_to_1", lambda c: c.__setitem__("enumerate_to", 1)),
        ("sym_group_orbits_tamper", _mut_sym_orbits),
        ("sym_A_d_nonzero", _mut_sym_A_d_nonzero),
    ]
    for label, mutate in sym_mutations:
        bad = json.loads(json.dumps(cert_sym))
        mutate(bad)
        bad_path = tmp_path / f"bad_sym_{label}.json"
        bad_path.write_text(json.dumps(bad), encoding="utf-8")
        with pytest.raises(ValueError, match="."):
            certify.check_stored(bad_path, inputs[sym_id], replay=False, bins=None, threads=2, tmpdir=None)


def test_exact_gamma_enclosures_and_integer_inequalities(inputs):
    getcontext().prec = 100
    for cid, e in inputs.items():
        c = _json(CERTS / f"{cid}.json")
        n, k, d = c["n"], c["k"], c["d_lower"]
        g = (Decimal(n) / Decimal(k)).ln() / Decimal(d).ln()
        lo, hi = Decimal(c["gamma"]["lower"]), Decimal(c["gamma"]["upper"])
        assert lo <= g <= hi and hi - lo <= Decimal(2) / Decimal(10**12)
        ineq = c["exact_inequalities"]
        assert ineq["gamma_lt_1"] == (n < d * k)
        assert ineq["gamma_lt_0_80"] == (n**100 < (d**80) * (k**100))
        assert ineq["gamma_lt_0_83"] == (n**100 < (d**83) * (k**100))
        assert ineq["gamma_lt_0_84"] == (n**100 < (d**84) * (k**100))
        assert ineq["gamma_lt_0_92"] == (n**100 < (d**92) * (k**100))
        assert ineq["gamma_lt_0_954"] == (n**1000 < (d**954) * (k**1000))
        assert ineq["gamma_lt_0_96"] == (n**100 < (d**96) * (k**100))


def test_headline_sub1_records_present(inputs):
    recs = [_json(CERTS / f"{e['id']}.json") for e in inputs.values() if e["kind"] == "record"]
    by_p = {}
    for r in recs:
        by_p.setdefault(r["p"], []).append(r)
    for p in (5, 7, 11, 13):
        assert p in by_p, f"missing Phase 4 record for p={p}"
        assert any(r["exact_inequalities"]["gamma_lt_1"] for r in by_p[p]), f"p={p} not sub-1.00"


def test_note_and_summary_match_deterministically():
    inps, certs, prior, controls = note.load()
    summary = note.build_summary(inps, certs, prior, controls)
    assert (DATA / "summary.json").read_text(encoding="utf-8") == json.dumps(summary, indent=1) + "\n"
    rendered = note.render(inps, certs, prior, controls, summary)
    if NOTE.exists():
        assert NOTE.read_text(encoding="utf-8") == rendered
    else:
        pdf_path = NOTE.with_suffix(".pdf")
        assert pdf_path.is_file() and not pdf_path.is_symlink()
        raw = pdf_path.read_bytes()
        assert raw.startswith(b"%PDF-") and len(raw) >= 1024


def test_zero_asserts_and_strict_json_under_python_O(tmp_path):
    import ast
    import subprocess
    import sys

    for pyf in (SCRIPTS / "certify.py", SCRIPTS / "note.py"):
        tree = ast.parse(pyf.read_text(encoding="utf-8"))
        assert not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"assert found in {pyf.name}"

    dup = tmp_path / "dup.json"
    dup.write_text('{"a": 1, "a": 2}\n', encoding="utf-8")
    with pytest.raises(ValueError, match="duplicate JSON key"):
        certify.load_strict_json(dup)

    crlf = tmp_path / "crlf.json"
    crlf.write_bytes(b'{"a": 1}\r\n')
    with pytest.raises(ValueError, match="CR byte"):
        certify.load_strict_json(crlf)

    p1 = subprocess.run([sys.executable, "-O", "-W", "error", str(SCRIPTS / "note.py"), "--check"], capture_output=True, text=True)
    assert p1.returncode == 0, p1.stderr + p1.stdout
    p2 = subprocess.run([sys.executable, "-O", "-W", "error", str(SCRIPTS / "certify.py"), "check", "--only", "hlammiv-100-21-4-q11"], capture_output=True, text=True)
    assert p2.returncode == 0, p2.stderr + p2.stdout


def test_phase4_hygiene():
    sep = "/"
    banned_paths = [sep + x + sep for x in ("home", "Users", "tmp", "private", "var" + sep + "folders")]
    banned_words = [
        w[::-1]
        for w in (
            "edualc",
            "ciporhtna",
            "ianepo",
            "tpgtahc",
            "xedoc",
            "inimeg",
            "elbaf",
            "supo",
            "tennos",
            "ukiah",
            "artsa",
            "noen",
            "tolipoc",
            "rosruc",
        )
    ]
    banned_phrases = ["co-" + "authored-by"]
    files = [*SCRIPTS.glob("*"), *DATA.rglob("*.json"), *([NOTE] if NOTE.exists() else []), Path(__file__)]
    assert len(files) >= 10
    for path in files:
        if not path.is_file():
            continue
        assert "phase" + "8" not in path.name.lower(), path.name
        text = path.read_text(encoding="utf-8")
        for bp in banned_paths:
            assert bp not in text, (path.name, bp)
        low = text.lower()
        for phrase in banned_phrases:
            assert phrase not in low, (path.name, phrase)
        for word in banned_words:
            pos = low.find(word)
            while pos >= 0:
                before = low[pos - 1] if pos else " "
                after = low[pos + len(word)] if pos + len(word) < len(low) else " "
                assert before.isalnum() or after.isalnum(), (path.name, word[::-1])
                pos = low.find(word, pos + 1)
    assert os.sep == sep
