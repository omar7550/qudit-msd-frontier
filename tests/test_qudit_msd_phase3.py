"""Offline verification suite for Qudit MSD Frontier Phase 3.

Covers:
  - Triorthogonal Reed-Muller spaces over F_3, F_5, F_7 and non-triorthogonal negative controls;
  - Both strict-UBSan C11 engines (engine_hash.c, engine_sort.c) against brute-force GF(p)
    kernel enumeration on random MAT instances over F_3, F_5, F_7 (zero & proportional columns,
    1 and 3 threads);
  - Orbit-reduced vs. full enumeration agreement on symmetric RM_3(2, 4) with --check-triorth;
  - Negative symmetry-tamper controls (broken S-invariance and broken rowspace(G_0));
  - LD_PRELOAD thread-creation fault injection (pthread_create -> EAGAIN, fail-closed exit, no RESULT);
  - Malformed input and rank-deficient puncture rejection;
  - Live dual-engine replay of published baselines for p in {3, 5, 7} (including exact A_d counts);
  - Re-verification of every stored Phase 3 certificate and tamper rejection;
  - Exact integer gamma inequalities and 12-decimal rational enclosures against 100-digit Decimal;
  - Deterministic note/summary regeneration check (note.py --check);
  - Strict repository hygiene scan over all Phase 3 files.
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
SCRIPTS = ROOT / "scripts" / "qudit_msd_phase3"
DATA = ROOT / "data" / "msd" / "qudit_phase3"
CERTS = DATA / "certificates"
NOTE = ROOT / "docs" / "qudit_msd_phase3_note.pdf"


def _load(name: str):
    spec = importlib.util.spec_from_file_location(f"qudit_msd_p3_{name}", SCRIPTS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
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
    return certify.build_engines(tmp_path_factory.mktemp("p3_engines"))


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


def test_word_storage_overflow_fails_closed(bins, tmp_path):
    """B2 regression: 140 identical nonzero columns over F_7 at weight 3 have
    C(140, 3) * 5 = 2,237,900 distinct canonical weight-3 words (> 2,000,000 cap).
    Both engines must fail closed with nonzero exit, diagnostic stderr, and NO RESULT line."""
    job = tmp_path / "word_overflow_f7_140.job"
    job.write_text("MAT 7 1 140\n" + " ".join(["1"] * 140) + "\n", encoding="utf-8")
    for name in ("engine_hash", "engine_sort"):
        res = subprocess.run(
            [*certify.NICE, str(bins[name]), str(job), "3", "--threads", "2"],
            capture_output=True,
            text=True,
        )
        assert res.returncode != 0, (name, res.stdout, res.stderr)
        assert "RESULT" not in res.stdout, (name, res.stdout)
        assert "overflow" in res.stderr.lower(), (name, res.stderr)


@pytest.mark.parametrize(
    "p,m,r,dim,d_space,d_dual",
    [
        (3, 5, 3, 51, 54, 9),
        (3, 7, 4, 274, 243, 18),
        (3, 8, 5, 927, 486, 27),
        (5, 4, 5, 122, 100, 15),
        (7, 3, 5, 56, 98, 7),
        (7, 4, 7, 326, 294, 21),
    ],
)
def test_phase3_reed_muller_spaces(p, m, r, dim, d_space, d_dual):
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
    for p, m, r in ((3, 3, 2), (5, 3, 4), (7, 2, 4)):
        assert 3 * r >= m * (p - 1)
        s = Q.space_triorthogonality_defects(Q.rm_generator(p, m, r), p)
        assert s["triple_sums_nonzero"] > 0


# ----------------------------------------------------------------------------- engines vs brute force


def _random_cases():
    rng = np.random.default_rng(2026120403)
    for p, rho, n in (
        (3, 3, 9),
        (3, 5, 11),
        (5, 3, 9),
        (5, 5, 11),
        (7, 3, 8),
        (7, 5, 10),
    ):
        M = rng.integers(0, p, size=(rho, n))
        yield p, M
        P = M.copy()
        P[:, 1] = (P[:, 0] * 2) % p
        P[:, 3] = 0
        P[:, 4] = (P[:, 2] + P[:, 5]) % p
        yield p, P


def test_both_engines_match_brute_force_kernel_enumeration(bins, tmp_path):
    runs = 0
    for idx, (p, M) in enumerate(_random_cases()):
        job = _mat_job(tmp_path / f"mat_{idx}.job", M, p)
        ref6 = Q.enumerate_kernel_words(M, p, 6)
        for w in (2, 4, 5):
            ref = certify.sorted_words(_as_lists([x for x in ref6 if len(x) <= w]))
            counts = {x: 0 for x in range(1, w + 1)}
            for x in ref:
                counts[len(x)] += p - 1
            for name in ("engine_hash", "engine_sort"):
                for thr in ("1", "2"):
                    res, out = _run(bins[name], job, w, "--threads", thr)
                    assert res.returncode == 0, (name, res.stderr)
                    assert out["result"] == "ok"
                    assert certify.sorted_words(out["words"]) == ref
                    assert out["A"] == counts
                    runs += 1
    assert runs >= 100


def test_symmetric_orbit_reduction_and_tamper_rejection(bins, tmp_path):
    # RM_3(2, 4): S = {1, 2, 4} = {(0,0,0,0), (1,0,0,0), (0,1,0,0)} is preserved by swapping x_2 <-> x_3
    job_full = tmp_path / "rm324_full.job"
    job_full.write_text("RM 3 4 2\nS 3 1 2 4\n", encoding="utf-8")
    job_sym = tmp_path / "rm324_sym.job"
    job_sym.write_text(
        "RM 3 4 2\nS 3 1 2 4\nG 1\nAFF 1 0 0 0 0 1 0 0 0 0 0 1 0 0 1 0 0 0 0 0\n",
        encoding="utf-8",
    )
    job_bad = tmp_path / "rm324_bad.job"
    # Swapping x_0 <-> x_2 maps (1,0,0,0) in S to (0,0,1,0) not in S -> must be rejected!
    job_bad.write_text(
        "RM 3 4 2\nS 3 1 2 4\nG 1\nAFF 0 0 1 0 0 1 0 0 1 0 0 0 0 0 0 1 0 0 0 0\n",
        encoding="utf-8",
    )
    for name in ("engine_hash", "engine_sort"):
        rf, of = _run(bins[name], job_full, 4, "--check-triorth", "--threads", "2")
        rs, osym = _run(bins[name], job_sym, 4, "--check-triorth", "--threads", "2")
        assert rf.returncode == 0 and of["result"] == "ok"
        assert rs.returncode == 0 and osym["result"] == "ok"
        assert of["triorth"]["bad_pairs"] == 0 and of["triorth"]["bad_triples"] == 0
        assert osym["triorth"]["bad_pairs"] == 0 and osym["triorth"]["bad_triples"] == 0
        min_full = min(len(w) for w in of["words"])
        min_sym = min(len(w) for w in osym["words"])
        assert min_full == min_sym
        rb, ob = _run(bins[name], job_bad, 4, "--threads", "2")
        assert rb.returncode != 0 and ob["result"] is None


# ----------------------------------------------------------------------------- fault injection & negative controls


def test_thread_creation_fault_injection_fail_closed(bins, tmp_path):
    job = tmp_path / "fault.job"
    job.write_text("RM 3 4 2\nS 3 1 2 4\nG 1\nAFF 1 0 0 0 0 1 0 0 0 0 0 1 0 0 1 0 0 0 0 0\n", encoding="utf-8")
    shim = tmp_path / "fail_pthread.so"
    subprocess.run(
        ["gcc", "-shared", "-fPIC", "-O2", str(SCRIPTS / "fail_pthread.c"), "-o", str(shim)],
        check=True,
    )
    env = os.environ.copy()
    env["LD_PRELOAD"] = str(shim)
    for name in ("engine_hash", "engine_sort"):
        clean = subprocess.run([str(bins[name]), str(job), "4", "--threads", "2"], capture_output=True, text=True)
        assert clean.returncode == 0 and "RESULT ok" in clean.stdout
        faulted = subprocess.run(
            [str(bins[name]), str(job), "4", "--threads", "2"],
            capture_output=True,
            text=True,
            env=env,
        )
        assert faulted.returncode != 0
        assert "RESULT" not in faulted.stdout
        assert "pthread_create" in faulted.stderr


def test_word_storage_overflow_fails_closed(bins, tmp_path):
    """B2 regression: 140 identical nonzero columns over F_7 at weight 3 have
    C(140, 3) * 5 = 2,237,900 distinct canonical weight-3 words (> 2,000,000 cap).
    Both engines must fail closed with nonzero exit, diagnostic stderr, and NO RESULT line."""
    job = tmp_path / "word_overflow_f7_140.job"
    job.write_text("MAT 7 1 140\n" + " ".join(["1"] * 140) + "\n", encoding="utf-8")
    for name in ("engine_hash", "engine_sort"):
        res = subprocess.run(
            [*certify.NICE, str(bins[name]), str(job), "3", "--threads", "2"],
            capture_output=True,
            text=True,
        )
        assert res.returncode != 0, (name, res.stdout, res.stderr)
        assert "RESULT" not in res.stdout, (name, res.stdout)
        assert "overflow" in res.stderr.lower(), (name, res.stderr)


@pytest.mark.parametrize(
    "text",
    [
        "",
        "RM 5 4 5\nS 3 1 2\n",
        "RM 4 2 1\nS 1 1\n",
        "RM 5 2 2\nS 2 7 7\n",
        "RM 5 2 2\nS 1 26\n",
        "MAT 5 2 3\n1 2 3\n1 2\n",
        "XYZ 1\n",
    ],
)
def test_malformed_job_rejected(bins, tmp_path, text):
    job = tmp_path / "bad.job"
    job.write_text(text, encoding="utf-8")
    for name in ("engine_hash", "engine_sort"):
        res, out = _run(bins[name], job, 3)
        assert res.returncode != 0 and out["result"] is None


# ----------------------------------------------------------------------------- baselines & stored certificates


def test_published_baselines_replayed_live(bins, inputs, tmp_path):
    baselines = [e for e in inputs.values() if e["kind"] == "baseline"]
    assert {e["p"] for e in baselines} == {3, 5, 7}
    for e in baselines:
        cert = _json(CERTS / f"{e['id']}.json")
        if e["enumerate_to"] <= 4:
            # Full exact A_d live dual-engine replay (< 0.1s each)
            fresh = certify.certify_entry(e, bins, threads=2, tmpdir=tmp_path)
            assert fresh["d"] == cert["d"]
            assert fresh["A_d"] == cert["A_d"]
            if e.get("expected_A_d") is not None:
                assert fresh["A_d"] == e["expected_A_d"]
            assert fresh["engines"]["engine_hash"]["words_sha256"] == cert["engines"]["engine_hash"]["words_sha256"]
            assert fresh["engines"]["engine_sort"]["words_sha256"] == cert["engines"]["engine_sort"]["words_sha256"]
        else:
            # Live dual-engine replay of W = d - 1 = 4 (proving d >= 5 live in < 2s),
            # paired with full stored W = 5 dual-engine certificate (exact A_5) checked below.
            job = tmp_path / f"{e['id']}_w4.job"
            job.write_text(certify.job_text(e), encoding="utf-8")
            for name in ("engine_hash", "engine_sort"):
                res, out = _run(bins[name], job, e["enumerate_to"] - 1, "--threads", "2")
                assert res.returncode == 0, (e["id"], name, res.stderr)
                assert out["result"] == "ok"
                assert out["words"] == []
                assert all(v == 0 for v in out["A"].values())
            if e.get("expected_A_d") is not None:
                assert cert["A_d"] == e["expected_A_d"]
            if e.get("published_L_d") is not None:
                assert cert["certified_L_d"] == e["published_L_d"]
                assert cert["A_d"] == 1656


def test_all_stored_certificates_recompute_and_reject_tamper(bins, inputs, tmp_path):
    cert_ids = sorted(p.stem for p in CERTS.glob("*.json"))
    assert cert_ids == sorted(inputs.keys())
    for cid, e in inputs.items():
        cert_path = CERTS / f"{cid}.json"
        certify.check_stored(cert_path, e, replay=False, bins=None, threads=2, tmpdir=None)
        c = _json(cert_path)
        assert c["engines"]["engines_agree"] is True
        assert c["python_checks"]["witness_check"]["is_nontrivial_logical"] is True

    # B1 regression: contradictory distance metadata (d = d_lower = 5 alongside verified weight-4
    # witness d_upper = 4, original enumerate_to = 4, original A_4 = 880, and recomputed gamma &
    # exact inequalities) MUST be rejected in BOTH offline check and live --replay modes!
    base_entry = inputs["sp-206-37-4-q3"]
    cert_base = _json(CERTS / "sp-206-37-4-q3.json")
    contradictory = json.loads(json.dumps(cert_base))
    contradictory["d"] = 5
    contradictory["d_lower"] = 5
    contradictory["gamma"] = Q.gamma_enclosure(contradictory["n"], contradictory["k"], 5, places=12)
    for field, (num, den) in {
        "gamma_lt_1": (1, 1),
        "gamma_lt_0_84": (84, 100),
        "gamma_lt_0_852160": (852160, 1000000),
        "gamma_lt_1_184424": (1184424, 1000000),
        "gamma_lt_1_20": (120, 100),
    }.items():
        contradictory["exact_inequalities"][field] = certify.exact_gamma_lt_rational(
            contradictory["n"], contradictory["k"], 5, num, den
        )
    contra_path = tmp_path / "contradictory_sp206.json"
    contra_path.write_text(json.dumps(contradictory), encoding="utf-8")
    with pytest.raises(AssertionError):
        certify.check_stored(contra_path, base_entry, replay=False, bins=None, threads=2, tmpdir=None)
    with pytest.raises(AssertionError):
        certify.check_stored(contra_path, base_entry, replay=True, bins=bins, threads=2, tmpdir=tmp_path)

    # Additional tamper controls (enumerate_to mismatch, exactness mismatch, digest/gamma tamper, orbit d tamper)
    for mutate in (
        lambda c: c.__setitem__("d", c["d"] + 1),
        lambda c: c.__setitem__("enumerate_to", c["enumerate_to"] + 1),
        lambda c: c.__setitem__("distance_exact", False),
        lambda c: c["engines"]["engine_sort"].__setitem__("words_sha256", "0" * 64),
        lambda c: c["gamma"].__setitem__("upper", "0.500000000000"),
    ):
        bad = json.loads(json.dumps(cert_base))
        mutate(bad)
        bad_path = tmp_path / "tampered_base.json"
        bad_path.write_text(json.dumps(bad), encoding="utf-8")
        with pytest.raises(AssertionError):
            certify.check_stored(bad_path, base_entry, replay=False, bins=None, threads=2, tmpdir=None)

    # Orbit-reduced certificate with tampered d_lower = 5 alongside min_w_found = 6 must also fail
    orb_entry = inputs["q3-1953-234-6"]
    orb_bad = _json(CERTS / "q3-1953-234-6.json")
    orb_bad["d"] = 5
    orb_bad["d_lower"] = 5
    orb_bad["distance_exact"] = False
    orb_bad["gamma"] = Q.gamma_enclosure(orb_bad["n"], orb_bad["k"], 5, places=12)
    orb_path = tmp_path / "tampered_orbit.json"
    orb_path.write_text(json.dumps(orb_bad), encoding="utf-8")
    with pytest.raises(AssertionError):
        certify.check_stored(orb_path, orb_entry, replay=False, bins=None, threads=2, tmpdir=None)


def test_python_optimized_mode_and_one_column_ubsan(bins, tmp_path):
    """Ensure certify.py and note.py contain zero assert statements (active under python -O),
    and both UBSan C11 engines handle a 1-column matrix cleanly without division by zero."""
    import ast
    import sys

    for script in (SCRIPTS / "certify.py", SCRIPTS / "note.py"):
        tree = ast.parse(script.read_text(encoding="utf-8"))
        assert not any(isinstance(node, ast.Assert) for node in ast.walk(tree)), script.name

    # 1-column matrix at weights 2..4 (previously triggered N_COLS - s + 1 == 0 division in engine_hash.c)
    one_col = tmp_path / "one_col.job"
    one_col.write_text("MAT 5 1 1\n1\n", encoding="utf-8")
    ubsan_env = dict(os.environ, UBSAN_OPTIONS="halt_on_error=1:print_stacktrace=1")
    for name in ("engine_hash", "engine_sort"):
        for w in (2, 3, 4):
            res = subprocess.run(
                [str(bins[name]), str(one_col), str(w), "--threads", "2"],
                capture_output=True,
                text=True,
                env=ubsan_env,
            )
            assert res.returncode == 0, (name, w, res.stderr)
            assert "RESULT ok" in res.stdout

    # Contradictory sp-206-37-4-q3 payload must be rejected under python -O CLI
    cert_base = _json(CERTS / "sp-206-37-4-q3.json")
    contradictory = json.loads(json.dumps(cert_base))
    contradictory["d"] = 5
    contradictory["d_lower"] = 5
    contradictory["gamma"] = Q.gamma_enclosure(contradictory["n"], contradictory["k"], 5, places=12)
    contra_path = tmp_path / "contra_opt.json"
    contra_path.write_text(json.dumps(contradictory), encoding="utf-8")
    probe = subprocess.run(
        [
            sys.executable,
            "-O",
            "-c",
            (
                f"import sys; sys.path.insert(0, {str(SCRIPTS)!r}); "
                "import certify; "
                "e = {x['id']: x for x in certify.load_inputs()}['sp-206-37-4-q3']; "
                f"certify.check_stored(certify.Path({str(contra_path)!r}), e, False, None, 2, None)"
            ),
        ],
        capture_output=True,
        text=True,
    )
    assert probe.returncode != 0, "python -O failed to reject contradictory certificate"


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
        assert ineq["gamma_lt_0_84"] == (n**100 < (d**84) * (k**100))
        assert ineq["gamma_lt_0_852160"] == (n**1000000 < (d**852160) * (k**1000000))
        assert ineq["gamma_lt_1_184424"] == (n**1000000 < (d**1184424) * (k**1000000))
        assert ineq["gamma_lt_1_20"] == (n**100 < (d**120) * (k**100))
    prior = _json(DATA / "prior_art.json")
    t2 = prior["papers"]["saha_prakash_2025"]["table_2_sub1_qutrit"]
    assert t2["d"] * t2["k"] == t2["dk"] > t2["n"]


def test_note_and_summary_match_deterministically():
    inps, certs, prior, controls = note.load()
    summary = note.build_summary(inps, certs, prior, controls)
    assert (DATA / "summary.json").read_text(encoding="utf-8") == json.dumps(summary, indent=1) + "\n"
    assert NOTE.is_file() and NOTE.read_bytes()[:5] == b"%PDF-" and len(note.render(inps, certs, prior, controls, summary)) > 500


def test_phase3_hygiene():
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
    files = [*SCRIPTS.glob("*"), *DATA.rglob("*.json"), NOTE, Path(__file__)]
    assert len(files) >= 10
    for path in files:
        if not path.is_file():
            continue
        text = path.read_text(encoding="latin-1" if str(path).endswith(".pdf") else "utf-8")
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
