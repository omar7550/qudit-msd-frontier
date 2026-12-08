"""Offline verification suite for Qudit MSD Frontier Phase 5.

Covers:
  - Triorthogonal Reed-Muller spaces across all 7 primes p in {3, 5, 7, 11, 13, 17, 19}
    plus non-triorthogonal negative controls;
  - Both strict-ISO-C11 UBSan engines against brute-force GF(p) kernel enumeration
    across all 7 primes (including zero/proportional columns and 1-col edge cases);
  - Source-staged compilation (zero TOCTOU: read once, hash bytes, stage private copy,
    compile staged copy, reject symlink sources);
  - C11 hardening: upfront CLI validation (rc=1), strict token reader rejecting
    CR/NUL/overflow/junk (rc=2), finish_stdout() /dev/full check (rc=4),
    MAX_WORDS_STORE fail-closed (rc=2), MAX_SORT_W7_KEYS fail-closed (rc=2), and
    thread-count-independent canonical output (--threads 1 == --threads 3);
  - Orbit-reduced w=6 and w=7 dual-engine agreement (including p=17, 19 general byte paths);
  - Zero-float and zero-ast.Assert enforcement on Phase 5 runtime scripts and JSON artifacts;
  - Recursive strict_json_equal tamper rejection, exact key set enforcement, and fail-closed
    renderer validation;
  - Live published baseline replay, stored certificate verification, 100-digit Decimal gamma check,
    python -O note --check, and repository hygiene scan.
"""

from __future__ import annotations

import ast
import copy
import importlib.util
import shutil
import subprocess
import sys
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np
import pytest

from qc_lab.msd import qudit_rm as Q

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS = ROOT / "scripts"
DATA = ROOT / "data" / "qudit_msd_phase5"
NOTE = ROOT / "docs" / "qudit_msd_phase5_note.md"


def _load(mod_name: str, rel_path: str):
    spec = importlib.util.spec_from_file_location(mod_name, ROOT / rel_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


certify = _load("qudit_msd_p5_certify", "scripts/certify_qudit_msd_phase5.py")
renderer = _load("qudit_msd_p5_render", "scripts/render_qudit_msd_phase5_note.py")


@pytest.fixture(scope="module")
def bins(tmp_path_factory):
    if shutil.which("gcc") is None:
        pytest.skip("gcc not available")
    return certify.build_engines(tmp_path_factory.mktemp("p5_ubsan_bins"))


def _run(binary: Path, job: Path, w: int, *extra: str, env: dict | None = None):
    res = subprocess.run([str(binary), str(job), str(w), *extra], capture_output=True, text=True, env=env)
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
        (3, 5, 3, 51, 54, 9),
        (5, 4, 5, 122, 100, 15),
        (7, 3, 5, 56, 98, 7),
        (11, 2, 6, 28, 55, 8),
        (11, 3, 9, 220, 242, 11),
        (13, 2, 7, 36, 78, 9),
        (13, 3, 11, 364, 338, 13),
        (17, 2, 10, 66, 119, 12),
        (19, 2, 11, 78, 152, 13),
    ],
)
def test_phase5_reed_muller_spaces(p, m, r, dim, d_space, d_dual):
    assert 3 * r < m * (p - 1)
    assert Q.max_triorthogonal_degree(p, m) == r
    assert Q.rm_dimension(p, m, r) == dim
    assert Q.rm_min_distance(p, m, r) == d_space
    assert Q.rm_min_distance(p, m, Q.dual_degree(p, m, r)) == d_dual
    if dim <= 80:
        H = Q.rm_generator(p, m, r)
        assert H.shape == (dim, p**m) and Q.rank_mod_p(H, p) == dim
        s = Q.space_triorthogonality_defects(H, p)
        assert s["pair_sums_nonzero"] == 0 and s["triple_sums_nonzero"] == 0


def test_non_triorthogonal_negative_controls():
    for p, m, r in ((5, 3, 4), (7, 2, 4), (11, 2, 7), (13, 2, 8), (17, 2, 11), (19, 2, 12)):
        assert 3 * r >= m * (p - 1)
        s = Q.space_triorthogonality_defects(Q.rm_generator(p, m, r), p)
        assert s["triple_sums_nonzero"] > 0


# ----------------------------------------------------------------------------- Source-staged compile & UBSan differential


def test_source_staged_compilation_and_hash_enforcement(tmp_path):
    if shutil.which("gcc") is None:
        pytest.skip("gcc not available")
    out_dir = tmp_path / "staged_build"
    built, shas = certify.build_engines_staged(out_dir)
    for name, src in certify.ENGINES.items():
        staged_c = out_dir / f"{name}.staged.c"
        assert staged_c.is_file()
        assert built[name].is_file()
        assert shas[name] == certify.sha256_bytes(staged_c.read_bytes())
        assert shas[name] == certify.sha256_file(src)

    # Wrong expected SHA must fail closed before compiling
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        certify.build_engines_staged(tmp_path / "bad_sha", expected_shas={"engine_hash": "0" * 64})

    # Symlink rejection on sha256_file / load_strict_json
    real_f = tmp_path / "real.json"
    real_f.write_text('{"a": 1}\n', encoding="utf-8")
    link_f = tmp_path / "link.json"
    link_f.symlink_to(real_f)
    with pytest.raises(ValueError, match="non-symlink"):
        certify.sha256_file(link_f)
    with pytest.raises(ValueError, match="non-symlink"):
        certify.load_strict_json(link_f)


def test_both_engines_ubsan_match_brute_force_all_7_primes(bins, tmp_path):
    rng = np.random.default_rng(2026120805)
    cases = [
        (3, 4, 9, 5),
        (5, 4, 8, 5),
        (7, 4, 8, 4),
        (11, 4, 7, 4),
        (13, 4, 7, 4),
        (17, 4, 6, 4),
        (19, 4, 6, 4),
    ]
    for idx, (p, rho, n, w) in enumerate(cases):
        M = rng.integers(0, p, size=(rho, n))
        P = M.copy()
        P[:, 1] = (P[:, 0] * 2) % p
        P[:, 2] = 0
        P[:, 3] = (P[:, 0] + P[:, 4]) % p
        for tag, mat in (("rand", M), ("struct", P)):
            job = _mat_job(tmp_path / f"mat_{idx}_{tag}.job", mat, p)
            ref = _as_lists(Q.enumerate_kernel_words(mat, p, w))
            for name in ("engine_hash", "engine_sort"):
                res, out = _run(bins[name], job, w, "--threads", "2")
                assert res.returncode == 0, (name, p, tag, res.stderr)
                assert "runtime error" not in res.stderr.lower(), (name, res.stderr)
                assert out["result"] == "ok"
                assert certify.sorted_words(out["words"]) == ref


@pytest.mark.parametrize("p", [3, 5, 7, 11, 13, 17, 19])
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
        assert out["A"] == {1: expected_a1}
        outs[name] = out
    assert certify.sorted_words(outs["engine_hash"]["words"]) == certify.sorted_words(outs["engine_sort"]["words"])


# ----------------------------------------------------------------------------- C11 hardening & controls


def test_cli_validation_and_strict_reader_rejections(bins, tmp_path):
    good = tmp_path / "good.job"
    good.write_text("MAT 17 2 3\n1 0 1\n0 1 1\n", encoding="utf-8")

    # Upfront CLI rejections must return rc == 1 and emit no RESULT
    bad_cli_args = [
        [str(good)],
        [str(good), "0"],
        [str(good), "9"],
        [str(good), "2", "--threads"],
        [str(good), "2", "--threads", "0"],
        [str(good), "2", "--threads", "17"],
        [str(good), "2", "--threads", "abc"],
        [str(good), "2", "--threads", "1", "--threads", "2"],
        [str(good), "2", "--check-triorth", "--check-triorth"],
        [str(good), "2", "--stop-on-first", "--stop-on-first"],
        [str(good), "2", "--unknown-flag"],
    ]
    for name in ("engine_hash", "engine_sort"):
        for argv in bad_cli_args:
            r = subprocess.run([str(bins[name]), *argv], capture_output=True, text=True)
            assert r.returncode == 1, (name, argv, r.returncode, r.stderr)
            assert "RESULT" not in r.stdout

    # Strict token reader rejections (rc == 2, no RESULT)
    bad_jobs = {
        "cr_byte": b"MAT 17 1 1\r\n0\r\n",
        "nul_byte": b"MAT 17 1 1\n0\x00\n",
        "overflow_u64": b"MAT 999999999999999999999999 1 1\n0\n",
        "entry_ge_p": b"MAT 17 1 1\n17\n",
        "negative_entry": b"MAT 17 1 1\n-1\n",
        "trailing_junk": b"MAT 17 1 1\n0\nEXTRA_TOKEN\n",
    }
    for label, payload in bad_jobs.items():
        jf = tmp_path / f"bad_{label}.job"
        jf.write_bytes(payload)
        for name in ("engine_hash", "engine_sort"):
            r = subprocess.run([str(bins[name]), str(jf), "1"], capture_output=True, text=True)
            assert r.returncode == 2, (name, label, r.returncode, r.stderr)
            assert "RESULT" not in r.stdout


def test_finish_stdout_dev_full_fails_closed(bins, tmp_path):
    if not Path("/dev/full").exists():
        pytest.skip("/dev/full not available")
    job = tmp_path / "devfull.job"
    job.write_text("MAT 19 2 3\n1 0 1\n0 1 1\n", encoding="utf-8")
    for name in ("engine_hash", "engine_sort"):
        with open("/dev/full", "wb") as df:
            r = subprocess.run([str(bins[name]), str(job), "3"], stdout=df, stderr=subprocess.PIPE, text=True)
        assert r.returncode == 4, (name, r.returncode, r.stderr)
        assert "stdout write error" in r.stderr


def test_word_store_overflow_and_sort_w7_cap_fail_closed(bins, tmp_path):
    job = tmp_path / "many_words.job"
    job.write_text("MAT 17 1 4\n0 0 0 0\n", encoding="utf-8")
    for name, src in certify.ENGINES.items():
        small_bin = tmp_path / f"{name}_cap4"
        subprocess.run(["gcc", *certify.CFLAGS, "-DMAX_WORDS_STORE=4", str(src), "-o", str(small_bin)], check=True)
        r = subprocess.run([str(small_bin), str(job), "2", "--threads", "2"], capture_output=True, text=True)
        assert r.returncode == 2, (name, r.returncode, r.stderr)
        assert "MAX_WORDS_STORE" in r.stderr
        assert "RESULT" not in r.stdout

    # Exercise --stop-on-first on both production binaries
    for name in ("engine_hash", "engine_sort"):
        r, out = _run(bins[name], job, 2, "--threads", "2", "--stop-on-first")
        assert r.returncode == 0, (name, r.stderr)
        assert out["result"] == "ok" and len(out["words"]) >= 1

    # Exercise MAX_SORT_W7_KEYS fail-closed guard on engine_sort with small cap override
    sort_cap = tmp_path / "engine_sort_w7cap"
    subprocess.run(
        ["gcc", *certify.CFLAGS, "-DMAX_SORT_W7_KEYS=100", str(certify.ENGINES["engine_sort"]), "-o", str(sort_cap)],
        check=True,
    )
    s5 = [1, 2, 6, 12, 26, 28, 56]
    j5 = tmp_path / "rm5_w7cap.job"
    j5.write_text(
        f"RM 5 3 3\nS {len(s5)} " + " ".join(map(str, s5)) + "\nG 1\nAFF 0 1 0 0 0 1 1 0 0 0 0 0\n",
        encoding="utf-8",
    )
    r = subprocess.run([str(sort_cap), str(j5), "7", "--threads", "2"], capture_output=True, text=True)
    assert r.returncode == 2, (r.returncode, r.stderr)
    assert "MAX_SORT_W7_KEYS" in r.stderr
    assert "RESULT" not in r.stdout


def test_orbit_reduced_w6_w7_and_thread_count_determinism(bins, tmp_path):
    # 1. RM_5(3, 3) C_3 orbit-reduced w=6 (nibble-SWAR) + --threads 1 == --threads 3
    s5 = [1, 2, 6, 12, 26, 28, 56]
    j5 = tmp_path / "rm5_c3.job"
    j5.write_text(
        f"RM 5 3 3\nS {len(s5)} " + " ".join(map(str, s5)) + "\nG 1\nAFF 0 1 0 0 0 1 1 0 0 0 0 0\n",
        encoding="utf-8",
    )
    r_h1, o_h1 = _run(bins["engine_hash"], j5, 6, "--threads", "1", "--check-triorth")
    r_h3, o_h3 = _run(bins["engine_hash"], j5, 6, "--threads", "3", "--check-triorth")
    r_s1, o_s1 = _run(bins["engine_sort"], j5, 6, "--threads", "1", "--check-triorth")
    r_s3, o_s3 = _run(bins["engine_sort"], j5, 6, "--threads", "3", "--check-triorth")
    assert r_h1.returncode == 0 and r_h3.returncode == 0
    assert r_s1.returncode == 0 and r_s3.returncode == 0
    assert r_h1.stdout == r_h3.stdout, "engine_hash w=6 not thread-count deterministic"
    assert r_s1.stdout == r_s3.stdout, "engine_sort w=6 not thread-count deterministic"
    assert o_h1["group"] == o_s1["group"]
    assert o_h1["orbit_cert"] == o_s1["orbit_cert"]
    assert certify.words_digest(o_h1["words"]) == certify.words_digest(o_s1["words"])

    # 2. RM_5(3, 3) k=1 (rho=19, d_dual=10) C_3 orbit-reduced w=7 agreement (nibble-SWAR)
    j5_w7 = tmp_path / "rm5_c3_k1.job"
    j5_w7.write_text(
        "RM 5 3 3\nS 1 1\nG 1\nAFF 0 1 0 0 0 1 1 0 0 0 0 0\n",
        encoding="utf-8",
    )
    rh7, oh7 = _run(bins["engine_hash"], j5_w7, 7, "--threads", "2")
    rs7, os7 = _run(bins["engine_sort"], j5_w7, 7, "--threads", "2")
    assert rh7.returncode == 0 and rs7.returncode == 0
    assert oh7["orbit_cert"] == os7["orbit_cert"]
    assert certify.words_digest(oh7["words"]) == certify.words_digest(os7["words"])

    # 3. RM_17(5, 2) C_2 swap symmetry (general byte path for p=17, w=5)
    pts17 = [(0, 0), (1, 0), (0, 1), (2, 0), (0, 2)]
    s17 = sorted(x + 17 * y + 1 for x, y in pts17)
    j17 = tmp_path / "rm17_c2.job"
    j17.write_text(
        f"RM 17 2 5\nS {len(s17)} " + " ".join(map(str, s17)) + "\nG 1\nAFF 0 1 1 0 0 0\n",
        encoding="utf-8",
    )
    rh, oh = _run(bins["engine_hash"], j17, 5, "--threads", "2", "--check-triorth")
    rs, os_ = _run(bins["engine_sort"], j17, 5, "--threads", "2", "--check-triorth")
    assert rh.returncode == 0 and rs.returncode == 0
    assert oh["group"] == os_["group"] and oh["orbit_cert"] == os_["orbit_cert"]
    assert certify.words_digest(oh["words"]) == certify.words_digest(os_["words"])


def test_negative_controls_dev_full_symmetry_and_reader():
    res = certify.run_fault_checks()
    certify.verify_controls(res)
    assert res["stdout_dev_full"]["fail_closed"] is True
    assert res["symmetry_tamper"]["all_rejected"] is True
    assert res["strict_reader_tamper"]["all_rejected"] is True


# ----------------------------------------------------------------------------- zero-float, zero-assert, strict_json_equal


def test_zero_floats_and_zero_ast_assert_in_runtime_scripts_and_jsons():
    for rel in ("scripts/certify_qudit_msd_phase5.py", "scripts/render_qudit_msd_phase5_note.py"):
        src = (ROOT / rel).read_text(encoding="utf-8")
        tree = ast.parse(src, filename=rel)
        for node in ast.walk(tree):
            assert not isinstance(node, ast.Assert), f"ast.Assert forbidden in {rel}:{getattr(node, 'lineno', '?')}"
            if isinstance(node, ast.Constant):
                assert not isinstance(node.value, float), f"float literal forbidden in {rel}:{node.lineno}"
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                assert node.func.id != "float", f"float() call forbidden in {rel}:{node.lineno}"

    for jf in (certify.PRIOR_ART_PIN, certify.DESIGNS, certify.CERTIFICATES):
        parsed = certify.load_strict_json(jf)
        certify.reject_floats(parsed, jf.name)


def test_strict_json_equal_rejects_bool_int_confusion():
    assert certify.strict_json_equal(1, 1) is True
    assert certify.strict_json_equal(True, True) is True
    assert certify.strict_json_equal(True, 1) is False
    assert certify.strict_json_equal(False, 0) is False
    assert certify.strict_json_equal({"a": [1, True]}, {"a": [1, 1]}) is False
    assert certify.strict_json_equal({"a": [1, False]}, {"a": [1, 0]}) is False


# ----------------------------------------------------------------------------- baselines, stored certs, note, hygiene


def test_published_baselines_reproduced_live(bins, tmp_path):
    designs = certify.load_designs()
    bundle = certify.load_strict_json(certify.CERTIFICATES)
    cert_by_id = {c["id"]: c for c in bundle["certificates"]}
    baselines = [d for d in designs if d["kind"] == "baseline"]
    assert len(baselines) >= 2
    for d in baselines:
        cert = cert_by_id[d["id"]]
        fresh = certify.certify_entry(d, bins, 2, tmp_path)
        assert fresh["A_d"] == d["expected_A_d"] == cert["A_d"]
        assert fresh["engines"]["engine_hash"]["words_sha256"] == cert["engines"]["engine_hash"]["words_sha256"]
        assert fresh["engines"]["engine_sort"]["words_sha256"] == cert["engines"]["engine_sort"]["words_sha256"]


def test_stored_certificates_verified_and_tamper_rejected():
    pin, designs, bundle = certify.verify_all_artifacts(replay=False)
    assert pin["verified_on"] == "2026-12-08"
    cert_by_id = {c["id"]: c for c in bundle["certificates"]}
    recs = [c for c in bundle["certificates"] if c["kind"] == "record"]
    assert len(recs) >= 4
    # Must include p=17 and p=19 sub-0.80 records
    rec_primes = {c["p"] for c in recs}
    assert 17 in rec_primes and 19 in rec_primes

    # Check 100-digit Decimal enclosure for every certificate
    getcontext().prec = 100
    for c in bundle["certificates"]:
        g_dec = (Decimal(c["n"]) / Decimal(c["k"])).ln() / Decimal(c["d_lower"]).ln()
        lo = Decimal(c["gamma"]["lower"])
        hi = Decimal(c["gamma"]["upper"])
        assert lo <= g_dec <= hi
        assert hi - lo == Decimal("1e-12")

    # Tamper rejection checks (including bool == int confusion and extra key injection)
    d0 = designs[0]
    c0 = cert_by_id[d0["id"]]

    tampered_d = copy.deepcopy(c0)
    tampered_d["d_lower"] = True
    with pytest.raises(ValueError):
        certify.verify_certificate_record(tampered_d, d0)

    tampered_sha = copy.deepcopy(c0)
    tampered_sha["engines"]["engine_hash"]["source_sha256"] = "0" * 64
    with pytest.raises(ValueError):
        certify.verify_certificate_record(tampered_sha, d0)

    tampered_gamma = copy.deepcopy(c0)
    tampered_gamma["gamma"]["upper"] = "0.000000000001"
    with pytest.raises(ValueError):
        certify.verify_certificate_record(tampered_gamma, d0)

    tampered_extra = copy.deepcopy(c0)
    tampered_extra["injected_key"] = 1
    with pytest.raises(ValueError):
        certify.verify_certificate_record(tampered_extra, d0)


def test_b1_b2_n4_strict_evidence_loader_and_subset_controls(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """Regression suite for B1 (strict engine evidence & live replay), B2 (design/pin schemas), and N4 (--only)."""
    designs = certify.load_designs()
    _, _, bundle = certify.verify_all_artifacts(replay=False)
    by_id_design = {d["id"]: d for d in designs}
    by_id_cert = {c["id"]: c for c in bundle["certificates"]}

    # --- B1 offline probes on baseline sp-206-37-4-q3 ---
    d_q3 = by_id_design["sp-206-37-4-q3"]
    c_q3 = by_id_cert["sp-206-37-4-q3"]

    # 1) Falsified N/dim/rho in both engine headers
    t_hdr = copy.deepcopy(c_q3)
    for en in ("engine_hash", "engine_sort"):
        t_hdr["engines"][en]["header"]["N"] = 0
        t_hdr["engines"][en]["header"]["dim"] = 0
        t_hdr["engines"][en]["header"]["rho"] = 0
    with pytest.raises(ValueError, match="header mismatch"):
        certify.verify_certificate_record(t_hdr, d_q3)

    # 2) Extra shared key in engine header
    t_hdr_key = copy.deepcopy(c_q3)
    for en in ("engine_hash", "engine_sort"):
        t_hdr_key["engines"][en]["header"]["extra_k"] = 1
    with pytest.raises(ValueError, match="exact key set mismatch"):
        certify.verify_certificate_record(t_hdr_key, d_q3)

    # 3) Falsified triorthogonality pair/triple counts
    t_tri = copy.deepcopy(c_q3)
    for en in ("engine_hash", "engine_sort"):
        t_tri["engines"][en]["triorth"]["pairs"] = 1
        t_tri["engines"][en]["triorth"]["triples"] = 1
    with pytest.raises(ValueError, match="triorth mismatch"):
        certify.verify_certificate_record(t_tri, d_q3)

    # 4) Falsified words_count=0 despite A_4=880
    t_wc = copy.deepcopy(c_q3)
    for en in ("engine_hash", "engine_sort"):
        t_wc["engines"][en]["words_count"] = 0
        t_wc["engines"][en]["words_sha256"] = certify.words_digest([])
    with pytest.raises(ValueError, match="words_count"):
        certify.verify_certificate_record(t_wc, d_q3)

    # 5) Non-hex 64-char words_sha256
    t_nonhex = copy.deepcopy(c_q3)
    for en in ("engine_hash", "engine_sort"):
        t_nonhex["engines"][en]["words_sha256"] = "z" * 64
    with pytest.raises(ValueError, match="64 lowercase hex"):
        certify.verify_certificate_record(t_nonhex, d_q3)

    # 6) Deleted or mismatched min_weight_words_checked
    t_del_mwc = copy.deepcopy(c_q3)
    del t_del_mwc["python_checks"]["min_weight_words_checked"]
    with pytest.raises(ValueError, match="exact key set mismatch"):
        certify.verify_certificate_record(t_del_mwc, d_q3)

    t_bad_mwc = copy.deepcopy(c_q3)
    t_bad_mwc["python_checks"]["min_weight_words_checked"]["count"] = 1
    with pytest.raises(ValueError, match="min_weight_words_checked.count"):
        certify.verify_certificate_record(t_bad_mwc, d_q3)

    # 7) Symmetry-mode group.covered=0 rejected on q17-240-49-7
    d_q17 = by_id_design["q17-240-49-7"]
    c_q17 = copy.deepcopy(by_id_cert["q17-240-49-7"])
    for en in ("engine_hash", "engine_sort"):
        c_q17["engines"][en]["group"]["covered"] = 0
    with pytest.raises(ValueError, match="group.covered"):
        certify.verify_certificate_record(c_q17, d_q17)

    # 8) Live replay=True rejects any forged deterministic field on sp-112-13-3-q5
    t_bundle = copy.deepcopy(bundle)
    for rec in t_bundle["certificates"]:
        if rec["id"] == "sp-112-13-3-q5":
            for en in ("engine_hash", "engine_sort"):
                rec["engines"][en]["words_sha256"] = "0" * 64
    forged_cert_path = tmp_path / "forged_certificates.json"
    certify.dump_strict_json(forged_cert_path, t_bundle)
    monkeypatch.setattr(certify, "CERTIFICATES", forged_cert_path)
    with pytest.raises(ValueError, match="live replay mismatch"):
        certify.verify_all_artifacts(replay=True, threads=1, only={"sp-112-13-3-q5"})
    monkeypatch.setattr(certify, "CERTIFICATES", DATA / "certificates.json")

    # --- B2 schema probes with recomputed SHA-256 bindings ---
    def _write_bound_probe(mod_designs: dict | None = None, mod_pin: dict | None = None) -> None:
        p_pin = tmp_path / "prior_art_pin.json"
        p_des = tmp_path / "designs.json"
        p_crt = tmp_path / "certificates.json"
        pin_obj = mod_pin if mod_pin is not None else certify.load_strict_json(DATA / "prior_art_pin.json")
        des_obj = mod_designs if mod_designs is not None else certify.load_strict_json(DATA / "designs.json")
        crt_obj = copy.deepcopy(bundle)
        certify.dump_strict_json(p_pin, pin_obj)
        certify.dump_strict_json(p_des, des_obj)
        crt_obj["bindings"]["prior_art_pin_sha256"] = certify.sha256_file(p_pin)
        crt_obj["bindings"]["designs_sha256"] = certify.sha256_file(p_des)
        certify.dump_strict_json(p_crt, crt_obj)
        monkeypatch.setattr(certify, "PRIOR_ART_PIN", p_pin)
        monkeypatch.setattr(certify, "DESIGNS", p_des)
        monkeypatch.setattr(certify, "CERTIFICATES", p_crt)

    raw_designs = certify.load_strict_json(DATA / "designs.json")
    raw_pin = certify.load_strict_json(DATA / "prior_art_pin.json")

    # Extra design-entry key
    d_extra = copy.deepcopy(raw_designs)
    d_extra["entries"][0]["unexpected_field"] = 42
    _write_bound_probe(mod_designs=d_extra)
    with pytest.raises(ValueError, match="exact key set mismatch"):
        certify.verify_all_artifacts(replay=False)

    # String "6" for enumerate_to
    d_str_enum = copy.deepcopy(raw_designs)
    d_str_enum["entries"][4]["enumerate_to"] = "6"
    _write_bound_probe(mod_designs=d_str_enum)
    with pytest.raises(ValueError, match="enumerate_to must be strict int"):
        certify.verify_all_artifacts(replay=False)

    # Boolean True in columns
    d_bool_col = copy.deepcopy(raw_designs)
    d_bool_col["entries"][0]["columns"][0] = True
    _write_bound_probe(mod_designs=d_bool_col)
    with pytest.raises(ValueError, match="invalid column index"):
        certify.verify_all_artifacts(replay=False)

    # Extra top-level key in prior_art_pin.json
    p_extra = copy.deepcopy(raw_pin)
    p_extra["extra_top_key"] = "injected"
    _write_bound_probe(mod_pin=p_extra)
    with pytest.raises(ValueError, match="exact key set mismatch"):
        certify.verify_all_artifacts(replay=False)

    # Nested Boolean A_d inside papers.saha_prakash_2025.table_3_best.p3 (Sol R2 probe)
    p_bool_ad = copy.deepcopy(raw_pin)
    p_bool_ad["papers"]["saha_prakash_2025"]["table_3_best"]["p3"]["A_d"] = True
    _write_bound_probe(mod_pin=p_bool_ad)
    with pytest.raises(ValueError, match="expected strict positive int"):
        certify.verify_all_artifacts(replay=False)

    # Unexpected nested key inside papers.saha_prakash_2025 (Sol R2 probe)
    p_nested_key = copy.deepcopy(raw_pin)
    p_nested_key["papers"]["saha_prakash_2025"]["injected_nested"] = "bad"
    _write_bound_probe(mod_pin=p_nested_key)
    with pytest.raises(ValueError, match="exact key set mismatch"):
        certify.verify_all_artifacts(replay=False)

    # Nested Boolean n inside repositories.hlammiv_qudit_msd_search.best_published_records.p17_m2_unit
    p_repo_bool = copy.deepcopy(raw_pin)
    p_repo_bool["repositories"]["hlammiv_qudit_msd_search"]["best_published_records"]["p17_m2_unit"]["n"] = True
    _write_bound_probe(mod_pin=p_repo_bool)
    with pytest.raises(ValueError, match="expected strict positive int"):
        certify.verify_all_artifacts(replay=False)

    # Unexpected nested key inside local_prior_phases.phase1_main
    p_lpp_key = copy.deepcopy(raw_pin)
    p_lpp_key["local_prior_phases"]["phase1_main"]["extra"] = 1
    _write_bound_probe(mod_pin=p_lpp_key)
    with pytest.raises(ValueError, match="exact key set mismatch"):
        certify.verify_all_artifacts(replay=False)

    # Restore original paths and test N4 (--only unknown ID & accurate subset count)
    monkeypatch.setattr(certify, "PRIOR_ART_PIN", DATA / "prior_art_pin.json")
    monkeypatch.setattr(certify, "DESIGNS", DATA / "designs.json")
    monkeypatch.setattr(certify, "CERTIFICATES", DATA / "certificates.json")

    with pytest.raises(ValueError, match="unknown --only"):
        certify.verify_all_artifacts(replay=False, only={"does-not-exist"})

    r_sub = subprocess.run(
        [sys.executable, "-O", "-W", "error", str(SCRIPTS / "certify_qudit_msd_phase5.py"), "--check", "--only", "sp-112-13-3-q5"],
        capture_output=True,
        text=True,
    )
    assert r_sub.returncode == 0, (r_sub.stdout, r_sub.stderr)
    assert "verified 1/9" in r_sub.stdout

    r_bad = subprocess.run(
        [sys.executable, "-O", "-W", "error", str(SCRIPTS / "certify_qudit_msd_phase5.py"), "--check", "--only", "no-such-id"],
        capture_output=True,
        text=True,
    )
    assert r_bad.returncode != 0


def test_renderer_check_under_python_O():
    r = subprocess.run(
        [sys.executable, "-O", str(SCRIPTS / "render_qudit_msd_phase5_note.py"), "--check"],
        capture_output=True,
        text=True,
    )
    assert r.returncode == 0, (r.stdout, r.stderr)
    if NOTE.is_file():
        note_txt = NOTE.read_text(encoding="utf-8")
    else:
        import render_qudit_msd_phase5_note as render_mod

        assert render_mod._published_pdf_ok(), "Expected PDF-only publication artifact when markdown note is absent"
        pin, designs, bundle = render_mod.validate_artifacts_for_render()
        note_txt = render_mod.render_note(pin, designs, bundle)
    assert "--python 3.12" in note_txt


def test_phase5_repository_hygiene():
    files = [
        DATA / "prior_art_pin.json",
        DATA / "designs.json",
        DATA / "certificates.json",
        SCRIPTS / "qudit_msd_phase5_engine_hash.c",
        SCRIPTS / "qudit_msd_phase5_engine_sort.c",
        SCRIPTS / "certify_qudit_msd_phase5.py",
        SCRIPTS / "render_qudit_msd_phase5_note.py",
        ROOT / "tests" / "test_qudit_msd_phase5.py",
    ]
    if NOTE.is_file():
        files.append(NOTE)
    else:
        pdf_path = NOTE.with_suffix(".pdf")
        assert pdf_path.is_file() and pdf_path.read_bytes()[:5] == b"%PDF-"
    banned = [
        "/" + "home/",
        "/" + "Users/",
        "anthro" + "pic",
        "cla" + "ude",
        "open" + "ai",
        "gem" + "ini",
        "co-authored" + "-by",
        "LD_" + "PRELOAD",
        "RTLD_" + "NEXT",
        "dl" + "sym",
    ]
    for fp in files:
        assert fp.is_file(), f"missing Phase 5 deliverable: {fp}"
        low = fp.read_text(encoding="utf-8").lower()
        for tok in banned:
            assert tok.lower() not in low, f"forbidden token {tok!r} found in {fp.name}"
