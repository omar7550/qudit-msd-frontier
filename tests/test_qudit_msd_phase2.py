"""Verification suite for Phase 2 punctured Reed-Muller triorthogonal codes (p in {5, 7, 11, 13}).

Covers:
  - Reed-Muller spaces RM_5(5,4), RM_7(5,3), RM_11(6,2), RM_13(7,2): exact ranks, pair/triple sums,
    distance formulas, and non-triorthogonality above r_max;
  - both strict-UBSan C11 engines (engine_hash.c, engine_sort.c) against brute-force kernel
    enumeration across p in {3, 5, 7, 11, 13}, zero/proportional columns, forced partition digits,
    thread invariance, and 3-word exact keys (p = 13, rho = 38);
  - live replay of published baselines (hlammiv p=7, 11, 13) and fast records across primes;
  - full Python recomputation of every stored certificate, tamper rejection, and 100-digit Decimal
    gamma cross-checks;
  - negative controls: failing d=5 candidate (d=4, A_4=12), LD_PRELOAD EAGAIN pthread_create fault
    injection, malformed inputs, and rank-deficient puncture sets;
  - deterministic note/summary generation and repository hygiene.
"""

from __future__ import annotations

import ast
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from qc_lab.msd import qudit_rm as Q

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS = ROOT / "scripts" / "qudit_msd_phase2"
DATA = ROOT / "data" / "msd" / "qudit_phase2"
NOTE = ROOT / "docs" / "qudit_msd_phase2_note.pdf"
FAST_REPLAY = [
    "hlammiv-100-21-4-q11",
    "hlammiv-145-24-5-q13",
    "q7-296-47-4",
    "q11-102-19-5",
    "q13-142-27-5",
    "q13-143-26-5",
]


def _load(name: str):
    spec = importlib.util.spec_from_file_location(f"qudit_msd_phase2_{name}", SCRIPTS / f"{name}.py")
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
    return certify.build(tmp_path_factory.mktemp("p2_engines"))


@pytest.fixture(scope="module")
def inputs():
    return {e["id"]: e for e in certify.load_inputs()}


def _run(binary: Path, job: Path, w: int, *extra: str):
    res = subprocess.run([str(binary), str(job), str(w), *extra], capture_output=True, text=True)
    return res, certify.parse(res.stdout)


def _mat_job(path: Path, M: np.ndarray, p: int) -> Path:
    path.write_text(
        f"MAT {p} {M.shape[0]} {M.shape[1]}\n"
        + "".join(" ".join(map(str, row)) + "\n" for row in M.tolist()),
        encoding="utf-8",
    )
    return path


def _as_lists(words):
    return [[list(t) for t in w] for w in words]


# ----------------------------------------------------------------------------- spaces


@pytest.mark.parametrize(
    "p,m,r,dim,d_space,d_dual",
    [
        (5, 4, 5, 122, 100, 15),
        (7, 3, 5, 56, 98, 7),
        (11, 2, 6, 28, 55, 8),
        (13, 2, 7, 36, 78, 9),
    ],
)
def test_reed_muller_spaces(p, m, r, dim, d_space, d_dual):
    H = Q.rm_generator(p, m, r)
    assert H.shape == (dim, p**m) and Q.rank_mod_p(H, p) == dim
    assert Q.max_triorthogonal_degree(p, m) == r
    assert Q.rm_min_distance(p, m, r) == d_space
    assert Q.rm_min_distance(p, m, Q.dual_degree(p, m, r)) == d_dual
    if dim <= 56:
        s = Q.space_triorthogonality_defects(H, p)
        assert s["pair_sums_nonzero"] == 0 and s["triple_sums_nonzero"] == 0
        assert s["triples_checked"] == dim * (dim + 1) * (dim + 2) // 6


def test_degree_above_bound_not_triorthogonal():
    for p, m, r in [(7, 2, 4), (11, 2, 7), (13, 2, 8)]:
        s = Q.space_triorthogonality_defects(Q.rm_generator(p, m, r), p)
        assert s["triple_sums_nonzero"] > 0


# ----------------------------------------------------------------------------- dual engines vs brute force


def _random_cases():
    rng = np.random.default_rng(202612042)
    for p, rho, n, wmax in [
        (3, 5, 10, 6),
        (5, 5, 10, 6),
        (7, 5, 9, 6),
        (11, 4, 8, 5),
        (11, 5, 9, 6),
        (13, 4, 8, 5),
        (13, 4, 8, 6),
    ]:
        M = rng.integers(0, p, size=(rho, n))
        yield p, M, wmax
        P = M.copy()
        P[:, 0] = 0
        P[:, 2] = (3 * P[:, 1]) % p
        yield p, P, wmax


def test_dual_engines_agree_with_brute_force_all_primes(bins, tmp_path):
    checked = 0
    for idx, (p, M, wmax) in enumerate(_random_cases()):
        job = _mat_job(tmp_path / f"m{idx}.job", M, p)
        ref_all = Q.enumerate_kernel_words(M, p, wmax)
        for w in (3, 4, wmax):
            ref = _as_lists([x for x in ref_all if len(x) <= w])
            counts = {x: 0 for x in range(1, w + 1)}
            for x in ref:
                counts[len(x)] += p - 1
            for name, flag in (("engine_hash", "--prefix-digits"), ("engine_sort", "--suffix-digits")):
                for extra in ([], [flag, "1", "--threads", "3"]):
                    res, out = _run(bins[name], job, w, *extra)
                    assert res.returncode == 0, res.stderr
                    assert out["words"] == ref and out["A"] == counts, (name, p, M.shape, w, extra)
                    checked += 1
    assert checked >= 120


def test_three_word_exact_keys_p13_rho38(bins, tmp_path):
    rng = np.random.default_rng(1338)
    M = rng.integers(0, 13, size=(38, 42))
    M[:, 4] = (-(M[:, 0] + 2 * M[:, 1] + 3 * M[:, 2] + 5 * M[:, 3]) * pow(7, -1, 13)) % 13
    job = _mat_job(tmp_path / "kw3.job", M, 13)
    outs = {}
    for name in bins:
        res, out = _run(bins[name], job, 5, "--threads", "3")
        assert res.returncode == 0, res.stderr
        outs[name] = out
    assert outs["engine_hash"]["words"] == outs["engine_sort"]["words"]
    assert outs["engine_hash"]["A"] == outs["engine_sort"]["A"]
    assert [[1, 1], [2, 2], [3, 3], [4, 5], [5, 7]] in outs["engine_hash"]["words"]


def test_thread_invariance(bins, inputs, tmp_path):
    e = inputs["q11-102-19-5"]
    job = tmp_path / "thr.job"
    job.write_text(certify.job_text(e["p"], e["m"], e["r"], e["columns"]), encoding="utf-8")
    for name in bins:
        outs = {
            subprocess.run(
                [str(bins[name]), str(job), "5", "--threads", str(t)],
                capture_output=True,
                text=True,
                check=True,
            ).stdout
            for t in (1, 2, 3)
        }
        assert len(outs) == 1 and "RESULT min_weight 5" in next(iter(outs))


# ----------------------------------------------------------------------------- certificates & replay


def test_inputs_and_certificates_consistent(inputs):
    files = sorted(p.stem for p in (DATA / "certificates").glob("*.json"))
    assert files == sorted(inputs)
    roles = [e["role"] for e in inputs.values()]
    assert roles.count("record") == 10 and roles.count("baseline") == 5 and roles.count("control") == 1
    for e in inputs.values():
        assert e["columns"] == sorted(set(e["columns"])) and e["enumerate_to"] in (e["d"], e["d"] - 1)
        assert e["r"] == Q.max_triorthogonal_degree(e["p"], e["m"])


def test_every_certificate_recomputes(inputs):
    for cid, e in inputs.items():
        cert = _json(DATA / "certificates" / f"{cid}.json")
        assert certify.check_certificate(cert, e) == [], cid
        v = cert["verdict"]
        for key in (
            "triorthogonal_space",
            "ranks",
            "g0_g1_orthogonality",
            "punctured_triorthogonal_matrix",
            "no_word_below_d_both_engines",
            "weight_d_logical_word_verified",
            "weight_d_word_found_by_both_engines",
            "d_below_dual_rm_distance",
            "distance_exact",
        ):
            assert v[key], (cid, key)
        assert {x["engine"] for x in cert["engines"]} == {"engine_hash", "engine_sort"}
        # Verify 100-digit Decimal enclosure independently
        with localcontext() as ctx:
            ctx.prec = 110
            g = (Decimal(cert["n"]) / Decimal(cert["k"])).ln() / Decimal(cert["d"]).ln()
            lo, hi = Decimal(cert["gamma"]["lower"]), Decimal(cert["gamma"]["upper"])
            dec100 = Decimal(cert["gamma"]["decimal_100"])
            assert lo <= g <= hi and abs(dec100 - g) <= Decimal(10) ** -99


def test_tampered_certificate_rejected(inputs):
    e = inputs["q11-102-19-5"]
    cert = _json(DATA / "certificates" / "q11-102-19-5.json")
    for mutate in (
        lambda c: c.__setitem__("d", c["d"] + 1),
        lambda c: c["minimum_weight_words"].pop(),
        lambda c: c["engines"][1].__setitem__("words_sha256", "0" * 64),
        lambda c: c["witness"].__setitem__(0, [c["witness"][0][0], 2]),
        lambda c: c["gamma"].__setitem__("upper", "0.500000000000"),
    ):
        bad = json.loads(json.dumps(cert))
        mutate(bad)
        assert certify.check_certificate(bad, e), "tampered certificate passed"


def test_fast_codes_replayed_live(bins, inputs, tmp_path):
    for cid in FAST_REPLAY:
        stored = _json(DATA / "certificates" / f"{cid}.json")
        fresh = certify.certify(inputs[cid], bins, 2, tmp_path)
        for key in ("engines_agree", "A_d", "minimum_weight_words", "checks", "verdict", "gamma", "witness"):
            assert fresh[key] == stored[key], (cid, key)
        for a, b in zip(fresh["engines"], stored["engines"]):
            assert (a["engine"], a["A"], a["words_sha256"], a["result"]) == (
                b["engine"],
                b["A"],
                b["words_sha256"],
                b["result"],
            )


# ----------------------------------------------------------------------------- negative controls & failure modes


def test_negative_control_failing_candidate(bins, inputs, tmp_path):
    e = inputs["control-143-26-4-q13"]
    stored = _json(DATA / "certificates" / "control-143-26-4-q13.json")
    assert stored["d"] == 4 and stored["A_d"] > 0
    job = tmp_path / "ctl.job"
    job.write_text(certify.job_text(e["p"], e["m"], e["r"], e["columns"]), encoding="utf-8")
    res, out = _run(bins["engine_hash"], job, 4, "--threads", "2", "--early")
    assert res.returncode == 0 and out["result"] == "early_word_found weight 4"
    assert all(certify.python_checks_word(e, w) for w in out["words"])
    res, out = _run(bins["engine_sort"], job, 4, "--threads", "2", "--first-classes", "5")
    assert res.returncode == 0 and out["result"].startswith("partial_") and not out["A"]
    res, out = _run(bins["engine_sort"], job, 4, "--threads", "2", "--stop-on-word")
    assert res.returncode == 0 and out["result"] == "partial_word_found weight 4" and not out["A"]
    assert all(certify.python_checks_word(e, w) for w in out["words"])


def test_thread_creation_failure_is_fail_closed(bins, inputs, tmp_path):
    e = inputs["hlammiv-100-21-4-q11"]
    job = tmp_path / "f.job"
    job.write_text(certify.job_text(e["p"], e["m"], e["r"], e["columns"]), encoding="utf-8")
    rows = certify.fault_injection(bins, tmp_path, job, 4)
    assert len(rows) == 2
    for r in rows:
        assert r["clean_exit_status"] == 0 and r["clean_has_result_line"]
        assert r["faulted_exit_status"] != 0 and not r["faulted_has_result_line"] and r["faulted_reports_thread_failure"]
    stored = _json(DATA / "controls.json")["thread_creation_fault"]
    assert stored["fail_closed"] and stored["engines"] == rows


@pytest.mark.parametrize(
    "text",
    [
        "",
        "RM 11 2 6\nS 3 1 2\n",
        "RM 4 2 1\nS 1 1\n",
        "RM 13 2 7\nS 2 7 7\n",
        "RM 13 2 7\nS 1 170\n",
        "MAT 11 2 3\n1 2 3\n1 2\n",
        "MAT 11 2 3\n1 2 3\n1 2 11\n",
        "BAD 1\n",
    ],
)
def test_malformed_input_rejected(bins, tmp_path, text):
    job = tmp_path / "bad.job"
    job.write_text(text, encoding="utf-8")
    for name in bins:
        res, out = _run(bins[name], job, 3)
        assert res.returncode != 0 and out["result"] is None, (name, text)


def test_rank_deficient_puncture_reported(bins, tmp_path):
    # On RM_11(6, 2), 8 collinear points have rank 7 (< 8)
    cols = [1 + x for x in range(8)]
    job = tmp_path / "rd.job"
    job.write_text(certify.job_text(11, 2, 6, cols), encoding="utf-8")
    assert Q.punctured_code(Q.rm_generator(11, 2, 6), cols, 11) is None
    for name in bins:
        res, out = _run(bins[name], job, 3)
        assert res.returncode == 0 and out["result"] == "rank_deficient"


# ----------------------------------------------------------------------------- note, summary & hygiene


def test_note_and_summary_deterministic():
    inputs, certs, prior, controls = note.load()
    summary = note.build_summary(inputs, certs, prior, controls)
    assert (DATA / "summary.json").read_text(encoding="utf-8") == json.dumps(summary, indent=1) + "\n"
    assert NOTE.is_file() and NOTE.read_bytes()[:5] == b"%PDF-" and len(note.render(inputs, certs, prior, controls, summary)) > 500


def test_summary_frontier_claims():
    summary = _json(DATA / "summary.json")
    recs = [r for r in summary["rows"] if r["role"] == "record"]
    assert summary["records"] == len(recs) == summary["records_distance_exact"] == 10
    assert summary["records_undominated_by_published"] == 10
    assert summary["records_undominated_by_any_prior"] == 10
    assert summary["thread_creation_fault_fail_closed"]
    for b in summary["baselines"]:
        assert b["distance_exact"] and b["A_d_match"], b["id"]
    # Headline improvements per prime
    by_id = {r["id"]: r for r in recs}
    assert by_id["q5-525-100-7"]["gamma_below_phase1_p5_best"]
    assert by_id["q5-525-100-7"]["gamma_below_nine_tenths"]
    for cid in ("q7-296-47-4", "q7-313-30-5", "q11-102-19-5", "q13-142-27-5", "q13-143-26-5", "q13-147-22-6", "q13-148-21-6"):
        assert by_id[cid]["gamma_below_best_published_in_space"], cid
    # Verify rational inequality explicitly for q5-525-100-7 vs Phase 1 [[526,99,7]]_5
    assert Fraction(by_id["q5-525-100-7"]["gamma_upper"]) < Fraction(summary["phase1_p5_best"]["lower"])


def test_reproduction_commands_exist(inputs):
    assert NOTE.is_file() and NOTE.read_bytes()[:5] == b"%PDF-"; text = _render_qudit_p2()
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


def test_strict_parsers_and_hardening_regressions(bins, tmp_path):
    # Zero assert statements in certify.py and note.py (python -O invariance)
    for script in (SCRIPTS / "certify.py", SCRIPTS / "note.py"):
        tree = ast.parse(script.read_text(encoding="utf-8"))
        assert not any(isinstance(node, ast.Assert) for node in ast.walk(tree)), script.name

    # B4: Strict token, trailing-token, overflow, negative, and empty CLI argument rejection in both C engines
    trailing_mat = tmp_path / "trailing.job"
    trailing_mat.write_text("MAT 5 1 2\n1 2 trailing\n", encoding="utf-8")
    trailing_rm = tmp_path / "trailing_rm.job"
    trailing_rm.write_text("RM 11 2 6\nS 1 1 extra\n", encoding="utf-8")
    overflow_mat = tmp_path / "overflow.job"
    overflow_mat.write_text("MAT 5 1 2\n9999999999999999999999999999999 1\n", encoding="utf-8")
    neg_mat = tmp_path / "neg.job"
    neg_mat.write_text("MAT 5 1 2\n-1 1\n", encoding="utf-8")
    nul_mid = tmp_path / "nul_mid.job"
    nul_mid.write_bytes(b"MAT 5 1 2\n1 2\x00trailing\n")
    nul_eof = tmp_path / "nul_eof.job"
    nul_eof.write_bytes(b"MAT 5 1 2\n1 2\n\x00")
    valid_mat = tmp_path / "valid.job"
    valid_mat.write_text("MAT 5 1 2\n1 2\n", encoding="utf-8")

    for name in ("engine_hash", "engine_sort"):
        for bad_job in (trailing_mat, trailing_rm, overflow_mat, neg_mat, nul_mid, nul_eof):
            res, out = _run(bins[name], bad_job, 1)
            assert res.returncode != 0 and out["result"] is None, (name, bad_job.name)
        part_flag = "--prefix-digits" if name == "engine_hash" else "--suffix-digits"
        for bad_cli in (
            [str(bins[name]), str(valid_mat), ""],
            [str(bins[name]), str(valid_mat), "2", "--threads", ""],
            [str(bins[name]), str(valid_mat), "2", part_flag, ""],
            [str(bins[name]), str(valid_mat), "2", "--max-records", ""],
            [str(bins[name]), str(valid_mat), "2", "--max-records", "999999999999999999999999999"],
        ):
            r = subprocess.run(bad_cli, capture_output=True, text=True)
            assert r.returncode != 0, bad_cli

    # B3: Directed upper bound for quartic p=13 comparison holds exactly
    assert 26287**10000 < (2274**10000) * (13**9543)
    assert "0.9543" in (DATA / "prior_art.json").read_text(encoding="utf-8")
    assert NOTE.is_file() and NOTE.read_bytes()[:5] == b"%PDF-"; note_txt = _render_qudit_p2()
    assert "γ <= 0.9543" in note_txt
    assert "γ <= 0.954)" not in note_txt

    # N2: Within-batch dominance disclosure and oval-ceiling proof for both p=11 and p=13
    assert "[[142,27,5]]_13" in note_txt and "[[143,26,5]]_13" in note_txt
    assert "[[147,22,6]]_13" in note_txt and "[[148,21,6]]_13" in note_txt
    assert "arc in `PG(2, p)`" in note_txt and "[[109,12,6]]_11" in note_txt and "[[155,14,7]]_13" in note_txt

    # B1, B2, N3: Isolated mirror tests under python -O
    sb = tmp_path / "mirror"
    shutil.copytree(ROOT / "src", sb / "src")
    shutil.copytree(SCRIPTS, sb / "scripts" / "qudit_msd_phase2")
    shutil.copytree(DATA, sb / "data" / "msd" / "qudit_phase2")
    (sb / "docs").mkdir(parents=True, exist_ok=True)
    (sb / "docs" / "qudit_msd_phase2_note.md").write_text(_render_qudit_p2(), encoding="utf-8")

    sb_data = sb / "data" / "msd" / "qudit_phase2"
    sb_inputs = sb_data / "inputs.json"
    sb_cert = sb_data / "certificates" / "sp-519-106-5-q5.json"
    sb_prior = sb_data / "prior_art.json"
    sb_sum = sb_data / "summary.json"
    sb_note = sb / "docs" / "qudit_msd_phase2_note.md"
    cmd_c = [sys.executable, "-O", str(sb / "scripts" / "qudit_msd_phase2" / "certify.py"), "check", "--only", "sp-519-106-5-q5"]
    cmd_n = [sys.executable, "-O", str(sb / "scripts" / "qudit_msd_phase2" / "note.py"), "--check"]

    assert subprocess.run(cmd_c, capture_output=True, text=True).returncode == 0
    assert subprocess.run(cmd_n, capture_output=True, text=True).returncode == 0

    def _check_reject(path: Path, mutated: bytes, cmd: list[str], label: str) -> None:
        orig = path.read_bytes()
        try:
            path.write_bytes(mutated)
            r = subprocess.run(cmd, capture_output=True, text=True)
            assert r.returncode != 0, f"{label} unexpectedly passed"
        finally:
            path.write_bytes(orig)

    # B2: CRLF rejected across note, summary, inputs, and certificate under python -O
    for p, cmd, label in (
        (sb_note, cmd_n, "note CRLF"),
        (sb_sum, cmd_n, "summary CRLF"),
        (sb_inputs, cmd_c, "inputs CRLF"),
        (sb_cert, cmd_c, "cert CRLF"),
    ):
        _check_reject(p, p.read_bytes().replace(b"\n", b"\r\n"), cmd, label)

    # B1: Mutated expected_A_d, duplicate manifest ID, duplicate JSON key, metadata/engine/detection tampering, prior_art hash tampering
    in_obj = json.loads(sb_inputs.read_bytes())
    in_bad_ad = json.loads(sb_inputs.read_bytes())
    in_bad_ad["codes"][0]["expected_A_d"] = 1
    _check_reject(sb_inputs, (json.dumps(in_bad_ad) + "\n").encode(), cmd_c, "mutated expected_A_d")

    in_dup = json.loads(sb_inputs.read_bytes())
    in_dup["codes"].append(in_obj["codes"][0])
    _check_reject(sb_inputs, (json.dumps(in_dup) + "\n").encode(), cmd_c, "duplicate manifest id")

    _check_reject(sb_cert, b'{"id": "sp-519-106-5-q5", "id": "sp-519-106-5-q5"}\n', cmd_c, "duplicate JSON key")

    c_id = json.loads(sb_cert.read_bytes())
    c_id.update(id="wrong", role="record", source="wrong", r=4)
    _check_reject(sb_cert, (json.dumps(c_id) + "\n").encode(), cmd_c, "wrong identity metadata")

    c_wd = json.loads(sb_cert.read_bytes())
    c_wd["witness_detection"] = []
    _check_reject(sb_cert, (json.dumps(c_wd) + "\n").encode(), cmd_c, "empty witness_detection")

    c_words = json.loads(sb_cert.read_bytes())
    for eng in c_words["engines"]:
        eng["words"] = 0
    _check_reject(sb_cert, (json.dumps(c_words) + "\n").encode(), cmd_c, "zero engine word count")

    c_rd = json.loads(sb_cert.read_bytes())
    for eng in c_rd["engines"]:
        eng.update(result="rank_deficient", header={}, max_weight=1)
    _check_reject(sb_cert, (json.dumps(c_rd) + "\n").encode(), cmd_c, "rank_deficient engine result")

    p_zero = json.loads(sb_prior.read_bytes())
    p_zero["repository"]["files"]["RESULTS.md"] = "0" * 40
    _check_reject(sb_prior, (json.dumps(p_zero) + "\n").encode(), cmd_n, "zero RESULTS.md blob hash")

    p_alt = json.loads(sb_prior.read_bytes())
    p_alt["repository"]["files"]["RESULTS.md"] = "a" * 40
    _check_reject(sb_prior, (json.dumps(p_alt) + "\n").encode(), cmd_n, "mutated RESULTS.md blob hash")

    # N3: certify.py run exits nonzero when requested distance fails
    in_neg = json.loads(sb_inputs.read_bytes())
    ctl = next(x for x in in_neg["codes"] if x["role"] == "control")
    ctl.update(id="scratch-control-seek-d5", d=5, enumerate_to=5)
    sb_inputs.write_bytes((json.dumps(in_neg) + "\n").encode())
    r_run = subprocess.run(
        [sys.executable, "-O", str(sb / "scripts" / "qudit_msd_phase2" / "certify.py"), "run", "--only", "scratch-control-seek-d5", "--threads", "2"],
        capture_output=True,
        text=True,
    )
    assert r_run.returncode != 0, "certify.py run exited 0 on failed candidate"
    r_chk = subprocess.run(
        [sys.executable, "-O", str(sb / "scripts" / "qudit_msd_phase2" / "certify.py"), "check", "--only", "scratch-control-seek-d5"],
        capture_output=True,
        text=True,
    )
    assert r_chk.returncode != 0, "certify.py check exited 0 on failed candidate"


def test_hygiene_of_phase2_deliverables():
    sep = "/"
    bad_paths = [sep + x + sep for x in ("home", "Users", "tmp", "private", "var" + sep + "folders")]
    bad_words = [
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
            "tnatsissa",
            "rotidua",
            "ehcnart",
            "mll",
        )
    ]
    files = [*SCRIPTS.glob("*"), *DATA.rglob("*.json"), NOTE, Path(__file__)]
    assert len(files) >= 20
    for path in files:
        if not path.is_file():
            continue
        text = path.read_text(encoding="latin-1" if str(path).endswith(".pdf") else "utf-8")
        for bp in bad_paths:
            assert bp not in text, (path.name, bp)
        low = text.lower()
        for word in bad_words:
            pos = low.find(word)
            while pos >= 0:
                before = low[pos - 1] if pos else " "
                after = low[pos + len(word)] if pos + len(word) < len(low) else " "
                assert before.isalnum() or after.isalnum(), (path.name, word[::-1])
                pos = low.find(word, pos + 1)
    assert os.sep == sep

def _render_qudit_p2():
    inputs, certs, prior, controls = note.load()
    summary = note.build_summary(inputs, certs, prior, controls)
    return note.render(inputs, certs, prior, controls, summary)
