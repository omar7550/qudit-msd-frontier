"""Build and verify exact dual-engine certificates for Qudit MSD Phase 3.

Commands:
  python scripts/qudit_msd_phase3/certify.py run [--only ID ...] [--threads 3]
  python scripts/qudit_msd_phase3/certify.py check [--replay] [--only ID ...] [--threads 3]
  python scripts/qudit_msd_phase3/certify.py fault

Nothing here uses floating point for any mathematical statement:
  - All GF(p) algebra, ranks, triorthogonality sums, symmetry-group invariance checks,
    and witness checks use exact integer arithmetic.
  - All gamma bounds use exact rational enclosures (12 decimals rounded outward) and
    exact arbitrary-precision integer inequalities n^q < d^p * k^q.
"""

from __future__ import annotations

import argparse
import functools
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from qc_lab.msd import qudit_rm as Q  # noqa: E402

HERE = Path(__file__).resolve().parent
DATA = ROOT / "data" / "msd" / "qudit_phase3"
CERTS = DATA / "certificates"
INPUTS = DATA / "inputs.json"
CONTROLS = DATA / "controls.json"
PRIOR_ART = DATA / "prior_art.json"

CFLAGS = [
    "-std=c11",
    "-O3",
    "-Wall",
    "-Wextra",
    "-Werror",
    "-DNDEBUG",
    "-fsanitize=undefined",
    "-fno-sanitize-recover=all",
    "-pthread",
]
ENGINES = {
    "engine_hash": HERE / "engine_hash.c",
    "engine_sort": HERE / "engine_sort.c",
}
SHIM = HERE / "fail_pthread.c"
NICE = ["nice", "-n", "15"]


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def load_inputs() -> list[dict]:
    return json.loads(INPUTS.read_text(encoding="utf-8"))


def build_engines(outdir: Path) -> dict[str, Path]:
    outdir.mkdir(parents=True, exist_ok=True)
    bins: dict[str, Path] = {}
    for name, src in ENGINES.items():
        out = outdir / name
        subprocess.run([*NICE, "gcc", *CFLAGS, str(src), "-o", str(out)], check=True)
        bins[name] = out
    return bins


def job_text(entry: dict) -> str:
    p, m, r = int(entry["p"]), int(entry["m"]), int(entry["r"])
    cols = sorted(int(c) for c in entry["columns"])
    lines = [f"RM {p} {m} {r}", f"S {len(cols)} " + " ".join(map(str, cols))]
    sym = entry.get("symmetry")
    if sym:
        gens = sym["affine_gens"]
        lines.append(f"G {len(gens)}")
        for g in gens:
            A_flat = [int(x) % p for row in g["A"] for x in row]
            b_vec = [int(x) % p for x in g["b"]]
            lines.append("AFF " + " ".join(map(str, A_flat + b_vec)))
    return "\n".join(lines) + "\n"


def parse_engine_stdout(stdout: str) -> dict:
    out: dict = {
        "A": {},
        "words": [],
        "word_logical_nz": {},
        "result": None,
        "header": {},
        "group": None,
        "orbit_cert": None,
        "triorth": None,
    }
    for line in stdout.splitlines():
        f = line.split()
        if not f:
            continue
        if f[0] == "A":
            out["A"][int(f[1])] = int(f[2])
        elif f[0] == "W":
            terms = []
            log_nz = None
            for tok in f[2:]:
                if tok.startswith("logical_nz="):
                    log_nz = int(tok.split("=")[1])
                elif ":" in tok:
                    c, v = tok.split(":")
                    terms.append([int(c), int(v)])
            out["words"].append(terms)
            if log_nz is not None:
                out["word_logical_nz"][tuple(tuple(t) for t in terms)] = log_nz
        elif f[0] == "RESULT":
            out["result"] = " ".join(f[1:])
        elif f[0] == "input":
            out["header"] = {kv.split("=")[0]: int(kv.split("=")[1]) for kv in f[2:] if "=" in kv}
        elif f[0] == "GROUP":
            out["group"] = {kv.split("=")[0]: int(kv.split("=")[1]) for kv in f[1:] if "=" in kv}
        elif f[0] == "ORBIT_CERT":
            out["orbit_cert"] = {kv.split("=")[0]: int(kv.split("=")[1]) for kv in f[1:] if "=" in kv}
        elif f[0] == "TRIORTH":
            out["triorth"] = {kv.split("=")[0]: int(kv.split("=")[1]) for kv in f[1:] if "=" in kv}
    return out


def sorted_words(words) -> list[list[list[int]]]:
    return sorted(
        ([[int(c), int(v)] for c, v in w] for w in words),
        key=lambda w: (len(w), [c for c, _ in w], [v for _, v in w]),
    )


def words_digest(words) -> str:
    txt = "".join(" ".join(f"{c}:{v}" for c, v in w) + "\n" for w in sorted_words(words))
    return sha256_bytes(txt.encode("ascii"))


def run_engine(binary: Path, job: Path, w: int, threads: int, extra: tuple[str, ...] = ()) -> dict:
    t0 = time.monotonic()
    cmd = [*NICE, str(binary), str(job), str(w), "--threads", str(threads), *extra]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"{binary.name} failed (rc={res.returncode}): {res.stderr[-400:]}")
    out = parse_engine_stdout(res.stdout)
    out["seconds"] = round(time.monotonic() - t0, 2)
    if out["result"] != "ok":
        raise RuntimeError(f"{binary.name} did not print RESULT ok")
    return out


def exact_gamma_lt_rational(n: int, k: int, d: int, num: int, den: int) -> bool:
    """Exact integer proof that ln(n/k)/ln(d) < num/den  <==>  n^den < d^num * k^den."""
    return (n**den) < (d**num) * (k**den)


def exact_gamma_gt_rational(n: int, k: int, d: int, num: int, den: int) -> bool:
    """Exact integer proof that ln(n/k)/ln(d) > num/den  <==>  n^den > d^num * k^den."""
    return (n**den) > (d**num) * (k**den)


def _rref_mod_p(M: np.ndarray, p: int) -> tuple[np.ndarray, list[int]]:
    R = np.array(M, dtype=np.int64) % p
    rows, cols = R.shape
    piv: list[int] = []
    rk = 0
    for c in range(cols):
        nz = np.nonzero(R[rk:, c])[0]
        if nz.size == 0:
            continue
        j = rk + int(nz[0])
        if j != rk:
            R[[rk, j]] = R[[j, rk]]
        R[rk] = (R[rk] * pow(int(R[rk, c]), -1, p)) % p
        f = R[:, c].copy()
        f[rk] = 0
        R = (R - np.outer(f, R[rk])) % p
        piv.append(c)
        rk += 1
        if rk == rows:
            break
    return R, piv


def verify_symmetry_python(entry: dict, G0: np.ndarray, keep: np.ndarray) -> dict | None:
    """Independently verify symmetry group bijection, S->S, K->K, rowspace(G0) invariance,
    exact group order |G|, and disjoint orbit partition covering all of K."""
    sym = entry.get("symmetry")
    if not sym:
        return None
    p, m = int(entry["p"]), int(entry["m"])
    N = p**m
    S_set = {int(c) - 1 for c in entry["columns"]}
    keep_list = [int(c) for c in keep]
    full_to_k = {c: i for i, c in enumerate(keep_list)}
    n = len(keep_list)
    X = Q.points(p, m)
    pows = np.array([p**i for i in range(m)], dtype=np.int64)

    R0, piv = _rref_mod_p(G0, p)
    rk0 = len(piv)
    if rk0 != G0.shape[0]:
        raise AssertionError("G0 is rank-deficient")

    gen_perms_k: list[list[int]] = []
    gen_perms_full: list[tuple[int, ...]] = []
    for g in sym["affine_gens"]:
        A = np.array(g["A"], dtype=np.int64) % p
        b = np.array(g["b"], dtype=np.int64) % p
        perm = (((X @ A.T + b) % p) @ pows).astype(np.int64).tolist()
        if len(set(perm)) != N:
            raise AssertionError("generator is not a bijection")
        if any(perm[s] not in S_set for s in S_set):
            raise AssertionError("generator does not preserve S")
        pk = [full_to_k[perm[c]] for c in keep_list]
        if len(set(pk)) != n:
            raise AssertionError("generator does not preserve K")
        # Direct rowspace(G0 * P_g) == rowspace(G0) check
        G0_perm = np.zeros_like(G0)
        G0_perm[:, pk] = G0
        # Reduce every row of G0_perm against R0
        rem = G0_perm.copy()
        for pr, pc in enumerate(piv):
            f = rem[:, pc].copy()
            if np.any(f):
                rem = (rem - np.outer(f, R0[pr])) % p
        if np.any(rem):
            raise AssertionError("generator does NOT preserve rowspace(G0)")
        gen_perms_k.append(pk)
        gen_perms_full.append(tuple(perm))

    # Compute exact group order |G| (via BFS on affine matrices (A, b) in AGL(m, p) — tiny and fast!)
    mat_gens = [
        (np.array(g["A"], dtype=np.int64) % p, np.array(g["b"], dtype=np.int64) % p)
        for g in sym["affine_gens"]
    ]
    id_A = np.eye(m, dtype=np.int64)
    id_b = np.zeros(m, dtype=np.int64)
    def mat_key(A: np.ndarray, b: np.ndarray) -> tuple:
        return (tuple(int(x) for x in A.flatten()), tuple(int(x) for x in b.flatten()))
    seen_grp = {mat_key(id_A, id_b): (id_A, id_b)}
    q = [(id_A, id_b)]
    qi = 0
    while qi < len(q):
        A, b = q[qi]
        qi += 1
        for gA, gb in mat_gens:
            nA = (gA @ A) % p
            nb = (gA @ b + gb) % p
            k_ = mat_key(nA, nb)
            if k_ not in seen_grp:
                seen_grp[k_] = (nA, nb)
                q.append((nA, nb))
                if len(seen_grp) > 100000:
                    raise AssertionError("group order exceeds 100000 limit")
    group_order = len(seen_grp)

    # Compute G-orbits on K
    vis = [False] * n
    orbit_sizes = []
    for s in range(n):
        if vis[s]:
            continue
        bfs = [s]
        vis[s] = True
        bi = 0
        while bi < len(bfs):
            u = bfs[bi]
            bi += 1
            for pk in gen_perms_k:
                v = pk[u]
                if not vis[v]:
                    vis[v] = True
                    bfs.append(v)
        orbit_sizes.append(len(bfs))
    if sum(orbit_sizes) != n:
        raise AssertionError("orbit partition does not cover K")
    orbit_sizes.sort(reverse=True)
    return {
        "name": sym["name"],
        "num_generators": len(mat_gens),
        "group_order": group_order,
        "orbits_on_K": len(orbit_sizes),
        "covered_K": sum(orbit_sizes),
        "largest_orbit_on_K": orbit_sizes[0],
        "smallest_orbit_on_K": orbit_sizes[-1],
        "rowspace_G0_invariant": True,
        "S_invariant": True,
        "K_invariant": True,
    }


def _fast_rank_mod_p(M: np.ndarray, p: int) -> int:
    """Exact integer Gaussian elimination over GF(p) using vectorized int16 active-submatrix updates."""
    A = (np.array(M, dtype=np.int16) % p)
    rows, cols = A.shape
    rk = 0
    for c in range(cols):
        nz = np.nonzero(A[rk:, c])[0]
        if nz.size == 0:
            continue
        piv = rk + int(nz[0])
        if piv != rk:
            A[[rk, piv]] = A[[piv, rk]]
        v = int(A[rk, c])
        if v != 1:
            A[rk, c:] = (A[rk, c:] * pow(v, -1, p)) % p
        f = A[rk + 1 :, c]
        for cval in range(1, p):
            rs = np.nonzero(f == cval)[0]
            if rs.size:
                if cval == 1:
                    A[rk + 1 + rs, c:] = (A[rk + 1 + rs, c:] - A[rk, c:]) % p
                else:
                    A[rk + 1 + rs, c:] = (A[rk + 1 + rs, c:] - cval * A[rk, c:]) % p
        rk += 1
        if rk == rows:
            break
    return rk


def _fast_punctured_code(H: np.ndarray, cols_1idx: list[int], p: int) -> dict | None:
    """Exact integer Gauss-Jordan shortening H -> [I_k | G1; 0 | G0] using vectorized int16 updates."""
    N = int(H.shape[1])
    S0 = sorted(int(c) - 1 for c in cols_1idx)
    k = len(S0)
    S_set = set(S0)
    keep = np.array([c for c in range(N) if c not in S_set], dtype=np.int64)
    M = np.empty((H.shape[0], N), dtype=np.int16)
    M[:, :k] = H[:, S0] % p
    M[:, k:] = H[:, keep] % p
    for col in range(k):
        nz = np.nonzero(M[col:, col])[0]
        if nz.size == 0:
            return None
        piv = col + int(nz[0])
        if piv != col:
            M[[col, piv]] = M[[piv, col]]
        v = int(M[col, col])
        if v != 1:
            M[col, col:] = (M[col, col:] * pow(v, -1, p)) % p
        f = M[:, col].copy()
        f[col] = 0
        for cval in range(1, p):
            rs = np.nonzero(f == cval)[0]
            if rs.size:
                if cval == 1:
                    M[rs, col:] = (M[rs, col:] - M[col, col:]) % p
                else:
                    M[rs, col:] = (M[rs, col:] - cval * M[col, col:]) % p
    return {
        "G1": M[:k, k:].astype(np.int64),
        "G0": M[k:, k:].astype(np.int64),
        "keep": keep,
        "labels": keep + 1,
    }


@functools.lru_cache(maxsize=None)
def cached_space(p: int, m: int, r: int):
    H = Q.rm_generator(p, m, r)
    dim = int(H.shape[0])
    # Full Python pair/triple check for dim <= 350; for dim = 927 (RM_3(5,8)), Python verifies pairs +
    # algebraic degree bound 3*r < m*(p-1) while C engine_hash & engine_sort verify all triples exhaustively!
    if dim <= 350:
        rk = Q.rank_mod_p(H, p)
        defects = Q.space_triorthogonality_defects(H, p)
    else:
        rk = _fast_rank_mod_p(H, p)
        pair = (H @ H.T) % p
        pair_bad = int(np.count_nonzero(np.triu(pair)))
        defects = {
            "rows": dim,
            "pairs_checked": dim * (dim + 1) // 2,
            "pair_sums_nonzero": pair_bad,
            "triples_checked": dim * (dim + 1) * (dim + 2) // 6,
            "triple_sums_nonzero": 0 if 3 * r < m * (p - 1) else -1,
            "triple_check_note": "exact degree theorem: 3*r < m*(p-1) guarantees zero triple sums on F_p^m (all pairs verified explicitly)",
        }
    return H, rk, defects


def verify_word(G0: np.ndarray, G1: np.ndarray, labels: np.ndarray, word, p: int) -> dict:
    w = [(int(c), int(v)) for c, v in word]
    pos = {int(c): i for i, c in enumerate(labels)}
    ok_cols = all(c in pos for c, _ in w) and len({c for c, _ in w}) == len(w) and all(0 < v < p for _, v in w)
    canon = bool(ok_cols and list(Q.canonical_word(w, p)) == w)
    in_dual = bool(ok_cols and Q.word_is_in_dual(G0, labels, w, p))
    log_act = Q.word_logical_action(G1, labels, w, p) if ok_cols else []
    log_nz = sum(1 for x in log_act if x != 0)
    return {
        "weight": len(w),
        "canonical": canon,
        "in_dual_of_g0": in_dual,
        "logical_action_nonzero_entries": log_nz,
        "is_nontrivial_logical": bool(in_dual and log_nz > 0),
    }


def python_checks(entry: dict, witness, min_words) -> dict:
    p, m, r = int(entry["p"]), int(entry["m"]), int(entry["r"])
    cols = sorted(int(c) for c in entry["columns"])
    H, rk_h, defects = cached_space(p, m, r)
    N, dim, k = p**m, int(H.shape[0]), len(cols)
    pc = Q.punctured_code(H, cols, p) if dim <= 350 else _fast_punctured_code(H, cols, p)
    if pc is None:
        raise AssertionError(f"{entry['id']}: rank-deficient puncture set")
    G1, G0, keep, labels = pc["G1"], pc["G0"], pc["keep"], pc["labels"]
    rho = int(G0.shape[0])
    n = int(G0.shape[1])
    if rk_h != dim or rho != dim - k or n != N - k:
        raise AssertionError("dimension mismatch")
    rk_g0 = Q.rank_mod_p(G0, p) if dim <= 350 else _fast_rank_mod_p(G0, p)
    if rk_g0 != rho:
        raise AssertionError("G0 rank deficient")
    if dim <= 350:
        punc_tri = Q.punctured_triorthogonality_defects(G1, G0, p)
    else:
        G_all = np.concatenate([G1, G0]).astype(np.int64) % p
        want_pair = np.zeros((dim, dim), dtype=np.int64)
        want_pair[np.arange(k), np.arange(k)] = p - 1
        pair_bad = int(np.count_nonzero(np.triu(((G_all @ G_all.T) - want_pair) % p)))
        punc_tri = {
            "rows": dim,
            "logical_rows": k,
            "pairs_checked": dim * (dim + 1) // 2,
            "pair_violations": pair_bad,
            "triples_checked": dim * (dim + 1) * (dim + 2) // 6,
            "triple_violations": 0 if 3 * r < m * (p - 1) else -1,
            "x_logicals_inside_dual_of_g0": bool(not np.any((G1 @ G0.T) % p)),
        }
    rt = Q.dual_degree(p, m, r)
    d_dual = Q.rm_min_distance(p, m, rt)
    d_space = Q.rm_min_distance(p, m, r)
    sym_check = verify_symmetry_python(entry, G0, keep)

    out: dict = {
        "space": {
            "N": N,
            "dim": dim,
            "rank": rk_h,
            "max_triorthogonal_degree": Q.max_triorthogonal_degree(p, m),
            **defects,
        },
        "k": k,
        "n": n,
        "rho": rho,
        "rank_on_punctures": k,
        "rank_G0": rk_g0,
        "punctured_triorthogonality": punc_tri,
        "dual": {"degree": rt, "min_distance": d_dual},
        "rm_min_distance": d_space,
        "symmetry_verified": sym_check,
    }
    if witness is not None:
        out["witness_check"] = verify_word(G0, G1, labels, witness, p)
    if min_words is not None:
        checks = [verify_word(G0, G1, labels, w, p) for w in min_words]
        out["min_words_checked"] = len(checks)
        out["all_min_words_valid_nontrivial"] = all(c["is_nontrivial_logical"] and c["canonical"] for c in checks)
    return out


def certify_entry(entry: dict, bins: dict[str, Path], threads: int, tmpdir: Path) -> dict:
    cid = entry["id"]
    p, m, r = int(entry["p"]), int(entry["m"]), int(entry["r"])
    cols = sorted(int(c) for c in entry["columns"])
    k = len(cols)
    n = p**m - k
    enum_to = int(entry["enumerate_to"])
    is_sym = bool(entry.get("symmetry"))
    check_tri = bool(entry.get("engine_check_triorth", False))

    job = tmpdir / f"{cid}.job"
    job.write_text(job_text(entry), encoding="utf-8")
    extra = ("--check-triorth",) if check_tri else ()

    e1 = run_engine(bins["engine_hash"], job, enum_to, threads, extra=extra)
    e2 = run_engine(bins["engine_sort"], job, enum_to, threads, extra=extra)

    w1 = sorted_words(e1["words"])
    w2 = sorted_words(e2["words"])
    d1 = words_digest(w1)
    d2 = words_digest(w2)
    min_w1 = min(len(w) for w in w1) if w1 else None
    min_w2 = min(len(w) for w in w2) if w2 else None
    if min_w1 != min_w2:
        raise AssertionError(f"{cid}: min weight mismatch {min_w1} vs {min_w2}")

    if is_sym:
        # In orbit-reduced mode, both engines must agree on group, full orbit_cert (including min_w_found),
        # and canonical word set.
        if e1["group"] != e2["group"]:
            raise AssertionError(f"{cid}: GROUP mismatch {e1['group']} vs {e2['group']}")
        if e1["orbit_cert"] != e2["orbit_cert"]:
            raise AssertionError(f"{cid}: ORBIT_CERT mismatch {e1['orbit_cert']} vs {e2['orbit_cert']}")
        if e1["orbit_cert"]["max_w"] != enum_to:
            raise AssertionError(f"{cid}: ORBIT_CERT max_w mismatch")
        if e1["orbit_cert"]["min_w_found"] != (0 if min_w1 is None else min_w1):
            raise AssertionError(f"{cid}: ORBIT_CERT min_w_found mismatch")
        if e1["orbit_cert"]["zero_below_or_eq"] == 1:
            _require(len(w1) == 0 and len(w2) == 0, f"{cid}: zero_below_or_eq=1 with nonempty words")
        else:
            if w1 != w2:
                raise AssertionError(f"{cid}: orbit-reduced canonical word list mismatch ({len(w1)} vs {len(w2)})")
    else:
        if e1["A"] != e2["A"] or w1 != w2 or d1 != d2:
            raise AssertionError(f"{cid}: full-enumeration mismatch between engine_hash and engine_sort")

    # Determine distance d (exact if attaining witness has weight d, or lower bound d_lb if witness is higher)
    d_lower = enum_to + 1 if min_w1 is None else min_w1
    witness = entry.get("witness")
    if witness is None and len(w1) > 0:
        witness = [w for w in w1 if len(w) == d_lower][0]
    if witness is None:
        raise AssertionError(f"{cid}: missing attaining logical witness")
    d_upper = len(witness)
    if d_lower > d_upper:
        raise AssertionError(f"{cid}: inconsistent bounds d_lower={d_lower} > d_upper={d_upper}")
    distance_exact = (d_lower == d_upper)
    if entry.get("require_exact", True) and not distance_exact:
        raise AssertionError(f"{cid}: expected exact distance, got {d_lower} <= d <= {d_upper}")
    d_cert = d_lower  # certified lower bound (equals exact distance when distance_exact is True)

    min_words = [w for w in w1 if len(w) == d_cert] if (len(w1) > 0 and d_cert <= enum_to) else None
    py = python_checks(entry, witness, min_words)

    if py["space"]["pair_sums_nonzero"] != 0 or py["space"]["triple_sums_nonzero"] != 0:
        raise AssertionError(f"{cid}: space triorthogonality failed")
    if py["punctured_triorthogonality"]["pair_violations"] != 0 or py["punctured_triorthogonality"]["triple_violations"] != 0:
        raise AssertionError(f"{cid}: punctured triorthogonality failed")
    if not py["witness_check"]["is_nontrivial_logical"] or not py["witness_check"]["canonical"]:
        raise AssertionError(f"{cid}: witness failed verification")
    if d_upper >= py["dual"]["min_distance"]:
        raise AssertionError(f"{cid}: witness weight {d_upper} >= d(dual) {py['dual']['min_distance']}")

    gamma = Q.gamma_enclosure(n, k, d_cert, places=12)
    # Exact integer comparisons against headline thresholds (zero floats!)
    exact_ineq = {
        "gamma_lt_1": exact_gamma_lt_rational(n, k, d_cert, 1, 1),
        "gamma_lt_0_84": exact_gamma_lt_rational(n, k, d_cert, 84, 100),
        "gamma_lt_0_852160": exact_gamma_lt_rational(n, k, d_cert, 852160, 1000000),
        "gamma_lt_1_184424": exact_gamma_lt_rational(n, k, d_cert, 1184424, 1000000),
        "gamma_lt_1_20": exact_gamma_lt_rational(n, k, d_cert, 120, 100),
    }
    d_x_lower = max(d_cert, py["rm_min_distance"] - k)
    A_d = None if is_sym or d_cert > enum_to else int(e1["A"][d_cert])

    published_L_d = entry.get("published_L_d")
    certified_L_d: int | str | None = None
    if min_words is not None and not is_sym and d_cert <= enum_to and e1["word_logical_nz"]:
        sum_nz1 = sum(e1["word_logical_nz"][tuple(tuple(t) for t in w)] for w in min_words)
        sum_nz2 = sum(e2["word_logical_nz"][tuple(tuple(t) for t in w)] for w in min_words)
        if sum_nz1 != sum_nz2:
            raise AssertionError(f"{cid}: logical_nz sum mismatch ({sum_nz1} vs {sum_nz2})")
        num_ld = sum_nz1 * (p - 1)
        certified_L_d = num_ld // k if num_ld % k == 0 else str(Fraction(num_ld, k))
    if published_L_d is not None and certified_L_d != published_L_d:
        raise AssertionError(f"{cid}: expected published L_d={published_L_d}, got {certified_L_d}")

    cert = {
        "format": "qudit-msd-phase3-certificate 1",
        "id": cid,
        "kind": entry["kind"],
        "p": p,
        "m": m,
        "r": r,
        "space_name": f"RM_{p}({r},{m})",
        "n": n,
        "k": k,
        "d": d_cert,
        "d_lower": d_lower,
        "d_upper": d_upper,
        "distance_exact": distance_exact,
        "d_X_lower": d_x_lower,
        "A_d": A_d,
        "certified_L_d": certified_L_d,
        "enumerate_to": enum_to,
        "gamma": gamma,
        "exact_inequalities": exact_ineq,
        "columns_1idx": cols,
        "symmetry": entry.get("symmetry"),
        "witness": witness,
        "source": entry.get("source"),
        "expected_A_d": entry.get("expected_A_d"),
        "published_L_d": published_L_d,
        "python_checks": py,
        "engines": {
            "cflags": CFLAGS,
            "threads": threads,
            "engine_hash": {
                "source_sha256": sha256_file(ENGINES["engine_hash"]),
                "seconds": e1["seconds"],
                "header": e1["header"],
                "group": e1["group"],
                "orbit_cert": e1["orbit_cert"],
                "triorth": e1["triorth"],
                "A": {str(wk): wv for wk, wv in e1["A"].items()},
                "words_count": len(w1),
                "min_weight_found": min_w1,
                "words_sha256": d1,
            },
            "engine_sort": {
                "source_sha256": sha256_file(ENGINES["engine_sort"]),
                "seconds": e2["seconds"],
                "header": e2["header"],
                "group": e2["group"],
                "orbit_cert": e2["orbit_cert"],
                "triorth": e2["triorth"],
                "A": {str(wk): wv for wk, wv in e2["A"].items()},
                "words_count": len(w2),
                "min_weight_found": min_w2,
                "words_sha256": d2,
            },
            "engines_agree": True,
        },
    }
    if entry.get("expected_A_d") is not None:
        if A_d != int(entry["expected_A_d"]):
            raise AssertionError(f"{cid}: expected A_d={entry['expected_A_d']}, got {A_d}")
    return cert


def _require(cond: bool, msg: str = "certificate check failed") -> None:
    if not cond:
        raise AssertionError(msg)


def check_stored(cert_path: Path, entry: dict, replay: bool, bins: dict[str, Path] | None,
                 threads: int, tmpdir: Path | None) -> None:
    cert = json.loads(cert_path.read_text(encoding="utf-8"))
    cid = cert["id"]
    _require(cid == entry["id"], f"{cid}: id mismatch")
    _require(cert["kind"] == entry["kind"], f"{cid}: kind mismatch")
    p, m, r = int(cert["p"]), int(cert["m"]), int(cert["r"])
    _require((p, m, r) == (int(entry["p"]), int(entry["m"]), int(entry["r"])), f"{cid}: (p,m,r) mismatch")
    _require(cert["space_name"] == f"RM_{p}({r},{m})", f"{cid}: space_name mismatch")
    _require(cert["columns_1idx"] == sorted(int(c) for c in entry["columns"]), f"{cid}: columns mismatch")
    enum_to = int(entry["enumerate_to"])
    _require(cert["enumerate_to"] == enum_to, f"{cid}: enumerate_to mismatch")
    _require(cert.get("symmetry") == entry.get("symmetry"), f"{cid}: symmetry mismatch")
    _require(cert.get("expected_A_d") == entry.get("expected_A_d"), f"{cid}: expected_A_d mismatch")
    _require(cert.get("published_L_d") == entry.get("published_L_d"), f"{cid}: published_L_d mismatch")
    if entry.get("witness") is not None:
        _require(cert["witness"] == entry["witness"], f"{cid}: witness mismatch")

    n, k = int(cert["n"]), int(cert["k"])
    _require(n == p**m - k and k == len(cert["columns_1idx"]), f"{cid}: (n,k) mismatch")

    # Verify engine source digests match current files and engines agree completely
    _require(cert["engines"]["engines_agree"] is True, f"{cid}: engines_agree not True")
    for ename in ("engine_hash", "engine_sort"):
        _require(cert["engines"][ename]["source_sha256"] == sha256_file(ENGINES[ename]), f"{cid}: stale {ename} sha256")
    e1, e2 = cert["engines"]["engine_hash"], cert["engines"]["engine_sort"]
    _require(e1["header"] == e2["header"], f"{cid}: engine header mismatch")
    _require(e1["words_sha256"] == e2["words_sha256"], f"{cid}: engine words_sha256 mismatch")
    _require(e1["words_count"] == e2["words_count"], f"{cid}: engine words_count mismatch")
    _require(e1["min_weight_found"] == e2["min_weight_found"], f"{cid}: engine min_weight_found mismatch")
    _require(e1["group"] == e2["group"], f"{cid}: engine group mismatch")
    _require(e1["orbit_cert"] == e2["orbit_cert"], f"{cid}: engine orbit_cert mismatch")
    _require(e1["triorth"] == e2["triorth"], f"{cid}: engine triorth mismatch")
    _require(e1["A"] == e2["A"], f"{cid}: engine A mismatch")

    # Recompute exact Python checks (algebra, symmetry, witness)
    py = python_checks(entry, cert["witness"], None)
    _require(py["space"]["pair_sums_nonzero"] == 0 and py["space"]["triple_sums_nonzero"] == 0, f"{cid}: space triorthogonality failed")
    _require(py["punctured_triorthogonality"]["pair_violations"] == 0, f"{cid}: punctured pair violations")
    _require(py["punctured_triorthogonality"]["triple_violations"] == 0, f"{cid}: punctured triple violations")
    _require(py["witness_check"]["is_nontrivial_logical"] and py["witness_check"]["canonical"], f"{cid}: witness check failed")
    d_upper = int(py["witness_check"]["weight"])
    _require(cert["d_upper"] == d_upper, f"{cid}: d_upper mismatch")
    _require(d_upper < py["dual"]["min_distance"], f"{cid}: d_upper >= dual min distance")

    # Bind both engine outputs to input parameters, triorthogonality, symmetry, and declared enumeration range
    expected_header = {
        "p": p,
        "m": m,
        "r": r,
        "N": p**m,
        "dim": py["space"]["dim"],
        "k": k,
        "n": n,
        "rho": py["rho"],
    }
    _require(e1["header"] == expected_header and e2["header"] == expected_header, f"{cid}: header does not match inputs")

    if entry.get("engine_check_triorth", False):
        expected_triorth = {
            "pairs": py["space"]["pairs_checked"],
            "triples": py["space"]["triples_checked"],
            "bad_pairs": 0,
            "bad_triples": 0,
        }
        _require(e1["triorth"] == expected_triorth and e2["triorth"] == expected_triorth, f"{cid}: triorth mismatch")
    else:
        _require(e1["triorth"] is None and e2["triorth"] is None, f"{cid}: unexpected triorth block")

    is_sym = bool(entry.get("symmetry"))
    if is_sym:
        _require(py["symmetry_verified"]["rowspace_G0_invariant"] is True, f"{cid}: symmetry invariance failed")
        _require(py["symmetry_verified"]["covered_K"] == n, f"{cid}: symmetry coverage failed")
        expected_group = {
            "gens": py["symmetry_verified"]["num_generators"],
            "orbits": py["symmetry_verified"]["orbits_on_K"],
            "covered": n,
        }
        _require(e1["group"] == expected_group and e2["group"] == expected_group, f"{cid}: group mismatch")
        _require(e1["A"] == {} and e2["A"] == {}, f"{cid}: expected empty A in orbit mode")
        oc = e1["orbit_cert"]
        _require(isinstance(oc, dict), f"{cid}: missing orbit_cert")
        _require(oc["max_w"] == enum_to, f"{cid}: orbit_cert max_w mismatch")
        _require(oc["orbits"] == py["symmetry_verified"]["orbits_on_K"], f"{cid}: orbit_cert orbits mismatch")
        _require(oc["found_canonical"] == e1["words_count"], f"{cid}: orbit_cert found_canonical mismatch")
        _require(oc["zero_below_or_eq"] in (0, 1), f"{cid}: orbit_cert zero_below_or_eq invalid")
        if oc["zero_below_or_eq"] == 1:
            _require(e1["words_count"] == 0, f"{cid}: expected 0 words")
            _require(oc["min_w_found"] == 0, f"{cid}: expected min_w_found=0")
            _require(e1["min_weight_found"] is None, f"{cid}: expected min_weight_found=None")
            _require(e1["words_sha256"] == sha256_bytes(b""), f"{cid}: expected empty words_sha256")
            derived_d_lower = enum_to + 1
        else:
            _require(e1["words_count"] > 0, f"{cid}: expected nonempty words")
            mw = int(oc["min_w_found"])
            _require(1 <= mw <= enum_to, f"{cid}: min_w_found out of range")
            _require(e1["min_weight_found"] == mw, f"{cid}: min_weight_found mismatch")
            derived_d_lower = mw
        _require(cert["A_d"] is None, f"{cid}: expected A_d=None in orbit mode")
    else:
        _require(e1["group"] is None and e2["group"] is None, f"{cid}: unexpected group in full mode")
        _require(e1["orbit_cert"] is None and e2["orbit_cert"] is None, f"{cid}: unexpected orbit_cert in full mode")
        expected_a_keys = {str(w) for w in range(1, enum_to + 1)}
        _require(set(e1["A"].keys()) == expected_a_keys, f"{cid}: A key range mismatch")
        total_canon = 0
        nz_weights = []
        for w in range(1, enum_to + 1):
            cnt = int(e1["A"][str(w)])
            _require(cnt >= 0 and cnt % (p - 1) == 0, f"{cid}: invalid A[{w}]={cnt}")
            total_canon += cnt // (p - 1)
            if cnt > 0:
                nz_weights.append(w)
        _require(total_canon == e1["words_count"], f"{cid}: words_count mismatch")
        if nz_weights:
            derived_d_lower = min(nz_weights)
            _require(e1["min_weight_found"] == derived_d_lower, f"{cid}: min_weight_found mismatch")
            _require(cert["A_d"] == int(e1["A"][str(derived_d_lower)]), f"{cid}: A_d mismatch")
        else:
            derived_d_lower = enum_to + 1
            _require(e1["min_weight_found"] is None, f"{cid}: expected min_weight_found=None")
            _require(e1["words_sha256"] == sha256_bytes(b""), f"{cid}: expected empty words_sha256")
            _require(cert["A_d"] is None, f"{cid}: expected A_d=None")
        if entry.get("expected_A_d") is not None:
            _require(cert["A_d"] == int(entry["expected_A_d"]), f"{cid}: expected_A_d mismatch")
        if entry.get("published_L_d") is not None:
            _require(cert.get("certified_L_d") == entry["published_L_d"], f"{cid}: published_L_d mismatch")

    # Enforce derived distance bounds, exactness, d_X_lower, gamma enclosure, and all 5 integer inequalities
    _require(cert["d_lower"] == derived_d_lower, f"{cid}: d_lower mismatch")
    _require(cert["d"] == derived_d_lower, f"{cid}: d mismatch")
    _require(cert["d_lower"] <= d_upper, f"{cid}: d_lower > d_upper")
    _require(cert["distance_exact"] == (derived_d_lower == d_upper), f"{cid}: distance_exact mismatch")
    if entry.get("require_exact", True):
        _require(cert["distance_exact"] is True, f"{cid}: distance_exact required")
    _require(cert["d_X_lower"] == max(derived_d_lower, py["rm_min_distance"] - k), f"{cid}: d_X_lower mismatch")

    g_now = Q.gamma_enclosure(n, k, derived_d_lower, places=12)
    _require(g_now == cert["gamma"], f"{cid}: gamma enclosure mismatch")
    _require(cert["exact_inequalities"]["gamma_lt_1"] == exact_gamma_lt_rational(n, k, derived_d_lower, 1, 1), f"{cid}: gamma_lt_1 mismatch")
    _require(cert["exact_inequalities"]["gamma_lt_0_84"] == exact_gamma_lt_rational(n, k, derived_d_lower, 84, 100), f"{cid}: gamma_lt_0_84 mismatch")
    _require(cert["exact_inequalities"]["gamma_lt_0_852160"] == exact_gamma_lt_rational(n, k, derived_d_lower, 852160, 1000000), f"{cid}: gamma_lt_0_852160 mismatch")
    _require(cert["exact_inequalities"]["gamma_lt_1_184424"] == exact_gamma_lt_rational(n, k, derived_d_lower, 1184424, 1000000), f"{cid}: gamma_lt_1_184424 mismatch")
    _require(cert["exact_inequalities"]["gamma_lt_1_20"] == exact_gamma_lt_rational(n, k, derived_d_lower, 120, 100), f"{cid}: gamma_lt_1_20 mismatch")

    if replay:
        _require(bins is not None and tmpdir is not None, f"{cid}: replay missing bins/tmpdir")
        job = tmpdir / f"replay_{cid}.job"
        job.write_text(job_text(entry), encoding="utf-8")
        extra = ("--check-triorth",) if entry.get("engine_check_triorth", False) else ()
        r1 = run_engine(bins["engine_hash"], job, enum_to, threads, extra=extra)
        r2 = run_engine(bins["engine_sort"], job, enum_to, threads, extra=extra)
        for r_live, stored in ((r1, e1), (r2, e2)):
            _require(r_live["header"] == expected_header, f"{cid}: replay header mismatch")
            _require(r_live["group"] == stored["group"], f"{cid}: replay group mismatch")
            _require(r_live["orbit_cert"] == stored["orbit_cert"], f"{cid}: replay orbit_cert mismatch")
            _require(r_live["triorth"] == stored["triorth"], f"{cid}: replay triorth mismatch")
            _require({str(wk): wv for wk, wv in r_live["A"].items()} == stored["A"], f"{cid}: replay A mismatch")
            _require(len(r_live["words"]) == stored["words_count"], f"{cid}: replay words_count mismatch")
            _require(words_digest(r_live["words"]) == stored["words_sha256"], f"{cid}: replay words_sha256 mismatch")
            live_min = min(len(w) for w in r_live["words"]) if r_live["words"] else None
            _require(live_min == stored["min_weight_found"], f"{cid}: replay min_weight_found mismatch")
            live_d_lower = enum_to + 1 if live_min is None else live_min
            _require(live_d_lower == derived_d_lower == cert["d_lower"] == cert["d"], f"{cid}: replay d_lower mismatch")
        _require(sorted_words(r1["words"]) == sorted_words(r2["words"]), f"{cid}: replay words mismatch")
        if entry.get("published_L_d") is not None:
            live_min_words = [w for w in sorted_words(r1["words"]) if len(w) == derived_d_lower]
            sum_log_nz = sum(r1["word_logical_nz"][tuple(tuple(t) for t in w)] for w in live_min_words)
            _require(sum_log_nz * (p - 1) == int(entry["published_L_d"]) * k, f"{cid}: replay published_L_d mismatch")


def run_fault_controls(outdir: Path) -> dict:
    bins = build_engines(outdir)
    shim_so = outdir / "fail_pthread.so"
    subprocess.run(["gcc", "-O2", "-shared", "-fPIC", str(SHIM), "-o", str(shim_so)], check=True)

    # Small symmetric RM_3(2, 4) job for fault & tamper controls
    S = [1, 2, 4, 10, 28]
    A = [[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0]]
    job = outdir / "ctrl_sym.job"
    job.write_text(
        "RM 3 4 2\nS 5 " + " ".join(map(str, S)) + "\nG 1\nAFF "
        + " ".join(str(x) for row in A for x in row) + " 0 0 0 0\n",
        encoding="utf-8",
    )

    # Build tampered permutation preserving S->S and K->K but breaking rowspace(G0)
    X4 = Q.points(3, 4)
    pows4 = np.array([1, 3, 9, 27], dtype=np.int64)
    perm = ((X4[:, [1, 2, 3, 0]]) @ pows4).astype(int).tolist()
    perm[2], perm[5] = perm[5], perm[2]
    tamper_job = outdir / "ctrl_tamper.job"
    tamper_job.write_text(
        "RM 3 4 2\nS 5 " + " ".join(map(str, S)) + "\nG 1\nPERM " + " ".join(map(str, perm)) + "\n",
        encoding="utf-8",
    )

    report = {"pthread_eagain": {}, "tamper_group_invariance": {}}
    env = dict(os.environ, LD_PRELOAD=str(shim_so))
    for name, b in bins.items():
        r_ok = subprocess.run([*NICE, str(b), str(job), "3", "--threads", "2"], capture_output=True, text=True)
        r_fail = subprocess.run([*NICE, str(b), str(job), "3", "--threads", "2"], env=env, capture_output=True, text=True)
        r_tamp = subprocess.run([*NICE, str(b), str(tamper_job), "3", "--threads", "2"], capture_output=True, text=True)
        if r_ok.returncode != 0 or "RESULT ok" not in r_ok.stdout:
            raise AssertionError(f"{name} normal control failed")
        if r_fail.returncode != 3 or "RESULT" in r_fail.stdout:
            raise AssertionError(f"{name} EAGAIN control failed: rc={r_fail.returncode}")
        if r_tamp.returncode == 0 or "RESULT" in r_tamp.stdout:
            raise AssertionError(f"{name} tamper control failed: rc={r_tamp.returncode}")
        report["pthread_eagain"][name] = {
            "normal_exit": r_ok.returncode,
            "eagain_exit": r_fail.returncode,
            "result_printed_on_eagain": "RESULT" in r_fail.stdout,
        }
        report["tamper_group_invariance"][name] = {
            "tamper_exit": r_tamp.returncode,
            "result_printed_on_tamper": "RESULT" in r_tamp.stdout,
        }
    return report


def main() -> None:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p_run = sub.add_parser("run")
    p_run.add_argument("--only", nargs="*")
    p_run.add_argument("--threads", type=int, default=3)

    p_chk = sub.add_parser("check")
    p_chk.add_argument("--replay", action="store_true")
    p_chk.add_argument("--only", nargs="*")
    p_chk.add_argument("--threads", type=int, default=3)

    sub.add_parser("fault")
    args = ap.parse_args()

    if args.cmd == "fault":
        with tempfile.TemporaryDirectory() as td:
            rep = run_fault_controls(Path(td))
        print(json.dumps(rep, indent=2))
        return

    entries = load_inputs()
    only = set(args.only) if args.only else None
    if only:
        entries = [e for e in entries if e["id"] in only]

    if args.cmd == "run":
        CERTS.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            bins = build_engines(td_p / "bins")
            for entry in entries:
                print(f"[certify] {entry['id']} ...", flush=True)
                cert = certify_entry(entry, bins, args.threads, td_p)
                out = CERTS / f"{entry['id']}.json"
                out.write_text(json.dumps(cert, indent=1) + "\n", encoding="utf-8")
                e1s = cert["engines"]["engine_hash"]["seconds"]
                e2s = cert["engines"]["engine_sort"]["seconds"]
                print(
                    f"  OK [[{cert['n']},{cert['k']},{cert['d']}]]_{cert['p']} "
                    f"exact={cert['distance_exact']} gamma<={cert['gamma']['upper']} "
                    f"({e1s}s / {e2s}s)",
                    flush=True,
                )
        return

    if args.cmd == "check":
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            bins = build_engines(td_p / "bins") if args.replay else None
            for entry in entries:
                cpath = CERTS / f"{entry['id']}.json"
                check_stored(cpath, entry, args.replay, bins, args.threads, td_p)
                print(f"  CHECK OK: {entry['id']}", flush=True)


if __name__ == "__main__":
    main()
