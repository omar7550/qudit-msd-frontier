"""Build and verify exact dual-engine certificates for Qudit MSD Phase 4.

Commands:
  python scripts/qudit_msd_phase4/certify.py run [--only ID ...] [--threads 3]
  python scripts/qudit_msd_phase4/certify.py check [--replay] [--only ID ...] [--threads 3]
  python scripts/qudit_msd_phase4/certify.py fault

Zero floating point is used for any mathematical claim:
  - All GF(p) algebra, ranks, pair/triple triorthogonality sums, symmetry-group
    invariance checks, and witness verifications use exact integer arithmetic.
  - All gamma bounds use exact rational enclosures (12 decimals rounded outward)
    and exact arbitrary-precision integer inequalities n^q < d^p * k^q.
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
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from qc_lab.msd import qudit_rm as Q  # noqa: E402

HERE = Path(__file__).resolve().parent
DATA = ROOT / "data" / "msd" / "qudit_phase4"
CERTS = DATA / "certificates"
INPUTS = DATA / "inputs.json"
CONTROLS = DATA / "controls.json"
PRIOR_ART = DATA / "prior_art.json"

CFLAGS = [
    "-std=c11",
    "-pedantic-errors",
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


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def load_strict_json(path: Path):
    raw = path.read_bytes()
    if b"\r" in raw:
        raise ValueError(f"CR byte in JSON file: {path}")

    def _no_dups(pairs: list[tuple[str, object]]) -> dict:
        out = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"duplicate JSON key {k!r} in {path}")
            out[k] = v
        return out

    def _no_const(tok: str) -> None:
        raise ValueError(f"non-standard JSON constant {tok!r} in {path}")

    return json.loads(raw.decode("utf-8"), object_pairs_hook=_no_dups, parse_constant=_no_const)


def load_inputs() -> list[dict]:
    data = load_strict_json(INPUTS)
    _require(isinstance(data, list) and len(data) > 0, "inputs.json must be a non-empty list")
    return data


def build_engines(outdir: Path) -> dict[str, Path]:
    outdir.mkdir(parents=True, exist_ok=True)
    bins: dict[str, Path] = {}
    for name, src in ENGINES.items():
        out = outdir / name
        subprocess.run(["gcc", *CFLAGS, str(src), "-o", str(out)], check=True)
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
    if len(piv) != G0.shape[0]:
        raise AssertionError("G0 is rank-deficient")

    gen_perms_k: list[list[int]] = []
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
        G0_perm = np.zeros_like(G0)
        G0_perm[:, pk] = G0
        rem = G0_perm.copy()
        for pr, pc in enumerate(piv):
            f = rem[:, pc].copy()
            if np.any(f):
                rem = (rem - np.outer(f, R0[pr])) % p
        if np.any(rem):
            raise AssertionError("generator does NOT preserve rowspace(G0)")
        gen_perms_k.append(pk)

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
    A = np.array(M, dtype=np.int16) % p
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
    rk = _fast_rank_mod_p(H, p)
    defects = Q.space_triorthogonality_defects(H, p)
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
    pc = _fast_punctured_code(H, cols, p)
    if pc is None:
        raise AssertionError(f"{entry['id']}: rank-deficient puncture set")
    G1, G0, keep, labels = pc["G1"], pc["G0"], pc["keep"], pc["labels"]
    rho = int(G0.shape[0])
    n = int(G0.shape[1])
    if rk_h != dim or rho != dim - k or n != N - k:
        raise AssertionError("dimension mismatch")
    rk_g0 = _fast_rank_mod_p(G0, p)
    if rk_g0 != rho:
        raise AssertionError("G0 rank deficient")
    punc_tri = Q.punctured_triorthogonality_defects(G1, G0, p)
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
        "witness_check": verify_word(G0, G1, labels, witness, p),
    }
    if min_words is not None:
        all_dual = True
        all_logical = True
        for w in min_words:
            chk = verify_word(G0, G1, labels, w, p)
            if not chk["in_dual_of_g0"]:
                all_dual = False
            if not chk["is_nontrivial_logical"]:
                all_logical = False
        out["min_weight_words_checked"] = {
            "count": len(min_words),
            "all_in_dual_of_g0": all_dual,
            "all_nontrivial_logical": all_logical,
        }
    return out


def certify_entry(entry: dict, bins: dict[str, Path], threads: int, tmpdir: Path) -> dict:
    cid = entry["id"]
    p, m, r = int(entry["p"]), int(entry["m"]), int(entry["r"])
    cols = sorted(int(c) for c in entry["columns"])
    N = p**m
    k = len(cols)
    n = N - k
    enum_to = int(entry["enumerate_to"])
    is_sym = bool(entry.get("symmetry"))

    job = tmpdir / f"{cid}.job"
    job.write_text(job_text(entry), encoding="utf-8")

    extra = ("--check-triorth",)
    e1 = run_engine(bins["engine_hash"], job, enum_to, threads, extra)
    e2 = run_engine(bins["engine_sort"], job, enum_to, threads, extra)

    if e1["header"] != e2["header"]:
        raise AssertionError(f"{cid}: engine header mismatch {e1['header']} vs {e2['header']}")
    if e1["triorth"] != e2["triorth"]:
        raise AssertionError(f"{cid}: triorth mismatch")
    if e1["triorth"]["bad_pairs"] != 0 or e1["triorth"]["bad_triples"] != 0:
        raise AssertionError(f"{cid}: C engine reported triorth violations")

    w1 = sorted_words(e1["words"])
    w2 = sorted_words(e2["words"])
    d1 = words_digest(w1)
    d2 = words_digest(w2)

    if is_sym:
        if e1["group"] != e2["group"]:
            raise AssertionError(f"{cid}: group mismatch {e1['group']} vs {e2['group']}")
        if e1["orbit_cert"] != e2["orbit_cert"]:
            raise AssertionError(f"{cid}: orbit_cert mismatch {e1['orbit_cert']} vs {e2['orbit_cert']}")
        if w1 != w2 or d1 != d2:
            raise AssertionError(f"{cid}: orbit-reduced canonical word list mismatch ({len(w1)} vs {len(w2)})")
    else:
        if e1["A"] != e2["A"] or w1 != w2 or d1 != d2:
            raise AssertionError(f"{cid}: full-enumeration mismatch between engine_hash and engine_sort")

    d_lower = enum_to + 1 if len(w1) == 0 else min(len(w) for w in w1)
    witness = entry.get("witness")
    if witness is None and len(w1) > 0:
        witness = [w for w in w1 if len(w) == d_lower][0]
    if witness is None:
        raise AssertionError(f"{cid}: missing attaining logical witness")
    d_upper = len(witness)
    distance_exact = d_lower == d_upper
    if entry.get("require_exact", True) and not distance_exact:
        raise AssertionError(f"{cid}: expected exact distance, got {d_lower} <= d <= {d_upper}")
    d_cert = d_lower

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
    exact_ineq = {
        "gamma_lt_1": exact_gamma_lt_rational(n, k, d_cert, 1, 1),
        "gamma_lt_0_80": exact_gamma_lt_rational(n, k, d_cert, 80, 100),
        "gamma_lt_0_83": exact_gamma_lt_rational(n, k, d_cert, 83, 100),
        "gamma_lt_0_84": exact_gamma_lt_rational(n, k, d_cert, 84, 100),
        "gamma_lt_0_92": exact_gamma_lt_rational(n, k, d_cert, 92, 100),
        "gamma_lt_0_954": exact_gamma_lt_rational(n, k, d_cert, 954, 1000),
        "gamma_lt_0_96": exact_gamma_lt_rational(n, k, d_cert, 96, 100),
    }
    d_x_lower = max(d_cert, py["rm_min_distance"] - k)
    A_d = None if is_sym or d_cert > enum_to else int(e1["A"][d_cert])

    cert = {
        "format": "qudit-msd-phase4-certificate 1",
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
        "enumerate_to": enum_to,
        "gamma": gamma,
        "exact_inequalities": exact_ineq,
        "columns_1idx": cols,
        "symmetry": entry.get("symmetry"),
        "witness": witness,
        "source": entry.get("source"),
        "expected_A_d": entry.get("expected_A_d"),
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
                "words_sha256": d2,
            },
            "engines_agree": True,
        },
    }
    if entry.get("expected_A_d") is not None:
        if A_d != int(entry["expected_A_d"]):
            raise AssertionError(f"{cid}: expected A_d={entry['expected_A_d']}, got {A_d}")
    return cert


def _is_int(val: object) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def check_stored(cert_path: Path, entry: dict, replay: bool, bins: dict[str, Path] | None,
                 threads: int, tmpdir: Path | None) -> None:
    cert = load_strict_json(cert_path)
    cid = cert["id"]
    _require(cid == entry["id"], f"id mismatch: {cid!r} != {entry['id']!r}")
    _require(cert["columns_1idx"] == sorted(int(c) for c in entry["columns"]), f"{cid}: columns mismatch")
    _require(cert["p"] == int(entry["p"]) and cert["m"] == int(entry["m"]) and cert["r"] == int(entry["r"]), f"{cid}: space mismatch")
    _require(cert["n"] == cert["p"] ** cert["m"] - cert["k"], f"{cid}: n mismatch")
    _require(cert["k"] == len(cert["columns_1idx"]), f"{cid}: k mismatch")
    _require(_is_int(cert["d_lower"]) and cert["d_lower"] >= 1, f"{cid}: invalid d_lower")
    _require(_is_int(cert["d_upper"]) and cert["d_upper"] >= 1, f"{cid}: invalid d_upper")
    _require(cert["d_lower"] <= cert["d_upper"], f"{cid}: impossible distance interval {cert['d_lower']} > {cert['d_upper']}")
    _require(cert["d"] == cert["d_lower"], f"{cid}: d != d_lower")
    _require(cert["distance_exact"] == (cert["d_lower"] == cert["d_upper"]), f"{cid}: distance_exact flag mismatch")
    if entry.get("require_exact", True):
        _require(cert["distance_exact"] is True, f"{cid}: entry requires exact distance")

    enum_to = int(entry["enumerate_to"])
    _require(_is_int(cert["enumerate_to"]) and cert["enumerate_to"] == enum_to, f"{cid}: enumerate_to mismatch")
    _require(cert["engines"]["engines_agree"] is True, f"{cid}: engines_agree not True")
    for name, src in ENGINES.items():
        _require(cert["engines"][name]["source_sha256"] == sha256_file(src), f"{cid}: {name} sha mismatch")
    eh = cert["engines"]["engine_hash"]
    es = cert["engines"]["engine_sort"]
    _require(eh["header"] == es["header"], f"{cid}: engine header mismatch")
    _require(eh["header"].get("max_w") == cert["enumerate_to"], f"{cid}: engine_hash header max_w mismatch")
    _require(es["header"].get("max_w") == cert["enumerate_to"], f"{cid}: engine_sort header max_w mismatch")
    _require(eh["triorth"] == es["triorth"], f"{cid}: engine triorth mismatch")
    _require(eh["triorth"]["bad_pairs"] == 0 and eh["triorth"]["bad_triples"] == 0, f"{cid}: triorth violations")
    _require(_is_int(eh["words_count"]) and eh["words_count"] >= 0, f"{cid}: invalid words_count")
    _require(eh["words_count"] == es["words_count"], f"{cid}: words_count mismatch")
    _require(eh["words_sha256"] == es["words_sha256"], f"{cid}: words_sha256 mismatch")

    # Recompute exact Python checks (triorthogonality, symmetry, witness, gamma, inequalities)
    py = python_checks(entry, cert["witness"], None)
    _require(py["space"]["pair_sums_nonzero"] == 0 and py["space"]["triple_sums_nonzero"] == 0, f"{cid}: ambient space not triorthogonal")
    _require(py["punctured_triorthogonality"]["pair_violations"] == 0, f"{cid}: pair violations")
    _require(py["punctured_triorthogonality"]["triple_violations"] == 0, f"{cid}: triple violations")
    _require(py["witness_check"]["is_nontrivial_logical"] is True, f"{cid}: witness not nontrivial logical")
    _require(py["witness_check"]["canonical"] is True, f"{cid}: witness not canonical")
    _require(py["witness_check"]["weight"] == cert["d_upper"], f"{cid}: witness weight != d_upper")
    _require(cert["d_upper"] < py["dual"]["min_distance"], f"{cid}: d_upper >= dual min distance")
    _require(py["symmetry_verified"] == cert["python_checks"]["symmetry_verified"], f"{cid}: symmetry_verified mismatch")
    _require(py["rm_min_distance"] == cert["python_checks"]["rm_min_distance"], f"{cid}: rm_min_distance mismatch")
    _require(
        eh["header"].get("p") == cert["p"]
        and eh["header"].get("m") == cert["m"]
        and eh["header"].get("r") == cert["r"]
        and eh["header"].get("N") == py["space"]["N"]
        and eh["header"].get("dim") == py["space"]["dim"]
        and eh["header"].get("k") == cert["k"]
        and eh["header"].get("n") == cert["n"]
        and eh["header"].get("rho") == py["rho"],
        f"{cid}: engine header geometry mismatch",
    )

    # Bind d_X_lower strictly to exact CSS formula
    _require(
        _is_int(cert["d_X_lower"]) and cert["d_X_lower"] == max(cert["d_lower"], py["rm_min_distance"] - cert["k"]),
        f"{cid}: d_X_lower mismatch",
    )

    # Bind symmetry metadata and d_lower / A_d strictly to engine outputs
    if entry.get("symmetry"):
        _require(cert.get("symmetry") == entry["symmetry"], f"{cid}: symmetry metadata mismatch")
        sym_py = py["symmetry_verified"]
        _require(
            isinstance(sym_py, dict)
            and sym_py.get("rowspace_G0_invariant") is True
            and sym_py.get("S_invariant") is True
            and sym_py.get("K_invariant") is True,
            f"{cid}: symmetry_verified invalid",
        )
        _require(eh["group"] == es["group"] and eh["orbit_cert"] == es["orbit_cert"], f"{cid}: symmetry cert mismatch")
        _require(isinstance(eh["group"], dict) and isinstance(eh["orbit_cert"], dict), f"{cid}: missing group/orbit_cert")
        _require(eh["group"].get("gens") == sym_py["num_generators"], f"{cid}: group gens mismatch")
        _require(eh["group"].get("orbits") == sym_py["orbits_on_K"], f"{cid}: group orbits mismatch")
        _require(eh["group"].get("covered") == sym_py["covered_K"] == cert["n"], f"{cid}: group covered mismatch")
        oc = eh["orbit_cert"]
        _require(oc.get("max_w") == cert["enumerate_to"], f"{cid}: orbit_cert max_w mismatch")
        _require(oc.get("orbits") == sym_py["orbits_on_K"], f"{cid}: orbit_cert orbits mismatch")
        _require(oc.get("found_canonical") == eh["words_count"], f"{cid}: orbit_cert found_canonical mismatch")
        _require(oc.get("zero_below_or_eq") == (1 if eh["words_count"] == 0 else 0), f"{cid}: orbit_cert zero_below_or_eq mismatch")
        _require(cert["A_d"] is None, f"{cid}: A_d must be None in symmetry mode")
        if eh["words_count"] == 0:
            _require(oc.get("min_w") == 0, f"{cid}: orbit_cert min_w nonzero with 0 words")
            _require(eh["words_sha256"] == sha256_bytes(b""), f"{cid}: empty words digest mismatch")
            _require(cert["d_lower"] == cert["enumerate_to"] + 1, f"{cid}: d_lower != enumerate_to + 1 with 0 words")
        else:
            min_w = oc.get("min_w")
            _require(_is_int(min_w) and 1 <= min_w <= cert["enumerate_to"], f"{cid}: invalid orbit_cert min_w")
            _require(cert["d_lower"] == min_w, f"{cid}: d_lower != orbit_cert min_w")
    else:
        _require(cert.get("symmetry") is None, f"{cid}: unexpected symmetry metadata")
        _require(py["symmetry_verified"] is None, f"{cid}: unexpected symmetry_verified")
        _require(eh.get("group") is None and es.get("group") is None, f"{cid}: unexpected engine group")
        _require(eh.get("orbit_cert") is None and es.get("orbit_cert") is None, f"{cid}: unexpected engine orbit_cert")
        _require(eh["A"] == es["A"], f"{cid}: weight enumerator mismatch")
        expected_w_keys = {str(w) for w in range(1, cert["enumerate_to"] + 1)}
        _require(isinstance(eh["A"], dict) and set(eh["A"].keys()) == expected_w_keys, f"{cid}: weight enumerator keys mismatch")
        p_minus_1 = cert["p"] - 1
        total_canon = 0
        min_nonzero_w = None
        for w_int in range(1, cert["enumerate_to"] + 1):
            cnt = eh["A"][str(w_int)]
            _require(_is_int(cnt) and cnt >= 0 and cnt % p_minus_1 == 0, f"{cid}: invalid A[{w_int}]")
            total_canon += cnt // p_minus_1
            if cnt > 0 and min_nonzero_w is None:
                min_nonzero_w = w_int
        _require(total_canon == eh["words_count"], f"{cid}: enumerator total != words_count")
        if min_nonzero_w is None:
            _require(eh["words_count"] == 0 and eh["words_sha256"] == sha256_bytes(b""), f"{cid}: empty enumerator mismatch")
            _require(cert["d_lower"] == cert["enumerate_to"] + 1, f"{cid}: d_lower != enumerate_to + 1")
            _require(cert["A_d"] is None, f"{cid}: A_d must be None when enumerator is all zero")
        else:
            _require(eh["words_count"] > 0, f"{cid}: nonzero enumerator with 0 words")
            _require(cert["d_lower"] == min_nonzero_w, f"{cid}: d_lower != min nonzero weight in A")
            _require(cert["A_d"] == int(eh["A"][str(min_nonzero_w)]), f"{cid}: A_d != A[d_lower]")
    if entry.get("expected_A_d") is not None:
        _require(cert["A_d"] == int(entry["expected_A_d"]), f"{cid}: expected A_d mismatch")

    g_re = Q.gamma_enclosure(cert["n"], cert["k"], cert["d_lower"], places=12)
    _require(g_re == cert["gamma"], f"{cid}: gamma enclosure mismatch")
    ineq = cert["exact_inequalities"]
    _require(ineq["gamma_lt_1"] == exact_gamma_lt_rational(cert["n"], cert["k"], cert["d_lower"], 1, 1), f"{cid}: gamma_lt_1 mismatch")
    _require(ineq["gamma_lt_0_80"] == exact_gamma_lt_rational(cert["n"], cert["k"], cert["d_lower"], 80, 100), f"{cid}: gamma_lt_0_80 mismatch")
    _require(ineq["gamma_lt_0_83"] == exact_gamma_lt_rational(cert["n"], cert["k"], cert["d_lower"], 83, 100), f"{cid}: gamma_lt_0_83 mismatch")
    _require(ineq["gamma_lt_0_84"] == exact_gamma_lt_rational(cert["n"], cert["k"], cert["d_lower"], 84, 100), f"{cid}: gamma_lt_0_84 mismatch")
    _require(ineq["gamma_lt_0_92"] == exact_gamma_lt_rational(cert["n"], cert["k"], cert["d_lower"], 92, 100), f"{cid}: gamma_lt_0_92 mismatch")
    _require(ineq["gamma_lt_0_954"] == exact_gamma_lt_rational(cert["n"], cert["k"], cert["d_lower"], 954, 1000), f"{cid}: gamma_lt_0_954 mismatch")
    _require(ineq["gamma_lt_0_96"] == exact_gamma_lt_rational(cert["n"], cert["k"], cert["d_lower"], 96, 100), f"{cid}: gamma_lt_0_96 mismatch")

    if replay:
        _require(bins is not None and tmpdir is not None, f"{cid}: replay requires compiled bins and tmpdir")
        fresh = certify_entry(entry, bins, threads, tmpdir)
        _require(fresh["d_lower"] == cert["d_lower"], f"{cid}: replay d_lower mismatch")
        _require(fresh["A_d"] == cert["A_d"], f"{cid}: replay A_d mismatch")
        _require(fresh["engines"]["engine_hash"]["words_sha256"] == eh["words_sha256"], f"{cid}: replay engine_hash words_sha256 mismatch")
        _require(fresh["engines"]["engine_sort"]["words_sha256"] == es["words_sha256"], f"{cid}: replay engine_sort words_sha256 mismatch")


def run_fault_checks() -> dict:
    """Verify LD_PRELOAD pthread_create EAGAIN fail-closed & symmetry tamper rejection on both engines."""
    with tempfile.TemporaryDirectory(prefix="qudit_p4_fault_") as td:
        tdir = Path(td)
        bins = build_engines(tdir / "bin")
        shim_so = tdir / "fail_pthread.so"
        subprocess.run(["gcc", "-shared", "-fPIC", str(SHIM), "-o", str(shim_so)], check=True)

        # Symmetric RM_5(3,3) test case for fault + tamper checks
        good_job = tdir / "good.job"
        good_job.write_text("RM 5 3 3\nS 7 1 2 6 12 26 28 56\nG 1\nAFF 0 1 0 0 0 1 1 0 0 0 0 0\n", encoding="utf-8")
        # Tamper 1: breaks S-invariance (translation)
        bad_s = tdir / "bad_s.job"
        bad_s.write_text("RM 5 3 3\nS 7 1 2 6 12 26 28 56\nG 1\nAFF 1 0 0 0 1 0 0 0 1 1 0 0\n", encoding="utf-8")
        # Tamper 2: non-bijection (singular matrix)
        bad_bij = tdir / "bad_bij.job"
        bad_bij.write_text("RM 5 3 3\nS 7 1 2 6 12 26 28 56\nG 1\nAFF 1 0 0 0 1 0 0 0 0 0 0 0\n", encoding="utf-8")

        env_fail = os.environ.copy()
        env_fail["LD_PRELOAD"] = str(shim_so)

        pthread_res = {}
        tamper_res = {}
        for name, bp in bins.items():
            r = subprocess.run([str(bp), str(good_job), "5", "--threads", "2"], env=env_fail, capture_output=True, text=True)
            ok_fail = (r.returncode == 3) and ("RESULT" not in r.stdout)
            pthread_res[name] = {"returncode": r.returncode, "no_result_line": "RESULT" not in r.stdout, "fail_closed": ok_fail}
            if not ok_fail:
                raise AssertionError(f"{name} did not fail closed on pthread_create EAGAIN")

            t_cases = {}
            for tname, tjob in (("broken_S", bad_s), ("singular_aff", bad_bij)):
                rt = subprocess.run([str(bp), str(tjob), "5", "--threads", "2"], capture_output=True, text=True)
                rejected = (rt.returncode != 0) and ("RESULT" not in rt.stdout)
                t_cases[tname] = {"returncode": rt.returncode, "rejected": rejected}
                if not rejected:
                    raise AssertionError(f"{name} did not reject tampered job {tname}")
            tamper_res[name] = t_cases

        return {
            "pthread_eagain": {"fail_closed": True, "engines": pthread_res},
            "symmetry_tamper": {"all_rejected": True, "engines": tamper_res},
        }


def main() -> None:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p_run = sub.add_parser("run")
    p_run.add_argument("--only", nargs="*", default=None)
    p_run.add_argument("--threads", type=int, default=2)
    p_chk = sub.add_parser("check")
    p_chk.add_argument("--replay", action="store_true")
    p_chk.add_argument("--only", nargs="*", default=None)
    p_chk.add_argument("--threads", type=int, default=2)
    sub.add_parser("fault")
    args = ap.parse_args()

    if args.cmd == "fault":
        out = run_fault_checks()
        print(json.dumps(out, indent=1))
        return

    entries = load_inputs()
    if args.only:
        only = set(args.only)
        entries = [e for e in entries if e["id"] in only]

    if args.cmd == "run":
        CERTS.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="qudit_p4_run_") as td:
            tdir = Path(td)
            bins = build_engines(tdir / "bin")
            for e in entries:
                print(f"[run] {e['id']} (p={e['p']} RM({e['r']},{e['m']}) k={len(e['columns'])} w<={e['enumerate_to']})", flush=True)
                cert = certify_entry(e, bins, args.threads, tdir)
                out_path = CERTS / f"{e['id']}.json"
                out_path.write_text(json.dumps(cert, indent=1) + "\n", encoding="utf-8")
                eh_s = cert["engines"]["engine_hash"]["seconds"]
                es_s = cert["engines"]["engine_sort"]["seconds"]
                print(f"  -> OK d={cert['d_lower']}..{cert['d_upper']} exact={cert['distance_exact']} gamma<={cert['gamma']['upper']} (hash {eh_s}s / sort {es_s}s)", flush=True)
    elif args.cmd == "check":
        if args.replay:
            with tempfile.TemporaryDirectory(prefix="qudit_p4_chk_") as td:
                tdir = Path(td)
                bins = build_engines(tdir / "bin")
                for e in entries:
                    check_stored(CERTS / f"{e['id']}.json", e, True, bins, args.threads, tdir)
                    print(f"[check --replay] {e['id']} OK", flush=True)
        else:
            for e in entries:
                check_stored(CERTS / f"{e['id']}.json", e, False, None, args.threads, None)
                print(f"[check] {e['id']} OK", flush=True)


if __name__ == "__main__":
    main()
