"""Search routines for Phase 2 punctured Reed-Muller triorthogonal codes (p in {5, 7, 11, 13}).

This module is strictly the discovery side; nothing printed here is a certificate.  Every
candidate set is independently verified from scratch by ``certify.py`` using both strict
UBSan C11 engines (``engine_hash.c`` and ``engine_sort.c``) plus exact Python checks.

Methods:
  - ``orbit_c5``: twisted order-5 affine orbit-union local search on ``RM_5(5, 4)`` keeping
    every plane quadratic word of ``RM_5(10, 4)`` at least ``d`` points outside the puncture set.
  - ``cap_grow``: greedy cap construction + 1-for-2 upgrade search on ``RM_7(5, 3)`` preserving
    the line-intersection cap (<= 2 per line for d = 5, <= 3 per line for d = 4) and full rank.
  - ``arc_swap``: ``(k, L)``-arc construction in ``AG(2, p)`` followed by exact ``G_1``-guided
    low-weight word elimination swaps for ``RM_11(6, 2)`` and ``RM_13(7, 2)``.
"""

from __future__ import annotations

import itertools
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from qc_lab.msd import qudit_rm as Q  # noqa: E402


def run_engine(binary: str | Path, p: int, m: int, r: int, cols, w: int, threads: int = 3, early: bool = False) -> dict:
    cols = sorted(int(c) for c in cols)
    with tempfile.NamedTemporaryFile("w", suffix=".job", delete=False) as fh:
        fh.write(f"RM {p} {m} {r}\nS {len(cols)} " + " ".join(map(str, cols)) + "\n")
        path = fh.name
    try:
        cmd = ["nice", "-n", "15", str(binary), path, str(w), "--threads", str(threads)]
        if early:
            cmd.append("--early")
        res = subprocess.run(cmd, capture_output=True, text=True, check=True)
        out = {"A": {}, "words": [], "result": None}
        for line in res.stdout.splitlines():
            f = line.split()
            if not f:
                continue
            if f[0] == "A":
                out["A"][int(f[1])] = int(f[2])
            elif f[0] == "W":
                out["words"].append(tuple((int(x.split(":")[0]), int(x.split(":")[1])) for x in f[2:]))
            elif f[0] == "RESULT":
                out["result"] = " ".join(f[1:])
        return out
    finally:
        os.unlink(path)


def ag_lines(p: int, m: int) -> tuple[np.ndarray, list[np.ndarray]]:
    """All affine lines in AG(m, p) and per-point incidence arrays."""
    weights = np.array([p**i for i in range(m)], dtype=np.int64)
    lines = []
    for c in range(m):
        for tail in itertools.product(range(p), repeat=m - 1 - c):
            dvec = np.zeros(m, dtype=np.int64)
            dvec[c] = 1
            dvec[c + 1 :] = tail
            comp = [i for i in range(m) if i != c]
            for off in itertools.product(range(p), repeat=m - 1):
                o = np.zeros(m, dtype=np.int64)
                o[comp] = off
                lines.append([int(((o + t * dvec) % p) @ weights) for t in range(p)])
    lines_arr = np.array(lines, dtype=np.int64)
    inc: list[list[int]] = [[] for _ in range(p**m)]
    for li, row in enumerate(lines_arr):
        for pt in row:
            inc[int(pt)].append(li)
    return lines_arr, [np.array(x, dtype=np.int64) for x in inc]


def twisted_c5_orbits() -> list[list[int]]:
    """125 free orbits of size 5 in F_5^4 under x -> J_4 x + e_4 (Jordan block + shift)."""
    X = Q.points(5, 4)
    w5 = np.array([1, 5, 25, 125], dtype=np.int64)
    J4 = np.array([[1, 1, 0, 0], [0, 1, 1, 0], [0, 0, 1, 1], [0, 0, 0, 1]], dtype=np.int64)
    b4 = np.array([0, 0, 0, 1], dtype=np.int64)
    img = (((X @ J4.T) + b4) % 5) @ w5
    seen = np.zeros(625, dtype=bool)
    orbs = []
    for i in range(625):
        if seen[i]:
            continue
        cur, orb = i, []
        while not seen[cur]:
            seen[cur] = True
            orb.append(int(cur))
            cur = int(img[cur])
        orbs.append(sorted(orb))
    return orbs


def find_arc_local(p: int, L: int, k: int, seed: int = 0, max_steps: int = 100000) -> tuple[list[int], int]:
    """Local search for a (k, L)-arc (at most L points per line) in AG(2, p)."""
    lines, pt_lines = ag_lines(p, 2)
    rng = np.random.default_rng(seed)
    member = np.zeros(p * p, dtype=bool)
    member[rng.choice(p * p, size=k, replace=False)] = True
    lc = np.zeros(len(lines), dtype=np.int64)
    for pt in np.nonzero(member)[0]:
        lc[pt_lines[pt]] += 1
    bad = int(np.maximum(lc - L, 0).sum())
    for _ in range(max_steps):
        if bad == 0:
            break
        li = int(rng.choice(np.nonzero(lc > L)[0]))
        s = int(rng.choice([int(x) for x in lines[li] if member[x]]))
        lc[pt_lines[s]] -= 1
        member[s] = False
        out = np.nonzero(~member)[0]
        cands = rng.choice(out, size=min(32, len(out)), replace=False)
        best_x, best_d = None, 10**9
        for x in cands:
            d = int(np.sum(lc[pt_lines[x]] >= L))
            if d < best_d:
                best_d, best_x = d, int(x)
                if d == 0:
                    break
        member[best_x] = True
        lc[pt_lines[best_x]] += 1
        bad = int(np.maximum(lc - L, 0).sum())
    return [int(x) + 1 for x in np.nonzero(member)[0]], bad


def swap_kill_2d(binary: str | Path, p: int, r: int, cols: list[int], d_target: int, L_cap: int,
                 max_iters: int = 40, seed: int = 0, threads: int = 3) -> tuple[list[int], int]:
    """Exact G_1-guided swap search eliminating words of weight < d_target while keeping line cap <= L_cap."""
    H = Q.rm_generator(p, 2, r)
    lines, pt_lines = ag_lines(p, 2)
    rng = np.random.default_rng(seed)
    S = sorted(cols)
    w_chk = d_target - 1
    for _ in range(max_iters):
        res = run_engine(binary, p, 2, r, S, w_chk, threads=threads, early=False)
        words = res["words"]
        if not words:
            return S, 0
        pc = Q.punctured_code(H, S, p)
        if pc is None:
            return S, 999999
        G1, labels = pc["G1"], pc["labels"]
        pos = {int(c): i for i, c in enumerate(labels)}
        V = np.zeros((len(words), len(labels)), dtype=np.int64)
        for wi, w in enumerate(words):
            for c, v in w:
                V[wi, pos[c]] = v
        kills = np.count_nonzero((G1 @ V.T) % p, axis=1)
        lc = np.zeros(len(lines), dtype=np.int64)
        for c in S:
            lc[pt_lines[c - 1]] += 1
        Sset = set(S)
        best_next, best_cnt = None, len(words)
        order = np.argsort(-(kills + rng.uniform(0, 0.5, size=len(S))))[: min(8, len(S))]
        for si in order:
            s = S[int(si)]
            lc[pt_lines[s - 1]] -= 1
            valid_add = [x + 1 for x in range(p * p) if (x + 1) not in Sset and np.all(lc[pt_lines[x]] < L_cap)]
            rng.shuffle(valid_add)
            for x in valid_add[:15]:
                S2 = sorted((Sset - {s}) | {x})
                if Q.rank_mod_p(H[:, [c - 1 for c in S2]], p) < len(S2):
                    continue
                w2 = run_engine(binary, p, 2, r, S2, w_chk, threads=threads, early=False)["words"]
                if len(w2) < best_cnt:
                    best_cnt, best_next = len(w2), S2
                    if best_cnt == 0:
                        return S2, 0
            lc[pt_lines[s - 1]] += 1
        if best_next is not None:
            S = best_next
        else:
            s = int(rng.choice(S))
            lc[pt_lines[s - 1]] -= 1
            valid_add = [x + 1 for x in range(p * p) if (x + 1) not in Sset and np.all(lc[pt_lines[x]] < L_cap)]
            if valid_add:
                x = int(rng.choice(valid_add))
                S2 = sorted((Sset - {s}) | {x})
                if Q.rank_mod_p(H[:, [c - 1 for c in S2]], p) == len(S2):
                    S = S2
    rem = len(run_engine(binary, p, 2, r, S, w_chk, threads=threads, early=False)["words"])
    return S, rem
