"""Search for puncture sets of Reed-Muller triorthogonal spaces with large distance.

This is the search side only: nothing it prints is a certificate.  Every set it returns is
re-checked from scratch by ``certify.py`` with two independent engines before it is recorded.

Sub-commands
  planeset   random k-set of AG(m, p) in which no plane word of RM_p(r~, m) has fewer than
             ``d`` points outside the set (local search on the exact plane-word weights, plus
             a cap on the number of set points in any hyperplane)
  grow       add points one at a time while engine 1 (early-exit mode) finds no word of
             weight below ``d``
  exchange   swap search driven by the complete list of words of weight at most ``d``:
             the effect of every single swap on the words of weight below ``d`` is exact
  anneal     swap search for the small spaces, with one exact engine evaluation per move

The plane machinery needs ``2 (p - 1) <= r~ - (m - 2)(p - 1)``, i.e. the indicator of a plane times
any quadratic function of the plane coordinates lies in the dual code; that holds for
RM_5(5, 4) (r~ = 10), which is the only space it is used for.
"""

from __future__ import annotations

import argparse
import itertools
import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from qc_lab.msd import qudit_rm as Q  # noqa: E402


# ----------------------------------------------------------------------------- engine wrapper


def write_job(path: Path, p: int, m: int, r: int, cols) -> None:
    cols = sorted(int(c) for c in cols)
    path.write_text(f"RM {p} {m} {r}\nS {len(cols)} " + " ".join(map(str, cols)) + "\n", encoding="utf-8")


def parse_engine(stdout: str) -> dict:
    out = {"A": {}, "words": [], "result": None, "rank_S": None}
    for line in stdout.splitlines():
        f = line.split()
        if not f:
            continue
        if f[0] == "A":
            out["A"][int(f[1])] = int(f[2])
        elif f[0] == "W":
            out["words"].append(tuple((int(x.split(":")[0]), int(x.split(":")[1])) for x in f[2:]))
        elif f[0] == "RESULT":
            out["result"] = " ".join(f[1:])
        elif f[0] == "input" and f[1] == "rm":
            out["rank_S"] = int(f[-1].split("=")[1])
    return out


def run_engine(binary: str, p: int, m: int, r: int, cols, w: int, threads: int = 3, early: bool = False,
               nice: int = 15, extra=()) -> dict:
    with tempfile.NamedTemporaryFile("w", suffix=".job", delete=False) as fh:
        job = Path(fh.name)
    try:
        write_job(job, p, m, r, cols)
        cmd = ["nice", "-n", str(nice), binary, str(job), str(w), "--threads", str(threads), *extra]
        if early:
            cmd.append("--early")
        t0 = time.time()
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"engine failed ({res.returncode}): {res.stderr[-300:]}")
        out = parse_engine(res.stdout)
        out["seconds"] = time.time() - t0
        return out
    finally:
        job.unlink(missing_ok=True)


# ----------------------------------------------------------------------------- affine geometry


class Planes:
    """Planes and hyperplanes of AG(m, p) with the supports of quadratic functions on a plane."""

    def __init__(self, p: int, m: int):
        self.p, self.m, self.N = p, m, p**m
        X = Q.points(p, m)
        weights = np.array([p**i for i in range(m)], dtype=np.int64)
        uv = np.array([(u, v) for u in range(p) for v in range(p)], dtype=np.int64)
        planes = []
        for c1, c2 in itertools.combinations(range(m), 2):
            free1 = [t for t in range(c1 + 1, m) if t != c2]
            free2 = list(range(c2 + 1, m))
            comp = [t for t in range(m) if t not in (c1, c2)]
            for e1 in itertools.product(range(p), repeat=len(free1)):
                a = np.zeros(m, dtype=np.int64)
                a[c1] = 1
                a[free1] = e1
                for e2 in itertools.product(range(p), repeat=len(free2)):
                    b = np.zeros(m, dtype=np.int64)
                    b[c2] = 1
                    b[free2] = e2
                    span = (uv[:, :1] * a + uv[:, 1:] * b) % p
                    for off in itertools.product(range(p), repeat=m - 2):
                        o = np.zeros(m, dtype=np.int64)
                        o[comp] = off
                        planes.append(((span + o) % p) @ weights)
        self.planes = np.array(planes, dtype=np.int64)                 # (#planes, p^2) point indices
        self.npl = self.planes.shape[0]
        inc = [[] for _ in range(self.N)]
        for i, row in enumerate(self.planes):
            for j, pt in enumerate(row):
                inc[int(pt)].append((i, j))
        self.pt_planes = np.array([[i for i, _ in lst] for lst in inc], dtype=np.int64)
        self.pt_local = np.array([[j for _, j in lst] for lst in inc], dtype=np.int64)
        # supports of nonzero quadratic functions in the local coordinates, as bit masks
        basis = np.stack([np.ones(p * p, dtype=np.int64), uv[:, 0], uv[:, 1], uv[:, 0] ** 2 % p,
                          uv[:, 0] * uv[:, 1] % p, uv[:, 1] ** 2 % p])
        co = np.array(list(itertools.product(range(p), repeat=6)), dtype=np.int64)[1:]
        nz = ((co @ basis) % p) != 0
        bits = (nz.astype(np.int64) << np.arange(p * p, dtype=np.int64)).sum(axis=1)
        self.supports = np.unique(bits)
        self.support_size = np.array([bin(int(x)).count("1") for x in self.supports], dtype=np.int64)
        self.min_support = int(self.support_size.min())
        self._pop = np.array([bin(x).count("1") for x in range(1 << 13)], dtype=np.int64)
        # hyperplanes: a . x = c
        hyp = []
        for a in itertools.product(range(p), repeat=m):
            nzp = [t for t in range(m) if a[t]]
            if not nzp or a[nzp[0]] != 1:
                continue
            val = (X @ np.array(a, dtype=np.int64)) % p
            for c in range(p):
                hyp.append(val == c)
        self.hyper = np.array(hyp, dtype=bool)                          # (#hyperplanes, N)

    def popcount(self, x: np.ndarray) -> np.ndarray:
        return self._pop[x & 8191] + self._pop[(x >> 13) & 8191]

    def local_masks(self, member: np.ndarray, idx: np.ndarray | None = None) -> np.ndarray:
        rows = self.planes if idx is None else self.planes[idx]
        return (member[rows].astype(np.int64) << np.arange(rows.shape[1], dtype=np.int64)).sum(axis=1)

    def plane_min(self, masks: np.ndarray) -> np.ndarray:
        """Smallest number of points outside the set over all plane words, per plane."""
        cnt = self.popcount(masks)
        out = self.min_support - cnt                                   # lower bound, exact when it is large
        hot = np.nonzero(cnt > 0)[0]
        if hot.size:
            outside = self.popcount(self.supports[None, :] & ~masks[hot, None])
            out[hot] = outside.min(axis=1)
        return out

    def bad_planes(self, member: np.ndarray, d: int, idx: np.ndarray | None = None):
        """Indices (into ``idx`` or all planes) of planes carrying a word with fewer than d points outside."""
        masks = self.local_masks(member, idx)
        cnt = self.popcount(masks)
        cand = np.nonzero(cnt >= self.min_support - d + 1)[0]
        if cand.size == 0:
            return cand, masks
        outside = self.popcount(self.supports[None, :] & ~masks[cand, None]).min(axis=1)
        return cand[outside < d], masks


def plane_good_set(G: Planes, k: int, d: int, hyper_cap: int, seed: int, max_steps: int = 200000,
                   start=None, frozen=(), verbose: bool = True):
    """Local search for a k-set with no plane word below d outside points and <= hyper_cap points per hyperplane.

    The state (points per plane, local bit masks, bad-plane flags, points per hyperplane) is
    updated incrementally: a move touches only the planes through the two points involved.
    """
    rng = np.random.default_rng(seed)
    member = np.zeros(G.N, dtype=bool)
    if start is not None:
        member[[c - 1 for c in start]] = True
    need = k - int(member.sum())
    if need < 0:
        raise ValueError("start set larger than k")
    free = np.nonzero(~member)[0]
    member[rng.choice(free, size=need, replace=False)] = True
    frozen = {c - 1 for c in frozen}
    thr = G.min_support - d + 1
    pt_hyper = [np.nonzero(G.hyper[:, x])[0] for x in range(G.N)]
    masks = G.local_masks(member)
    cnt = G.popcount(masks)
    hc = G.hyper[:, member].sum(axis=1).astype(np.int64)

    def bad_of(idx: np.ndarray) -> np.ndarray:
        res = np.zeros(idx.size, dtype=bool)
        hot = np.nonzero(cnt[idx] >= thr)[0]
        if hot.size:
            res[hot] = G.popcount(G.supports[None, :] & ~masks[idx[hot], None]).min(axis=1) < d
        return res

    bad = bad_of(np.arange(G.npl))

    def toggle(x: int, on: bool) -> None:
        pls, bits = G.pt_planes[x], np.int64(1) << G.pt_local[x]
        if on:
            masks[pls] |= bits
            cnt[pls] += 1
            hc[pt_hyper[x]] += 1
        else:
            masks[pls] &= ~bits
            cnt[pls] -= 1
            hc[pt_hyper[x]] -= 1
        member[x] = on

    def over() -> int:
        return int(np.maximum(hc - hyper_cap, 0).sum())

    cost = int(bad.sum()) + over()
    best = cost
    last_gain = 0
    for step in range(max_steps):
        if cost == 0:
            break
        nbad = np.nonzero(bad)[0]
        if nbad.size:
            pl = int(rng.choice(nbad))
            row = G.planes[pl]
            # only a set point inside the support of a bad word of this plane can repair it
            outside_w = G.popcount(G.supports & ~masks[pl])
            sup = int(rng.choice(G.supports[outside_w < d]))
            inside = [int(x) for j, x in enumerate(row) if (sup >> j) & 1 and member[x] and int(x) not in frozen]
        else:
            h = int(rng.choice(np.nonzero(hc > hyper_cap)[0]))
            inside = [int(x) for x in np.nonzero(G.hyper[h] & member)[0] if int(x) not in frozen]
        if not inside:
            continue
        s = int(rng.choice(inside))
        ps = G.pt_planes[s]
        old_s = bad[ps].copy()
        toggle(s, False)
        bad[ps] = bad_of(ps)
        base = int(bad.sum())
        outside = np.nonzero(~member)[0]
        best_x, best_c = None, None
        stalled = step - last_gain > 300          # widen the candidate pool when the walk stalls
        for x in rng.choice(outside, size=outside.size if stalled else min(32, outside.size), replace=False):
            x = int(x)
            if x == s:
                continue
            px = G.pt_planes[x]
            toggle(x, True)
            c = base - int(bad[px].sum()) + int(bad_of(px).sum()) + over()
            toggle(x, False)
            if best_c is None or c < best_c:
                best_x, best_c = x, c
        if best_c is not None and (best_c <= cost or rng.random() < 0.01):
            px = G.pt_planes[best_x]
            toggle(best_x, True)
            bad[px] = bad_of(px)
            cost = int(bad.sum()) + over()
        else:
            toggle(s, True)
            bad[ps] = old_s
        if cost < best:
            best = cost
            last_gain = step
            if verbose and (cost < 20 or cost % 20 == 0):
                print(f"  step {step}: violations {cost} (planes {int(bad.sum())}, hyperplane excess {over()})", flush=True)
    return sorted(int(x) + 1 for x in np.nonzero(member)[0]), cost


# ----------------------------------------------------------------------------- word bookkeeping


class Code:
    """Reduced generator matrix for a puncture set, to extend dual words onto the punctures."""

    def __init__(self, p: int, m: int, r: int, cols):
        self.p, self.m, self.r = p, m, r
        self.cols = sorted(int(c) for c in cols)
        self.pc = Q.punctured_code(code_h(p, m, r), self.cols, p)

    def full_support(self, word) -> tuple[list[int], list[int]]:
        """1-indexed puncture columns and surviving columns on which the dual word is nonzero."""
        lab = self.pc["labels"]
        pos = {int(c): i for i, c in enumerate(lab)}
        v = np.zeros(len(lab), dtype=np.int64)
        for c, x in word:
            v[pos[int(c)]] = x
        on_s = (self.pc["G1"] @ v) % self.p                         # g_S = -G_1 v
        return [self.cols[i] for i in np.nonzero(on_s)[0]], [int(c) for c, _ in word]


def exchange(engine: str, p: int, m: int, r: int, cols, d: int, iters: int, seed: int, threads: int = 3,
             checkpoint=None, log=print):
    """Swap search at fixed k driven by the complete list of words of weight <= d.

    After removing puncture s and adding puncture x, a word g has outside weight
    w(g) + [g(s) != 0] - [g(x) != 0].  So the words of weight < d afterwards are exactly: the old
    words of weight < d, except those of weight d - 1 that are nonzero at s and zero at x; plus
    the old words of weight d through x that vanish at s.  The complete list of words of
    weight <= d therefore gives the exact number of bad words after every swap.
    """
    rng = np.random.default_rng(seed)
    cols = sorted(int(c) for c in cols)
    N = p**m
    tabu: dict[tuple[int, int], int] = {}
    best = None
    for it in range(iters):
        res = run_engine(engine, p, m, r, cols, d, threads=threads)
        if res["result"] == "rank_deficient":
            raise RuntimeError("rank deficient set in exchange")
        words = res["words"]
        bad = [w for w in words if len(w) < d]
        crit = [w for w in words if len(w) == d]
        log(f"iter {it}: k={len(cols)} bad={len(bad)} weight_{d}={len(crit)} ({res['seconds']:.1f}s)")
        if best is None or len(bad) < best[0]:
            best = (len(bad), list(cols))
            if checkpoint is not None:
                Path(checkpoint).write_text(json.dumps({"p": p, "m": m, "r": r, "d_target": d, "k": len(cols), "columns": cols,
                                                        "bad_words": len(bad)}) + "\n", encoding="utf-8")
        if not bad:
            return cols, 0, res
        code = Code(p, m, r, cols)
        k = len(cols)
        col_pos = {c: i for i, c in enumerate(cols)}
        fix = np.zeros((len(bad), k), dtype=bool)                      # bad word b has weight d - 1 and is nonzero at s
        thru_bad = np.zeros((len(bad), N + 1), dtype=bool)             # bad word b passes through x
        for b, w in enumerate(bad):
            on_s, on_out = code.full_support(w)
            thru_bad[b, on_out] = True
            if len(w) == d - 1:
                fix[b, [col_pos[c] for c in on_s]] = True
        miss = np.zeros((len(crit), k), dtype=bool)                    # weight-d word c vanishes at s
        thru = np.zeros((len(crit), N + 1), dtype=bool)                # weight-d word c passes through x
        for c_i, w in enumerate(crit):
            on_s, on_out = code.full_support(w)
            miss[c_i] = True
            miss[c_i, [col_pos[c] for c in on_s]] = False
            thru[c_i, on_out] = True

        def prod(a, b):                                                # exact: the counts are far below 2^24
            return np.rint(a.T.astype(np.float32) @ b.astype(np.float32)).astype(np.int64)

        # bad afterwards = (bad words not repaired by s) + (repaired by s but undone by x) + (weight d, through x, vanishing at s)
        total = (len(bad) - fix.sum(axis=0))[None, :] + prod(thru_bad, fix) + prod(thru, miss)
        inside = set(cols)
        total[[c for c in range(N + 1) if c in inside or c == 0], :] = 10**9
        for (x, s), until in list(tabu.items()):
            if until <= it:
                del tabu[(x, s)]
            elif s in col_pos and x not in inside:
                total[x, col_pos[s]] = 10**9
        mn = int(total.min())
        xs, ss = np.nonzero(total == mn)
        order = rng.permutation(len(xs))
        chosen = None
        for j in order[:400]:
            x, s = int(xs[j]), cols[int(ss[j])]
            trial = sorted([c for c in cols if c != s] + [x])
            if Q.punctured_code(code_h(p, m, r), trial, p) is None:
                continue
            chosen = (x, s, trial)
            break
        if chosen is None:
            log("no admissible swap")
            return best[1], best[0], None
        x, s, trial = chosen
        log(f"   swap out {s} in {x}: predicted bad {mn}")
        tabu[(s, x)] = it + 12                                        # do not undo this swap for a while
        cols = trial
    return best[1], best[0], None


_H_CACHE: dict = {}


def code_h(p: int, m: int, r: int):
    if (p, m, r) not in _H_CACHE:
        _H_CACHE[(p, m, r)] = Q.rm_generator(p, m, r)
    return _H_CACHE[(p, m, r)]


def grow(engine: str, p: int, m: int, r: int, cols, d: int, seed: int, threads: int = 3, planes: Planes | None = None,
         hyper_cap: int = 10**9, max_tests: int = 10**9, log=print):
    """Add single points while no word of weight < d appears (engine 1, early-exit mode)."""
    rng = np.random.default_rng(seed)
    cols = sorted(int(c) for c in cols)
    N = p**m
    tests = 0
    progress = True
    while progress and tests < max_tests:
        progress = False
        cand = [c for c in rng.permutation(np.arange(1, N + 1)) if int(c) not in set(cols)]
        for x in cand:
            x = int(x)
            trial = sorted(cols + [x])
            if planes is not None:
                member = np.zeros(N, dtype=bool)
                member[[c - 1 for c in trial]] = True
                bad, _ = planes.bad_planes(member, d, planes.pt_planes[x - 1])
                if bad.size or int(planes.hyper[:, member].sum(axis=1).max()) > hyper_cap:
                    continue
            res = run_engine(engine, p, m, r, trial, d - 1, threads=threads, early=True)
            tests += 1
            if res["result"] == "rank_deficient":
                continue
            ok = res["result"].startswith("none_up_to")
            log(f"  k={len(cols)} + {x}: {'ok' if ok else 'word'} ({res['seconds']:.1f}s, test {tests})")
            if ok:
                cols = trial
                progress = True
                break
            if tests >= max_tests:
                break
    return cols


def anneal(engine: str, p: int, m: int, r: int, k: int, d: int, seed: int, steps: int, start=None, threads: int = 1,
           log=print):
    """Swap search for small spaces: one exact evaluation (words of weight < d) per proposed move."""
    rng = np.random.default_rng(seed)
    N = p**m
    H = code_h(p, m, r)

    def cost(cols):
        if Q.punctured_code(H, cols, p) is None:
            return 10**6, None
        res = run_engine(engine, p, m, r, cols, d - 1, threads=threads)
        return sum(res["A"].values()) // (p - 1), res

    cols = sorted(int(c) for c in (start if start is not None else rng.choice(np.arange(1, N + 1), size=k, replace=False)))
    while len(cols) < k:
        x = int(rng.integers(1, N + 1))
        if x not in cols:
            cols = sorted(cols + [x])
    cur, res = cost(cols)
    best = (cur, list(cols))
    for step in range(steps):
        if cur == 0:
            return cols, 0
        # prefer removing a puncture that lies on many bad words
        code = Code(p, m, r, cols)
        weight = np.ones(len(cols))
        if res is not None and res["words"]:
            pos = {c: i for i, c in enumerate(cols)}
            for w in res["words"][:200]:
                on_s, _ = code.full_support(w)
                for c in on_s:
                    weight[pos[c]] += 1
        s = cols[int(rng.choice(len(cols), p=weight / weight.sum()))]
        x = int(rng.integers(1, N + 1))
        if x in cols:
            continue
        trial = sorted([c for c in cols if c != s] + [x])
        new, nres = cost(trial)
        temp = max(0.05, 1.5 * (1 - step / steps))
        if new <= cur or rng.random() < np.exp((cur - new) / temp):
            cols, cur, res = trial, new, nres
            if cur < best[0]:
                best = (cur, list(cols))
                log(f"  step {step}: bad words {cur}")
    return best[1], best[0]


def climb(engine: str, p: int, m: int, r: int, start, d: int, k_max: int, attempts: int, iters: int, seed: int,
          threads: int, out_prefix: str, log=print):
    """Raise k one step at a time: add a random point to the last clean set, then repair by exchange."""
    rng = np.random.default_rng(seed)
    N = p**m
    H = code_h(p, m, r)
    cols = sorted(int(c) for c in start)
    while len(cols) < k_max:
        found = None
        for attempt in range(attempts):
            for _ in range(1000):
                x = int(rng.integers(1, N + 1))
                if x not in cols and Q.punctured_code(H, sorted(cols + [x]), p) is not None:
                    break
            else:
                break
            trial, bad, _ = exchange(engine, p, m, r, sorted(cols + [x]), d, iters, int(rng.integers(1 << 30)), threads,
                                     log=lambda *_: None)
            log(f"k={len(cols) + 1} attempt {attempt}: best bad {bad}")
            if bad == 0:
                found = trial
                break
        if found is None:
            break
        cols = found
        Path(f"{out_prefix}.k{len(cols)}.json").write_text(
            json.dumps({"p": p, "m": m, "r": r, "d_target": d, "k": len(cols), "columns": cols, "command": "climb",
                        "seed": seed, "bad_words": 0}) + "\n", encoding="utf-8")
    return cols


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(a):
        a.add_argument("--p", type=int, required=True)
        a.add_argument("--m", type=int, required=True)
        a.add_argument("--r", type=int)
        a.add_argument("--d", type=int, required=True)
        a.add_argument("--seed", type=int, default=1)
        a.add_argument("--engine", default=None, help="path of the engine_hash binary")
        a.add_argument("--threads", type=int, default=3)
        a.add_argument("--start", help="JSON file with a list of 1-indexed columns")
        a.add_argument("--out", required=True)

    a = sub.add_parser("planeset")
    common(a)
    a.add_argument("--k", type=int, required=True)
    a.add_argument("--hyper-cap", type=int, default=28)
    a.add_argument("--max-steps", type=int, default=200000)
    a = sub.add_parser("grow")
    common(a)
    a.add_argument("--hyper-cap", type=int, default=10**9)
    a.add_argument("--plane-screen", action="store_true")
    a.add_argument("--max-tests", type=int, default=10**9)
    a = sub.add_parser("exchange")
    common(a)
    a.add_argument("--iters", type=int, default=50)
    a = sub.add_parser("climb")
    common(a)
    a.add_argument("--k-max", type=int, required=True)
    a.add_argument("--attempts", type=int, default=20)
    a.add_argument("--iters", type=int, default=200)
    a = sub.add_parser("anneal")
    common(a)
    a.add_argument("--k", type=int, required=True)
    a.add_argument("--steps", type=int, default=2000)
    args = ap.parse_args()
    r = args.r if args.r is not None else Q.max_triorthogonal_degree(args.p, args.m)
    start = json.loads(Path(args.start).read_text())["columns"] if args.start else None
    t0 = time.time()
    extra = {}
    if args.cmd == "planeset":
        G = Planes(args.p, args.m)
        cols, cost = plane_good_set(G, args.k, args.d, args.hyper_cap, args.seed, args.max_steps, start=start)
        extra = {"violations": cost, "hyper_cap": args.hyper_cap}
    elif args.cmd == "grow":
        G = Planes(args.p, args.m) if args.plane_screen else None
        cols = grow(args.engine, args.p, args.m, r, start, args.d, args.seed, args.threads, G, args.hyper_cap, args.max_tests)
    elif args.cmd == "climb":
        cols = climb(args.engine, args.p, args.m, r, start, args.d, args.k_max, args.attempts, args.iters, args.seed,
                     args.threads, args.out)
    elif args.cmd == "exchange":
        cols, bad, _ = exchange(args.engine, args.p, args.m, r, start, args.d, args.iters, args.seed, args.threads,
                                checkpoint=args.out + ".best")
        extra = {"bad_words": bad}
    else:
        cols, bad = anneal(args.engine, args.p, args.m, r, args.k, args.d, args.seed, args.steps, start, args.threads)
        extra = {"bad_words": bad}
    Path(args.out).write_text(json.dumps({"p": args.p, "m": args.m, "r": r, "d_target": args.d, "k": len(cols),
                                          "columns": cols, "command": args.cmd, "seed": args.seed,
                                          "seconds": round(time.time() - t0, 1), **extra}) + "\n", encoding="utf-8")
    print(json.dumps({"k": len(cols), **extra, "seconds": round(time.time() - t0, 1)}))


if __name__ == "__main__":
    main()
