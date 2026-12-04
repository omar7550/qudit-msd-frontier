"""Exact checks for triorthogonal codes obtained by puncturing Reed-Muller codes over F_p.

Conventions follow T. Saha and S. Prakash, arXiv:2510.10852v1 (Section 2, Section 3.2, Appendix C):

* ``H`` generates ``RM_p(r, m)``: one row per monomial of total degree at most ``r`` (exponents at
  most ``p - 1``), one column per point of ``F_p^m``.  Column ``c`` (1-indexed) is the point with
  ``c - 1 = x_1 + x_2 p + x_3 p^2 + ...``.
* A puncture set ``S`` of ``k`` columns on which ``H`` has rank ``k`` gives the punctured generator
  matrix ``G'`` (``H`` without the columns of ``S``) and the shortened one ``G_0`` (the words of ``H``
  that vanish on ``S``, without those columns).  With ``H`` reduced so that it is the identity on
  ``S``, ``G' = [G_1; G_0]`` where the ``k`` rows of ``G_1`` are the logical rows.
* The code is ``CSS(X: G_0, Z: G'^perp)`` on ``n = p^m - k`` qudits with ``k`` logical qudits.  Its
  distance in the sense of the paper is ``d(G_0^perp)``: the smallest number of F_p-dependent
  columns of ``G_0``.  A word ``v`` of ``G_0^perp`` is a nontrivial logical Z operator exactly when
  ``G_1 v != 0``.

Everything here is integer arithmetic modulo ``p``; there is no floating point.
"""

from __future__ import annotations

import itertools
from typing import Iterable, Sequence

import numpy as np

from qc_lab.msd_uuv import decimal_bounds, gamma_interval

__all__ = [
    "apply_scalar",
    "canonical_word",
    "dual_degree",
    "enumerate_kernel_words",
    "gamma_enclosure",
    "low_weight_words",
    "max_triorthogonal_degree",
    "monomials",
    "points",
    "punctured_code",
    "punctured_triorthogonality_defects",
    "rank_mod_p",
    "rm_dimension",
    "rm_generator",
    "rm_min_distance",
    "space_triorthogonality_defects",
    "word_is_in_dual",
    "word_logical_action",
]


def points(p: int, m: int) -> np.ndarray:
    """``p^m x m`` array; row ``c`` holds the digits ``x_1, ..., x_m`` of ``c`` in base ``p``."""
    idx = np.arange(p**m, dtype=np.int64)
    return np.stack([(idx // p**i) % p for i in range(m)], axis=1)


def monomials(p: int, m: int, r: int) -> list[tuple[int, ...]]:
    """Exponent vectors with entries at most ``p - 1`` and sum at most ``r``, in lexicographic order."""
    return [e for e in itertools.product(range(p), repeat=m) if sum(e) <= r]


def rm_dimension(p: int, m: int, r: int) -> int:
    return len(monomials(p, m, r))


def rm_generator(p: int, m: int, r: int) -> np.ndarray:
    """Generator matrix of ``RM_p(r, m)`` over the integers modulo ``p`` (dtype int64)."""
    X = points(p, m)
    rows = []
    for e in monomials(p, m, r):
        v = np.ones(p**m, dtype=np.int64)
        for i, ei in enumerate(e):
            for _ in range(ei):
                v = v * X[:, i] % p
        rows.append(v)
    return np.stack(rows)


def rm_min_distance(p: int, m: int, r: int) -> int:
    """Minimum distance of the generalized Reed-Muller code: ``(p - b) p^(m - 1 - a)``, ``r = a (p - 1) + b``."""
    if not 0 <= r <= m * (p - 1):
        raise ValueError("degree out of range")
    if r == m * (p - 1):
        return 1
    a, b = divmod(r, p - 1)
    return (p - b) * p ** (m - 1 - a)


def dual_degree(p: int, m: int, r: int) -> int:
    """``RM_p(r, m)^perp = RM_p(m (p - 1) - r - 1, m)``."""
    return m * (p - 1) - r - 1


def max_triorthogonal_degree(p: int, m: int) -> int:
    """Largest ``r`` with ``3 r < m (p - 1)``; then every triple product of ``RM_p(r, m)`` sums to zero."""
    return (m * (p - 1) - 1) // 3


def rank_mod_p(M: np.ndarray, p: int) -> int:
    R = np.array(M, dtype=np.int64) % p
    rk = 0
    for c in range(R.shape[1]):
        nz = np.nonzero(R[rk:, c])[0]
        if nz.size == 0:
            continue
        j = rk + int(nz[0])
        if j != rk:
            R[[rk, j]] = R[[j, rk]]
        R[rk] = R[rk] * pow(int(R[rk, c]), -1, p) % p
        f = R[:, c].copy()
        f[rk] = 0
        R = (R - np.outer(f, R[rk])) % p
        rk += 1
        if rk == R.shape[0]:
            break
    return rk


def space_triorthogonality_defects(H: np.ndarray, p: int) -> dict:
    """Counts of nonzero pair sums and triple sums over all multisets of rows of ``H``.

    By multilinearity, zero defects on a basis means that the row space is a classical
    triorthogonal space in the sense of Definition 1 of arXiv:2510.10852v1 (weights ``c_i = 1``).
    """
    H = np.array(H, dtype=np.int64) % p
    D = H.shape[0]
    pair = (H @ H.T) % p
    pair_bad = int(np.count_nonzero(np.triu(pair)))
    triple_bad = 0
    for a in range(D):
        T = ((H[a] * H[a:]) @ H[a:].T) % p          # rows b >= a, columns c >= a
        triple_bad += int(np.count_nonzero(np.triu(T)))
    return {
        "rows": D,
        "pairs_checked": D * (D + 1) // 2,
        "pair_sums_nonzero": pair_bad,
        "triples_checked": D * (D + 1) * (D + 2) // 6,
        "triple_sums_nonzero": triple_bad,
    }


def punctured_code(H: np.ndarray, punctures_1idx: Sequence[int], p: int) -> dict | None:
    """Reduce ``H`` on the puncture set.  Returns ``None`` when ``H`` restricted to it has rank below ``k``.

    Keys: ``G1`` (``k x n`` logical rows), ``G0`` (``rho x n`` shortened generator), ``keep`` (0-indexed
    surviving columns, ascending), ``labels`` (their 1-indexed numbers).
    """
    S = [c - 1 for c in punctures_1idx]
    N = H.shape[1]
    if len(set(S)) != len(S) or any(not 0 <= s < N for s in S):
        raise ValueError("bad puncture set")
    R = np.array(H, dtype=np.int64) % p
    rk = 0
    for s in S:
        nz = np.nonzero(R[rk:, s])[0]
        if nz.size == 0:
            return None
        j = rk + int(nz[0])
        if j != rk:
            R[[rk, j]] = R[[j, rk]]
        R[rk] = R[rk] * pow(int(R[rk, s]), -1, p) % p
        f = R[:, s].copy()
        f[rk] = 0
        R = (R - np.outer(f, R[rk])) % p
        rk += 1
    keep = np.array([c for c in range(N) if c not in set(S)], dtype=np.int64)
    k = len(S)
    if np.any(R[k:][:, S]) or not np.array_equal(R[:k][:, S], np.eye(k, dtype=np.int64)):
        raise AssertionError("reduction on the puncture set failed")
    return {"G1": R[:k][:, keep], "G0": R[k:][:, keep], "keep": keep, "labels": keep + 1}


def punctured_triorthogonality_defects(G1: np.ndarray, G0: np.ndarray, p: int) -> dict:
    """Check the triorthogonal-matrix conditions of ``G' = [G_1; G_0]`` exactly.

    For a punctured triorthogonal space reduced to the identity on the puncture set, a pair sum
    is ``-1`` for a logical row with itself and 0 otherwise, and a triple sum is ``-1`` for a
    logical row taken three times and 0 otherwise.  Returns the number of violations of each.
    """
    G = np.concatenate([G1, G0]).astype(np.int64) % p
    k, D = G1.shape[0], G1.shape[0] + G0.shape[0]
    want_pair = np.zeros((D, D), dtype=np.int64)
    want_pair[np.arange(k), np.arange(k)] = p - 1
    pair_bad = int(np.count_nonzero(np.triu(((G @ G.T) - want_pair) % p)))
    triple_bad = 0
    for a in range(D):
        T = ((G[a] * G[a:]) @ G[a:].T) % p
        if a < k:
            T[0, 0] = (T[0, 0] + 1) % p
        triple_bad += int(np.count_nonzero(np.triu(T)))
    return {
        "rows": D,
        "logical_rows": k,
        "pairs_checked": D * (D + 1) // 2,
        "pair_violations": pair_bad,
        "triples_checked": D * (D + 1) * (D + 2) // 6,
        "triple_violations": triple_bad,
        "x_logicals_inside_dual_of_g0": bool(not np.any((G1.astype(np.int64) @ G0.T.astype(np.int64)) % p)),
    }


def canonical_word(terms: Iterable[tuple[int, int]], p: int) -> tuple[tuple[int, int], ...]:
    """Sort by column label and scale so that the first coefficient is 1."""
    t = sorted((int(c), int(v) % p) for c, v in terms)
    if not t or any(v == 0 for _, v in t) or len({c for c, _ in t}) != len(t):
        raise ValueError("bad word")
    inv = pow(t[0][1], -1, p)
    return tuple((c, v * inv % p) for c, v in t)


def apply_scalar(word: Sequence[tuple[int, int]], a: int, p: int) -> tuple[tuple[int, int], ...]:
    return tuple((c, v * a % p) for c, v in word)


def _word_vector(word: Sequence[tuple[int, int]], labels: np.ndarray) -> np.ndarray:
    pos = {int(c): i for i, c in enumerate(labels)}
    v = np.zeros(len(labels), dtype=np.int64)
    for c, x in word:
        v[pos[int(c)]] = int(x)
    return v


def word_is_in_dual(G0: np.ndarray, labels: np.ndarray, word: Sequence[tuple[int, int]], p: int) -> bool:
    """``G_0 v = 0`` for the vector with the given (column label, coefficient) entries."""
    return not np.any((np.array(G0, dtype=np.int64) @ _word_vector(word, labels)) % p)


def word_logical_action(G1: np.ndarray, labels: np.ndarray, word: Sequence[tuple[int, int]], p: int) -> list[int]:
    """``G_1 v``: the word is a nontrivial logical operator exactly when this is nonzero."""
    return [int(x) for x in (np.array(G1, dtype=np.int64) @ _word_vector(word, labels)) % p]


def enumerate_kernel_words(M: np.ndarray, p: int, max_weight: int, labels: Sequence[int] | None = None,
                           limit: int = 5_000_000) -> list[tuple[tuple[int, int], ...]]:
    """Every word of weight at most ``max_weight`` in the dual of ``M``, by listing the whole kernel.

    Only for small kernels (``p^(n - rank) <= limit``); used as an independent reference in tests.
    Words are returned in canonical form (first coefficient 1), sorted.
    """
    M = np.array(M, dtype=np.int64) % p
    rho, n = M.shape
    labels = list(range(1, n + 1)) if labels is None else [int(x) for x in labels]
    R = M.copy()
    piv: list[int] = []
    rk = 0
    for c in range(n):
        nz = np.nonzero(R[rk:, c])[0]
        if nz.size == 0:
            continue
        j = rk + int(nz[0])
        if j != rk:
            R[[rk, j]] = R[[j, rk]]
        R[rk] = R[rk] * pow(int(R[rk, c]), -1, p) % p
        f = R[:, c].copy()
        f[rk] = 0
        R = (R - np.outer(f, R[rk])) % p
        piv.append(c)
        rk += 1
        if rk == rho:
            break
    free = [c for c in range(n) if c not in piv]
    if p ** len(free) > limit:
        raise ValueError("kernel too large to enumerate")
    basis = np.zeros((len(free), n), dtype=np.int64)
    for i, c in enumerate(free):
        basis[i, c] = 1
        for row, pc in enumerate(piv):
            basis[i, pc] = (-R[row, c]) % p
    out = set()
    for coef in itertools.product(range(p), repeat=len(free)):
        if not any(coef):
            continue
        v = (np.array(coef, dtype=np.int64) @ basis) % p
        nzv = np.nonzero(v)[0]
        if nzv.size <= max_weight:
            out.add(canonical_word(((labels[i], int(v[i])) for i in nzv), p))
    return sorted(out, key=lambda w: (len(w), [c for c, _ in w], [v for _, v in w]))


def _combo_sums(C: np.ndarray, p: int, size: int, chunk: int = 200_000):
    """Yield (index arrays, coefficient tuple, sums) for all combinations of ``size`` columns with first coefficient 1."""
    n = C.shape[0]
    for idx in _index_chunks(n, size, chunk):
        for coef in itertools.product(range(1, p), repeat=size - 1):
            V = C[idx[0]].copy()
            for t in range(1, size):
                V += coef[t - 1] * C[idx[t]]
            yield idx, (1,) + coef, V % p


def _index_chunks(n: int, size: int, chunk: int):
    buf: list[tuple[int, ...]] = []
    for comb in itertools.combinations(range(n), size):
        buf.append(comb)
        if len(buf) == chunk:
            a = np.array(buf, dtype=np.int64)
            yield tuple(a[:, t] for t in range(size))
            buf = []
    if buf:
        a = np.array(buf, dtype=np.int64)
        yield tuple(a[:, t] for t in range(size))


def low_weight_words(M: np.ndarray, p: int, max_weight: int, labels: Sequence[int] | None = None) -> list[tuple[tuple[int, int], ...]]:
    """Every word of weight at most ``max_weight`` (at most 6) in the dual of ``M``, by a dictionary meet in the middle.

    A third, slow implementation (exact Python integers as keys) for cross-checks on small and
    medium inputs.  Words are returned in canonical form, sorted.
    """
    if not 1 <= max_weight <= 6:
        raise ValueError("max_weight must be 1..6")
    M = np.array(M, dtype=np.int64) % p
    rho, n = M.shape
    labels = list(range(1, n + 1)) if labels is None else [int(x) for x in labels]
    C = np.ascontiguousarray(M.T)
    big = rho * np.log2(p) >= 62
    pows = np.array([p**t for t in range(rho)], dtype=object if big else np.int64)
    inv = [0] + [pow(a, -1, p) for a in range(1, p)]
    a_max, a_store = (max_weight + 1) // 2, max_weight // 2
    table: dict[int, list[tuple[tuple[int, ...], tuple[int, ...], int]]] = {}
    zero_sums: list[tuple[tuple[int, ...], tuple[int, ...]]] = []
    words = set()

    def note(terms):
        acc: dict[int, int] = {}
        for c, v in terms:
            acc[c] = (acc.get(c, 0) + v) % p
        nzt = [(labels[c], v) for c, v in acc.items() if v]
        if not nzt:
            raise AssertionError("identical combinations")
        if len(nzt) <= max_weight:
            w = canonical_word(nzt, p)
            if not word_is_in_dual(M, np.array(labels), w, p):
                raise AssertionError("word failed verification")
            words.add(w)

    for size in range(1, a_max + 1):
        for idx, coef, V in _combo_sums(C, p, size):
            nzm = V != 0
            anynz = nzm.any(axis=1)
            first = nzm.argmax(axis=1)
            lead = V[np.arange(V.shape[0]), first]
            scale = np.array(inv, dtype=np.int64)[lead]
            Vn = (V * scale[:, None]) % p
            keys = (Vn.astype(object) @ pows) if big else (Vn @ pows)
            for row in range(V.shape[0]):
                combo = tuple(int(idx[t][row]) for t in range(size))
                if not anynz[row]:
                    note(list(zip(combo, coef)))
                    zero_sums.append((combo, coef))
                    continue
                key = int(keys[row])
                mu = int(scale[row])
                for ocombo, ocoef, omu in table.get(key, ()):
                    if len(ocombo) + size <= max_weight:
                        note([(c, v * mu) for c, v in zip(combo, coef)] + [(c, -v * omu) for c, v in zip(ocombo, ocoef)])
                if size <= a_store:
                    table.setdefault(key, []).append((combo, coef, mu))
    # words that split only into two combinations with zero sum
    for x, (ca, va) in enumerate(zero_sums):
        for cb, vb in zero_sums[x + 1:]:
            if len(ca) + len(cb) <= max_weight:
                for lam in range(1, p):
                    note(list(zip(ca, va)) + [(c, v * lam) for c, v in zip(cb, vb)])
    return sorted(words, key=lambda w: (len(w), [c for c, _ in w], [v for _, v in w]))


def gamma_enclosure(n: int, k: int, d: int, places: int = 12) -> dict:
    """Rational enclosure of ``gamma = ln(n / k) / ln(d)`` with outward-rounded decimal strings."""
    terms = 80
    lo, hi = gamma_interval(n, k, d, terms)
    while (hi - lo) * 10 ** (places + 2) > 1 and terms < 40000:   # the series converges slowly when n / k is large
        terms *= 2
        lo, hi = gamma_interval(n, k, d, terms)
    if not lo <= hi:
        raise AssertionError("empty enclosure")
    lo_s, hi_s = decimal_bounds(lo, hi, places)
    return {"lower": lo_s, "upper": hi_s, "places": places}
