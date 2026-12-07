"""Build and verify dual-engine certificates for Phase 2 punctured Reed-Muller triorthogonal codes.

Sub-commands:
  python scripts/qudit_msd_phase2/certify.py run [--only ID ...] [--threads 3] [--force]
      Compile both independent C11 engines (engine_hash.c and engine_sort.c) with strict UBSan
      flags, enumerate all words of weight <= enumerate_to in G_0^perp with each engine,
      verify exact list and SHA-256 agreement, perform exact GF(p) Python checks (Saha-Prakash
      Definition 1 pair/triple sums, puncture rank, G_0 rank, G_0 G_0^T = 0, G_1 G_0^T = 0,
      punctured triorthogonality, witness & minimum-weight word logical nontriviality, and
      100-digit Decimal plus rational-interval gamma enclosures), and write
      data/msd/qudit_phase2/certificates/<id>.json.

  python scripts/qudit_msd_phase2/certify.py check [--replay] [--only ID ...] [--threads 3]
      Recompute every Python check for every stored certificate.  With --replay, rebuild both
      engines and re-run them to confirm exact match against stored digests and counts.

  python scripts/qudit_msd_phase2/certify.py fault [--id ID] [--write]
      Negative control: run both engines under LD_PRELOAD=fail_pthread.so (every pthread_create
      returns EAGAIN) and confirm fail-closed nonzero exit with no RESULT line.
"""

from __future__ import annotations

import argparse
import decimal
import functools
import hashlib
import json
import os
import shutil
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
DATA = ROOT / "data" / "msd" / "qudit_phase2"
CERTS = DATA / "certificates"
INPUTS = DATA / "inputs.json"
CONTROLS = DATA / "controls.json"
CFLAGS = [
    "-std=c11",
    "-O3",
    "-Wall",
    "-Wextra",
    "-Werror",
    "-pedantic-errors",
    "-DNDEBUG",
    "-fsanitize=undefined",
    "-fno-sanitize-recover=all",
    "-pthread",
]
ENGINES = {"engine_hash": HERE / "engine_hash.c", "engine_sort": HERE / "engine_sort.c"}
PARTIAL_FLAG = {"engine_hash": ["--early"], "engine_sort": ["--stop-on-word"]}
SHIM = HERE / "fail_pthread.c"
NICE = ["nice", "-n", "15"]


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _unique_object_pairs(pairs: list[tuple[str, object]]) -> dict:
    obj: dict = {}
    for k, v in pairs:
        if k in obj:
            raise RuntimeError(f"duplicate JSON key: {k!r}")
        obj[k] = v
    return obj


def read_lf_text(path: Path) -> str:
    raw = path.read_bytes()
    if b"\r" in raw:
        raise RuntimeError(f"CR/CRLF line ending rejected in {path.name}")
    return raw.decode("utf-8")


def load_json_strict(path: Path):
    return json.loads(read_lf_text(path), object_pairs_hook=_unique_object_pairs)


def build(outdir: Path) -> dict[str, Path]:
    outdir.mkdir(parents=True, exist_ok=True)
    bins = {}
    for name, src in ENGINES.items():
        out = outdir / name
        subprocess.run(["gcc", *CFLAGS, str(src), "-o", str(out)], check=True)
        bins[name] = out
    return bins


def job_text(p: int, m: int, r: int, cols) -> str:
    cols = sorted(int(c) for c in cols)
    return f"RM {p} {m} {r}\nS {len(cols)} " + " ".join(map(str, cols)) + "\n"


def parse(stdout: str) -> dict:
    out = {"A": {}, "words": [], "result": None, "header": {}}
    for line in stdout.splitlines():
        f = line.split()
        if not f:
            continue
        if f[0] == "A":
            out["A"][int(f[1])] = int(f[2])
        elif f[0] == "W":
            out["words"].append([[int(x.split(":")[0]), int(x.split(":")[1])] for x in f[2:]])
        elif f[0] == "RESULT":
            out["result"] = " ".join(f[1:])
        elif f[0] == "input":
            out["header"] = {kv.split("=")[0]: int(kv.split("=")[1]) for kv in f[2:]}
    return out


def words_text(words) -> str:
    return "".join(" ".join(f"{c}:{v}" for c, v in w) + "\n" for w in words)


def run_engine(binary: Path, job: Path, w: int, threads: int, extra=()) -> dict:
    t0 = time.time()
    res = subprocess.run(
        [*NICE, str(binary), str(job), str(w), "--threads", str(threads), *extra],
        capture_output=True,
        text=True,
    )
    if res.returncode != 0:
        raise RuntimeError(f"{binary.name} exited with status {res.returncode}: {res.stderr[-300:]}")
    out = parse(res.stdout)
    out["seconds"] = round(time.time() - t0, 2)
    return out


def sorted_words(words):
    return sorted(
        ([[int(c), int(v)] for c, v in w] for w in words),
        key=lambda w: (len(w), [c for c, _ in w], [v for _, v in w]),
    )


@functools.lru_cache(maxsize=None)
def space(p: int, m: int, r: int):
    """Generator matrix of RM_p(r, m), its rank, and its pair and triple sums."""
    H = Q.rm_generator(p, m, r)
    return H, Q.rank_mod_p(H, p), Q.space_triorthogonality_defects(H, p)


def gamma_block(n: int, k: int, d: int) -> dict:
    """Rational enclosure (12-place outward rounded) cross-checked with 100-digit Decimal."""
    enc = Q.gamma_enclosure(n, k, d, 12)
    with decimal.localcontext() as ctx:
        ctx.prec = 110
        g_dec = (decimal.Decimal(n) / decimal.Decimal(k)).ln() / decimal.Decimal(d).ln()
        lo_d = decimal.Decimal(enc["lower"])
        hi_d = decimal.Decimal(enc["upper"])
        if not (lo_d <= g_dec <= hi_d):
            raise RuntimeError(f"100-digit Decimal {g_dec} outside rational enclosure [{lo_d}, {hi_d}]")
        dec100 = format(g_dec.quantize(decimal.Decimal(10) ** -100, rounding=decimal.ROUND_HALF_EVEN), "f")
    return {**enc, "decimal_100": dec100}


def python_checks(entry: dict, words, witness) -> dict:
    p, m, r, cols = entry["p"], entry["m"], entry["r"], sorted(entry["columns"])
    H, rank_h, defects = space(p, m, r)
    N, dim, k = p**m, H.shape[0], len(cols)
    pc = Q.punctured_code(H, cols, p)
    out = {
        "space": {
            "N": N,
            "dim": dim,
            "rank": rank_h,
            "max_triorthogonal_degree": Q.max_triorthogonal_degree(p, m),
            **defects,
        },
        "rank_on_punctures": None if pc is None else k,
    }
    if pc is None:
        out["rank_on_punctures"] = Q.rank_mod_p(H[:, [c - 1 for c in cols]], p)
        return out
    G1, G0, labels = pc["G1"], pc["G0"], pc["labels"]
    out["rho"] = int(G0.shape[0])
    out["rank_G0"] = Q.rank_mod_p(G0, p)
    out["g0_self_orthogonal"] = bool(not np.any((G0.astype(np.int64) @ G0.T.astype(np.int64)) % p))
    out["g1_orthogonal_to_g0"] = bool(not np.any((G1.astype(np.int64) @ G0.T.astype(np.int64)) % p))
    out["punctured"] = Q.punctured_triorthogonality_defects(G1, G0, p)
    rt = Q.dual_degree(p, m, r)
    out["dual"] = {"degree": rt, "min_distance": Q.rm_min_distance(p, m, rt)}
    out["rm_min_distance"] = Q.rm_min_distance(p, m, r)

    def batch(words_):
        pos = {int(c): i for i, c in enumerate(labels)}
        V = np.zeros((len(words_), len(labels)), dtype=np.int64)
        canon = []
        for i, word in enumerate(words_):
            w = [tuple(t) for t in word]
            ok = all(c in pos for c, _ in w) and len({c for c, _ in w}) == len(w) and all(0 < v < p for _, v in w)
            canon.append(bool(ok and list(Q.canonical_word(w, p)) == w))
            for c, v in w:
                if c in pos:
                    V[i, pos[c]] = v % p
        in_dual = ~np.any((G0.astype(np.int64) @ V.T) % p, axis=0)
        logical = np.count_nonzero((G1.astype(np.int64) @ V.T) % p, axis=0)
        return [
            {
                "in_dual_of_g0": bool(in_dual[i]),
                "canonical": canon[i],
                "logical_action_nonzero_entries": int(logical[i]),
            }
            for i in range(len(words_))
        ]

    if witness is not None:
        out["witness"] = {"weight": len(witness), **batch([witness])[0]}
    if words is not None:
        res = batch(words)
        out["minimum_words"] = {
            "count": len(words),
            "all_in_dual_of_g0": all(x["in_dual_of_g0"] for x in res),
            "all_canonical_and_distinct": all(x["canonical"] for x in res) and len({json.dumps(w) for w in words}) == len(words),
            "all_nontrivial_logical": all(x["logical_action_nonzero_entries"] > 0 for x in res),
        }
    return out


def python_checks_word(entry: dict, word) -> bool:
    p = entry["p"]
    pc = Q.punctured_code(space(p, entry["m"], entry["r"])[0], sorted(entry["columns"]), p)
    w = [tuple(t) for t in word]
    return bool(
        Q.word_is_in_dual(pc["G0"], pc["labels"], w, p)
        and np.count_nonzero(Q.word_logical_action(pc["G1"], pc["labels"], w, p)) > 0
    )


def certify(entry: dict, bins: dict[str, Path], threads: int, tmp: Path) -> dict:
    p, m, r, cols = entry["p"], entry["m"], entry["r"], sorted(entry["columns"])
    N, k, d = p**m, len(cols), entry["d"]
    w_full = entry["enumerate_to"]
    job = tmp / f"{entry['id']}.job"
    job.write_text(job_text(p, m, r, cols), encoding="utf-8")
    runs = {}
    for name, binary in bins.items():
        res = run_engine(binary, job, w_full, threads)
        res["threads"] = threads
        runs[name] = res
    lists = {name: sorted_words(res["words"]) for name, res in runs.items()}
    names = list(runs)
    agree = (
        lists[names[0]] == lists[names[1]]
        and runs[names[0]]["A"] == runs[names[1]]["A"]
        and runs[names[0]]["result"] == runs[names[1]]["result"]
    )
    words = lists[names[0]]
    engines = []
    for name in names:
        res = runs[name]
        engines.append(
            {
                "engine": name,
                "source_sha256": sha256_file(ENGINES[name]),
                "max_weight": w_full,
                "A": {str(w): c for w, c in sorted(res["A"].items())},
                "result": res["result"],
                "words": len(lists[name]),
                "words_sha256": sha256_bytes(words_text(lists[name]).encode()),
                "header": res["header"],
                "threads": res["threads"],
                "seconds": res["seconds"],
            }
        )
    cert = {
        "id": entry["id"],
        "role": entry["role"],
        "source": entry["source"],
        "code": f"[[{N - k},{k},{d}]]_{p}",
        "p": p,
        "m": m,
        "r": r,
        "N": N,
        "k": k,
        "n": N - k,
        "d": d,
        "puncture_columns_1indexed": cols,
        "puncture_sha256": sha256_bytes((" ".join(map(str, cols)) + "\n").encode()),
        "enumerate_to": w_full,
        "engines": engines,
        "engines_agree": agree,
    }
    witness = None
    if w_full >= d:
        min_words = [w for w in words if len(w) == d]
        cert["minimum_weight_words"] = min_words
        cert["A_d"] = len(min_words) * (p - 1)
        cert["A_d_exact"] = True
        witness = min_words[0] if min_words else None
        cert["witness_detection"] = [
            {"engine": n, "mode": "full enumeration", "found_weight_d_word": bool(min_words)} for n in names
        ]
    else:
        cert["A_d"] = None
        cert["A_d_exact"] = False
        det = []
        for name, binary in bins.items():
            res = run_engine(binary, job, d, threads, PARTIAL_FLAG[name])
            found = sorted_words([w for w in res["words"] if len(w) == d])
            lower = [w for w in res["words"] if len(w) < d]
            if lower:
                raise RuntimeError(f"partial run of {name} found word below claimed distance {d}")
            det.append(
                {
                    "engine": name,
                    "mode": "partial run: " + " ".join(PARTIAL_FLAG[name]),
                    "found_weight_d_word": bool(found),
                    "word": found[0] if found else None,
                    "seconds": res["seconds"],
                }
            )
        cert["witness_detection"] = det
        witness = next((x["word"] for x in det if x["word"]), None)
    cert["witness"] = witness
    cert["checks"] = python_checks(entry, cert.get("minimum_weight_words"), witness)
    for x in cert["witness_detection"]:
        if x.get("word"):
            x["word_verified"] = python_checks_word(entry, x["word"])
    cert["gamma"] = gamma_block(N - k, k, d)
    cert["d_x_lower_bound"] = max(d, cert["checks"]["rm_min_distance"] - k)
    cert["verdict"] = verdict(cert)
    return cert


def verdict(cert: dict) -> dict:
    c, d, p = cert["checks"], cert["d"], cert["p"]
    w_full = cert["enumerate_to"]
    sp, pu = c["space"], c.get("punctured")
    ok_space = sp["rank"] == sp["dim"] and sp["pair_sums_nonzero"] == 0 and sp["triple_sums_nonzero"] == 0
    ok_rank = c["rank_on_punctures"] == cert["k"] and c.get("rank_G0") == c.get("rho") == sp["dim"] - cert["k"]
    ok_orth = bool(c.get("g0_self_orthogonal")) and bool(c.get("g1_orthogonal_to_g0"))
    ok_punct = (
        pu is not None
        and pu["pair_violations"] == 0
        and pu["triple_violations"] == 0
        and pu["x_logicals_inside_dual_of_g0"]
    )
    engines = cert.get("engines")
    expected_engines = set(ENGINES)
    expected_a_keys = {str(w) for w in range(1, w_full + 1)}
    words_list = cert.get("minimum_weight_words")
    ok_engines = (
        isinstance(engines, list)
        and len(engines) == len(expected_engines)
        and {e.get("engine") for e in engines if isinstance(e, dict)} == expected_engines
    )
    if ok_engines:
        for e in engines:
            a_map = e.get("A")
            if not isinstance(a_map, dict) or set(a_map) != expected_a_keys:
                ok_engines = False
                break
            if e.get("max_weight") != w_full:
                ok_engines = False
                break
            if w_full >= d:
                if (
                    e.get("result") != f"min_weight {d}"
                    or not isinstance(words_list, list)
                    or e.get("words") != len(words_list)
                ):
                    ok_engines = False
                    break
            else:
                if e.get("result") != f"none_up_to {w_full}" or e.get("words") != 0:
                    ok_engines = False
                    break
    below = ok_engines and all(
        e["A"].get(str(w)) == 0 for e in engines for w in range(1, min(d, w_full + 1))
    )
    lower = bool(cert.get("engines_agree")) and below and w_full >= d - 1
    wit = c.get("witness")
    upper = wit is not None and wit["weight"] == d and wit["in_dual_of_g0"] and wit["logical_action_nonzero_entries"] > 0
    wd = cert.get("witness_detection")
    both_detect = (
        isinstance(wd, list)
        and len(wd) == len(expected_engines)
        and {x.get("engine") for x in wd if isinstance(x, dict)} == expected_engines
        and all(x.get("found_weight_d_word") is True for x in wd)
        and all(
            (x.get("word") is not None and x.get("word_verified") is True)
            if w_full < d
            else (x.get("word_verified", True) is True)
            for x in wd
        )
    )
    nondeg = d < c["dual"]["min_distance"] if "dual" in c else False
    exact_count = None
    if cert["A_d_exact"]:
        mw = c.get("minimum_words")
        exact_count = bool(
            ok_engines
            and mw
            and mw["count"] * (p - 1) == cert["A_d"]
            and mw["all_in_dual_of_g0"]
            and mw["all_canonical_and_distinct"]
            and mw["all_nontrivial_logical"]
            and all(e["A"].get(str(d)) == cert["A_d"] for e in engines)
        )
    return {
        "triorthogonal_space": ok_space,
        "ranks": ok_rank,
        "g0_g1_orthogonality": ok_orth,
        "punctured_triorthogonal_matrix": ok_punct,
        "no_word_below_d_both_engines": lower,
        "weight_d_logical_word_verified": upper,
        "weight_d_word_found_by_both_engines": both_detect,
        "d_below_dual_rm_distance": nondeg,
        "A_d_exact_and_consistent": exact_count,
        "distance_exact": bool(
            ok_space
            and ok_rank
            and ok_orth
            and ok_punct
            and lower
            and upper
            and both_detect
            and nondeg
            and (exact_count is not False)
        ),
    }


def load_inputs(only=None) -> list[dict]:
    doc = load_json_strict(INPUTS)
    entries = doc["codes"]
    if not isinstance(entries, list):
        raise RuntimeError("inputs.json 'codes' must be a list")
    seen: set[str] = set()
    for e in entries:
        if not isinstance(e, dict):
            raise RuntimeError("inputs.json entry must be an object")
        cid = e.get("id")
        if not isinstance(cid, str) or not cid:
            raise RuntimeError("inputs.json entry missing non-empty string id")
        if cid in seen:
            raise RuntimeError(f"duplicate manifest id: {cid}")
        seen.add(cid)
    if only:
        missing = set(only) - seen
        if missing:
            raise SystemExit(f"unknown ids: {sorted(missing)}")
        entries = [e for e in entries if e["id"] in only]
    return entries


def _flat(x) -> bool:
    def ints(v):
        return isinstance(v, list) and all(isinstance(t, int) and not isinstance(t, bool) for t in v)

    return isinstance(x, list) and len(x) > 0 and (ints(x) or all(ints(t) and len(t) == 2 for t in x))


def compact_json(obj, level: int = 0) -> str:
    pad, pad_in = " " * level, " " * (level + 1)
    if _flat(obj):
        return json.dumps(obj)
    if isinstance(obj, dict) and obj:
        body = ",\n".join(f"{pad_in}{json.dumps(str(k))}: {compact_json(v, level + 1)}" for k, v in obj.items())
        return "{\n" + body + "\n" + pad + "}"
    if isinstance(obj, list) and obj:
        body = ",\n".join(pad_in + compact_json(v, level + 1) for v in obj)
        return "[\n" + body + "\n" + pad + "]"
    return json.dumps(obj)


def dump(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes((compact_json(obj) + "\n").encode("utf-8"))


def cmd_run(args) -> int:
    try:
        entries = load_inputs(args.only)
    except RuntimeError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    failures = 0
    tmp = Path(tempfile.mkdtemp(prefix="qudit-msd-p2-"))
    try:
        bins = build(tmp)
        for e in entries:
            out = CERTS / f"{e['id']}.json"
            if out.exists() and not args.force:
                print(f"{e['id']}: certificate exists, skipped (use --force)")
                continue
            cert = certify(e, bins, args.threads, tmp)
            dump(out, cert)
            v = cert["verdict"]
            bad = check_certificate(cert, e)
            print(
                f"{e['id']}: {cert['code']} distance_exact={v['distance_exact']} A_d={cert['A_d']} "
                f"gamma={cert['gamma']['lower']}..{cert['gamma']['upper']} "
                f"seconds={[x['seconds'] for x in cert['engines']]}",
                flush=True,
            )
            if not v["distance_exact"] or bad:
                failures += 1
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return 1 if failures else 0


def check_certificate(cert: dict, entry: dict) -> list[str]:
    bad = []
    for field in ("id", "role", "source", "p", "m", "r", "d", "enumerate_to"):
        if cert.get(field) != entry.get(field):
            bad.append(f"{field} differs from inputs.json")
    cols = sorted(entry["columns"])
    if cert.get("puncture_columns_1indexed") != cols:
        bad.append("puncture set differs from inputs.json")
    if cert.get("puncture_sha256") != sha256_bytes((" ".join(map(str, cols)) + "\n").encode()):
        bad.append("puncture digest")
    p, m, r = entry["p"], entry["m"], entry["r"]
    N, k, d = p**m, len(cols), entry["d"]
    w_full = entry["enumerate_to"]
    if (cert.get("N"), cert.get("k"), cert.get("n"), cert.get("code")) != (N, k, N - k, f"[[{N - k},{k},{d}]]_{p}"):
        bad.append("parameters")
    words = cert.get("minimum_weight_words")
    recomputed_checks = python_checks(entry, words, cert.get("witness"))
    if cert.get("checks") != recomputed_checks:
        bad.append("python checks do not reproduce")
    if cert.get("gamma") != gamma_block(N - k, k, d):
        bad.append("gamma enclosure")
    if cert.get("verdict") != verdict(cert):
        bad.append("verdict does not follow from stored fields")
    if not (isinstance(cert.get("verdict"), dict) and cert["verdict"].get("distance_exact") is True):
        bad.append("distance not established")
    if entry.get("expected_A_d") is not None and cert.get("A_d") != entry["expected_A_d"]:
        bad.append("A_d differs from expected_A_d in inputs.json")
    engines = cert.get("engines")
    expected_engines = set(ENGINES)
    if not isinstance(engines, list) or len(engines) != len(expected_engines):
        bad.append("expected exactly two engine entries")
    else:
        names = [e.get("engine") for e in engines if isinstance(e, dict)]
        if set(names) != expected_engines or len(names) != len(expected_engines):
            bad.append("engines must be exact set {engine_hash, engine_sort}")
        else:
            e0, e1 = engines
            if (
                e0.get("A"),
                e0.get("words_sha256"),
                e0.get("result"),
                e0.get("words"),
                e0.get("max_weight"),
            ) != (
                e1.get("A"),
                e1.get("words_sha256"),
                e1.get("result"),
                e1.get("words"),
                e1.get("max_weight"),
            ) or cert.get("engines_agree") is not True:
                bad.append("engines disagree")
            expected_header = {
                "p": p,
                "m": m,
                "r": r,
                "N": N,
                "dim": recomputed_checks["space"]["dim"],
                "k": k,
                "rank_S": k,
            }
            expected_a_keys = {str(w) for w in range(1, w_full + 1)}
            for e in engines:
                if e.get("source_sha256") != sha256_file(ENGINES[e["engine"]]):
                    bad.append(f"{e['engine']} source changed since certificate was written")
                if e.get("header") != expected_header:
                    bad.append(f"{e['engine']} header does not match inputs.json")
                if e.get("max_weight") != w_full:
                    bad.append(f"{e['engine']} max_weight does not match enumerate_to")
                if not isinstance(e.get("A"), dict) or set(e["A"]) != expected_a_keys:
                    bad.append(f"{e['engine']} A keys do not match 1..enumerate_to")
                if w_full >= d:
                    if e.get("result") != f"min_weight {d}":
                        bad.append(f"{e['engine']} result mismatch")
                    if not isinstance(words, list) or e.get("words") != len(words):
                        bad.append(f"{e['engine']} word count mismatch")
                else:
                    if e.get("result") != f"none_up_to {w_full}":
                        bad.append(f"{e['engine']} result mismatch")
                    if e.get("words") != 0:
                        bad.append(f"{e['engine']} words count must be 0 when enumerate_to < d")
                    if e.get("words_sha256") != sha256_bytes(b""):
                        bad.append(f"{e['engine']} words_sha256 must be empty digest when enumerate_to < d")
    if w_full >= d:
        if cert.get("A_d_exact") is not True or not isinstance(words, list):
            bad.append("missing exact minimum_weight_words")
        else:
            if words != sorted_words(words):
                bad.append("word list not sorted")
            if isinstance(engines, list) and engines and w_full == d and engines[0].get("words_sha256") != sha256_bytes(words_text(words).encode()):
                bad.append("word digest")
            if cert.get("A_d") != len(words) * (p - 1):
                bad.append("A_d")
    else:
        if cert.get("A_d") is not None or cert.get("A_d_exact") is not False or "minimum_weight_words" in cert:
            bad.append("inconsistent partial A_d metadata")
    wd = cert.get("witness_detection")
    if not isinstance(wd, list) or len(wd) != len(expected_engines) or {
        x.get("engine") for x in wd if isinstance(x, dict)
    } != expected_engines:
        bad.append("witness_detection must have one entry per expected engine")
    else:
        for x in wd:
            if x.get("found_weight_d_word") is not True:
                bad.append(f"{x.get('engine')} did not find weight-d word")
            if w_full < d:
                w_det = x.get("word")
                if not w_det or len(w_det) != d or x.get("word_verified") is not True or not python_checks_word(entry, w_det):
                    bad.append(f"{x.get('engine')} partial witness word missing or invalid")
            elif x.get("word") is not None:
                if len(x["word"]) != d or x.get("word_verified") is not True or not python_checks_word(entry, x["word"]):
                    bad.append("a detected word does not verify")
    if cert.get("d_x_lower_bound") != max(d, recomputed_checks["rm_min_distance"] - k):
        bad.append("d_X bound")
    return bad


def cmd_check(args) -> int:
    try:
        entries = load_inputs(args.only)
    except RuntimeError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    failures = 0
    tmp = Path(tempfile.mkdtemp(prefix="qudit-msd-p2-"))
    try:
        bins = build(tmp) if args.replay else None
        for e in entries:
            path = CERTS / f"{e['id']}.json"
            if not path.exists():
                print(f"{e['id']}: MISSING certificate")
                failures += 1
                continue
            try:
                cert = load_json_strict(path)
            except (RuntimeError, json.JSONDecodeError, UnicodeDecodeError) as exc:
                print(f"{e['id']}: FAIL {exc}", flush=True)
                failures += 1
                continue
            bad = check_certificate(cert, e)
            if args.replay:
                fresh = certify(e, bins, args.threads, tmp)
                replay_keys = (
                    "id",
                    "role",
                    "source",
                    "code",
                    "p",
                    "m",
                    "r",
                    "N",
                    "k",
                    "n",
                    "d",
                    "puncture_columns_1indexed",
                    "puncture_sha256",
                    "enumerate_to",
                    "engines_agree",
                    "A_d",
                    "A_d_exact",
                    "minimum_weight_words",
                    "checks",
                    "verdict",
                    "gamma",
                    "d_x_lower_bound",
                )
                for key in replay_keys:
                    if fresh.get(key) != cert.get(key):
                        bad.append(f"replay differs in {key}")
                fresh_eng = {x["engine"]: x for x in fresh["engines"]}
                cert_eng = {x.get("engine"): x for x in cert.get("engines", []) if isinstance(x, dict)}
                if set(fresh_eng) != set(cert_eng) or len(cert.get("engines", [])) != len(fresh["engines"]):
                    bad.append("replay engine set differs")
                else:
                    for name, a in fresh_eng.items():
                        b = cert_eng[name]
                        for ek in ("engine", "source_sha256", "max_weight", "A", "result", "words", "words_sha256", "header"):
                            if a.get(ek) != b.get(ek):
                                bad.append(f"replay of {name} differs in {ek}")
                if e["enumerate_to"] >= e["d"]:
                    if fresh.get("witness_detection") != cert.get("witness_detection"):
                        bad.append("replay differs in witness_detection")
                else:
                    wd_cert = cert.get("witness_detection")
                    if not isinstance(wd_cert, list) or {
                        x.get("engine") for x in wd_cert if isinstance(x, dict)
                    } != set(ENGINES):
                        bad.append("replay witness_detection engine set differs")
            print(f"{e['id']}: {'ok' if not bad else 'FAIL ' + '; '.join(bad)}", flush=True)
            failures += bool(bad)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print(f"{len(entries)} certificates checked, {failures} failed")
    return 1 if failures else 0


def fault_injection(bins: dict[str, Path], tmp: Path, job: Path, w: int) -> list[dict]:
    lib = tmp / "fail_pthread.so"
    subprocess.run(
        ["gcc", "-std=c11", "-O2", "-Wall", "-Wextra", "-Werror", "-shared", "-fPIC", str(SHIM), "-o", str(lib)],
        check=True,
    )
    rows = []
    for name, binary in bins.items():
        clean = subprocess.run([str(binary), str(job), str(w), "--threads", "2"], capture_output=True, text=True)
        env = dict(os.environ, LD_PRELOAD=str(lib))
        res = subprocess.run([str(binary), str(job), str(w), "--threads", "2"], capture_output=True, text=True, env=env)
        rows.append(
            {
                "engine": name,
                "clean_exit_status": clean.returncode,
                "clean_has_result_line": any(line.startswith("RESULT") for line in clean.stdout.splitlines()),
                "faulted_exit_status": res.returncode,
                "faulted_has_result_line": any(line.startswith("RESULT") for line in res.stdout.splitlines()),
                "faulted_reports_thread_failure": "pthread_create failed" in res.stderr,
            }
        )
    return rows


def cmd_fault(args) -> int:
    tmp = Path(tempfile.mkdtemp(prefix="qudit-msd-p2-"))
    try:
        bins = build(tmp)
        e = load_inputs([args.id])[0]
        job = tmp / "fault.job"
        job.write_text(job_text(e["p"], e["m"], e["r"], e["columns"]), encoding="utf-8")
        rows = fault_injection(bins, tmp, job, e["enumerate_to"])
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    ok = all(
        r["clean_exit_status"] == 0
        and r["clean_has_result_line"]
        and r["faulted_exit_status"] != 0
        and not r["faulted_has_result_line"]
        and r["faulted_reports_thread_failure"]
        for r in rows
    )
    out = {
        "control": "pthread_create replaced by a function returning EAGAIN (LD_PRELOAD)",
        "input": args.id,
        "engines": rows,
        "fail_closed": ok,
    }
    if args.write:
        doc = load_json_strict(CONTROLS) if CONTROLS.exists() else {}
        doc["thread_creation_fault"] = out
        dump(CONTROLS, doc)
    print(json.dumps(out, indent=1))
    return 0 if ok else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("run")
    a.add_argument("--only", nargs="*")
    a.add_argument("--threads", type=int, default=3)
    a.add_argument("--force", action="store_true")
    a = sub.add_parser("check")
    a.add_argument("--only", nargs="*")
    a.add_argument("--replay", action="store_true")
    a.add_argument("--threads", type=int, default=3)
    a = sub.add_parser("fault")
    a.add_argument("--id", default="hlammiv-100-21-4-q11")
    a.add_argument("--write", action="store_true")
    args = ap.parse_args()
    return {"run": cmd_run, "check": cmd_check, "fault": cmd_fault}[args.cmd](args)


if __name__ == "__main__":
    raise SystemExit(main())
