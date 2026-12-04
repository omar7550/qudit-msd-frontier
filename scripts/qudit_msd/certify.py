"""Build and check the certificates of the ququint and qutrit punctured Reed-Muller codes.

  python scripts/qudit_msd/certify.py run [--only ID ...] [--threads 3]
      For every entry of data/msd/qudit_q5_q3/inputs.json: build both C engines with the
      certification flags, enumerate the words of weight <= max_weight of G_0^perp with each,
      compare the two word lists, run the exact Python checks and write
      data/msd/qudit_q5_q3/certificates/<id>.json.

  python scripts/qudit_msd/certify.py check [--replay] [--only ID ...]
      Recompute everything that Python can recompute for every stored certificate (spaces,
      ranks, triorthogonality, every stored word, counts, digests, exponent enclosures).
      With --replay the engines are rebuilt and rerun and their output is compared with the
      stored digests.  Exit status 0 only if every check passes.

  python scripts/qudit_msd/certify.py fault
      Negative control: run both engines with a preloaded pthread_create that always fails
      and confirm that they exit with a nonzero status and print no RESULT line.

Nothing here uses floating point for a mathematical statement.  Times are wall-clock seconds
and are the only fields that change from run to run.
"""

from __future__ import annotations

import argparse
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
DATA = ROOT / "data" / "msd" / "qudit_q5_q3"
CERTS = DATA / "certificates"
INPUTS = DATA / "inputs.json"
CONTROLS = DATA / "controls.json"
CFLAGS = ["-std=c11", "-O3", "-Wall", "-Wextra", "-Werror", "-fsanitize=undefined", "-fno-sanitize-recover=all", "-pthread"]
ENGINES = {"engine_hash": HERE / "engine_hash.c", "engine_sort": HERE / "engine_sort.c"}
PARTIAL_FLAG = {"engine_hash": ["--early"], "engine_sort": ["--first-classes", "24"]}
SHIM = HERE / "fail_pthread.c"
NICE = ["nice", "-n", "15"]


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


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
    res = subprocess.run([*NICE, str(binary), str(job), str(w), "--threads", str(threads), *extra], capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"{binary.name} exited with status {res.returncode}: {res.stderr[-300:]}")
    out = parse(res.stdout)
    out["seconds"] = round(time.time() - t0, 2)
    return out


def sorted_words(words):
    return sorted(([[int(c), int(v)] for c, v in w] for w in words), key=lambda w: (len(w), [c for c, _ in w], [v for _, v in w]))


@functools.lru_cache(maxsize=None)
def space(p: int, m: int, r: int):
    """Generator matrix of RM_p(r, m), its rank and its pair and triple sums (computed once per space)."""
    H = Q.rm_generator(p, m, r)
    return H, Q.rank_mod_p(H, p), Q.space_triorthogonality_defects(H, p)


def python_checks(entry: dict, words, witness) -> dict:
    """All checks that do not need the engines.  ``words``: complete list of minimum-weight words or None."""
    p, m, r, cols = entry["p"], entry["m"], entry["r"], sorted(entry["columns"])
    H, rank_h, defects = space(p, m, r)
    N, dim, k = p**m, H.shape[0], len(cols)
    pc = Q.punctured_code(H, cols, p)
    out = {
        "space": {"N": N, "dim": dim, "rank": rank_h, "max_triorthogonal_degree": Q.max_triorthogonal_degree(p, m), **defects},
        "rank_on_punctures": None if pc is None else k,
    }
    if pc is None:
        out["rank_on_punctures"] = Q.rank_mod_p(H[:, [c - 1 for c in cols]], p)
        return out
    G1, G0, labels = pc["G1"], pc["G0"], pc["labels"]
    out["rho"] = int(G0.shape[0])
    out["rank_G0"] = Q.rank_mod_p(G0, p)
    out["punctured"] = Q.punctured_triorthogonality_defects(G1, G0, p)
    rt = Q.dual_degree(p, m, r)
    out["dual"] = {"degree": rt, "min_distance": Q.rm_min_distance(p, m, rt)}
    out["rm_min_distance"] = Q.rm_min_distance(p, m, r)

    def batch(words_):
        """For each word: G_0 v = 0, canonical form, number of nonzero entries of G_1 v (all at once)."""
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
        return [{"in_dual_of_g0": bool(in_dual[i]), "canonical": canon[i], "logical_action_nonzero_entries": int(logical[i])}
                for i in range(len(words_))]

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


def gamma_block(n: int, k: int, d: int) -> dict:
    return Q.gamma_enclosure(n, k, d, 12)


def stored_run(reuse: Path | None, entry_id: str, name: str, w: int):
    """Output of an earlier run of the same engine source on the same input, if one was saved.

    A long enumeration is run once and its standard output kept next to a small JSON file
    (source digest, input digest, weight bound, threads, seconds).  It is used only if all of
    these match the present sources and input.
    """
    if reuse is None:
        return None
    meta_path, out_path = reuse / f"{entry_id}.{name}.w{w}.json", reuse / f"{entry_id}.{name}.w{w}.out"
    if not (meta_path.exists() and out_path.exists()):
        return None
    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    if meta["source_sha256"] != sha256_file(ENGINES[name]) or meta["max_weight"] != w:
        raise RuntimeError(f"stored output of {name} for {entry_id} does not match the current source")
    out = parse(out_path.read_text(encoding="utf-8"))
    if out["result"] is None:
        raise RuntimeError("stored output has no RESULT line")
    out["seconds"], out["threads"], out["job_sha256"] = meta["seconds"], meta["threads"], meta["job_sha256"]
    return out


def certify(entry: dict, bins: dict[str, Path], threads: int, tmp: Path, reuse: Path | None = None) -> dict:
    p, m, r, cols = entry["p"], entry["m"], entry["r"], sorted(entry["columns"])
    N, k = p**m, len(cols)
    d = entry["d"]
    w_full = entry["enumerate_to"]                 # both engines list every word of weight <= w_full
    job = tmp / f"{entry['id']}.job"
    job.write_text(job_text(p, m, r, cols), encoding="utf-8")
    runs = {}
    for name, binary in bins.items():
        res = stored_run(reuse, entry["id"], name, w_full)
        if res is not None and res["job_sha256"] != sha256_file(job):
            raise RuntimeError("stored output belongs to a different puncture set")
        if res is None:
            res = run_engine(binary, job, w_full, threads)
            res["threads"] = threads
        runs[name] = res
    lists = {name: sorted_words(res["words"]) for name, res in runs.items()}
    names = list(runs)
    agree = lists[names[0]] == lists[names[1]] and runs[names[0]]["A"] == runs[names[1]]["A"] \
        and runs[names[0]]["result"] == runs[names[1]]["result"]
    words = lists[names[0]]
    engines = []
    for name in names:
        res = runs[name]
        engines.append({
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
        })
    cert = {
        "id": entry["id"],
        "role": entry["role"],
        "source": entry["source"],
        "code": f"[[{N - k},{k},{d}]]_{p}",
        "p": p, "m": m, "r": r, "N": N, "k": k, "n": N - k, "d": d,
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
        cert["witness_detection"] = [{"engine": n, "mode": "full enumeration", "found_weight_d_word": bool(min_words)} for n in names]
    else:
        # exact lower bound from the full enumeration to d - 1; the upper bound is a word of weight d
        # found by each engine in a partial run (sound for existence only)
        cert["A_d"] = None
        cert["A_d_exact"] = False
        det = []
        for name, binary in bins.items():
            res = run_engine(binary, job, d, threads, PARTIAL_FLAG[name])
            found = sorted_words([w for w in res["words"] if len(w) == d])
            lower = [w for w in res["words"] if len(w) < d]
            if lower:
                raise RuntimeError("a partial run found a word below the claimed distance")
            det.append({"engine": name, "mode": "partial run: " + " ".join(PARTIAL_FLAG[name]), "found_weight_d_word": bool(found),
                        "word": found[0] if found else None, "seconds": res["seconds"]})
        cert["witness_detection"] = det
        witness = next((x["word"] for x in det if x["word"]), None)
    cert["witness"] = witness
    cert["checks"] = python_checks(entry, cert.get("minimum_weight_words"), witness)
    for x in cert["witness_detection"]:
        if x.get("word"):
            chk = python_checks_word(entry, x["word"])
            x["word_verified"] = chk
    cert["gamma"] = gamma_block(N - k, k, d)
    cert["d_x_lower_bound"] = max(d, cert["checks"]["rm_min_distance"] - k)
    cert["verdict"] = verdict(cert)
    return cert


def python_checks_word(entry: dict, word) -> bool:
    p = entry["p"]
    pc = Q.punctured_code(space(p, entry["m"], entry["r"])[0], sorted(entry["columns"]), p)
    w = [tuple(t) for t in word]
    return bool(Q.word_is_in_dual(pc["G0"], pc["labels"], w, p)
                and np.count_nonzero(Q.word_logical_action(pc["G1"], pc["labels"], w, p)) > 0)


def verdict(cert: dict) -> dict:
    """The statements a certificate supports, each derived from stored fields."""
    c, d, p = cert["checks"], cert["d"], cert["p"]
    sp, pu = c["space"], c.get("punctured")
    ok_space = sp["rank"] == sp["dim"] and sp["pair_sums_nonzero"] == 0 and sp["triple_sums_nonzero"] == 0
    ok_rank = c["rank_on_punctures"] == cert["k"] and c.get("rank_G0") == c.get("rho") == sp["dim"] - cert["k"]
    ok_punct = pu is not None and pu["pair_violations"] == 0 and pu["triple_violations"] == 0 and pu["x_logicals_inside_dual_of_g0"]
    below = all(e["A"].get(str(w)) == 0 for e in cert["engines"] for w in range(1, min(d, cert["enumerate_to"] + 1)))
    lower = cert["engines_agree"] and below and cert["enumerate_to"] >= d - 1
    wit = c.get("witness")
    upper = wit is not None and wit["weight"] == d and wit["in_dual_of_g0"] and wit["logical_action_nonzero_entries"] > 0
    both_detect = all(x["found_weight_d_word"] for x in cert["witness_detection"]) and \
        all(x.get("word_verified", True) for x in cert["witness_detection"])
    nondeg = d < c["dual"]["min_distance"] if "dual" in c else False
    exact_count = None
    if cert["A_d_exact"]:
        mw = c.get("minimum_words")
        exact_count = bool(mw and mw["count"] * (p - 1) == cert["A_d"] and mw["all_in_dual_of_g0"]
                           and mw["all_canonical_and_distinct"] and mw["all_nontrivial_logical"]
                           and all(e["A"].get(str(d)) == cert["A_d"] for e in cert["engines"]))
    return {
        "triorthogonal_space": ok_space,
        "ranks": ok_rank,
        "punctured_triorthogonal_matrix": ok_punct,
        "no_word_below_d_both_engines": lower,
        "weight_d_logical_word_verified": upper,
        "weight_d_word_found_by_both_engines": both_detect,
        "d_below_dual_rm_distance": nondeg,
        "A_d_exact_and_consistent": exact_count,
        "distance_exact": bool(ok_space and ok_rank and ok_punct and lower and upper and both_detect and nondeg
                               and (exact_count is not False)),
    }


def load_inputs(only=None) -> list[dict]:
    entries = json.loads(INPUTS.read_text(encoding="utf-8"))["codes"]
    if only:
        missing = set(only) - {e["id"] for e in entries}
        if missing:
            raise SystemExit(f"unknown ids: {sorted(missing)}")
        entries = [e for e in entries if e["id"] in only]
    return entries


def _flat(x) -> bool:
    """A list of integers, or a list of pairs of integers: written on one line."""
    def ints(v):
        return isinstance(v, list) and all(isinstance(t, int) and not isinstance(t, bool) for t in v)
    return isinstance(x, list) and len(x) > 0 and (ints(x) or all(ints(t) and len(t) == 2 for t in x))


def compact_json(obj, level: int = 0) -> str:
    """Indented JSON in which lists of integers and lists of integer pairs stay on one line."""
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
    path.write_text(compact_json(obj) + "\n", encoding="utf-8")


def cmd_run(args) -> int:
    entries = load_inputs(args.only)
    tmp = Path(tempfile.mkdtemp(prefix="qudit-msd-"))
    try:
        bins = build(tmp)
        for e in entries:
            out = CERTS / f"{e['id']}.json"
            if out.exists() and not args.force:
                print(f"{e['id']}: certificate exists, skipped (use --force)")
                continue
            cert = certify(e, bins, args.threads, tmp, Path(args.reuse) if args.reuse else None)
            dump(out, cert)
            v = cert["verdict"]
            print(f"{e['id']}: {cert['code']} distance_exact={v['distance_exact']} A_d={cert['A_d']} "
                  f"seconds={[x['seconds'] for x in cert['engines']]}", flush=True)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return 0


def check_certificate(cert: dict, entry: dict) -> list[str]:
    """Problems found when the stored certificate is recomputed in Python."""
    bad = []
    cols = sorted(entry["columns"])
    if cert["puncture_columns_1indexed"] != cols:
        bad.append("puncture set differs from inputs.json")
    if cert["puncture_sha256"] != sha256_bytes((" ".join(map(str, cols)) + "\n").encode()):
        bad.append("puncture digest")
    p, N, k, d = cert["p"], cert["p"] ** cert["m"], len(cols), cert["d"]
    if (cert["N"], cert["k"], cert["n"], cert["code"]) != (N, k, N - k, f"[[{N - k},{k},{d}]]_{p}"):
        bad.append("parameters")
    if d != entry["d"] or cert["enumerate_to"] != entry["enumerate_to"]:
        bad.append("distance or enumeration bound differs from inputs.json")
    words = cert.get("minimum_weight_words")
    if cert["checks"] != python_checks(entry, words, cert["witness"]):
        bad.append("python checks do not reproduce")
    if cert["gamma"] != gamma_block(N - k, k, d):
        bad.append("gamma enclosure")
    if cert["verdict"] != verdict(cert):
        bad.append("verdict does not follow from the stored fields")
    if not cert["verdict"]["distance_exact"]:
        bad.append("distance not established")
    e0, e1 = cert["engines"]
    if e0["engine"] == e1["engine"]:
        bad.append("one engine listed twice")
    if (e0["A"], e0["words_sha256"], e0["result"]) != (e1["A"], e1["words_sha256"], e1["result"]) or not cert["engines_agree"]:
        bad.append("engines disagree")
    for e in cert["engines"]:
        if e["source_sha256"] != sha256_file(ENGINES[e["engine"]]):
            bad.append(f"{e['engine']} source changed since the certificate was written")
    if words is not None:
        if words != sorted_words(words):
            bad.append("word list not sorted")
        # the stored digest covers every enumerated word; with enumerate_to == d and nothing below d it is this list
        if cert["enumerate_to"] == d and e0["words_sha256"] != sha256_bytes(words_text(words).encode()):
            bad.append("word digest")
        if cert["A_d"] != len(words) * (p - 1):
            bad.append("A_d")
    for x in cert["witness_detection"]:
        if x.get("word") and not python_checks_word(entry, x["word"]):
            bad.append("a detected word does not verify")
    if cert["d_x_lower_bound"] != max(d, cert["checks"]["rm_min_distance"] - k):
        bad.append("d_X bound")
    return bad


def cmd_check(args) -> int:
    entries = load_inputs(args.only)
    failures = 0
    tmp = Path(tempfile.mkdtemp(prefix="qudit-msd-"))
    try:
        bins = build(tmp) if args.replay else None
        for e in entries:
            path = CERTS / f"{e['id']}.json"
            if not path.exists():
                print(f"{e['id']}: MISSING certificate")
                failures += 1
                continue
            cert = json.loads(path.read_text(encoding="utf-8"))
            bad = check_certificate(cert, e)
            if args.replay:
                fresh = certify(e, bins, args.threads, tmp)
                for key in ("engines_agree", "A_d", "minimum_weight_words", "checks", "verdict", "gamma"):
                    if fresh.get(key) != cert.get(key):
                        bad.append(f"replay differs in {key}")
                for a, b in zip(fresh["engines"], cert["engines"]):
                    if (a["A"], a["words_sha256"], a["result"]) != (b["A"], b["words_sha256"], b["result"]):
                        bad.append(f"replay of {a['engine']} differs")
            print(f"{e['id']}: {'ok' if not bad else 'FAIL ' + '; '.join(bad)}", flush=True)
            failures += bool(bad)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print(f"{len(entries)} certificates checked, {failures} failed")
    return 1 if failures else 0


def fault_injection(bins: dict[str, Path], tmp: Path, job: Path, w: int) -> list[dict]:
    lib = tmp / "fail_pthread.so"
    subprocess.run(["gcc", "-std=c11", "-O2", "-Wall", "-Wextra", "-Werror", "-shared", "-fPIC", str(SHIM), "-o", str(lib)], check=True)
    rows = []
    for name, binary in bins.items():
        clean = subprocess.run([str(binary), str(job), str(w), "--threads", "2"], capture_output=True, text=True)
        env = dict(os.environ, LD_PRELOAD=str(lib))
        res = subprocess.run([str(binary), str(job), str(w), "--threads", "2"], capture_output=True, text=True, env=env)
        rows.append({
            "engine": name,
            "clean_exit_status": clean.returncode,
            "clean_has_result_line": any(line.startswith("RESULT") for line in clean.stdout.splitlines()),
            "faulted_exit_status": res.returncode,
            "faulted_has_result_line": any(line.startswith("RESULT") for line in res.stdout.splitlines()),
            "faulted_reports_thread_failure": "pthread_create failed" in res.stderr,
        })
    return rows


def cmd_fault(args) -> int:
    tmp = Path(tempfile.mkdtemp(prefix="qudit-msd-"))
    try:
        bins = build(tmp)
        e = load_inputs([args.id])[0]
        job = tmp / "fault.job"
        job.write_text(job_text(e["p"], e["m"], e["r"], e["columns"]), encoding="utf-8")
        rows = fault_injection(bins, tmp, job, e["enumerate_to"])
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    ok = all(r["clean_exit_status"] == 0 and r["clean_has_result_line"] and r["faulted_exit_status"] != 0
             and not r["faulted_has_result_line"] and r["faulted_reports_thread_failure"] for r in rows)
    out = {"control": "pthread_create replaced by a function returning EAGAIN (LD_PRELOAD)", "input": args.id,
           "engines": rows, "fail_closed": ok}
    if args.write:
        doc = json.loads(CONTROLS.read_text(encoding="utf-8")) if CONTROLS.exists() else {}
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
    a.add_argument("--reuse", help="directory with saved engine outputs of long enumerations (see stored_run)")
    a = sub.add_parser("check")
    a.add_argument("--only", nargs="*")
    a.add_argument("--replay", action="store_true")
    a.add_argument("--threads", type=int, default=3)
    a = sub.add_parser("fault")
    a.add_argument("--id", default="sp-112-13-3-q5")
    a.add_argument("--write", action="store_true")
    args = ap.parse_args()
    return {"run": cmd_run, "check": cmd_check, "fault": cmd_fault}[args.cmd](args)


if __name__ == "__main__":
    raise SystemExit(main())
