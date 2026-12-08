"""Build and verify exact dual-engine certificates for Qudit MSD Phase 5.

Commands:
  uv run --python 3.12 python -O scripts/certify_qudit_msd_phase5.py --run [--only ID ...] [--threads 3]
  uv run --python 3.12 python -O scripts/certify_qudit_msd_phase5.py --check [--replay] [--only ID ...] [--threads 3]
  uv run --python 3.12 python -O scripts/certify_qudit_msd_phase5.py --fault

Offline vs. live replay verification:
  - `--check` (default): offline verification of all SHA-256 bindings (prior_art_pin.json,
    designs.json, both C11 sources, and on-disk Phase 3/4 certificates), strict JSON schema
    and exact key sets, recursive type-strict equality, and exact Python GF(p) recomputation
    of ambient/punctured triorthogonality, symmetry invariance, logical witnesses, and
    arbitrary-precision integer gamma inequalities.
  - `--check --replay`: additionally performs source-staged C11 compilation (read once,
    hash exact bytes, stage private copy, compile staged copy) and re-runs BOTH independent
    C11 UBSan engines live, requiring bit-identical canonical word digests and orbit/full certs.

Zero floating point and zero Python assert statements are used anywhere.
"""

from __future__ import annotations

import argparse
import functools
import hashlib
import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
from qc_lab.msd import qudit_rm as Q  # noqa: E402

DATA = ROOT / "data" / "qudit_msd_phase5"
PRIOR_ART_PIN = DATA / "prior_art_pin.json"
DESIGNS = DATA / "designs.json"
CERTIFICATES = DATA / "certificates.json"

ENGINES = {
    "engine_hash": ROOT / "scripts" / "qudit_msd_phase5_engine_hash.c",
    "engine_sort": ROOT / "scripts" / "qudit_msd_phase5_engine_sort.c",
}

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
NICE = ["nice", "-n", "15"]

GAMMA_THRESHOLDS: tuple[tuple[str, int, int], ...] = (
    ("gamma_lt_1", 1, 1),
    ("gamma_lt_0_96", 96, 100),
    ("gamma_lt_0_954", 954, 1000),
    ("gamma_lt_0_92", 92, 100),
    ("gamma_lt_0_90", 90, 100),
    ("gamma_lt_0_88", 88, 100),
    ("gamma_lt_0_85", 85, 100),
    ("gamma_lt_0_84", 84, 100),
    ("gamma_lt_0_83", 83, 100),
    ("gamma_lt_0_80", 80, 100),
    ("gamma_lt_0_79", 79, 100),
    ("gamma_lt_0_78", 78, 100),
    ("gamma_lt_0_76", 76, 100),
    ("gamma_lt_0_75", 75, 100),
    ("gamma_lt_0_74", 74, 100),
)

BUNDLE_KEYS = frozenset({"format", "bindings", "controls", "certificates"})
BINDINGS_KEYS = frozenset({"prior_art_pin_sha256", "designs_sha256", "engine_hash_sha256", "engine_sort_sha256"})
CONTROLS_KEYS = frozenset({"stdout_dev_full", "symmetry_tamper", "strict_reader_tamper"})
DEV_FULL_KEYS = frozenset({"engine_hash", "engine_sort", "fail_closed"})
DEV_FULL_ENGINE_KEYS = frozenset({"returncode", "has_result", "has_error_msg", "fail_closed"})
TAMPER_BLOCK_KEYS = frozenset({"cases", "all_rejected"})
TAMPER_CASE_KEYS = frozenset({"case", "engine_hash", "engine_sort", "both_rejected"})
TAMPER_ENGINE_KEYS = frozenset({"returncode", "rejected"})
CERT_KEYS = frozenset(
    {
        "format",
        "id",
        "kind",
        "p",
        "m",
        "r",
        "space_name",
        "n",
        "k",
        "d",
        "d_lower",
        "d_upper",
        "distance_exact",
        "d_X_lower",
        "A_d",
        "enumerate_to",
        "gamma",
        "exact_inequalities",
        "columns_1idx",
        "symmetry",
        "witness",
        "source",
        "expected_A_d",
        "python_checks",
        "engines",
    }
)
ENGINES_BLOCK_KEYS = frozenset({"cflags", "threads", "engine_hash", "engine_sort", "engines_agree"})
ENGINE_REC_KEYS = frozenset(
    {"source_sha256", "elapsed_ms", "header", "group", "orbit_cert", "triorth", "A", "words_count", "words_sha256"}
)
GAMMA_KEYS = frozenset({"lower", "upper", "places"})
HEADER_KEYS = frozenset({"p", "m", "r", "N", "dim", "k", "n", "rho", "max_w"})
TRIORTH_KEYS = frozenset({"pairs", "triples", "bad_pairs", "bad_triples"})
GROUP_KEYS = frozenset({"gens", "orbits", "covered"})
ORBIT_CERT_KEYS = frozenset({"max_w", "orbits", "found_canonical", "min_w", "zero_below_or_eq"})
DESIGN_BASELINE_KEYS = frozenset(
    {"id", "kind", "p", "m", "r", "columns", "enumerate_to", "require_exact", "source", "expected_A_d"}
)
DESIGN_RECORD_KEYS = frozenset(
    {"id", "kind", "p", "m", "r", "columns", "enumerate_to", "require_exact", "symmetry", "witness"}
)
SYMMETRY_KEYS = frozenset({"name", "affine_gens"})
AFFINE_GEN_KEYS = frozenset({"A", "b"})
PRIOR_ART_TOP_KEYS = frozenset({"format", "verified_on", "papers", "repositories", "local_prior_phases"})
LOCAL_PRIOR_PHASES_KEYS = frozenset({"phase1_main", "phase2", "phase3_on_disk", "phase4_on_disk"})
PRIOR_DISK_REC_KEYS = frozenset(
    {"p", "space", "n", "k", "d_lower", "d_upper", "distance_exact", "gamma_upper", "path", "sha256"}
)
HEX_LOWER = frozenset("0123456789abcdef")

# Exact recursive schema for data/qudit_msd_phase5/prior_art_pin.json (every nested key & scalar type).
_S_STR = "str"
_S_POS_INT = "pos_int"
_S_BOOL = "bool"
_S_SHA256 = "sha256"
_S_HEX40 = "hex40"
_S_HEX8 = "hex8"

_PAPER_BASE_JOURNAL = {
    "arxiv": _S_STR,
    "journal": _S_STR,
    "title": _S_STR,
    "authors": _S_STR,
    "published": _S_STR,
    "relevance": _S_STR,
}
_PAPER_BASE_ARXIV = {
    "arxiv": _S_STR,
    "title": _S_STR,
    "authors": _S_STR,
    "published": _S_STR,
    "relevance": _S_STR,
}
_SP_T3_ENTRY = {"space": _S_STR, "n": _S_POS_INT, "k": _S_POS_INT, "d": _S_POS_INT, "A_d": _S_POS_INT, "gamma_printed": _S_STR}
_HL_SIMPLE = {"space": _S_STR, "n": _S_POS_INT, "k": _S_POS_INT, "d": _S_POS_INT, "gamma_printed": _S_STR}
_LOCAL_SUMMARY = {"id": _S_STR, "space": _S_STR, "n": _S_POS_INT, "k": _S_POS_INT, "d": _S_POS_INT, "gamma_upper": _S_STR}

PRIOR_ART_SCHEMA: dict = {
    "format": _S_STR,
    "verified_on": _S_STR,
    "papers": {
        "campbell_anwar_browne_2012": _PAPER_BASE_JOURNAL,
        "krishna_tillich_2019": _PAPER_BASE_JOURNAL,
        "prakash_2020": _PAPER_BASE_JOURNAL,
        "prakash_saha_2025": {
            "arxiv": _S_STR,
            "journal": _S_STR,
            "title": _S_STR,
            "authors": _S_STR,
            "published": _S_STR,
            "family": _S_STR,
        },
        "golowich_guruswami_2024": _PAPER_BASE_ARXIV,
        "saha_prakash_2025": {
            "arxiv": _S_STR,
            "journal": _S_STR,
            "title": _S_STR,
            "authors": _S_STR,
            "published": _S_STR,
            "definition_1": _S_STR,
            "distance_convention": _S_STR,
            "table_3_best": {"p3": _SP_T3_ENTRY, "p5": _SP_T3_ENTRY},
            "analytic_manhattan_crossovers": {
                "p3_table2": {"n": _S_POS_INT, "k": _S_POS_INT, "d": _S_POS_INT},
                "p7_sample_m4": {"n": _S_POS_INT, "k": _S_POS_INT, "d": _S_POS_INT, "gamma_printed": _S_STR},
                "p7_sub1_table2_m13": {
                    "theorem": _S_STR,
                    "m": _S_POS_INT,
                    "w": _S_POS_INT,
                    "n": _S_POS_INT,
                    "k": _S_POS_INT,
                    "d": _S_POS_INT,
                    "d_times_k": _S_POS_INT,
                    "gamma_lower": _S_STR,
                    "gamma_upper": _S_STR,
                },
                "p11_sub1_crossover": {"n_approx": _S_POS_INT, "gamma_printed": _S_STR},
                "p17_sub1_crossover": {
                    "n": _S_POS_INT,
                    "k": _S_POS_INT,
                    "d": _S_POS_INT,
                    "gamma_lower": _S_STR,
                    "gamma_upper": _S_STR,
                },
                "p19_sub1_crossover": {"n_approx": _S_POS_INT, "gamma_printed": _S_STR},
            },
        },
        "cervia_et_al_2025": _PAPER_BASE_ARXIV,
        "prakash_ramya_2026": _PAPER_BASE_ARXIV,
        "prakash_2026": _PAPER_BASE_ARXIV,
    },
    "repositories": {
        "hlammiv_qudit_msd_search": {
            "name": _S_STR,
            "url": _S_STR,
            "commit": _S_HEX40,
            "commit_date": _S_STR,
            "best_published_records": {
                "p3_unit": _HL_SIMPLE,
                "p5_unit": _HL_SIMPLE,
                "p7_m3_unit": _HL_SIMPLE,
                "p7_m4_unit": _HL_SIMPLE,
                "p7_m4_weighted_multispecies": {
                    "space": _S_STR,
                    "n": _S_POS_INT,
                    "k": _S_POS_INT,
                    "d": _S_POS_INT,
                    "gamma_printed": _S_STR,
                    "raw_U_only_exponent": _S_STR,
                    "note": _S_STR,
                },
                "p11_m2_unit": _HL_SIMPLE,
                "p11_m4_levelset_unit": {
                    "space": _S_STR,
                    "n": _S_POS_INT,
                    "k": _S_POS_INT,
                    "d": _S_POS_INT,
                    "gamma_lower": _S_STR,
                    "gamma_upper": _S_STR,
                    "note": _S_STR,
                },
                "p13_m2_unit": _HL_SIMPLE,
                "p13_m4_levelset_unit": {
                    "space": _S_STR,
                    "n": _S_POS_INT,
                    "k": _S_POS_INT,
                    "d_lower": _S_POS_INT,
                    "d_upper": _S_POS_INT,
                    "gamma_lower": _S_STR,
                    "gamma_upper": _S_STR,
                    "note": _S_STR,
                },
                "p17_m2_unit": {
                    "space": _S_STR,
                    "n": _S_POS_INT,
                    "k": _S_POS_INT,
                    "d": _S_POS_INT,
                    "A_d": _S_POS_INT,
                    "gamma_lower": _S_STR,
                    "gamma_upper": _S_STR,
                    "note": _S_STR,
                },
                "p17_m4_levelset_unit": {
                    "space": _S_STR,
                    "n": _S_POS_INT,
                    "k": _S_POS_INT,
                    "d_lower": _S_POS_INT,
                    "gamma_lower": _S_STR,
                    "gamma_upper": _S_STR,
                    "note": _S_STR,
                },
                "p19_m2_unit": {
                    "space": _S_STR,
                    "n": _S_POS_INT,
                    "k": _S_POS_INT,
                    "d": _S_POS_INT,
                    "gamma_lower": _S_STR,
                    "gamma_upper": _S_STR,
                    "note": _S_STR,
                },
                "p19_m4_levelset_unit": {
                    "space": _S_STR,
                    "n": _S_POS_INT,
                    "k": _S_POS_INT,
                    "d_lower": _S_POS_INT,
                    "gamma_lower": _S_STR,
                    "gamma_upper": _S_STR,
                    "note": _S_STR,
                },
            },
        }
    },
    "local_prior_phases": {
        "phase1_main": {"commit": _S_HEX8, "p5_best": _LOCAL_SUMMARY},
        "phase2": {"p5_best": _LOCAL_SUMMARY, "p11_best": _LOCAL_SUMMARY, "p13_best": _LOCAL_SUMMARY},
        "phase3_on_disk": {
            "q3-5699-862-7": {
                "path": _S_STR, "sha256": _S_SHA256, "p": _S_POS_INT, "space": _S_STR,
                "n": _S_POS_INT, "k": _S_POS_INT, "d_lower": _S_POS_INT, "d_upper": _S_POS_INT,
                "distance_exact": _S_BOOL, "gamma_upper": _S_STR,
            },
            "q5-532-93-8": {
                "path": _S_STR, "sha256": _S_SHA256, "p": _S_POS_INT, "space": _S_STR,
                "n": _S_POS_INT, "k": _S_POS_INT, "d_lower": _S_POS_INT, "d_upper": _S_POS_INT,
                "distance_exact": _S_BOOL, "gamma_upper": _S_STR,
            },
            "q7-2100-301-6": {
                "path": _S_STR, "sha256": _S_SHA256, "p": _S_POS_INT, "space": _S_STR,
                "n": _S_POS_INT, "k": _S_POS_INT, "d_lower": _S_POS_INT, "d_upper": _S_POS_INT,
                "distance_exact": _S_BOOL, "gamma_upper": _S_STR,
            },
        },
        "phase4_on_disk": {
            "q5-531-94-8": {
                "path": _S_STR, "sha256": _S_SHA256, "p": _S_POS_INT, "space": _S_STR,
                "n": _S_POS_INT, "k": _S_POS_INT, "d_lower": _S_POS_INT, "d_upper": _S_POS_INT,
                "distance_exact": _S_BOOL, "gamma_upper": _S_STR,
            },
            "q7-2100-301-7": {
                "path": _S_STR, "sha256": _S_SHA256, "p": _S_POS_INT, "space": _S_STR,
                "n": _S_POS_INT, "k": _S_POS_INT, "d_lower": _S_POS_INT, "d_upper": _S_POS_INT,
                "distance_exact": _S_BOOL, "gamma_upper": _S_STR,
            },
            "q11-1127-204-6": {
                "path": _S_STR, "sha256": _S_SHA256, "p": _S_POS_INT, "space": _S_STR,
                "n": _S_POS_INT, "k": _S_POS_INT, "d_lower": _S_POS_INT, "d_upper": _S_POS_INT,
                "distance_exact": _S_BOOL, "gamma_upper": _S_STR,
            },
            "q13-1860-337-6": {
                "path": _S_STR, "sha256": _S_SHA256, "p": _S_POS_INT, "space": _S_STR,
                "n": _S_POS_INT, "k": _S_POS_INT, "d_lower": _S_POS_INT, "d_upper": _S_POS_INT,
                "distance_exact": _S_BOOL, "gamma_upper": _S_STR,
            },
        },
    },
}


def _is_hex_len(val: object, n: int) -> bool:
    return isinstance(val, str) and len(val) == n and all(ch in HEX_LOWER for ch in val)


def _validate_exact_schema(obj: object, schema: object, ctx: str) -> None:
    if isinstance(schema, dict):
        _require_exact_keys(obj, frozenset(schema.keys()), ctx)
        for k, sub in schema.items():
            _validate_exact_schema(obj[k], sub, f"{ctx}.{k}")
    elif schema == _S_STR:
        _require(isinstance(obj, str) and len(obj) > 0, f"{ctx}: expected non-empty str")
    elif schema == _S_POS_INT:
        _require(_is_int(obj) and obj >= 1, f"{ctx}: expected strict positive int")
    elif schema == _S_BOOL:
        _require(isinstance(obj, bool), f"{ctx}: expected bool")
    elif schema == _S_SHA256:
        _require(_is_hex_len(obj, 64), f"{ctx}: expected 64-char lowercase hex sha256")
    elif schema == _S_HEX40:
        _require(_is_hex_len(obj, 40), f"{ctx}: expected 40-char lowercase hex commit")
    elif schema == _S_HEX8:
        _require(_is_hex_len(obj, 8), f"{ctx}: expected 8-char lowercase hex commit")
    else:
        raise ValueError(f"{ctx}: unknown schema spec {schema!r}")
EXPECTED_SYMMETRY_CASES = ("broken_S_invariance", "singular_affine_matrix")
EXPECTED_READER_CASES = ("cr_byte", "trailing_junk")


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def _is_int(val: object) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _is_sha256_hex(val: object) -> bool:
    return isinstance(val, str) and len(val) == 64 and all(ch in HEX_LOWER for ch in val)


def _validate_design_entry(entry: object) -> None:
    _require(isinstance(entry, dict), "design entry must be a dict")
    cid = entry.get("id")
    _require(isinstance(cid, str) and len(cid) > 0, "design entry id must be a non-empty string")
    kind = entry.get("kind")
    if strict_json_equal(kind, "baseline"):
        _require_exact_keys(entry, DESIGN_BASELINE_KEYS, f"design({cid})")
        _require(isinstance(entry["source"], str) and len(entry["source"]) > 0, f"{cid}: source must be non-empty str")
        exp_ad = entry["expected_A_d"]
        _require(exp_ad is None or (_is_int(exp_ad) and exp_ad >= 0), f"{cid}: expected_A_d must be None or non-negative int")
    elif strict_json_equal(kind, "record"):
        _require_exact_keys(entry, DESIGN_RECORD_KEYS, f"design({cid})")
    else:
        raise ValueError(f"{cid}: unsupported design kind {kind!r}")

    p = entry["p"]
    m = entry["m"]
    r = entry["r"]
    enum_to = entry["enumerate_to"]
    req_exact = entry["require_exact"]
    _require(_is_int(p) and p >= 3, f"{cid}: p must be strict int >= 3")
    _require(_is_int(m) and m >= 1, f"{cid}: m must be strict int >= 1")
    _require(_is_int(r) and 1 <= r < m * (p - 1), f"{cid}: r must be strict int in 1..m(p-1)-1")
    _require(_is_int(enum_to) and 1 <= enum_to <= 7, f"{cid}: enumerate_to must be strict int in 1..7")
    _require(isinstance(req_exact, bool), f"{cid}: require_exact must be bool")

    N = p ** m
    cols = entry["columns"]
    _require(isinstance(cols, list) and len(cols) > 0, f"{cid}: columns must be a non-empty list")
    seen_cols: set[int] = set()
    for c in cols:
        _require(_is_int(c) and 1 <= c <= N, f"{cid}: invalid column index {c!r}")
        _require(c not in seen_cols, f"{cid}: duplicate column index {c}")
        seen_cols.add(c)

    if strict_json_equal(kind, "record"):
        sym = entry["symmetry"]
        if sym is not None:
            _require_exact_keys(sym, SYMMETRY_KEYS, f"design({cid}).symmetry")
            _require(isinstance(sym["name"], str) and len(sym["name"]) > 0, f"{cid}: symmetry.name must be non-empty str")
            gens = sym["affine_gens"]
            _require(isinstance(gens, list) and len(gens) > 0, f"{cid}: symmetry.affine_gens must be non-empty list")
            for gi, g in enumerate(gens):
                _require_exact_keys(g, AFFINE_GEN_KEYS, f"design({cid}).symmetry.affine_gens[{gi}]")
                A = g["A"]
                b = g["b"]
                _require(isinstance(A, list) and len(A) == m, f"{cid}: affine_gens[{gi}].A must have {m} rows")
                for row in A:
                    _require(isinstance(row, list) and len(row) == m, f"{cid}: affine_gens[{gi}].A row length != {m}")
                    for val in row:
                        _require(_is_int(val) and 0 <= val < p, f"{cid}: affine_gens[{gi}].A entry must be strict int mod p")
                _require(isinstance(b, list) and len(b) == m, f"{cid}: affine_gens[{gi}].b length != {m}")
                for val in b:
                    _require(_is_int(val) and 0 <= val < p, f"{cid}: affine_gens[{gi}].b entry must be strict int mod p")

        wit = entry["witness"]
        if wit is not None:
            _require(isinstance(wit, list) and len(wit) > 0, f"{cid}: witness must be a non-empty list")
            seen_wcols: set[int] = set()
            for pair in wit:
                _require(isinstance(pair, list) and len(pair) == 2, f"{cid}: witness term must be [col, val]")
                wc, wv = pair
                _require(_is_int(wc) and 1 <= wc <= N, f"{cid}: invalid witness column {wc!r}")
                _require(_is_int(wv) and 1 <= wv < p, f"{cid}: invalid witness coeff {wv!r}")
                _require(wc not in seen_wcols, f"{cid}: duplicate witness column {wc}")
                seen_wcols.add(wc)


def _strip_replay_volatile(cert: dict) -> dict:
    """Copy a certificate stripping only non-deterministic runtime timing/thread metadata."""
    out = dict(cert)
    engs = dict(cert["engines"])
    engs.pop("threads", None)
    for ename in ("engine_hash", "engine_sort"):
        erec = dict(engs[ename])
        erec.pop("elapsed_ms", None)
        engs[ename] = erec
    out["engines"] = engs
    return out


def _require_exact_keys(obj: object, expected: frozenset[str], ctx: str) -> None:
    _require(isinstance(obj, dict), f"{ctx}: expected dict")
    got = frozenset(obj.keys())
    if got != expected:
        extra = sorted(got - expected)
        missing = sorted(expected - got)
        raise ValueError(f"{ctx}: exact key set mismatch (missing={missing}, extra={extra})")


def strict_json_equal(a: object, b: object) -> bool:
    """Recursive type-strict JSON equality (never equates True == 1 or False == 0)."""
    if type(a) is not type(b):
        return False
    if isinstance(a, dict):
        if len(a) != len(b):
            return False
        for k, v in a.items():
            if k not in b or not strict_json_equal(v, b[k]):
                return False
        return True
    if isinstance(a, list):
        if len(a) != len(b):
            return False
        return all(strict_json_equal(x, y) for x, y in zip(a, b))
    return a == b


strict_type_eq = strict_json_equal


def reject_floats(obj: object, ctx: str = "root") -> None:
    if isinstance(obj, float):
        raise ValueError(f"float value forbidden in Phase 5 JSON at {ctx}: {obj!r}")
    if isinstance(obj, dict):
        for k, v in obj.items():
            reject_floats(v, f"{ctx}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            reject_floats(v, f"{ctx}[{i}]")


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path: Path) -> str:
    _require(path.is_file() and not path.is_symlink(), f"regular non-symlink file required: {path}")
    return sha256_bytes(path.read_bytes())


def load_strict_json(path: Path) -> object:
    _require(path.is_file() and not path.is_symlink(), f"regular non-symlink JSON file required: {path}")
    raw = path.read_bytes()
    if b"\r" in raw:
        raise ValueError(f"CR byte in JSON file: {path}")

    def _no_dups(pairs: list[tuple[str, object]]) -> dict[str, object]:
        out: dict[str, object] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"duplicate JSON key {k!r} in {path}")
            out[k] = v
        return out

    def _no_const(tok: str) -> None:
        raise ValueError(f"non-standard JSON constant {tok!r} in {path}")

    parsed = json.loads(raw.decode("utf-8"), object_pairs_hook=_no_dups, parse_constant=_no_const)
    reject_floats(parsed, path.name)
    return parsed


def dump_strict_json(path: Path, obj: object) -> None:
    reject_floats(obj, path.name)
    text = json.dumps(obj, indent=1, sort_keys=False) + "\n"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(text.encode("utf-8"))


def load_designs() -> list[dict]:
    data = load_strict_json(DESIGNS)
    _require(isinstance(data, dict) and strict_json_equal(data.get("format"), "qudit-msd-phase5-designs 1"), "bad designs.json format")
    _require_exact_keys(data, frozenset({"format", "entries"}), "designs.json")
    entries = data.get("entries")
    _require(isinstance(entries, list) and len(entries) > 0, "designs.json entries must be a non-empty list")
    seen_ids: set[str] = set()
    for e in entries:
        _validate_design_entry(e)
        _require(e["id"] not in seen_ids, f"duplicate design id {e['id']!r}")
        seen_ids.add(e["id"])
    return entries


def verify_prior_art_pin() -> dict:
    pin = load_strict_json(PRIOR_ART_PIN)
    _require(isinstance(pin, dict) and strict_json_equal(pin.get("format"), "qudit-msd-phase5-prior-art 1"), "bad prior_art_pin format")
    _validate_exact_schema(pin, PRIOR_ART_SCHEMA, "prior_art_pin.json")
    local = pin["local_prior_phases"]
    for phase_key in ("phase3_on_disk", "phase4_on_disk"):
        block = local[phase_key]
        for cid, rec in block.items():
            _require(rec["p"] >= 3, f"{cid}: p < 3")
            _require(rec["d_upper"] >= rec["d_lower"], f"{cid}: d_upper < d_lower")
            _require(
                strict_json_equal(rec["distance_exact"], strict_json_equal(rec["d_lower"], rec["d_upper"])),
                f"{cid}: distance_exact mismatch",
            )
            rel = rec["path"]
            exp_sha = rec["sha256"]
            target = ROOT / rel
            _require(target.is_file() and not target.is_symlink(), f"on-disk prior cert missing: {rel}")
            got_sha = sha256_file(target)
            _require(strict_json_equal(got_sha, exp_sha), f"on-disk prior cert SHA-256 mismatch for {rel}: {got_sha} != {exp_sha}")
    return pin


def build_engines_staged(
    outdir: Path,
    extra_cflags: tuple[str, ...] = (),
    expected_shas: dict[str, str] | None = None,
) -> tuple[dict[str, Path], dict[str, str]]:
    """Source-staged compilation eliminating compile-time TOCTOU:

    Reads each C11 source into memory once via read_bytes(), hashes those exact bytes,
    checks expected_shas if supplied, stages a private copy inside outdir, and compiles
    ONLY the staged copy.
    """
    outdir.mkdir(parents=True, exist_ok=True)
    bins: dict[str, Path] = {}
    shas: dict[str, str] = {}
    for name, src in ENGINES.items():
        _require(src.is_file() and not src.is_symlink(), f"engine source must be a regular non-symlink file: {src}")
        src_bytes = src.read_bytes()
        src_sha = sha256_bytes(src_bytes)
        if expected_shas is not None and name in expected_shas:
            _require(
                strict_json_equal(src_sha, expected_shas[name]),
                f"{name}: staged source SHA-256 mismatch: {src_sha} != {expected_shas[name]}",
            )
        staged_c = outdir / f"{name}.staged.c"
        staged_c.write_bytes(src_bytes)
        out = outdir / name
        subprocess.run(["gcc", *CFLAGS, *extra_cflags, str(staged_c), "-o", str(out)], check=True)
        bins[name] = out
        shas[name] = src_sha
    return bins, shas


def build_engines(outdir: Path, extra_cflags: tuple[str, ...] = ()) -> dict[str, Path]:
    bins, _ = build_engines_staged(outdir, extra_cflags=extra_cflags)
    return bins


def job_text(entry: dict) -> str:
    p, m, r = entry["p"], entry["m"], entry["r"]
    _require(_is_int(p) and _is_int(m) and _is_int(r), "job_text requires strict int p, m, r")
    _require(isinstance(entry["columns"], list) and all(_is_int(c) for c in entry["columns"]), "job_text requires strict int columns")
    cols = sorted(entry["columns"])
    lines = [f"RM {p} {m} {r}", f"S {len(cols)} " + " ".join(map(str, cols))]
    sym = entry.get("symmetry")
    if sym:
        gens = sym["affine_gens"]
        lines.append(f"G {len(gens)}")
        for g in gens:
            A_flat = [x % p for row in g["A"] for x in row]
            b_vec = [x % p for x in g["b"]]
            _require(all(_is_int(x) for row in g["A"] for x in row) and all(_is_int(x) for x in g["b"]), "job_text requires strict int affine_gens")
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
    t0 = time.monotonic_ns()
    cmd = [*NICE, str(binary), str(job), str(w), "--threads", str(threads), *extra]
    res = subprocess.run(cmd, capture_output=True, text=True)
    elapsed_ms = (time.monotonic_ns() - t0) // 1_000_000
    if res.returncode != 0:
        raise RuntimeError(f"{binary.name} failed (rc={res.returncode}): {res.stderr[-400:]}")
    out = parse_engine_stdout(res.stdout)
    out["elapsed_ms"] = int(elapsed_ms)
    if out["result"] != "ok":
        raise RuntimeError(f"{binary.name} did not print RESULT ok")
    return out


def exact_gamma_lt_rational(n: int, k: int, d: int, num: int, den: int) -> bool:
    """Exact integer proof: ln(n/k)/ln(d) < num/den  <==>  n^den < d^num * k^den."""
    _require(n > k > 0 and d >= 2 and num > 0 and den > 0, "invalid gamma inequality parameters")
    return (n**den) < (d**num) * (k**den)


def compute_exact_inequalities(n: int, k: int, d: int) -> dict[str, bool]:
    return {name: exact_gamma_lt_rational(n, k, d, num, den) for name, num, den in GAMMA_THRESHOLDS}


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
    _require(bool(np.array_equal(M[:k, :k], np.eye(k, dtype=np.int16))), "unit-charge G1|_S != I_k")
    _require(bool(not np.any(M[k:, :k])), "shortened G0|_S != 0")
    return {
        "G1": M[:k, k:].astype(np.int64),
        "G0": M[k:, k:].astype(np.int64),
        "keep": keep,
        "labels": keep + 1,
    }


@functools.lru_cache(maxsize=None)
def cached_space(p: int, m: int, r: int):
    H = Q.rm_generator(p, m, r)
    rk = _fast_rank_mod_p(H, p)
    defects = Q.space_triorthogonality_defects(H, p)
    return H, rk, defects


def verify_symmetry_python(entry: dict, G0: np.ndarray, keep: np.ndarray) -> dict | None:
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
    _require(len(piv) == G0.shape[0], "G0 is rank-deficient")

    gen_perms_k: list[list[int]] = []
    for g in sym["affine_gens"]:
        A = np.array(g["A"], dtype=np.int64) % p
        b = np.array(g["b"], dtype=np.int64) % p
        perm = (((X @ A.T + b) % p) @ pows).astype(np.int64).tolist()
        _require(len(set(perm)) == N, "generator is not a bijection")
        _require(all(perm[s] in S_set for s in S_set), "generator does not preserve S")
        pk = [full_to_k[perm[c]] for c in keep_list]
        _require(len(set(pk)) == n, "generator does not preserve K")
        G0_perm = np.zeros_like(G0)
        G0_perm[:, pk] = G0
        rem = G0_perm.copy()
        for pr, pc in enumerate(piv):
            f = rem[:, pc].copy()
            if np.any(f):
                rem = (rem - np.outer(f, R0[pr])) % p
        _require(not np.any(rem), "generator does NOT preserve rowspace(G0)")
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
    scalar_free = True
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
                c0 = int(nA[0, 0])
                if c0 != 1 and np.array_equal(nA, (c0 * id_A) % p):
                    scalar_free = False
                _require(len(seen_grp) <= 100000, "group order exceeds 100000 limit")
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
    _require(sum(orbit_sizes) == n, "orbit partition does not cover K")
    orbit_sizes.sort(reverse=True)
    return {
        "name": sym["name"],
        "num_generators": len(mat_gens),
        "group_order": group_order,
        "scalar_free": scalar_free,
        "orbits_on_K": len(orbit_sizes),
        "covered_K": sum(orbit_sizes),
        "largest_orbit_on_K": orbit_sizes[0],
        "smallest_orbit_on_K": orbit_sizes[-1],
        "rowspace_G0_invariant": True,
        "S_invariant": True,
        "K_invariant": True,
    }


def verify_word(G0: np.ndarray, G1: np.ndarray, labels: np.ndarray, word, p: int) -> dict:
    _require(isinstance(word, list) and len(word) > 0, "witness must be a non-empty list")
    w: list[tuple[int, int]] = []
    for pair in word:
        _require(isinstance(pair, list) and len(pair) == 2, "witness entry must be [col, val]")
        _require(_is_int(pair[0]) and _is_int(pair[1]), "witness col/val must be strict ints")
        w.append((pair[0], pair[1]))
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
    _require(pc is not None, f"{entry['id']}: rank-deficient puncture set")
    G1, G0, keep, labels = pc["G1"], pc["G0"], pc["keep"], pc["labels"]
    rho = int(G0.shape[0])
    n = int(G0.shape[1])
    _require(rk_h == dim and rho == dim - k and n == N - k, "dimension mismatch")
    rk_g0 = _fast_rank_mod_p(G0, p)
    _require(rk_g0 == rho, "G0 rank deficient")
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
        "unit_charge": True,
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


def certify_entry(
    entry: dict,
    bins: dict[str, Path],
    threads: int,
    tmpdir: Path,
    src_shas: dict[str, str] | None = None,
) -> dict:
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

    _require(strict_json_equal(e1["header"], e2["header"]), f"{cid}: engine header mismatch")
    _require(strict_json_equal(e1["triorth"], e2["triorth"]), f"{cid}: triorth mismatch")
    _require(
        e1["triorth"] is not None
        and strict_json_equal(e1["triorth"].get("bad_pairs"), 0)
        and strict_json_equal(e1["triorth"].get("bad_triples"), 0),
        f"{cid}: C engine reported triorth violations",
    )

    w1 = sorted_words(e1["words"])
    w2 = sorted_words(e2["words"])
    d1 = words_digest(w1)
    d2 = words_digest(w2)

    if is_sym:
        _require(strict_json_equal(e1["group"], e2["group"]), f"{cid}: group mismatch")
        _require(strict_json_equal(e1["orbit_cert"], e2["orbit_cert"]), f"{cid}: orbit_cert mismatch")
        _require(strict_json_equal(w1, w2) and strict_json_equal(d1, d2), f"{cid}: orbit-reduced canonical word list mismatch")
    else:
        _require(
            strict_json_equal(e1["A"], e2["A"]) and strict_json_equal(w1, w2) and strict_json_equal(d1, d2),
            f"{cid}: full-enumeration mismatch",
        )

    d_lower = enum_to + 1 if len(w1) == 0 else min(len(w) for w in w1)
    witness = entry.get("witness")
    if witness is None and len(w1) > 0:
        witness = [w for w in w1 if len(w) == d_lower][0]
    _require(witness is not None, f"{cid}: missing attaining logical witness")
    d_upper = len(witness)
    distance_exact = d_lower == d_upper
    if entry.get("require_exact", True):
        _require(distance_exact, f"{cid}: expected exact distance, got {d_lower} <= d <= {d_upper}")
    d_cert = d_lower

    min_words = [w for w in w1 if len(w) == d_cert] if (len(w1) > 0 and d_cert <= enum_to) else None
    py = python_checks(entry, witness, min_words)

    _require(
        strict_json_equal(py["space"].get("pair_sums_nonzero"), 0)
        and strict_json_equal(py["space"].get("triple_sums_nonzero"), 0),
        f"{cid}: space triorth failed",
    )
    _require(
        strict_json_equal(py["punctured_triorthogonality"].get("pair_violations"), 0)
        and strict_json_equal(py["punctured_triorthogonality"].get("triple_violations"), 0),
        f"{cid}: punctured triorth failed",
    )
    _require(
        py["witness_check"]["is_nontrivial_logical"] is True and py["witness_check"]["canonical"] is True,
        f"{cid}: witness invalid",
    )
    _require(d_upper < py["dual"]["min_distance"], f"{cid}: witness weight >= d(dual)")

    gamma = Q.gamma_enclosure(n, k, d_cert, places=12)
    exact_ineq = compute_exact_inequalities(n, k, d_cert)
    d_x_lower = max(d_cert, py["rm_min_distance"] - k)
    A_d = None if is_sym or d_cert > enum_to else int(e1["A"][d_cert])

    if entry.get("expected_A_d") is not None:
        _require(strict_json_equal(A_d, int(entry["expected_A_d"])), f"{cid}: expected A_d={entry['expected_A_d']}, got {A_d}")

    eh_sha = src_shas["engine_hash"] if src_shas else sha256_file(ENGINES["engine_hash"])
    es_sha = src_shas["engine_sort"] if src_shas else sha256_file(ENGINES["engine_sort"])

    return {
        "format": "qudit-msd-phase5-certificate 1",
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
            "cflags": list(CFLAGS),
            "threads": threads,
            "engine_hash": {
                "source_sha256": eh_sha,
                "elapsed_ms": e1["elapsed_ms"],
                "header": e1["header"],
                "group": e1["group"],
                "orbit_cert": e1["orbit_cert"],
                "triorth": e1["triorth"],
                "A": {str(wk): wv for wk, wv in e1["A"].items()},
                "words_count": len(w1),
                "words_sha256": d1,
            },
            "engine_sort": {
                "source_sha256": es_sha,
                "elapsed_ms": e2["elapsed_ms"],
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


def run_fault_checks(bins: dict[str, Path] | None = None, tmpdir: Path | None = None) -> dict:
    with tempfile.TemporaryDirectory(prefix="p5_fault_", dir="/var/tmp") as td_str:
        td = Path(td_str) if tmpdir is None else tmpdir
        td.mkdir(parents=True, exist_ok=True)
        if bins is None:
            bins, _ = build_engines_staged(td / "bins")

        # 1. /dev/full stdout write-error check (both engines must return rc == 4)
        devfull_job = td / "devfull.job"
        devfull_job.write_text("MAT 19 2 3\n1 0 1\n0 1 1\n", encoding="utf-8")
        devfull_res: dict[str, object] = {}
        devfull_ok = True
        _require(Path("/dev/full").exists(), "/dev/full is required for stdout error control")
        for name, b in bins.items():
            with open("/dev/full", "wb") as df:
                r = subprocess.run([str(b), str(devfull_job), "3"], stdout=df, stderr=subprocess.PIPE, text=True)
            has_err = "stdout write error" in r.stderr
            ok = (r.returncode == 4) and has_err
            devfull_res[name] = {
                "returncode": int(r.returncode),
                "has_result": False,
                "has_error_msg": has_err,
                "fail_closed": ok,
            }
            if not ok:
                devfull_ok = False
        devfull_res["fail_closed"] = devfull_ok

        # 2. Symmetry tamper controls (broken S-invariance + singular matrix)
        s5 = [1, 2, 6, 12, 26, 28, 56]
        tamper_cases = [
            (
                "broken_S_invariance",
                f"RM 5 3 3\nS {len(s5)} " + " ".join(map(str, s5)) + "\nG 1\nAFF 1 0 0 0 1 0 0 0 1 1 0 0\n",
            ),
            (
                "singular_affine_matrix",
                f"RM 5 3 3\nS {len(s5)} " + " ".join(map(str, s5)) + "\nG 1\nAFF 0 0 0 0 1 0 0 0 1 0 0 0\n",
            ),
        ]
        tamper_out = []
        all_sym_rejected = True
        for label, body in tamper_cases:
            jf = td / f"tamper_{label}.job"
            jf.write_text(body, encoding="utf-8")
            rec: dict[str, object] = {"case": label}
            both = True
            for name, b in bins.items():
                r = subprocess.run([str(b), str(jf), "4", "--threads", "2"], capture_output=True, text=True)
                rej = (r.returncode != 0) and ("RESULT" not in r.stdout)
                rec[name] = {"returncode": int(r.returncode), "rejected": rej}
                if not rej:
                    both = False
            rec["both_rejected"] = both
            if not both:
                all_sym_rejected = False
            tamper_out.append(rec)

        # 3. Strict input token reader rejections (CR byte + trailing junk -> rc == 2)
        reader_cases = [
            ("cr_byte", b"MAT 17 1 1\r\n0\r\n"),
            ("trailing_junk", b"MAT 17 1 1\n0\nEXTRA_TOKEN\n"),
        ]
        reader_out = []
        all_reader_rejected = True
        for label, payload in reader_cases:
            jf = td / f"reader_{label}.job"
            jf.write_bytes(payload)
            rec_r: dict[str, object] = {"case": label}
            both_r = True
            for name, b in bins.items():
                r = subprocess.run([str(b), str(jf), "1"], capture_output=True, text=True)
                rej = (r.returncode == 2) and ("RESULT" not in r.stdout)
                rec_r[name] = {"returncode": int(r.returncode), "rejected": rej}
                if not rej:
                    both_r = False
            rec_r["both_rejected"] = both_r
            if not both_r:
                all_reader_rejected = False
            reader_out.append(rec_r)

        return {
            "stdout_dev_full": devfull_res,
            "symmetry_tamper": {"cases": tamper_out, "all_rejected": all_sym_rejected},
            "strict_reader_tamper": {"cases": reader_out, "all_rejected": all_reader_rejected},
        }


def verify_controls(controls: object) -> None:
    _require_exact_keys(controls, CONTROLS_KEYS, "controls")
    assert_ctrl = controls if isinstance(controls, dict) else {}

    df = assert_ctrl["stdout_dev_full"]
    _require_exact_keys(df, DEV_FULL_KEYS, "controls.stdout_dev_full")
    _require(strict_json_equal(df["fail_closed"], True), "stdout_dev_full.fail_closed must be True")
    for ename in ("engine_hash", "engine_sort"):
        er = df[ename]
        _require_exact_keys(er, DEV_FULL_ENGINE_KEYS, f"controls.stdout_dev_full.{ename}")
        _require(strict_json_equal(er["returncode"], 4), f"stdout_dev_full.{ename}.returncode must be 4")
        _require(strict_json_equal(er["has_result"], False), f"stdout_dev_full.{ename}.has_result must be False")
        _require(strict_json_equal(er["has_error_msg"], True), f"stdout_dev_full.{ename}.has_error_msg must be True")
        _require(strict_json_equal(er["fail_closed"], True), f"stdout_dev_full.{ename}.fail_closed must be True")

    for block_name, exp_cases, exact_rc in (
        ("symmetry_tamper", EXPECTED_SYMMETRY_CASES, None),
        ("strict_reader_tamper", EXPECTED_READER_CASES, 2),
    ):
        blk = assert_ctrl[block_name]
        _require_exact_keys(blk, TAMPER_BLOCK_KEYS, f"controls.{block_name}")
        _require(strict_json_equal(blk["all_rejected"], True), f"{block_name}.all_rejected must be True")
        cases = blk["cases"]
        _require(isinstance(cases, list) and len(cases) == len(exp_cases), f"{block_name}.cases length mismatch")
        for idx, (rec, exp_label) in enumerate(zip(cases, exp_cases)):
            _require_exact_keys(rec, TAMPER_CASE_KEYS, f"controls.{block_name}.cases[{idx}]")
            _require(strict_json_equal(rec["case"], exp_label), f"{block_name}.cases[{idx}].case mismatch")
            _require(strict_json_equal(rec["both_rejected"], True), f"{block_name}.cases[{idx}].both_rejected not True")
            for ename in ("engine_hash", "engine_sort"):
                er = rec[ename]
                _require_exact_keys(er, TAMPER_ENGINE_KEYS, f"controls.{block_name}.cases[{idx}].{ename}")
                rc = er["returncode"]
                _require(_is_int(rc) and rc > 0, f"{block_name}.{exp_label}.{ename} rc must be positive int")
                if exact_rc is not None:
                    _require(strict_json_equal(rc, exact_rc), f"{block_name}.{exp_label}.{ename} rc must be {exact_rc}")
                _require(strict_json_equal(er["rejected"], True), f"{block_name}.{exp_label}.{ename} rejected not True")


def verify_certificate_record(cert: dict, entry: dict) -> None:
    _validate_design_entry(entry)
    _require_exact_keys(cert, CERT_KEYS, f"certificate({entry['id']})")
    cid = cert["id"]
    _require(strict_json_equal(cert.get("format"), "qudit-msd-phase5-certificate 1"), f"{cid}: bad cert format")
    _require(strict_json_equal(cid, entry["id"]), f"{cid}: id mismatch")
    _require(strict_json_equal(cert["kind"], entry["kind"]), f"{cid}: kind mismatch")
    _require(
        strict_json_equal(cert["p"], entry["p"])
        and strict_json_equal(cert["m"], entry["m"])
        and strict_json_equal(cert["r"], entry["r"]),
        f"{cid}: space mismatch",
    )
    _require(strict_json_equal(cert["space_name"], f"RM_{entry['p']}({entry['r']},{entry['m']})"), f"{cid}: space_name mismatch")
    _require(strict_json_equal(cert["columns_1idx"], sorted(entry["columns"])), f"{cid}: columns mismatch")
    _require(strict_json_equal(cert["symmetry"], entry.get("symmetry")), f"{cid}: symmetry mismatch")
    _require(strict_json_equal(cert["source"], entry.get("source")), f"{cid}: source mismatch")
    _require(strict_json_equal(cert["expected_A_d"], entry.get("expected_A_d")), f"{cid}: expected_A_d mismatch")
    _require(_is_int(cert["k"]) and strict_json_equal(cert["k"], len(cert["columns_1idx"])), f"{cid}: k mismatch")
    _require(_is_int(cert["n"]) and strict_json_equal(cert["n"], cert["p"] ** cert["m"] - cert["k"]), f"{cid}: n mismatch")
    _require(_is_int(cert["d_lower"]) and cert["d_lower"] >= 1, f"{cid}: invalid d_lower")
    _require(_is_int(cert["d_upper"]) and cert["d_upper"] >= 1, f"{cid}: invalid d_upper")
    _require(cert["d_lower"] <= cert["d_upper"], f"{cid}: d_lower > d_upper")
    _require(strict_json_equal(cert["d"], cert["d_lower"]), f"{cid}: d != d_lower")
    is_exact = bool(strict_json_equal(cert["d_lower"], cert["d_upper"]))
    _require(strict_json_equal(cert["distance_exact"], is_exact), f"{cid}: distance_exact mismatch")
    if entry["require_exact"]:
        _require(strict_json_equal(cert["distance_exact"], True), f"{cid}: entry requires exact distance")

    enum_to = entry["enumerate_to"]
    _require(strict_json_equal(cert["enumerate_to"], enum_to), f"{cid}: enumerate_to mismatch")

    py = python_checks(entry, cert["witness"], None)
    _require(
        strict_json_equal(py["space"]["pair_sums_nonzero"], 0)
        and strict_json_equal(py["space"]["triple_sums_nonzero"], 0),
        f"{cid}: ambient space not triorthogonal",
    )
    _require(strict_json_equal(py["punctured_triorthogonality"]["pair_violations"], 0), f"{cid}: pair violations")
    _require(strict_json_equal(py["punctured_triorthogonality"]["triple_violations"], 0), f"{cid}: triple violations")
    _require(strict_json_equal(py["punctured_triorthogonality"]["x_logicals_inside_dual_of_g0"], True), f"{cid}: X logicals not in G0^perp")
    _require(strict_json_equal(py["witness_check"]["is_nontrivial_logical"], True), f"{cid}: witness not nontrivial logical")
    _require(strict_json_equal(py["witness_check"]["canonical"], True), f"{cid}: witness not canonical")
    _require(strict_json_equal(py["witness_check"]["weight"], cert["d_upper"]), f"{cid}: witness weight != d_upper")
    _require(cert["d_upper"] < py["dual"]["min_distance"], f"{cid}: d_upper >= d_dual")
    _require(strict_json_equal(cert["d_X_lower"], max(cert["d_lower"], py["rm_min_distance"] - cert["k"])), f"{cid}: d_X_lower mismatch")

    expected_dim = py["space"]["dim"]
    expected_N = cert["p"] ** cert["m"]
    expected_rho = expected_dim - cert["k"]
    expected_header = {
        "p": cert["p"],
        "m": cert["m"],
        "r": cert["r"],
        "N": expected_N,
        "dim": expected_dim,
        "k": cert["k"],
        "n": cert["n"],
        "rho": expected_rho,
        "max_w": enum_to,
    }
    expected_triorth = {
        "pairs": expected_dim * (expected_dim + 1) // 2,
        "triples": expected_dim * (expected_dim + 1) * (expected_dim + 2) // 6,
        "bad_pairs": 0,
        "bad_triples": 0,
    }

    engs = cert["engines"]
    _require_exact_keys(engs, ENGINES_BLOCK_KEYS, f"{cid}.engines")
    _require(strict_json_equal(engs["engines_agree"], True), f"{cid}: engines_agree not True")
    _require(strict_json_equal(engs["cflags"], list(CFLAGS)), f"{cid}: cflags mismatch")
    _require(_is_int(engs["threads"]) and 1 <= engs["threads"] <= 16, f"{cid}: invalid threads")

    for name, src in ENGINES.items():
        erec = engs[name]
        _require_exact_keys(erec, ENGINE_REC_KEYS, f"{cid}.engines.{name}")
        _require(_is_sha256_hex(erec["source_sha256"]), f"{cid}: {name} source_sha256 not valid hex")
        _require(strict_json_equal(erec["source_sha256"], sha256_file(src)), f"{cid}: {name} source_sha256 mismatch")
        _require(_is_int(erec["elapsed_ms"]) and erec["elapsed_ms"] >= 0, f"{cid}: {name} elapsed_ms invalid")
        _require(_is_sha256_hex(erec["words_sha256"]), f"{cid}: {name} words_sha256 not 64 lowercase hex chars")
        _require_exact_keys(erec["header"], HEADER_KEYS, f"{cid}.engines.{name}.header")
        _require(strict_json_equal(erec["header"], expected_header), f"{cid}: {name} header mismatch: {erec['header']} != {expected_header}")
        _require_exact_keys(erec["triorth"], TRIORTH_KEYS, f"{cid}.engines.{name}.triorth")
        _require(strict_json_equal(erec["triorth"], expected_triorth), f"{cid}: {name} triorth mismatch: {erec['triorth']} != {expected_triorth}")

    eh = engs["engine_hash"]
    es = engs["engine_sort"]
    _require(_is_int(eh["words_count"]) and eh["words_count"] >= 0, f"{cid}: invalid words_count")
    _require(strict_json_equal(eh["words_count"], es["words_count"]), f"{cid}: words_count mismatch")
    _require(strict_json_equal(eh["words_sha256"], es["words_sha256"]), f"{cid}: words_sha256 mismatch")
    if strict_json_equal(eh["words_count"], 0):
        _require(strict_json_equal(eh["words_sha256"], words_digest([])), f"{cid}: empty words_sha256 mismatch")

    is_sym = bool(entry.get("symmetry"))
    require_mwc = False
    if is_sym:
        _require(strict_json_equal(eh["group"], es["group"]), f"{cid}: group mismatch")
        _require(strict_json_equal(eh["orbit_cert"], es["orbit_cert"]), f"{cid}: orbit_cert mismatch")
        _require_exact_keys(eh["group"], GROUP_KEYS, f"{cid}.engines.engine_hash.group")
        _require_exact_keys(eh["orbit_cert"], ORBIT_CERT_KEYS, f"{cid}.engines.engine_hash.orbit_cert")
        _require(strict_json_equal(eh["group"]["covered"], cert["n"]), f"{cid}: group.covered != n")
        _require(strict_json_equal(eh["A"], {}) and strict_json_equal(es["A"], {}), f"{cid}: symmetry mode A must be empty")
        _require(cert["A_d"] is None, f"{cid}: symmetry mode A_d must be None")
        oc = eh["orbit_cert"]
        _require(strict_json_equal(oc["max_w"], enum_to), f"{cid}: orbit_cert max_w mismatch")
        _require(strict_json_equal(oc["orbits"], eh["group"]["orbits"]), f"{cid}: orbit_cert orbits mismatch")
        _require(strict_json_equal(oc["found_canonical"], eh["words_count"]), f"{cid}: found_canonical != words_count")
        if strict_json_equal(oc["zero_below_or_eq"], 1):
            _require(
                strict_json_equal(eh["words_count"], 0)
                and strict_json_equal(oc["min_w"], 0)
                and strict_json_equal(cert["d_lower"], enum_to + 1),
                f"{cid}: zero_below_or_eq inconsistency",
            )
        else:
            _require(
                strict_json_equal(oc["zero_below_or_eq"], 0)
                and eh["words_count"] > 0
                and strict_json_equal(cert["d_lower"], oc["min_w"]),
                f"{cid}: orbit_cert min_w inconsistency",
            )
            require_mwc = True
        _require(
            py["symmetry_verified"] is not None
            and strict_json_equal(py["symmetry_verified"]["scalar_free"], True),
            f"{cid}: symmetry not scalar-free",
        )
        _require(strict_json_equal(py["symmetry_verified"]["orbits_on_K"], eh["group"]["orbits"]), f"{cid}: orbits_on_K mismatch")
        _require(strict_json_equal(py["symmetry_verified"]["covered_K"], cert["n"]), f"{cid}: covered_K mismatch")
        _require(strict_json_equal(py["symmetry_verified"]["num_generators"], eh["group"]["gens"]), f"{cid}: num_generators mismatch")
    else:
        _require(eh["group"] is None and es["group"] is None, f"{cid}: full mode group must be None")
        _require(eh["orbit_cert"] is None and es["orbit_cert"] is None, f"{cid}: full mode orbit_cert must be None")
        _require(strict_json_equal(eh["A"], es["A"]), f"{cid}: full-mode A mismatch")
        _require(strict_json_equal(sorted(eh["A"].keys()), [str(i) for i in range(1, enum_to + 1)]), f"{cid}: full-mode A keys mismatch")
        for wk, wv in eh["A"].items():
            _require(_is_int(wv) and wv >= 0, f"{cid}: full-mode A[{wk}] must be non-negative strict int")
        if cert["d_lower"] <= enum_to:
            for w_below in range(1, cert["d_lower"]):
                _require(strict_json_equal(eh["A"].get(str(w_below)), 0), f"{cid}: nonzero A_{w_below} below d_lower")
            ad_val = eh["A"].get(str(cert["d_lower"]))
            _require(_is_int(ad_val) and ad_val > 0, f"{cid}: A_d must be positive")
            _require(strict_json_equal(cert["A_d"], ad_val), f"{cid}: A_d mismatch")
            _require(ad_val % (cert["p"] - 1) == 0, f"{cid}: A_d not divisible by p - 1")
            _require(
                strict_json_equal(eh["words_count"], ad_val // (cert["p"] - 1)),
                f"{cid}: full-mode words_count ({eh['words_count']}) != A_d/(p-1) ({ad_val // (cert['p'] - 1)})",
            )
            require_mwc = True
        else:
            for w_below in range(1, enum_to + 1):
                _require(strict_json_equal(eh["A"].get(str(w_below)), 0), f"{cid}: nonzero A_{w_below} when d_lower > enumerate_to")
            _require(strict_json_equal(eh["words_count"], 0), f"{cid}: words_count must be 0 when d_lower > enumerate_to")
            _require(cert["A_d"] is None, f"{cid}: A_d must be None when d_lower > enumerate_to")
        if entry.get("expected_A_d") is not None:
            _require(strict_json_equal(cert["A_d"], entry["expected_A_d"]), f"{cid}: expected_A_d mismatch")

    stored_py_raw = cert["python_checks"]
    _require(isinstance(stored_py_raw, dict), f"{cid}: python_checks must be dict")
    expected_py_keys = frozenset(py.keys()) | (frozenset({"min_weight_words_checked"}) if require_mwc else frozenset())
    _require_exact_keys(stored_py_raw, expected_py_keys, f"{cid}.python_checks")
    stored_py = {k_: v_ for k_, v_ in stored_py_raw.items() if k_ != "min_weight_words_checked"}
    _require(strict_json_equal(stored_py, py), f"{cid}: python_checks mismatch")
    if require_mwc:
        mwc = stored_py_raw["min_weight_words_checked"]
        _require_exact_keys(mwc, frozenset({"count", "all_in_dual_of_g0", "all_nontrivial_logical"}), f"{cid}.min_weight_words_checked")
        _require(strict_json_equal(mwc["count"], eh["words_count"]), f"{cid}: min_weight_words_checked.count != words_count")
        _require(strict_json_equal(mwc["all_in_dual_of_g0"], True), f"{cid}: min_weight_words_checked dual failed")
        _require(strict_json_equal(mwc["all_nontrivial_logical"], True), f"{cid}: min_weight_words_checked logical failed")

    _require_exact_keys(cert["gamma"], GAMMA_KEYS, f"{cid}.gamma")
    exp_gamma = Q.gamma_enclosure(cert["n"], cert["k"], cert["d_lower"], places=12)
    _require(strict_json_equal(cert["gamma"], exp_gamma), f"{cid}: gamma enclosure mismatch")
    exp_ineq = compute_exact_inequalities(cert["n"], cert["k"], cert["d_lower"])
    _require(strict_json_equal(cert["exact_inequalities"], exp_ineq), f"{cid}: exact_inequalities mismatch")


def verify_all_artifacts(replay: bool = False, threads: int = 3, only: set[str] | None = None) -> tuple[dict, list[dict], dict]:
    pin = verify_prior_art_pin()
    designs = load_designs()
    known_ids = {d["id"] for d in designs}
    if only is not None:
        unknown = sorted(only - known_ids)
        _require(len(unknown) == 0, f"unknown --only design id(s): {unknown}")
    bundle = load_strict_json(CERTIFICATES)
    _require_exact_keys(bundle, BUNDLE_KEYS, "certificates.json")
    _require(strict_json_equal(bundle.get("format"), "qudit-msd-phase5-certificates 1"), "bad certificates.json format")

    bindings = bundle.get("bindings")
    _require_exact_keys(bindings, BINDINGS_KEYS, "certificates.json.bindings")
    expected_bindings = {
        "prior_art_pin_sha256": sha256_file(PRIOR_ART_PIN),
        "designs_sha256": sha256_file(DESIGNS),
        "engine_hash_sha256": sha256_file(ENGINES["engine_hash"]),
        "engine_sort_sha256": sha256_file(ENGINES["engine_sort"]),
    }
    _require(strict_json_equal(bindings, expected_bindings), f"bindings SHA-256 mismatch: {bindings} != {expected_bindings}")

    verify_controls(bundle.get("controls"))

    certs = bundle.get("certificates")
    _require(isinstance(certs, list) and len(certs) == len(designs), "certificate count != design count")
    by_id = {c["id"]: c for c in certs if isinstance(c, dict) and isinstance(c.get("id"), str)}
    _require(len(by_id) == len(certs), "duplicate or malformed certificate ids")
    _require(strict_json_equal([c["id"] for c in certs], [d["id"] for d in designs]), "certificate ordering != designs ordering")

    if replay:
        with tempfile.TemporaryDirectory(prefix="p5_replay_", dir="/var/tmp") as td_str:
            td = Path(td_str)
            bins, src_shas = build_engines_staged(
                td / "bins",
                expected_shas={
                    "engine_hash": expected_bindings["engine_hash_sha256"],
                    "engine_sort": expected_bindings["engine_sort_sha256"],
                },
            )
            for entry in designs:
                if only and entry["id"] not in only:
                    continue
                cert = by_id[entry["id"]]
                verify_certificate_record(cert, entry)
                fresh = certify_entry(entry, bins, threads, td, src_shas=src_shas)
                verify_certificate_record(fresh, entry)
                _require(
                    strict_json_equal(_strip_replay_volatile(fresh), _strip_replay_volatile(cert)),
                    f"{entry['id']}: live replay mismatch against stored certificate",
                )
    else:
        for entry in designs:
            if only and entry["id"] not in only:
                continue
            verify_certificate_record(by_id[entry["id"]], entry)

    return pin, designs, bundle


def run_all(threads: int, only: set[str] | None) -> None:
    verify_prior_art_pin()
    designs = load_designs()
    known_ids = {d["id"] for d in designs}
    if only is not None:
        unknown = sorted(only - known_ids)
        _require(len(unknown) == 0, f"unknown --only design id(s): {unknown}")
    existing_by_id: dict[str, dict] = {}
    if CERTIFICATES.is_file():
        old = load_strict_json(CERTIFICATES)
        if isinstance(old, dict) and isinstance(old.get("certificates"), list):
            existing_by_id = {c["id"]: c for c in old["certificates"]}

    with tempfile.TemporaryDirectory(prefix="p5_run_", dir="/var/tmp") as td_str:
        td = Path(td_str)
        bins, src_shas = build_engines_staged(td / "bins")
        controls = run_fault_checks(bins=bins, tmpdir=td / "fault")
        verify_controls(controls)

        certs_out: list[dict] = []
        for entry in designs:
            cid = entry["id"]
            if only and cid not in only:
                _require(cid in existing_by_id, f"--only skipped {cid} which has no existing certificate")
                certs_out.append(existing_by_id[cid])
                continue
            print(
                f"[certify] {cid} (p={entry['p']} RM_{entry['p']}({entry['r']},{entry['m']}) max_w={entry['enumerate_to']}) ...",
                flush=True,
            )
            cert = certify_entry(entry, bins, threads, td, src_shas=src_shas)
            eh_ms = cert["engines"]["engine_hash"]["elapsed_ms"]
            es_ms = cert["engines"]["engine_sort"]["elapsed_ms"]
            print(
                f"[done]    {cid}: [[{cert['n']},{cert['k']},{cert['d_lower']}..{cert['d_upper']}]]_{cert['p']} "
                f"gamma<={cert['gamma']['upper']} hash={eh_ms}ms sort={es_ms}ms",
                flush=True,
            )
            certs_out.append(cert)

        bundle = {
            "format": "qudit-msd-phase5-certificates 1",
            "bindings": {
                "prior_art_pin_sha256": sha256_file(PRIOR_ART_PIN),
                "designs_sha256": sha256_file(DESIGNS),
                "engine_hash_sha256": src_shas["engine_hash"],
                "engine_sort_sha256": src_shas["engine_sort"],
            },
            "controls": controls,
            "certificates": certs_out,
        }
        dump_strict_json(CERTIFICATES, bundle)
        print(f"Wrote {CERTIFICATES} ({len(certs_out)} certificates).", flush=True)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Qudit MSD Phase 5 dual-engine certifier and verifier.")
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--run", action="store_true", help="Certify designs via source-staged C11 engines and write certificates.json")
    mode.add_argument("--check", action="store_true", help="Offline verification of stored certificates, bindings, and exact GF(p) algebra (add --replay for live C11 replay)")
    mode.add_argument("--fault", action="store_true", help="Run live /dev/full stdout error, symmetry tamper, and strict reader controls")
    ap.add_argument("--replay", action="store_true", help="With --check: source-stage compile and re-run both C11 engines live")
    ap.add_argument("--threads", type=int, default=3, help="Worker thread count (1..16)")
    ap.add_argument("--only", nargs="*", default=None, help="Optional subset of design IDs")
    args = ap.parse_args(argv)
    _require(1 <= args.threads <= 16, "threads must be in 1..16")
    only = set(args.only) if args.only else None

    if args.run:
        run_all(args.threads, only)
    elif args.check:
        _, designs, _ = verify_all_artifacts(replay=args.replay, threads=args.threads, only=only)
        checked_n = len(only) if only is not None else len(designs)
        mode_desc = (
            "live dual-engine C11 source-staged replay + exact GF(p) + SHA-256"
            if args.replay
            else "offline structural + exact GF(p) + SHA-256 (pass --replay to re-run both C11 engines live)"
        )
        print(f"OK [{mode_desc}]: verified {checked_n}/{len(designs)} Phase 5 certificates.")
    elif args.fault:
        res = run_fault_checks()
        print(json.dumps(res, indent=1))
        verify_controls(res)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
