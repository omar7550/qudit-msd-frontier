#!/usr/bin/env bash
set -euo pipefail

echo "[1/4] Verifying SHA-256 checksums..."
sha256sum -c CHECKSUMS

echo "[2/4] Re-checking all 19 certificates (exact GF(p) ranks, triorthogonality, witnesses, digests)..."
uv run python scripts/qudit_msd/certify.py check

echo "[3/4] Checking technical note and summary against certificates..."
uv run python scripts/qudit_msd/note.py --check

echo "[4/4] Running full pytest verification suite (live UBSan C11 dual-engine replays, EAGAIN fault injection, brute-force differential tests)..."
uv run pytest -v -W error tests/test_qudit_msd_q5_q3.py

echo "ALL CHECKS PASSED."
