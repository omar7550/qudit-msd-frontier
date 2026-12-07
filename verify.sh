#!/usr/bin/env bash
set -euo pipefail

echo "[1/10] Verifying SHA-256 checksums..."
sha256sum -c --strict CHECKSUMS

echo "[2/10] Phase 1: Re-checking all 19 certificates (p in {3, 5})..."
uv run --python 3.12 python -O scripts/qudit_msd/certify.py check

echo "[3/10] Phase 1: Checking technical note and summary..."
uv run --python 3.12 python -O scripts/qudit_msd/note.py --check

echo "[4/10] Phase 1: Running pytest suite..."
uv run --python 3.12 pytest -v -W error tests/test_qudit_msd_q5_q3.py

echo "[5/10] Phase 2: Re-checking all 16 certificates (p in {5, 7, 11, 13})..."
uv run --python 3.12 python -O scripts/qudit_msd_phase2/certify.py check

echo "[6/10] Phase 2: Checking technical note and summary..."
uv run --python 3.12 python -O scripts/qudit_msd_phase2/note.py --check

echo "[7/10] Phase 2: Running pytest suite..."
uv run --python 3.12 pytest -v -W error tests/test_qudit_msd_phase2.py

echo "[8/10] Phase 3: Re-checking all 9 certificates (p in {3, 5, 7})..."
uv run --python 3.12 python -O scripts/qudit_msd_phase3/certify.py check

echo "[9/10] Phase 3: Checking technical note and summary..."
uv run --python 3.12 python -O scripts/qudit_msd_phase3/note.py --check

echo "[10/10] Phase 3: Running pytest suite..."
uv run --python 3.12 pytest -v -W error tests/test_qudit_msd_phase3.py

echo "ALL CHECKS PASSED."
