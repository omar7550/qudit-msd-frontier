#!/usr/bin/env bash
set -euo pipefail

echo "[1/13] Verifying SHA-256 checksums..."
sha256sum -c --strict CHECKSUMS

echo "[2/13] Phase 1: Re-checking all 19 certificates (p in {3, 5})..."
uv run --python 3.12 python -O scripts/qudit_msd/certify.py check

echo "[3/13] Phase 1: Checking technical note and summary..."
uv run --python 3.12 python -O scripts/qudit_msd/note.py --check

echo "[4/13] Phase 1: Running pytest suite..."
uv run --python 3.12 pytest -v -W error tests/test_qudit_msd_q5_q3.py

echo "[5/13] Phase 2: Re-checking all 16 certificates (p in {5, 7, 11, 13})..."
uv run --python 3.12 python -O scripts/qudit_msd_phase2/certify.py check

echo "[6/13] Phase 2: Checking technical note and summary..."
uv run --python 3.12 python -O scripts/qudit_msd_phase2/note.py --check

echo "[7/13] Phase 2: Running pytest suite..."
uv run --python 3.12 pytest -v -W error tests/test_qudit_msd_phase2.py

echo "[8/13] Phase 3: Re-checking all 9 certificates (p in {3, 5, 7})..."
uv run --python 3.12 python -O scripts/qudit_msd_phase3/certify.py check

echo "[9/13] Phase 3: Checking technical note and summary..."
uv run --python 3.12 python -O scripts/qudit_msd_phase3/note.py --check

echo "[10/13] Phase 3: Running pytest suite..."
uv run --python 3.12 pytest -v -W error tests/test_qudit_msd_phase3.py

echo "[11/13] Phase 4: Re-checking all 8 certificates (p in {5, 7, 11, 13})..."
uv run --python 3.12 python -O scripts/qudit_msd_phase4/certify.py check

echo "[12/13] Phase 4: Checking technical note and summary..."
uv run --python 3.12 python -O scripts/qudit_msd_phase4/note.py --check

echo "[13/13] Phase 4: Running pytest suite..."
uv run --python 3.12 pytest -v -W error tests/test_qudit_msd_phase4.py

echo "ALL 13/13 CHECKS PASSED."
