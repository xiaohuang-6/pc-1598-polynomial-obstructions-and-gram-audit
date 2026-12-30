#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1

# Refuse optimized Python explicitly (exit 2)
if [[ "${PYTHONOPTIMIZE:-}" != "" && "${PYTHONOPTIMIZE:-}" != "0" ]]; then
  echo "ERROR: PYTHONOPTIMIZE is refused (exit 2)." >&2
  exit 2
fi
for arg in "$@"; do
  if [[ "$arg" == "-O" || "$arg" == "-OO" ]]; then
    echo "ERROR: $arg is refused (exit 2)." >&2
    exit 2
  fi
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

RECOMPUTE=0
if [[ "${1:-}" == "--recompute" ]]; then
  RECOMPUTE=1
fi

if [[ "$RECOMPUTE" -eq 1 ]]; then
  python3 scripts/prove_theorem_1.py
  python3 scripts/prove_theorem_2.py --max-order 7
  python3 scripts/prove_theorem_3.py
  python3 scripts/prove_theorem_4.py
  python3 scripts/prove_theorem_5.py
  python3 scripts/audit_literature.py
else
  # Full byte-exact replay check into a temp snapshot without mutating tree
  TMP_SNAP="$(mktemp -d)"
  trap 'rm -rf "$TMP_SNAP"' EXIT
  cp -a data "$TMP_SNAP/data_orig"
  python3 scripts/prove_theorem_1.py
  python3 scripts/prove_theorem_2.py --max-order 7
  python3 scripts/prove_theorem_3.py
  python3 scripts/prove_theorem_4.py
  python3 scripts/prove_theorem_5.py
  python3 scripts/audit_literature.py
  diff -ru "$TMP_SNAP/data_orig" data
  echo "DOUBLE_RUN_BYTE_IDENTICAL=PASS"
fi

python3 scripts/make_manifest.py --verify manifest.json
python3 scripts/tamper_tests.py
python3 scripts/check_hygiene.py

echo "VERIFY_ALL=PASS"
