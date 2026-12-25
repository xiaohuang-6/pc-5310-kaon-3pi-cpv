#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TMPDIR_WORK="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_WORK"' EXIT

# 1. Decompress, compile with strict warnings-as-errors, and reproduce summary.json
gzip -dc "$ROOT/solve_fixed.cpp.gz" > "$TMPDIR_WORK/solve_fixed.cpp"
g++ -O3 -std=c++17 -Wall -Wextra -Werror -fopenmp "$TMPDIR_WORK/solve_fixed.cpp" -o "$TMPDIR_WORK/solve_fixed"
"$TMPDIR_WORK/solve_fixed" --mode all --out "$TMPDIR_WORK/summary_repro.json"

if cmp -s "$ROOT/summary.json" "$TMPDIR_WORK/summary_repro.json"; then
  echo "REPRO_SUMMARY_BYTE_IDENTICAL PASS"
else
  echo "REPRO_SUMMARY_BYTE_IDENTICAL FAIL"
  diff -u "$ROOT/summary.json" "$TMPDIR_WORK/summary_repro.json" | head -n 40
  exit 1
fi

# 2. Run pure-stdlib verifier + 14 tamper tests
python3 -B "$ROOT/verify.py"

# 3. Bytecode hygiene check
PYC_COUNT="$(find "$ROOT" -name '*.pyc' -o -name '__pycache__' | wc -l | tr -d ' ')"
echo "PYC_COUNT=${PYC_COUNT}"
test "$PYC_COUNT" -eq 0
echo "VERIFY_SH_PASS"
