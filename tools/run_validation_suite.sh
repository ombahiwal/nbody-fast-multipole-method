#!/bin/bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT_DIR="$ROOT_DIR/tools_out"
mkdir -p "$OUT_DIR"

BUILD_DEBUG="$ROOT_DIR/build-debug"
BUILD_RELEASE="$ROOT_DIR/build-release"

cmake -S "$ROOT_DIR" -B "$BUILD_DEBUG" -DCMAKE_BUILD_TYPE=Debug
cmake --build "$BUILD_DEBUG" -j 8

cmake -S "$ROOT_DIR" -B "$BUILD_RELEASE" -DCMAKE_BUILD_TYPE=Release
cmake --build "$BUILD_RELEASE" -j 8

# 1) Small-N direct-sum checks
OMP_NUM_THREADS=1 "$BUILD_DEBUG/validate_fmm" --n 50  --p 3 --leaf 100 --depth -1 --near-radius 1 --softening 1e-11 --seed 42
OMP_NUM_THREADS=1 "$BUILD_DEBUG/validate_fmm" --n 200 --p 3 --leaf 100 --depth -1 --near-radius 1 --softening 1e-11 --seed 42

# 2) Regression dump with vectors (CSV)
NEW_DUMP="$OUT_DIR/new_dump.txt"
"$BUILD_RELEASE/validate_fmm" --csv "$ROOT_DIR/data/scenario1.csv" --n 200 --dump 50 --dump-vectors \
  --p 3 --leaf 100 --depth -1 --near-radius 1 --softening 1e-11 --seed 42 > "$NEW_DUMP"

# Optional regression comparison (set BASELINE_DUMP to a vector dump file)
if [ -n "${BASELINE_DUMP:-}" ]; then
  python3 "$ROOT_DIR/tools/compare_regression.py" "$NEW_DUMP" "$BASELINE_DUMP"
else
  echo "BASELINE_DUMP not set; skipping regression comparison."
fi

# 3) Energy drift (N=10k, 1000 steps)
OMP_NUM_THREADS=1 "$BUILD_RELEASE/simulate" --file "$ROOT_DIR/data/scenario2_300000.csv" --bodies 10000 \
  --dt 1h --t_end 1000h --vs 1000h --vs_dir "$OUT_DIR/energy" --method fmm --fmm-p 3 --fmm-leaf 100 --log

# 4) Performance scaling (N=300k, eval only)
for t in 1 2 4 8; do
  OMP_NUM_THREADS=$t "$BUILD_RELEASE/validate_fmm" --csv-runtime --csv "$ROOT_DIR/data/scenario2_300000.csv" \
    --n 300000 --p 3 --leaf 100 --depth -1 --near-radius 1 --softening 1e-11 --seed 42
 done

# 5) Optional comparisons (BH + adaptive) on small N
OMP_NUM_THREADS=1 "$BUILD_DEBUG/validate_fmm" --n 200 --p 3 --leaf 100 --depth -1 --near-radius 1 --softening 1e-11 --seed 42 --bh-compare
OMP_NUM_THREADS=1 "$BUILD_DEBUG/validate_fmm" --n 200 --p 3 --leaf 100 --depth -1 --near-radius 1 --softening 1e-11 --seed 42 --adaptive

echo "Validation suite complete. Outputs in $OUT_DIR"
