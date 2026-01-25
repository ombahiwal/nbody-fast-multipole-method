#!/bin/bash

# Run FMM-only benchmarks and generate plots (no Barnes-Hut runs).

set -e
set -o pipefail

if [[ "$1" == "-h" || "$1" == "--help" ]]; then
    echo "Usage: benchmark/benchmark_fmm_only.sh [file] [dt] [t_end] [vs] [fmm_order] [fmm_leaf] [fmm_depth]"
    echo "Defaults: file=data/scenario2_300000.csv dt=1h t_end=1d vs=1d fmm_order=3 fmm_leaf=100 fmm_depth=-1"
    exit 0
fi

# Resolve project root (mirrors benchmark.sh)
if [ -n "$SLURM_SUBMIT_DIR" ]; then
    PROJECT_ROOT="$SLURM_SUBMIT_DIR"
elif [ -n "${BASH_SOURCE[0]}" ]; then
    SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
else
    PROJECT_ROOT="$(pwd)"
fi

cd "$PROJECT_ROOT" || {
    echo "Error: Cannot change to project root directory: $PROJECT_ROOT" >&2
    exit 1
}

if [ ! -f "CMakeLists.txt" ]; then
    echo "Error: Must run from project root directory" >&2
    exit 1
fi

file=${1:-"data/scenario2_300000.csv"}
dt=${2:-"1h"}
t_end=${3:-"1d"}
vs=${4:-"1d"}
fmm_order=${5:-"3"}
fmm_leaf=${6:-"100"}
fmm_depth=${7:-"-1"}

if [[ "$file" != /* ]]; then
    file="$PROJECT_ROOT/$file"
fi

if [ ! -f "$file" ]; then
    echo "Error: Input file not found: $file" >&2
    exit 1
fi

simulate_binary="$PROJECT_ROOT/build/simulate"
if [ ! -x "$simulate_binary" ]; then
    echo "Error: Simulation binary not found: $simulate_binary" >&2
    echo "Build first: cd build && cmake .. && make" >&2
    exit 1
fi

echo "Running FMM-only benchmark..."
echo "  file:      $file"
echo "  dt:        $dt"
echo "  t_end:     $t_end"
echo "  vs:        $vs"
echo "  fmm_order: $fmm_order"
echo "  fmm_leaf:  $fmm_leaf"
echo "  fmm_depth: $fmm_depth"
echo ""

# benchmark.sh expects the accuracy value at arg 5 even when method is FMM.
dummy_theta="1.05"
bash "$PROJECT_ROOT/benchmark.sh" "$file" "$dt" "$t_end" "$vs" "$dummy_theta" \
    "fmm" "$fmm_order" "$fmm_leaf" "$fmm_depth"
