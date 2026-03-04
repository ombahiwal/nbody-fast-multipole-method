#!/bin/bash

#SBATCH --partition=all
#SBATCH --job-name="bnchmrk_1node"
#SBATCH --output=benchmark_1node_%j.out
#SBATCH --error=benchmark_1node_%j.err
#SBATCH --time=10:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --exclusive

set -euo pipefail

# Resolve project root (same style as other run scripts)
if [ -n "${SLURM_SUBMIT_DIR:-}" ]; then
    PROJECT_ROOT="$SLURM_SUBMIT_DIR"
elif [ -n "${BASH_SOURCE[0]:-}" ]; then
    PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
else
    PROJECT_ROOT="$(pwd)"
fi

cd "$PROJECT_ROOT" || {
    echo "Error: Cannot change to project root: $PROJECT_ROOT" >&2
    exit 1
}

if [ ! -f "CMakeLists.txt" ]; then
    echo "Error: Must run from project root directory" >&2
    exit 1
fi

# Positional args mirror benchmark.sh
file=${1:-"data/scenario2_300000.csv"}
dt=${2:-"1h"}
t_end=${3:-"1d"}
vs=${4:-"1d"}
theta=${5:-"1.05"}
method=${6:-${METHOD:-"fmm"}}
fmm_order=${7:-${FMM_ORDER:-"3"}}
fmm_leaf=${8:-${FMM_LEAF:-"100"}}
fmm_depth=${9:-${FMM_DEPTH:-"-1"}}

# 1-node defaults:
# - fixed phases use 1 node and 32 OpenMP threads
# - node sweep is reduced to 1 (single-point)
# - weak scaling disabled for a pure 1-node benchmark run
export METHOD="$method"
export SOFTENING="${SOFTENING:-0}"
export FIXED_NODES="${FIXED_NODES:-1}"
export FIXED_THREADS="${FIXED_THREADS:-32}"
export NODE_COUNTS="${NODE_COUNTS:-1}"
export THREAD_COUNTS="${THREAD_COUNTS:-1 2 4 8 16 32}"
export WEAK_SCALE="${WEAK_SCALE:-0}"
export OMP_PROC_BIND="${OMP_PROC_BIND:-close}"
export OMP_PLACES="${OMP_PLACES:-cores}"
export BENCHMARK_RUN_TAG="${BENCHMARK_RUN_TAG:-1node_$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-$$}}"

echo "=============================================================================="
echo "1-Node Benchmark Wrapper"
echo "=============================================================================="
echo "Project root:   $PROJECT_ROOT"
echo "Input file:     $file"
echo "dt/t_end/vs:    $dt / $t_end / $vs"
echo "Method:         $METHOD"
echo "FMM p/leaf/depth: $fmm_order / $fmm_leaf / $fmm_depth"
echo "SOFTENING:      $SOFTENING"
echo "FIXED_NODES:    $FIXED_NODES"
echo "FIXED_THREADS:  $FIXED_THREADS"
echo "NODE_COUNTS:    $NODE_COUNTS"
echo "THREAD_COUNTS:  $THREAD_COUNTS"
echo "WEAK_SCALE:     $WEAK_SCALE"
echo "RUN_TAG:        $BENCHMARK_RUN_TAG"
echo "=============================================================================="

bash "$PROJECT_ROOT/benchmark.sh" "$file" "$dt" "$t_end" "$vs" "$theta" "$method" "$fmm_order" "$fmm_leaf" "$fmm_depth"
