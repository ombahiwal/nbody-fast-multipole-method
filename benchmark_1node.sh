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

# Resolve project root robustly:
# prefer SLURM submit dir only if it contains this project, otherwise fallback to script dir.
if [ -n "${SLURM_SUBMIT_DIR:-}" ] && [ -f "${SLURM_SUBMIT_DIR}/CMakeLists.txt" ]; then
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
# Default to skip plotting on remote/cluster runs (can be overridden with SKIP_PLOTS=0).
export SKIP_PLOTS="${SKIP_PLOTS:-1}"

# Accuracy-validation defaults (override via env if needed).
# Using a larger deterministic validation subset reduces noise in mean_rel_err
# during order sweeps compared to the benchmark.sh defaults.
export VALIDATE_CSV="${VALIDATE_CSV:-1}"
export VALIDATE_N="${VALIDATE_N:-10000}"
export VALIDATE_SAMPLE="${VALIDATE_SAMPLE:-2000}"
export VALIDATE_SEED="${VALIDATE_SEED:-42}"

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
echo "SKIP_PLOTS:     $SKIP_PLOTS"
echo "VALIDATE_CSV:   $VALIDATE_CSV"
echo "VALIDATE_N:     $VALIDATE_N"
echo "VALIDATE_SAMPLE:$VALIDATE_SAMPLE"
echo "VALIDATE_SEED:  $VALIDATE_SEED"
echo "RUN_TAG:        $BENCHMARK_RUN_TAG"
echo "=============================================================================="

bash "$PROJECT_ROOT/benchmark.sh" "$file" "$dt" "$t_end" "$vs" "$theta" "$method" "$fmm_order" "$fmm_leaf" "$fmm_depth"

# Print deterministic post-run location and plotting command for convenience.
input_abs="$file"
if [[ "$input_abs" != /* ]]; then
    input_abs="$PROJECT_ROOT/$input_abs"
fi
sanitized_file=$(basename "$input_abs" .csv | tr -c 'A-Za-z0-9' '_')
accuracy_tag="p_${fmm_order}"
benchmark_dir_base="$PROJECT_ROOT/benchmark/${sanitized_file}_dt_${dt}_tend_${t_end}_vs_${vs}_${method}_${accuracy_tag}"
output_dir="${benchmark_dir_base}_${BENCHMARK_RUN_TAG}"
actual_output_dir=""
if [ -n "${BENCHMARK_OUTDIR:-}" ]; then
    if [[ "$BENCHMARK_OUTDIR" != /* ]]; then
        outdir_base="$PROJECT_ROOT/$BENCHMARK_OUTDIR"
    else
        outdir_base="$BENCHMARK_OUTDIR"
    fi
    # benchmark.sh may suffix this path to avoid overwrite.
    matched_outdir=$(ls -1dt "${outdir_base}"* 2>/dev/null | head -1 || true)
    if [ -n "${matched_outdir:-}" ]; then
        actual_output_dir="$matched_outdir"
    else
        actual_output_dir="$outdir_base"
    fi
else
    # benchmark.sh may append suffixes (_1, _2, ...) to avoid overwrite.
    matched_dir=$(ls -1dt "${benchmark_dir_base}_${BENCHMARK_RUN_TAG}"* 2>/dev/null | head -1 || true)
    if [ -n "${matched_dir:-}" ]; then
        actual_output_dir="$matched_dir"
    else
        actual_output_dir="$output_dir"
    fi
fi

echo ""
echo "=============================================================================="
echo "1-node benchmark finished."
echo "Expected output directory:"
echo "  $output_dir"
echo "Detected output directory:"
echo "  $actual_output_dir"
echo ""
echo "If SKIP_PLOTS=1, generate plots later with:"
echo "  python3 \"$PROJECT_ROOT/benchmark/plot_enhanced.py\" \"$actual_output_dir\""
echo ""
echo "Quick check:"
echo "  ls -la \"$actual_output_dir\""
echo "=============================================================================="
