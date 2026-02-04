#!/bin/bash

# Compare Barnes-Hut vs FMM by running benchmark.sh twice and plotting overlays.

#SBATCH --partition=all
#SBATCH --job-name="bnchmrk_compare"
#SBATCH --nodes=4
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --time=02:00:00
#SBATCH --exclusive

set -e
set -o pipefail

if [[ "$1" == "-h" || "$1" == "--help" ]]; then
    echo "Usage: benchmark_compare_methods.sh [file] [dt] [t_end] [vs] [theta] [fmm_order] [fmm_leaf] [fmm_depth] [fmm_depth_bias]"
    echo "Defaults: file=data/scenario2_300000.csv dt=1h t_end=1d vs=1d theta=1.05 fmm_order=4 fmm_leaf=100 fmm_depth=-1 fmm_depth_bias=0"
    echo "Env: SKIP_RUN=1 (skip runs; use existing dirs), FORCE_RUN=1 (always re-run)"
    exit 0
fi

# Resolve project root (similar to benchmark.sh)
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
theta=${5:-"1.05"}
fmm_order=${6:-"4"}
fmm_leaf=${7:-"100"}
fmm_depth=${8:-"-1"}
fmm_depth_bias=${9:-${FMM_DEPTH_BIAS:-"0"}}

force_run=${FORCE_RUN:-0}
skip_run=${SKIP_RUN:-0}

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

sanitized_file=$(basename "$file" .csv | tr -c 'A-Za-z0-9' '_')
bh_dir="$PROJECT_ROOT/benchmark/${sanitized_file}_dt_${dt}_tend_${t_end}_vs_${vs}_bh_theta_${theta}"
fmm_dir="$PROJECT_ROOT/benchmark/${sanitized_file}_dt_${dt}_tend_${t_end}_vs_${vs}_fmm_p_${fmm_order}"

compare_dir="$PROJECT_ROOT/benchmark/compare_${sanitized_file}_dt_${dt}_tend_${t_end}_vs_${vs}"
mkdir -p "$compare_dir"

bh_ready=0
fmm_ready=0
if [ -f "$bh_dir/data_bodies.dat" ]; then
    bh_ready=1
fi
if [ -f "$fmm_dir/data_bodies_uniform.dat" ] || [ -f "$fmm_dir/data_bodies.dat" ]; then
    fmm_ready=1
fi

if [ "$force_run" = "1" ]; then
    bh_ready=0
    fmm_ready=0
fi

if [ "$skip_run" = "1" ]; then
    if [ "$bh_ready" -ne 1 ] || [ "$fmm_ready" -ne 1 ]; then
        echo "Error: SKIP_RUN=1 but benchmark outputs not found." >&2
        echo "Expected BH dir: $bh_dir (data_bodies.dat)" >&2
        echo "Expected FMM dir: $fmm_dir (data_bodies_uniform.dat or data_bodies.dat)" >&2
        exit 1
    fi
else
    if [ "$bh_ready" -ne 1 ]; then
        echo "Running Barnes-Hut benchmark..."
        ALLOW_BH=1 bash "$PROJECT_ROOT/benchmark.sh" "$file" "$dt" "$t_end" "$vs" "$theta" "bh"
    else
        echo "Using existing BH benchmark: $bh_dir"
    fi
    if [ "$fmm_ready" -ne 1 ]; then
        echo "Running FMM benchmark (uniform + adaptive)..."
        COMPARE_FMM_MODES=1 FMM_DEPTH_BIAS="$fmm_depth_bias" bash "$PROJECT_ROOT/benchmark.sh" "$file" "$dt" "$t_end" "$vs" "$theta" "fmm" "$fmm_order" "$fmm_leaf" "$fmm_depth"
    else
        echo "Using existing FMM benchmark: $fmm_dir"
    fi
fi

python3 "$PROJECT_ROOT/benchmark/plot_compare_methods.py" \
    --bh "$bh_dir" \
    --fmm "$fmm_dir" \
    --out "$compare_dir/plot_compare_methods.png" \
    --out-dir "$compare_dir"

echo "Comparison complete."
echo "BH dir:  $bh_dir"
echo "FMM dir: $fmm_dir"
echo "Plot:    $compare_dir/plot_compare_methods.png"
echo "Separate plots: $compare_dir/compare_*.png"
