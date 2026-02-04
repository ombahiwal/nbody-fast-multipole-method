#!/bin/bash

#SBATCH --partition=all
#SBATCH --job-name="adaptive_fmm_bench"
#SBATCH --output=adaptive_fmm_bench.out
#SBATCH --error=adaptive_fmm_bench.err
#SBATCH --time=10:00:00
#SBATCH --nodes=4
#SBATCH --exclusive

set -euo pipefail

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
    cat <<USAGE
Usage: benchmark_adaptive_fmm.sh [file] [dt] [t_end] [vs] [fmm_order] [fmm_leaf] [fmm_depth] [fmm_depth_bias] [adaptive_theta]
Defaults: file=data/scenario2_300000.csv dt=1h t_end=1d vs=1d fmm_order=4 fmm_leaf=100 fmm_depth=-1 fmm_depth_bias=0 adaptive_theta=0.8
Env overrides:
  FMM_ADAPTIVE_VALUES="0.6 0.8 1.0"  (adaptive-theta sweep values)
USAGE
    exit 0
fi

# Resolve project root
if [ -n "${SLURM_SUBMIT_DIR:-}" ]; then
    PROJECT_ROOT="$SLURM_SUBMIT_DIR"
elif [ -n "${BASH_SOURCE[0]:-}" ]; then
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
fmm_order=${5:-"4"}
fmm_leaf=${6:-"100"}
fmm_depth=${7:-"-1"}
fmm_depth_bias=${8:-"0"}
adaptive_theta=${9:-"0.8"}

if [[ "$file" != /* ]]; then
    file="$PROJECT_ROOT/$file"
fi
if [ ! -f "$file" ]; then
    echo "Error: Input file not found: $file" >&2
    exit 1
fi

export METHOD="fmm"
export FMM_ADAPTIVE=1
export COMPARE_FMM_MODES=0
export FMM_ORDER="$fmm_order"
export FMM_LEAF="$fmm_leaf"
export FMM_DEPTH="$fmm_depth"
export FMM_DEPTH_BIAS="$fmm_depth_bias"
export FMM_ADAPTIVE_THETA="$adaptive_theta"
export FMM_ADAPTIVE_VALUES="${FMM_ADAPTIVE_VALUES:-"0.6 0.8 1.0"}"

bash "$PROJECT_ROOT/benchmark.sh" "$file" "$dt" "$t_end" "$vs" "1.05" "fmm" "$fmm_order" "$fmm_leaf" "$fmm_depth"
