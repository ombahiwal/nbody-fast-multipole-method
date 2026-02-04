#!/bin/bash

#SBATCH --partition=all
#SBATCH --job-name="uniform_fmm_bench"
#SBATCH --output=uniform_fmm_bench.out
#SBATCH --error=uniform_fmm_bench.err
#SBATCH --time=10:00:00
#SBATCH --nodes=4
#SBATCH --exclusive

set -euo pipefail
set -x

trap 'echo "Error on line $LINENO" >&2' ERR

# =============================================================================
# Uniform GR FMM Benchmark Script (adaptive=false)
# =============================================================================
# - Supports SLURM (srun) or mpirun/mpiexec
# - Strong/weak scaling + tuning sweeps
# - Outputs CSV + raw logs
# =============================================================================

# Project root detection (matches benchmark.sh style)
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

# Defaults
NODES_ARG="1 2 3 4"
RANKS_PER_NODE_ARG="1 2 4"
THREADS_ARG="1 2 4 8 16 32"
BASE_N=300000
STEPS=10
SEED=42
DT_STR="1h"
VS_STR="1d"
FILE="data/scenario2_300000.csv"
LAUNCHER="auto"
DRY_RUN=0
DO_STRONG=1
DO_WEAK=1

DEPTH_DEFAULT="-1"
P_VALUES_DEFAULT="3 4 5 6"
LEAF_VALUES_DEFAULT="64 100 128 256"
NEAR_VALUES_DEFAULT="1"
SOFT_VALUES_DEFAULT="1e-11"
DEPTH_BIAS_VALUES_DEFAULT="0 1"

WARMUP=${WARMUP:-0}
REPS=${REPS:-1}

OUTDIR=""

usage() {
    cat <<EOF
Usage: $0 [options]

Options:
  --nodes <list>            Node counts (e.g., "1,2,4")
  --ranks-per-node <list>   Ranks per node (e.g., "1,2,4")
  --threads <list>          Threads per rank (e.g., "1,2,4,8")
  --launcher <auto|srun|mpirun|mpiexec|none>
  --strong                  Run strong scaling
  --weak                    Run weak scaling
  --outdir <path>           Output directory
  --n <N>                   Base N (for strong) / per-baseline (for weak)
  --steps <steps>           Number of integration steps
  --seed <seed>             RNG seed
  --file <csv>              Input CSV file
  --dry-run                 Print commands without executing
  -h, --help                Show this help

Environment:
  MAX_THREADS_PER_NODE      Cap cores used per node (default: 32)
EOF
}

parse_list() {
    local input="$1"
    input="${input//,/ }"
    echo "$input"
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --nodes)
            NODES_ARG="$2"; shift 2;;
        --ranks-per-node)
            RANKS_PER_NODE_ARG="$2"; shift 2;;
        --threads)
            THREADS_ARG="$2"; shift 2;;
        --launcher)
            LAUNCHER="$2"; shift 2;;
        --strong)
            DO_STRONG=1; shift 1;;
        --weak)
            DO_WEAK=1; shift 1;;
        --outdir)
            OUTDIR="$2"; shift 2;;
        --n)
            BASE_N="$2"; shift 2;;
        --steps)
            STEPS="$2"; shift 2;;
        --seed)
            SEED="$2"; shift 2;;
        --file)
            FILE="$2"; shift 2;;
        --dry-run)
            DRY_RUN=1; shift 1;;
        -h|--help)
            usage; exit 0;;
        *)
            echo "Unknown option: $1" >&2
            usage
            exit 1;;
    esac
done

if [ "$DO_STRONG" -eq 0 ] && [ "$DO_WEAK" -eq 0 ]; then
    DO_STRONG=1
fi

# Resolve file to absolute path
if [[ "$FILE" != /* ]]; then
    FILE="$PROJECT_ROOT/$FILE"
fi
if [ ! -f "$FILE" ]; then
    echo "Error: Input file not found: $FILE" >&2
    exit 1
fi

# Output directory
if [ -z "$OUTDIR" ]; then
    timestamp=$(date +%Y%m%d_%H%M%S)
    OUTDIR="$PROJECT_ROOT/benchmark/uniform_fmm_${timestamp}"
fi
mkdir -p "$OUTDIR/logs" "$OUTDIR/plots" "$OUTDIR/tmp"

# Find executables
find_exe() {
    local name="$1"
    local candidates=(
        "$PROJECT_ROOT/build-release/$name"
        "$PROJECT_ROOT/build/$name"
        "$PROJECT_ROOT/build-debug/$name"
    )
    for c in "${candidates[@]}"; do
        if [ -x "$c" ]; then
            echo "$c"
            return 0
        fi
    done
    if [ "$DRY_RUN" -eq 1 ]; then
        echo "$name"
        return 0
    fi
    return 1
}

SIM_EXE=$(find_exe simulate || true)
if [ -z "$SIM_EXE" ]; then
    echo "Error: simulate executable not found (build-release/build/build-debug)." >&2
    exit 1
fi

# Detect launcher
if [ "$LAUNCHER" = "auto" ]; then
    if command -v srun >/dev/null 2>&1 && [ -n "${SLURM_JOB_ID:-}" ]; then
        LAUNCHER="srun"
    elif command -v mpirun >/dev/null 2>&1; then
        LAUNCHER="mpirun"
    elif command -v mpiexec >/dev/null 2>&1; then
        LAUNCHER="mpiexec"
    else
        LAUNCHER="none"
    fi
fi

# Host/system info
HOSTNAME=$(hostname || echo unknown)
GIT_HASH=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)
DATE_STR=$(date)

if ! command -v python3 >/dev/null 2>&1; then
    if [ "$DRY_RUN" -eq 0 ]; then
        echo "Error: python3 is required for statistics and timing." >&2
        exit 1
    else
        echo "Warning: python3 not found; dry-run only." >&2
    fi
fi

cat > "$OUTDIR/metadata.txt" <<EOF
DATE=$DATE_STR
HOST=$HOSTNAME
GIT_HASH=$GIT_HASH
PROJECT_ROOT=$PROJECT_ROOT
LAUNCHER=$LAUNCHER
OMP_PROC_BIND=${OMP_PROC_BIND:-close}
OMP_PLACES=${OMP_PLACES:-cores}
EOF

CSV_FILE="$OUTDIR/results.csv"

cat > "$CSV_FILE" <<EOF
timestamp,git_hash,study,mode,tuning_param,launcher,nodes,ranks_per_node,threads,total_cores,n,steps,seed,p,leaf,depth,depth_bias,near_radius,softening,eval_ms_median,eval_ms_min,eval_ms_max,eval_ms_std,sim_ms_median,sim_ms_min,sim_ms_max,sim_ms_std,m2l_ms_median
EOF

# Parse lists
read -r -a NODES_LIST <<< "$(parse_list "$NODES_ARG")"
read -r -a RPN_LIST <<< "$(parse_list "$RANKS_PER_NODE_ARG")"
read -r -a THREADS_LIST <<< "$(parse_list "$THREADS_ARG")"

P_VALUES=(${FMM_P_VALUES:-$P_VALUES_DEFAULT})
LEAF_VALUES=(${FMM_LEAF_VALUES:-$LEAF_VALUES_DEFAULT})
NEAR_VALUES=(${FMM_NEAR_VALUES:-$NEAR_VALUES_DEFAULT})
SOFT_VALUES=(${FMM_SOFT_VALUES:-$SOFT_VALUES_DEFAULT})
DEPTH=${FMM_DEPTH:-$DEPTH_DEFAULT}
DEPTH_BIAS_VALUES=(${FMM_DEPTH_BIAS_VALUES:-$DEPTH_BIAS_VALUES_DEFAULT})

# Core count (best effort)
cores_per_node=0
if [ -n "${SLURM_CPUS_ON_NODE:-}" ]; then
    cores_per_node="$SLURM_CPUS_ON_NODE"
elif command -v nproc >/dev/null 2>&1; then
    cores_per_node=$(nproc)
elif command -v sysctl >/dev/null 2>&1; then
    cores_per_node=$(sysctl -n hw.logicalcpu || echo 0)
fi

# Optional cap for cluster allocations (e.g., 32 cores per node on simcl1).
max_threads_per_node=${MAX_THREADS_PER_NODE:-32}
if [ "$max_threads_per_node" -gt 0 ]; then
    if [ "$cores_per_node" -le 0 ] || [ "$max_threads_per_node" -lt "$cores_per_node" ]; then
        cores_per_node="$max_threads_per_node"
    fi
fi

build_launcher_cmd() {
    local nodes="$1"
    local rpn="$2"
    local threads="$3"
    local total_ranks=$((nodes * rpn))
    local cmd=()

    if [ "$LAUNCHER" = "srun" ]; then
        cmd=(srun --exclusive -N "$nodes" --ntasks-per-node "$rpn" --cpus-per-task "$threads")
    elif [ "$LAUNCHER" = "mpirun" ] || [ "$LAUNCHER" = "mpiexec" ]; then
        cmd=($LAUNCHER -np "$total_ranks")
    elif [ "$LAUNCHER" = "none" ]; then
        cmd=()
    else
        echo "Error: unsupported launcher '$LAUNCHER'" >&2
        exit 1
    fi
    echo "${cmd[@]}"
}

threads_for_rpn() {
    local rpn="$1"
    local max_threads=0
    if [ "$cores_per_node" -gt 0 ] && [ "$rpn" -gt 0 ]; then
        max_threads=$((cores_per_node / rpn))
    fi
    local out=()
    for t in "${THREADS_LIST[@]}"; do
        if [ "$max_threads" -gt 0 ] && [ "$t" -gt "$max_threads" ]; then
            continue
        fi
        out+=("$t")
    done
    if [ "${#out[@]}" -eq 0 ]; then
        if [ "$max_threads" -gt 0 ]; then
            out+=("$max_threads")
        else
            out+=("1")
        fi
    fi
    echo "${out[@]}"
}

now_seconds() {
    if command -v python3 >/dev/null 2>&1; then
        python3 - <<'PY'
import time
print(time.time())
PY
    else
        date +%s
    fi
}

compute_stats() {
    python3 - "$@" <<'PY'
import math, sys, statistics
values = [float(v) for v in sys.argv[1:]]
if not values:
    print("nan,nan,nan,nan")
    raise SystemExit(0)
values_sorted = sorted(values)
median = statistics.median(values_sorted)
min_v = values_sorted[0]
max_v = values_sorted[-1]
std = statistics.pstdev(values_sorted) if len(values_sorted) > 1 else 0.0
print(f"{median},{min_v},{max_v},{std}")
PY
}

parse_max_time_seconds() {
    local pattern="$1"
    local logfile="$2"
    awk -v pat="$pattern" '
        $0 ~ pat {
            if ($NF+0 > max) { max=$NF+0 }
        }
        END { if (max > 0) { print max } }
    ' "$logfile"
}

run_command() {
    local log_file="$1"
    shift
    local cmd=("$@")

    if [ "$DRY_RUN" -eq 1 ]; then
        echo "DRY-RUN: ${cmd[*]}"
        return 0
    fi

    "${cmd[@]}" 2>&1 | tee "$log_file"
}

run_eval_once() {
    local nodes="$1"
    local rpn="$2"
    local threads="$3"
    local n="$4"
    local p="$5"
    local leaf="$6"
    local depth="$7"
    local depth_bias="$8"
    local near="${9}"
    local soft="${10}"
    local rep_label="${11}"

    local total_cores=$((nodes * rpn * threads))
    local log_file="$OUTDIR/logs/eval_${rep_label}_n${n}_p${p}_leaf${leaf}_d${depth}_bias${depth_bias}_r${rpn}_t${threads}_n${nodes}.log"

    local launcher_cmd
    launcher_cmd=$(build_launcher_cmd "$nodes" "$rpn" "$threads")

    local eval_steps=1
    local eval_t_end="${eval_steps}h"
    local cmd=(env OMP_NUM_THREADS="$threads" OMP_PROC_BIND=close OMP_PLACES=cores)
    if [ -n "$launcher_cmd" ]; then
        cmd+=($launcher_cmd)
    fi
    cmd+=("$SIM_EXE" --file "$FILE" --dt "$DT_STR" --t_end "$eval_t_end" --vs "$eval_t_end" \
          --vs_dir "$OUTDIR/tmp" --method fmm --fmm-p "$p" --fmm-leaf "$leaf" \
          --fmm-depth "$depth" --fmm-depth-bias "$depth_bias" --fmm-near-radius "$near" --softening "$soft" \
          --bodies "$n" --benchmark --log)

    if [ "$DRY_RUN" -eq 1 ]; then
        echo "0,"
        return 0
    fi

    local start
    local end
    start=$(now_seconds)
    run_command "$log_file" "${cmd[@]}" >/dev/null
    end=$(now_seconds)

    local eval_sec
    eval_sec=$(parse_max_time_seconds "FMM_EVAL_TIME" "$log_file" || true)
    if [ -z "$eval_sec" ]; then
        eval_sec=$(python3 - <<PY
import sys
print(float("$end") - float("$start"))
PY
)
    fi

    local eval_ms
    eval_ms=$(python3 - <<PY
print(float("$eval_sec") * 1000.0)
PY
)

    local m2l_sec
    m2l_sec=$(parse_max_time_seconds "FMM_UNIFORM_M2L_TIME" "$log_file" || true)
    if [ -n "$m2l_sec" ]; then
        local m2l_ms
        m2l_ms=$(python3 - <<PY
print(float("$m2l_sec") * 1000.0)
PY
)
        echo "$eval_ms,$m2l_ms"
        return 0
    fi

    echo "$eval_ms,"
}

run_sim_once() {
    local nodes="$1"
    local rpn="$2"
    local threads="$3"
    local n="$4"
    local p="$5"
    local leaf="$6"
    local depth="$7"
    local depth_bias="$8"
    local near="${9}"
    local soft="${10}"
    local steps="${11}"
    local rep_label="${12}"

    local log_file="$OUTDIR/logs/sim_${rep_label}_n${n}_p${p}_leaf${leaf}_d${depth}_bias${depth_bias}_r${rpn}_t${threads}_n${nodes}.log"

    local launcher_cmd
    launcher_cmd=$(build_launcher_cmd "$nodes" "$rpn" "$threads")

    local t_end="${steps}h"
    local cmd=(env OMP_NUM_THREADS="$threads" OMP_PROC_BIND=close OMP_PLACES=cores)
    if [ -n "$launcher_cmd" ]; then
        cmd+=($launcher_cmd)
    fi
    cmd+=("$SIM_EXE" --file "$FILE" --dt "$DT_STR" --t_end "$t_end" --vs "$VS_STR" \
          --vs_dir "$OUTDIR/tmp" --method fmm --fmm-p "$p" --fmm-leaf "$leaf" \
          --fmm-depth "$depth" --fmm-depth-bias "$depth_bias" --fmm-near-radius "$near" --softening "$soft" \
          --bodies "$n" --benchmark)

    if [ "$DRY_RUN" -eq 1 ]; then
        echo "0"
        return 0
    fi

    local start
    local end
    start=$(now_seconds)
    run_command "$log_file" "${cmd[@]}" >/dev/null
    end=$(now_seconds)

    local total_ms
    total_ms=$(python3 - <<PY
print((float("$end") - float("$start")) * 1000.0)
PY
)
    local per_step_ms
    per_step_ms=$(python3 - <<PY
print(float("$total_ms") / float("$steps"))
PY
)
    echo "$per_step_ms"
}

check_oversubscription() {
    local rpn="$1"
    local threads="$2"
    if [ "$cores_per_node" -gt 0 ]; then
        local needed=$((rpn * threads))
        if [ "$needed" -gt "$cores_per_node" ]; then
            echo "Warning: oversubscription detected: ranks_per_node * threads = $needed > cores_per_node=$cores_per_node (skipping config)" >&2
            return 1
        fi
    fi
    return 0
}

run_config() {
    local study="$1"
    local mode="$2"
    local tuning_param="$3"
    local nodes="$4"
    local rpn="$5"
    local threads="$6"
    local n="$7"
    local steps="$8"
    local p="$9"
    local leaf="${10}"
    local depth="${11}"
    local depth_bias="${12}"
    local near="${13}"
    local soft="${14}"

    if ! check_oversubscription "$rpn" "$threads"; then
        return 0
    fi

    local eval_values=()
    local m2l_values=()
    local sim_values=()

    for ((w=1; w<=WARMUP; w++)); do
        run_eval_once "$nodes" "$rpn" "$threads" "$n" "$p" "$leaf" "$depth" "$depth_bias" "$near" "$soft" "warmup${w}" >/dev/null || true
        run_sim_once "$nodes" "$rpn" "$threads" "$n" "$p" "$leaf" "$depth" "$depth_bias" "$near" "$soft" "$steps" "warmup${w}" >/dev/null || true
    done

    for ((r=1; r<=REPS; r++)); do
        local eval_out
        eval_out=$(run_eval_once "$nodes" "$rpn" "$threads" "$n" "$p" "$leaf" "$depth" "$depth_bias" "$near" "$soft" "rep${r}")
        local eval_ms
        local m2l_ms
        eval_ms=$(echo "$eval_out" | awk -F',' '{print $1}')
        m2l_ms=$(echo "$eval_out" | awk -F',' '{print $2}')
        eval_values+=("$eval_ms")
        if [ -n "$m2l_ms" ]; then
            m2l_values+=("$m2l_ms")
        fi

        local sim_ms
        sim_ms=$(run_sim_once "$nodes" "$rpn" "$threads" "$n" "$p" "$leaf" "$depth" "$depth_bias" "$near" "$soft" "$steps" "rep${r}")
        sim_values+=("$sim_ms")
    done

    local eval_stats
    local sim_stats
    local eval_median eval_min eval_max eval_std
    local sim_median sim_min sim_max sim_std
    eval_stats=$(compute_stats "${eval_values[@]}")
    sim_stats=$(compute_stats "${sim_values[@]}")
    IFS=',' read -r eval_median eval_min eval_max eval_std <<< "$eval_stats"
    IFS=',' read -r sim_median sim_min sim_max sim_std <<< "$sim_stats"

    local m2l_median=""
    if [ "${#m2l_values[@]}" -gt 0 ]; then
        local m2l_stats
        m2l_stats=$(compute_stats "${m2l_values[@]}")
        IFS=',' read -r m2l_median _ _ _ <<< "$m2l_stats"
    fi

    local total_cores=$((nodes * rpn * threads))
    local timestamp
    timestamp=$(date +%Y-%m-%dT%H:%M:%S)

    cat >> "$CSV_FILE" <<EOF
$timestamp,$GIT_HASH,$study,$mode,$tuning_param,$LAUNCHER,$nodes,$rpn,$threads,$total_cores,$n,$steps,$SEED,$p,$leaf,$depth,$depth_bias,$near,$soft,$eval_median,$eval_min,$eval_max,$eval_std,$sim_median,$sim_min,$sim_max,$sim_std,$m2l_median
EOF
}

# Scaling sweeps (strong/weak)
read -r -a _base_threads_list <<< "$(threads_for_rpn "${RPN_LIST[0]}")"
base_threads=${_base_threads_list[0]}
base_total_cores=$((NODES_LIST[0] * RPN_LIST[0] * base_threads))
if [ "$base_total_cores" -le 0 ]; then
    base_total_cores=1
fi

if [ "$DO_STRONG" -eq 1 ]; then
    for nodes in "${NODES_LIST[@]}"; do
        for rpn in "${RPN_LIST[@]}"; do
            read -r -a threads_list <<< "$(threads_for_rpn "$rpn")"
            for threads in "${threads_list[@]}"; do
                n="$BASE_N"
                run_config "scaling" "strong" "" "$nodes" "$rpn" "$threads" "$n" "$STEPS" \
                           "${P_VALUES[0]}" "${LEAF_VALUES[0]}" "$DEPTH" "${DEPTH_BIAS_VALUES[0]}" \
                           "${NEAR_VALUES[0]}" "${SOFT_VALUES[0]}"
            done
        done
    done
fi

if [ "$DO_WEAK" -eq 1 ]; then
    for nodes in "${NODES_LIST[@]}"; do
        for rpn in "${RPN_LIST[@]}"; do
            read -r -a threads_list <<< "$(threads_for_rpn "$rpn")"
            for threads in "${threads_list[@]}"; do
                total_cores=$((nodes * rpn * threads))
                n=$((BASE_N * total_cores / base_total_cores))
                run_config "scaling" "weak" "" "$nodes" "$rpn" "$threads" "$n" "$STEPS" \
                           "${P_VALUES[0]}" "${LEAF_VALUES[0]}" "$DEPTH" "${DEPTH_BIAS_VALUES[0]}" \
                           "${NEAR_VALUES[0]}" "${SOFT_VALUES[0]}"
            done
        done
    done
fi

# Tuning sweeps (baseline layout)
BASE_NODES=${NODES_LIST[0]}
BASE_RPN=${RPN_LIST[0]}
read -r -a BASE_THREADS_LIST <<< "$(threads_for_rpn "$BASE_RPN")"
BASE_THREADS=${BASE_THREADS_LIST[0]}

for leaf in "${LEAF_VALUES[@]}"; do
    run_config "tuning" "tuning" "leaf" "$BASE_NODES" "$BASE_RPN" "$BASE_THREADS" "$BASE_N" "$STEPS" \
               "${P_VALUES[0]}" "$leaf" "$DEPTH" "${DEPTH_BIAS_VALUES[0]}" "${NEAR_VALUES[0]}" "${SOFT_VALUES[0]}"
done

if [ "${#DEPTH_BIAS_VALUES[@]}" -gt 1 ]; then
    for depth_bias in "${DEPTH_BIAS_VALUES[@]}"; do
        for leaf in "${LEAF_VALUES[@]}"; do
            run_config "tuning" "tuning" "leaf_bias" "$BASE_NODES" "$BASE_RPN" "$BASE_THREADS" "$BASE_N" "$STEPS" \
                       "${P_VALUES[0]}" "$leaf" "$DEPTH" "$depth_bias" "${NEAR_VALUES[0]}" "${SOFT_VALUES[0]}"
        done
    done
fi

for p in "${P_VALUES[@]}"; do
    run_config "tuning" "tuning" "p" "$BASE_NODES" "$BASE_RPN" "$BASE_THREADS" "$BASE_N" "$STEPS" \
               "$p" "${LEAF_VALUES[0]}" "$DEPTH" "${DEPTH_BIAS_VALUES[0]}" "${NEAR_VALUES[0]}" "${SOFT_VALUES[0]}"
done

for soft in "${SOFT_VALUES[@]}"; do
    run_config "tuning" "tuning" "softening" "$BASE_NODES" "$BASE_RPN" "$BASE_THREADS" "$BASE_N" "$STEPS" \
               "${P_VALUES[0]}" "${LEAF_VALUES[0]}" "$DEPTH" "${DEPTH_BIAS_VALUES[0]}" "${NEAR_VALUES[0]}" "$soft"
done

if [ "${#NEAR_VALUES[@]}" -gt 1 ]; then
    for near in "${NEAR_VALUES[@]}"; do
        run_config "tuning" "tuning" "near" "$BASE_NODES" "$BASE_RPN" "$BASE_THREADS" "$BASE_N" "$STEPS" \
                   "${P_VALUES[0]}" "${LEAF_VALUES[0]}" "$DEPTH" "${DEPTH_BIAS_VALUES[0]}" "$near" "${SOFT_VALUES[0]}"
    done
fi

# Plotting convenience
if command -v python3 >/dev/null 2>&1; then
    python3 "$PROJECT_ROOT/scripts/plot_benchmark_uniform_fmm.py" --csv "$CSV_FILE" --outdir "$OUTDIR/plots" || true
else
    echo "Warning: python3 not found; skipping plots." >&2
fi

echo "Benchmark complete. Results: $CSV_FILE"
