#!/bin/bash

#SBATCH --partition=all
#SBATCH --job-name="compare_600k"
#SBATCH --nodes=4
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --time=02:00:00
#SBATCH --exclusive

set -e
set -o pipefail

# Compare FMM vs BH at 600k bodies and generate simple gnuplot.

if [[ "$1" == "-h" || "$1" == "--help" ]]; then
    echo "Usage: benchmark_600k_compare.sh [dt] [t_end] [vs] [theta] [fmm_order] [fmm_leaf] [nodes] [threads]"
    echo "Defaults: dt=1h t_end=1h vs=1h theta=1.05 fmm_order=4 fmm_leaf=100 nodes=4 threads=\$SLURM_CPUS_PER_TASK or 8"
    echo "Optional env: FMM_DEPTH_BIAS (default 0)"
    exit 0
fi

# Resolve project root
if [ -n "$SLURM_SUBMIT_DIR" ]; then
    PROJECT_ROOT="$SLURM_SUBMIT_DIR"
elif [ -n "${BASH_SOURCE[0]}" ]; then
    SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    PROJECT_ROOT="$(cd "$SCRIPT_DIR" && pwd)"
else
    PROJECT_ROOT="$(pwd)"
fi

cd "$PROJECT_ROOT" || {
    echo "Error: Cannot change to project root directory: $PROJECT_ROOT" >&2
    exit 1
}

file="$PROJECT_ROOT/data/scenario2_600000.csv"
if [ ! -f "$file" ]; then
    echo "Error: 600k dataset not found at $file" >&2
    exit 1
fi

dt=${1:-"1h"}
t_end=${2:-"1h"}
vs=${3:-"1h"}
theta=${4:-"1.05"}
fmm_order=${5:-"4"}
fmm_leaf=${6:-"100"}
nodes=${7:-"4"}
threads=${8:-${SLURM_CPUS_PER_TASK:-"8"}}
fmm_depth_bias=${FMM_DEPTH_BIAS:-0}

if [ -n "${SLURM_JOB_NUM_NODES:-}" ] && [ "$SLURM_JOB_NUM_NODES" -gt 0 ] && [ "$nodes" -gt "$SLURM_JOB_NUM_NODES" ]; then
    echo "Warning: nodes=$nodes exceeds SLURM allocation ($SLURM_JOB_NUM_NODES); clamping." >&2
    nodes="$SLURM_JOB_NUM_NODES"
fi
if [ -n "${SLURM_CPUS_PER_TASK:-}" ] && [ "$SLURM_CPUS_PER_TASK" -gt 0 ] && [ "$threads" -gt "$SLURM_CPUS_PER_TASK" ]; then
    echo "Warning: threads=$threads exceeds SLURM_CPUS_PER_TASK ($SLURM_CPUS_PER_TASK); clamping." >&2
    threads="$SLURM_CPUS_PER_TASK"
fi
if [ "$nodes" -lt 1 ]; then
    nodes=1
fi
if [ "$threads" -lt 1 ]; then
    threads=1
fi

simulate_binary="$PROJECT_ROOT/build/simulate"
if [ ! -x "$simulate_binary" ]; then
    echo "Error: Simulation binary not found: $simulate_binary" >&2
    echo "Build first: cd build && cmake .. && make" >&2
    exit 1
fi

timestamp=$(date +%Y%m%d_%H%M%S)
out_dir="$PROJECT_ROOT/benchmark/compare_scenario2_600000_dt_${dt}_tend_${t_end}_vs_${vs}_$timestamp"
mkdir -p "$out_dir"

log_fmm="$out_dir/fmm.log"
log_bh="$out_dir/bh.log"

run_cmd() {
    local method="$1"
    if [ -n "$SLURM_JOB_ID" ]; then
        OMP_NUM_THREADS="$threads" srun --export=ALL --exclusive \
            --nodes "$nodes" \
            --ntasks "$nodes" \
            --ntasks-per-node 1 \
            --cpus-per-task "$threads" \
            "$simulate_binary" \
            --file "$file" --dt "$dt" --t_end "$t_end" --vs "$vs" \
            --method "$method" "$@" --bodies 600000 --log --benchmark
    else
        OMP_NUM_THREADS="$threads" \
        mpirun -np "$nodes" "$simulate_binary" \
            --file "$file" --dt "$dt" --t_end "$t_end" --vs "$vs" \
            --method "$method" "$@" --bodies 600000 --log --benchmark
    fi
}

echo "Running FMM (p=$fmm_order, leaf=$fmm_leaf, depth_bias=$fmm_depth_bias)..."
run_cmd fmm --fmm-p "$fmm_order" --fmm-leaf "$fmm_leaf" --fmm-depth-bias "$fmm_depth_bias" >"$log_fmm" 2>&1

echo "Running BH (theta=$theta)..."
run_cmd bh --theta "$theta" >"$log_bh" 2>&1

extract_time() {
    local log="$1"
    local t
    t=$(rg -n "SIMULATION_TIME" "$log" | tail -1 | awk '{print $2}')
    if [ -z "$t" ]; then
        t=$(rg -n "TOTAL_TIME" "$log" | tail -1 | awk '{print $2}')
    fi
    echo "${t:-na}"
}

fmm_time=$(extract_time "$log_fmm")
bh_time=$(extract_time "$log_bh")

data_file="$out_dir/data_compare.dat"
cat >"$data_file" <<EOF
method runtime
FMM $fmm_time
BH $bh_time
EOF

plot_file="$out_dir/plot_compare_600k.png"
gnuplot <<EOF
set terminal pngcairo size 900,600 enhanced font "Arial,12"
set output "$plot_file"
set title "FMM vs BH Runtime (600k bodies)\\n(nodes=$nodes, threads=$threads, dt=$dt, t_end=$t_end)"
set style data histograms
set style fill solid 0.8 border -1
set boxwidth 0.6
set ylabel "Simulation Time (s)"
set grid ytics
plot "$data_file" using 2:xtic(1) title ""
EOF

echo "Done."
echo "Logs: $log_fmm, $log_bh"
echo "Data: $data_file"
echo "Plot: $plot_file"
