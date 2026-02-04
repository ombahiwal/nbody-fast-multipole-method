#!/bin/bash

#SBATCH --partition=all
#SBATCH --nodelist=simcl1n[1-4]
#SBATCH --job-name="bnchmrk"
#SBATCH --output=benchmark_output.out
#SBATCH --error=benchmark_error.err
#SBATCH --time=02:00:00
#SBATCH --nodes=4
#SBATCH --exclusive

# Exit immediately if a command exits with a non-zero status
set -e
set -x

# =============================================================================
# Benchmark Script - N-body Simulation Performance Testing
# =============================================================================
# This script runs comprehensive benchmarks varying:
#   - Number of bodies
#   - OpenMP thread count
#   - MPI node count
#   - Accuracy parameter (order for FMM)
#
# Note: FMM logs include FMM_BUILD_TIME and FMM_EVAL_TIME when --log is enabled.
# Note: MPI FMM uses Morton partition + LET exchange (distributed FMM).
#
# Usage:
#   sbatch benchmark.sh [input_file] [dt] [t_end] [vs] [theta] [method] [fmm_order] [fmm_leaf] [fmm_depth]
#   or set METHOD/FMM_ORDER/FMM_LEAF/FMM_DEPTH environment variables
#
# Defaults:
#   input_file: data/scenario2_300000.csv
#   dt: 1h
#   t_end: 1d
#   vs: 1d
#   theta: 1.05 (Barnes-Hut only)
#   method: all | bh | fmm (default: all)
#   Optional env:
#     FMM_LEAF_AUTO=1      # auto-select leaf size per N (uniform FMM only)
#     FMM_LEAF_TARGET=100  # base leaf at N=300k (used by auto)
#     FMM_THETA=0.5        # uniform FMM MAC parameter
#     FMM_ADAPTIVE_THETA=0.5 # adaptive FMM MAC parameter
#     MIN_FMM_DEPTH=5      # guard against too-shallow fixed depth
#     WARN_SHALLOW_DEPTH=1 # set 0 to disable depth guard
# =============================================================================

# Script directory (project root)
# Get absolute path to script directory, handling both direct execution and sbatch
if [ -n "$SLURM_SUBMIT_DIR" ]; then
    # Running under SLURM - use submission directory
    PROJECT_ROOT="$SLURM_SUBMIT_DIR"
elif [ -n "${BASH_SOURCE[0]}" ]; then
    # Direct execution - get script directory and go up to project root
    SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
else
    # Fallback to current directory
    PROJECT_ROOT="$(pwd)"
fi

# Change to project root directory
cd "$PROJECT_ROOT" || {
    echo "Error: Cannot change to project root directory: $PROJECT_ROOT" >&2
    exit 1
}

# Verify we're in the project root
if [ ! -f "CMakeLists.txt" ]; then
    echo "Error: Must run from project root directory" >&2
    echo "Current directory: $(pwd)" >&2
    echo "Expected file: CMakeLists.txt" >&2
    exit 1
fi

# Default Parameters
file=${1:-"data/scenario2_300000.csv"}
dt=${2:-"1h"}
t_end=${3:-"1d"}
vs=${4:-"1d"}
theta=${5:-"1.05"}
method=${6:-${METHOD:-"all"}}
fmm_order=${7:-${FMM_ORDER:-"3"}}
fmm_leaf=${8:-${FMM_LEAF:-"100"}}
fmm_depth=${9:-${FMM_DEPTH:-"-1"}}
fmm_depth_bias=${FMM_DEPTH_BIAS:-"0"}
fmm_adaptive_default=${FMM_ADAPTIVE:-0}
fmm_theta=${FMM_THETA:-"0.5"}
fmm_adaptive_theta=${FMM_ADAPTIVE_THETA:-"0.8"}
fmm_adaptive_task_depth=${FMM_ADAPTIVE_TASK_DEPTH:-"-1"}
fmm_leaf_adaptive=${FMM_LEAF_ADAPTIVE:-"200"}
fmm_depth_adaptive=${FMM_DEPTH_ADAPTIVE:-"$fmm_depth"}
fmm_leaf_auto=${FMM_LEAF_AUTO:-0}
min_fmm_depth=${MIN_FMM_DEPTH:-"5"}
warn_shallow_depth=${WARN_SHALLOW_DEPTH:-0}
softening=${SOFTENING:-"1e-11"}
fmm_near_radius=${FMM_NEAR_RADIUS:-1}
validate_csv_enabled=${VALIDATE_CSV:-1}
validate_csv_n=${VALIDATE_N:-2000}
validate_csv_sample=${VALIDATE_SAMPLE:-500}
validate_csv_seed=${VALIDATE_SEED:-42}

# Optional FMM-only sweeps (enabled by default)
sweep_fmm_leaf=${SWEEP_FMM_LEAF:-1}
sweep_fmm_depth=${SWEEP_FMM_DEPTH:-1}
sweep_fmm_grid=${SWEEP_FMM_GRID:-1}
sweep_fmm_adaptive=${SWEEP_FMM_ADAPTIVE:-1}
compare_fmm_modes=${COMPARE_FMM_MODES:-1}
fmm_leaf_values=(${FMM_LEAF_VALUES:-"100 200 400"})
fmm_depth_values=(${FMM_DEPTH_VALUES:-"-1 3 4 5"})
fmm_order_values=(${FMM_ORDER_VALUES:-"3 4 5"})
# Adaptive sweep values: use 0 for uniform baseline, >0 as adaptive-theta values.
fmm_adaptive_values=(${FMM_ADAPTIVE_VALUES:-"0 0.6 0.8 1.0"})
# Weak scaling enabled by default; set WEAK_SCALE=0 to disable.
weak_scale_enabled=${WEAK_SCALE:-1}
# Bodies per thread for weak scaling (per MPI rank thread count).
weak_bodies_per_thread=${WEAK_BODIES_PER_THREAD:-"2500"}

method=$(echo "$method" | tr '[:upper:]' '[:lower:]')

choose_leaf_for_n() {
    local n=$1
    local target=${FMM_LEAF_TARGET:-"100"}
    local base=300000
    local min_leaf=25
    local max_leaf=400
    local leaf=$target

    if [ "$n" -le 0 ]; then
        echo "$leaf"
        return
    fi

    if [ "$n" -ge "$base" ]; then
        leaf=$target
        while [ $((leaf * 8)) -le "$max_leaf" ] && [ $((n / base)) -ge 8 ]; do
            leaf=$((leaf * 2))
            n=$((n / 8))
        done
    else
        leaf=$target
        while [ $((leaf / 2)) -ge "$min_leaf" ] && [ $((base / n)) -ge 8 ]; do
            leaf=$((leaf / 2))
            base=$((base / 8))
        done
    fi

    if [ "$leaf" -lt "$min_leaf" ]; then
        leaf=$min_leaf
    elif [ "$leaf" -gt "$max_leaf" ]; then
        leaf=$max_leaf
    fi

    echo "$leaf"
}

guard_depth() {
    local depth=$1
    if [ "$warn_shallow_depth" = "0" ]; then
        return 0
    fi
    if [ "$depth" -ge 0 ] && [ "$min_fmm_depth" -ge 0 ] && [ "$depth" -lt "$min_fmm_depth" ]; then
        echo "Warning: fmm_depth=$depth is below MIN_FMM_DEPTH=$min_fmm_depth. Continuing anyway." >&2
    fi
}
if [ "$method" = "all" ] || [ "$method" = "both" ] || [ "$method" = "compare" ]; then
    echo "Running combined Barnes-Hut + FMM benchmarks..."

    bash "$PROJECT_ROOT/benchmark.sh" "$file" "$dt" "$t_end" "$vs" "$theta" "bh"
    bash "$PROJECT_ROOT/benchmark.sh" "$file" "$dt" "$t_end" "$vs" "$theta" "fmm" "$fmm_order" "$fmm_leaf" "$fmm_depth"

    sanitized_file=$(basename "$file" .csv | tr -c 'A-Za-z0-9' '_')
    bh_dir="$PROJECT_ROOT/benchmark/${sanitized_file}_dt_${dt}_tend_${t_end}_vs_${vs}_bh_theta_${theta}"
    fmm_dir="$PROJECT_ROOT/benchmark/${sanitized_file}_dt_${dt}_tend_${t_end}_vs_${vs}_fmm_p_${fmm_order}"
    compare_dir="$PROJECT_ROOT/benchmark/compare_${sanitized_file}_dt_${dt}_tend_${t_end}_vs_${vs}"
    mkdir -p "$compare_dir"

    if command -v python3 &> /dev/null; then
        python3 "$PROJECT_ROOT/benchmark/plot_compare_methods.py" \
            --bh "$bh_dir" \
            --fmm "$fmm_dir" \
            --out "$compare_dir/plot_compare_methods.png" \
            --out-dir "$compare_dir"
    else
        echo "Warning: python3 not found; skipping compare plot." >&2
    fi

    echo "Comparison complete."
    echo "BH dir:  $bh_dir"
    echo "FMM dir: $fmm_dir"
    echo "Plot:    $compare_dir/plot_compare_methods.png"
    exit 0
fi

if [ "$method" = "bh" ]; then
    accuracy_label="theta"
    fixed_accuracy="$theta"
else
    accuracy_label="order"
    fixed_accuracy="$fmm_order"
fi

# Convert relative paths to absolute
if [[ "$file" != /* ]]; then
    # Relative path - make absolute
    file="$PROJECT_ROOT/$file"
fi

# Verify input file exists
if [ ! -f "$file" ]; then
    echo "Error: Input file not found: $file" >&2
    exit 1
fi

# Determine scenario save path (matches simulate's output naming)
input_dir="$(dirname "$file")"
input_filename="$(basename "$file")"
input_stem="${input_filename%.*}"
if [[ "$input_stem" == scenario1* ]]; then
    scenario_base="scenario1"
elif [[ "$input_stem" == scenario2* ]]; then
    scenario_base="scenario2"
else
    scenario_base="$input_stem"
fi
scenario_save_path="$input_dir/${scenario_base}_save.csv"


# Setup Benchmark Directory (absolute paths)
sanitized_file=$(basename "$file" .csv | tr -c 'A-Za-z0-9' '_')
timestamp=$(date +%Y%m%d_%H%M%S)
if [ "$method" = "bh" ]; then
    accuracy_tag="theta_${theta}"
else
    accuracy_tag="p_${fmm_order}"
fi
benchmark_dir="$PROJECT_ROOT/benchmark/${sanitized_file}_dt_${dt}_tend_${t_end}_vs_${vs}_${method}_${accuracy_tag}"
mkdir -p "$benchmark_dir/vs_outputs"
log_dir="$benchmark_dir/logs"
mkdir -p "$log_dir"

# Data and Plot Files (absolute paths)
data_bodies_file="$benchmark_dir/data_bodies.dat"
data_bodies_csv="$benchmark_dir/data_bodies.csv"
plot_bodies_file="$benchmark_dir/plot_bodies.png"

data_threads_file="$benchmark_dir/data_threads.dat"
data_threads_csv="$benchmark_dir/data_threads.csv"
plot_threads_file="$benchmark_dir/plot_threads.png"

data_nodes_file="$benchmark_dir/data_nodes.dat"
data_nodes_csv="$benchmark_dir/data_nodes.csv"
plot_nodes_file="$benchmark_dir/plot_nodes.png"

# Optional FMM uniform vs adaptive comparison outputs
data_bodies_uniform_file="$benchmark_dir/data_bodies_uniform.dat"
data_bodies_adaptive_file="$benchmark_dir/data_bodies_adaptive.dat"
data_threads_uniform_file="$benchmark_dir/data_threads_uniform.dat"
data_threads_adaptive_file="$benchmark_dir/data_threads_adaptive.dat"
data_nodes_uniform_file="$benchmark_dir/data_nodes_uniform.dat"
data_nodes_adaptive_file="$benchmark_dir/data_nodes_adaptive.dat"
plot_bodies_compare_file="$benchmark_dir/plot_bodies_fmm_compare.png"
plot_threads_compare_file="$benchmark_dir/plot_threads_fmm_compare.png"
plot_nodes_compare_file="$benchmark_dir/plot_nodes_fmm_compare.png"
plot_bodies_uniform_file="$benchmark_dir/plot_bodies_fmm_uniform.png"
plot_bodies_adaptive_file="$benchmark_dir/plot_bodies_fmm_adaptive.png"
plot_threads_uniform_file="$benchmark_dir/plot_threads_fmm_uniform.png"
plot_threads_adaptive_file="$benchmark_dir/plot_threads_fmm_adaptive.png"
plot_nodes_uniform_file="$benchmark_dir/plot_nodes_fmm_uniform.png"
plot_nodes_adaptive_file="$benchmark_dir/plot_nodes_fmm_adaptive.png"

if [ "$method" = "bh" ]; then
    data_accuracy_file="$benchmark_dir/data_theta.dat"
else
    data_accuracy_file="$benchmark_dir/data_order.dat"
fi
plot_theta_file="$benchmark_dir/plot_theta.png"
reference_state_file="$benchmark_dir/${scenario_base}_${accuracy_label}_reference.csv"

# Optional separate accuracy sweep outputs for uniform/adaptive FMM
data_accuracy_uniform_file="$benchmark_dir/data_order_uniform.dat"
data_accuracy_adaptive_file="$benchmark_dir/data_order_adaptive.dat"
plot_accuracy_uniform_file="$benchmark_dir/plot_order_uniform.png"
plot_accuracy_adaptive_file="$benchmark_dir/plot_order_adaptive.png"

# Weak scaling outputs
data_weak_file="$benchmark_dir/data_weak.dat"
plot_weak_file="$benchmark_dir/plot_weak.png"

# Optional FMM sweep outputs
data_leaf_file="$benchmark_dir/data_fmm_leaf.dat"
plot_leaf_file="$benchmark_dir/plot_fmm_leaf.png"
reference_leaf_state_file="$benchmark_dir/${scenario_base}_leaf_reference.csv"

data_depth_file="$benchmark_dir/data_fmm_depth.dat"
plot_depth_file="$benchmark_dir/plot_fmm_depth.png"
reference_depth_state_file="$benchmark_dir/${scenario_base}_depth_reference.csv"

data_grid_file="$benchmark_dir/data_fmm_grid.dat"
plot_grid_file="$benchmark_dir/plot_fmm_grid.png"
reference_grid_state_file="$benchmark_dir/${scenario_base}_grid_reference.csv"

data_adaptive_file="$benchmark_dir/data_fmm_adaptive.dat"
plot_adaptive_file="$benchmark_dir/plot_fmm_adaptive.png"
reference_adaptive_state_file="$benchmark_dir/${scenario_base}_adaptive_reference.csv"

# Initialize data files with headers
echo "bodies nodes threads simulation_time" > "$data_bodies_file"
echo "bodies,nodes,threads,simulation_time" > "$data_bodies_csv"
echo "nodes threads simulation_time speedup efficiency" > "$data_threads_file"
echo "nodes,threads,simulation_time,speedup,efficiency" > "$data_threads_csv"
echo "threads nodes simulation_time speedup efficiency" > "$data_nodes_file"
echo "threads,nodes,simulation_time,speedup,efficiency" > "$data_nodes_csv"
echo "nodes threads bodies simulation_time" > "$data_weak_file"
if [ "$method" = "bh" ]; then
    echo "theta runtime mean_rel_err energy_drift relative_energy_error" > "$data_accuracy_file"
else
    echo "order runtime mean_rel_err energy_drift relative_energy_error" > "$data_accuracy_file"
fi

if [ "$method" = "fmm" ] && [ "$compare_fmm_modes" != "0" ]; then
    echo "order runtime mean_rel_err energy_drift relative_energy_error" > "$data_accuracy_uniform_file"
    echo "order runtime mean_rel_err energy_drift relative_energy_error" > "$data_accuracy_adaptive_file"
fi

if [ "$method" = "fmm" ] && [ "$sweep_fmm_leaf" != "0" ]; then
    echo "leaf runtime mean_rel_err energy_drift relative_energy_error" > "$data_leaf_file"
fi

if [ "$method" = "fmm" ] && [ "$sweep_fmm_depth" != "0" ]; then
    echo "depth runtime mean_rel_err energy_drift relative_energy_error" > "$data_depth_file"
fi

if [ "$method" = "fmm" ] && [ "$sweep_fmm_grid" != "0" ]; then
    echo "order leaf runtime mean_rel_err energy_drift relative_energy_error" > "$data_grid_file"
fi
if [ "$method" = "fmm" ] && [ "$sweep_fmm_adaptive" != "0" ]; then
    echo "adaptive_theta runtime mean_rel_err energy_drift relative_energy_error" > "$data_adaptive_file"
fi

if [ "$method" = "fmm" ] && [ "$compare_fmm_modes" != "0" ]; then
    echo "bodies nodes threads simulation_time" > "$data_bodies_uniform_file"
    echo "bodies nodes threads simulation_time" > "$data_bodies_adaptive_file"
    echo "nodes threads simulation_time speedup efficiency" > "$data_threads_uniform_file"
    echo "nodes threads simulation_time speedup efficiency" > "$data_threads_adaptive_file"
    echo "threads nodes simulation_time speedup efficiency" > "$data_nodes_uniform_file"
    echo "threads nodes simulation_time speedup efficiency" > "$data_nodes_adaptive_file"
fi

# Parameter Ranges
body_counts=(10000 50000 100000 200000 300000)
node_counts=(1 2 3 4)
# Sweep threads up to 32 (clamped by allocation).
thread_counts=(1 2 4 6 8 10 12 16 20 24 28 32)
if [ "$method" = "bh" ]; then
    accuracy_values=(0.1 0.5 0.7 0.9 1.05 1.2 1.4 1.5 2.0)
else
    accuracy_values=(2 3 4 5 6 7)
fi

# Optional overrides for smaller/local runs:
#   BODY_COUNTS="1000 5000"
#   NODE_COUNTS="1 2"
#   THREAD_COUNTS="1 2 4 8"
#   ACCURACY_VALUES="2 3 4"
if [ -n "${BODY_COUNTS:-}" ]; then
    read -r -a body_counts <<<"$BODY_COUNTS"
fi
if [ -n "${NODE_COUNTS:-}" ]; then
    read -r -a node_counts <<<"$NODE_COUNTS"
fi
if [ -n "${THREAD_COUNTS:-}" ]; then
    read -r -a thread_counts <<<"$THREAD_COUNTS"
fi
if [ -n "${ACCURACY_VALUES:-}" ]; then
    read -r -a accuracy_values <<<"$ACCURACY_VALUES"
fi

# Check if we're on cluster (SLURM) or local
if [ -n "$SLURM_JOB_ID" ]; then
    IS_CLUSTER=true
else
    IS_CLUSTER=false
    echo "Warning: Not running on SLURM cluster. Using local MPI."
    echo "For proper benchmarks, submit via: sbatch benchmark.sh"
fi

# Determine allocation limits (best-effort) and clamp ranges to respect them.
max_nodes_allocated=${SLURM_JOB_NUM_NODES:-${SLURM_NNODES:-0}}
if [ -z "$max_nodes_allocated" ] || [ "$max_nodes_allocated" -le 0 ]; then
    max_nodes_allocated=0
fi
max_threads_allocated=${SLURM_CPUS_PER_TASK:-0}
if [ -z "$max_threads_allocated" ] || [ "$max_threads_allocated" -le 0 ]; then
    max_threads_allocated=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)
fi

if [ "$max_nodes_allocated" -gt 0 ]; then
    filtered_nodes=()
    for n in "${node_counts[@]}"; do
        if [ "$n" -le "$max_nodes_allocated" ]; then
            filtered_nodes+=("$n")
        fi
    done
    node_counts=("${filtered_nodes[@]}")
fi

if [ "${#node_counts[@]}" -eq 0 ]; then
    if [ "$max_nodes_allocated" -gt 0 ]; then
        node_counts=("$max_nodes_allocated")
    else
        node_counts=(1)
    fi
fi

if [ "$max_threads_allocated" -gt 0 ]; then
    filtered_threads=()
    for t in "${thread_counts[@]}"; do
        if [ "$t" -le "$max_threads_allocated" ]; then
            filtered_threads+=("$t")
        fi
    done
    thread_counts=("${filtered_threads[@]}")
fi

if [ "${#thread_counts[@]}" -eq 0 ]; then
    if [ "$max_threads_allocated" -gt 0 ]; then
        thread_counts=("$max_threads_allocated")
    else
        thread_counts=(1)
    fi
fi

# Build Directory and Simulation Binary (absolute paths)
BUILD_DIR="$PROJECT_ROOT/build"
if [ ! -d "$BUILD_DIR" ]; then
    echo "Error: Build directory not found: $BUILD_DIR" >&2
    echo "Please build the project first: cd build && cmake .. && make" >&2
    exit 1
fi

simulate_binary="$BUILD_DIR/simulate"

# Check if the simulation binary exists and is executable
if [ ! -x "$simulate_binary" ]; then
    echo "Error: Simulation binary '$simulate_binary' not found or not executable."
    exit 1
fi

# Function to Run Simulation
# Arguments:
#   1. bodies
#   2. nodes
#   3. threads
#   4. accuracy parameter (theta or order)
#   5. fmm adaptive flag (0/1, optional)
#   6. benchmark mode (1=disable outputs, 0=write final CSV/PVD, optional)
#   7. adaptive theta (optional; overrides FMM_ADAPTIVE_THETA for this run)
# Returns:
#   simulation_time total_time initial_energy final_energy energy_drift
run_simulation() {
    local bodies=$1
    local nodes=$2
    local threads=$3
    local current_param=$4
    local adaptive_flag=${5:-$fmm_adaptive_default}
    local benchmark_mode=${6:-1}
    local adaptive_theta_override=${7:-$fmm_adaptive_theta}
    if [ "$IS_CLUSTER" = true ] && [ -n "${SLURM_CPUS_PER_TASK:-}" ] && [ "$threads" -gt "$SLURM_CPUS_PER_TASK" ]; then
        echo "Warning: Requested threads ($threads) exceed SLURM_CPUS_PER_TASK ($SLURM_CPUS_PER_TASK); capping." >&2
        threads="$SLURM_CPUS_PER_TASK"
    fi
    local param_tag
    param_tag=$(echo "$current_param" | tr -c 'A-Za-z0-9._-' '_')
    local run_tag="b${bodies}_n${nodes}_t${threads}_${accuracy_label}${param_tag}"
    local log_base="$log_dir/run_${run_tag}_$(date +%Y%m%d_%H%M%S)"
    local log_file="${log_base}.log"
    local benchmark_arg=""
    if [ "$benchmark_mode" != "0" ]; then
        benchmark_arg="--benchmark"
    fi

    # Set the number of OpenMP threads
    export OMP_NUM_THREADS=$threads

    local algo_args=""
    if [ "$method" = "bh" ]; then
        algo_args="--method bh --theta $current_param"
    else
        local current_leaf="$fmm_leaf"
        local current_depth="$fmm_depth"
        if [ "$adaptive_flag" != "0" ]; then
            current_leaf="$fmm_leaf_adaptive"
            current_depth="$fmm_depth_adaptive"
        fi
        if [ "$fmm_leaf_auto" != "0" ] && [ "$adaptive_flag" = "0" ]; then
            current_leaf="$(choose_leaf_for_n "$bodies")"
        fi
        guard_depth "$current_depth"
        algo_args="--method fmm --fmm-p $current_param --fmm-leaf $current_leaf --fmm-depth $current_depth --fmm-depth-bias $fmm_depth_bias --fmm-near-radius $fmm_near_radius --fmm-theta $fmm_theta"
        if [ "$adaptive_flag" != "0" ]; then
            algo_args="$algo_args --fmm-adaptive --fmm-adaptive-theta $adaptive_theta_override"
        fi
    fi

    # Run the simulation and capture output
    local exit_code=0
    if [ "$IS_CLUSTER" = true ]; then
        # Change to build directory for execution
        cd "$BUILD_DIR"
        # Use per-task log files for SLURM; rank 0 log is parsed for metrics.
        srun --export=ALL --exclusive \
            --nodes "$nodes" \
            --ntasks "$nodes" \
            --ntasks-per-node 1 \
            --cpus-per-task "$threads" \
            --output "${log_base}_%t.log" \
            --error "${log_base}_%t.log" \
            "$simulate_binary" \
            --file "$file" --dt "$dt" --t_end "$t_end" --vs "$vs" \
            --vs_dir "$benchmark_dir/vs_outputs" $algo_args --bodies "$bodies" --log $benchmark_arg || exit_code=$?
        cd "$PROJECT_ROOT"
        if [ -f "${log_base}_0.log" ]; then
            log_file="${log_base}_0.log"
        else
            # Fallback: pick the first task log if rank 0 log is missing.
            log_file=$(ls -1 "${log_base}_"*.log 2>/dev/null | head -1)
        fi
    else
        # Local MPI: scale ranks with the requested node count
        cd "$BUILD_DIR"
        mpirun -np "$nodes" "$simulate_binary" \
            --file "$file" --dt "$dt" --t_end "$t_end" --vs "$vs" \
            --vs_dir "$benchmark_dir/vs_outputs" $algo_args --bodies "$bodies" $benchmark_arg >"$log_file" 2>&1 || exit_code=$?
        cd "$PROJECT_ROOT"
    fi

    # Check if simulation failed
    if [ $exit_code -ne 0 ]; then
        echo "Warning: Simulation failed with exit code $exit_code for ${accuracy_label}=$current_param" >&2
        echo "Log file: $log_file" >&2
        echo "Last 20 lines of output:" >&2
        tail -20 "$log_file" >&2
    fi

    # Extract SIMULATION_TIME, TOTAL_TIME, and energy metrics
    simulation_time=$(grep "SIMULATION_TIME" "$log_file" 2>/dev/null | awk '{print $2}' | tail -1 || true)
    total_time=$(grep "TOTAL_TIME" "$log_file" 2>/dev/null | awk '{print $2}' | tail -1 || true)
    initial_energy=$(grep "INITIAL_ENERGY" "$log_file" 2>/dev/null | awk '{print $2}' | tail -1 || true)
    final_energy=$(grep "FINAL_ENERGY" "$log_file" 2>/dev/null | awk '{print $2}' | tail -1 || true)
    energy_drift=$(grep "ENERGY_DRIFT" "$log_file" 2>/dev/null | awk '{print $2}' | tail -1 || true)

    # Handle cases where metrics aren't found
    simulation_time=${simulation_time:-na}
    total_time=${total_time:-na}
    initial_energy=${initial_energy:-na}
    final_energy=${final_energy:-na}
    energy_drift=${energy_drift:-na}

    # Debug output if metrics are missing
    if [ "$simulation_time" = "na" ] || [ "$total_time" = "na" ] || [ "$energy_drift" = "na" ]; then
        echo "Warning: Missing metrics for bodies=$bodies nodes=$nodes threads=$threads ${accuracy_label}=$current_param" >&2
        echo "SIMULATION_TIME found: $simulation_time" >&2
        echo "TOTAL_TIME found: $total_time" >&2
        echo "ENERGY_DRIFT found: $energy_drift" >&2
        if [ "$energy_drift" = "na" ]; then
            echo "Log file: $log_file" >&2
            echo "Last 10 lines of simulation output:" >&2
            tail -10 "$log_file" >&2
        fi
    fi

    echo "$simulation_time $total_time $initial_energy $final_energy $energy_drift"
}

select_runtime() {
    local metrics=$1
    local sim_time
    local total_time
    sim_time=$(echo "$metrics" | awk '{print $1}')
    total_time=$(echo "$metrics" | awk '{print $2}')
    if [ -z "$sim_time" ] || [ "$sim_time" = "na" ]; then
        echo "$total_time"
    else
        echo "$sim_time"
    fi
}

compute_accuracy_error() {
    local method=$1
    local current_param=$2
    local current_leaf=$3
    local current_depth=$4
    local adaptive_flag=${5:-0}
    local adaptive_theta_override=${6:-$fmm_adaptive_theta}

    if [ "$validate_csv_enabled" = "0" ]; then
        echo "na"
        return
    fi

    local validate_binary="$BUILD_DIR/validate_fmm"
    if [ ! -x "$validate_binary" ]; then
        echo "na"
        return
    fi

    local args=("$validate_binary" --csv "$file" --n "$validate_csv_n" --sample "$validate_csv_sample" --seed "$validate_csv_seed" --softening "$softening")
    if [ "$method" = "bh" ]; then
        args+=(--theta "$current_param")
    else
        args+=(--p "$current_param" --leaf "$current_leaf" --depth "$current_depth" --near-radius "$fmm_near_radius")
        if [ "$adaptive_flag" != "0" ]; then
            args+=(--adaptive --adaptive-theta "$adaptive_theta_override" --adaptive-task-depth "$fmm_adaptive_task_depth")
        fi
    fi

    local output
    output=$("${args[@]}" 2>/dev/null) || {
        echo "na"
        return
    }

    local line
    if [ "$method" = "bh" ]; then
        line=$(echo "$output" | grep -m1 "BH : mean |a_bh-a_dir|")
    else
        line=$(echo "$output" | grep -m1 "FMM: mean |a_fmm-a_dir|")
    fi
    if [ -z "$line" ]; then
        echo "na"
        return
    fi
    echo "$line" | awk -F'= ' '{print $2}' | awk -F',' '{print $1}'
}

# =======================
# Phase 1: Runtime vs. Number of Bodies
# =======================
fixed_nodes=4
fixed_threads=32
if [ "$max_nodes_allocated" -gt 0 ] && [ "$fixed_nodes" -gt "$max_nodes_allocated" ]; then
    echo "Warning: fixed_nodes=$fixed_nodes exceeds allocation ($max_nodes_allocated). Clamping." >&2
    fixed_nodes="$max_nodes_allocated"
fi
if [ "$max_threads_allocated" -gt 0 ] && [ "$fixed_threads" -gt "$max_threads_allocated" ]; then
    echo "Warning: fixed_threads=$fixed_threads exceeds per-task allocation ($max_threads_allocated). Clamping." >&2
    fixed_threads="$max_threads_allocated"
fi
# Accuracy parameter (theta for BH, order for FMM)
fixed_param="$fixed_accuracy"
# Extract body count from filename if possible, otherwise use default
if [[ "$file" =~ scenario2_([0-9]+)\.csv ]]; then
    fixed_bodies=${BASH_REMATCH[1]}
    echo "Auto-detected body count from filename: $fixed_bodies"
else
    fixed_bodies=300000  # Default for new dataset
fi

cat > "$benchmark_dir/benchmark_meta.json" <<EOF
{
  "method": "$method",
  "accuracy_label": "$accuracy_label",
  "accuracy_value": "$fixed_param",
  "fixed_nodes": $fixed_nodes,
  "fixed_threads": $fixed_threads,
  "fixed_bodies": $fixed_bodies,
  "fmm_order": $fmm_order,
  "fmm_leaf": $fmm_leaf,
  "fmm_leaf_adaptive": $fmm_leaf_adaptive,
  "fmm_depth": $fmm_depth,
  "fmm_depth_bias": $fmm_depth_bias,
  "fmm_depth_adaptive": "$fmm_depth_adaptive",
  "fmm_near_radius": $fmm_near_radius,
  "fmm_theta": $fmm_theta,
  "fmm_adaptive_theta": $fmm_adaptive_theta,
  "fmm_adaptive_default": $fmm_adaptive_default
}
EOF

echo "Starting Phase 1: Runtime vs. Number of Bodies"
for bodies in "${body_counts[@]}"; do
    metrics=$(run_simulation "$bodies" "$fixed_nodes" "$fixed_threads" "$fixed_param")
    runtime=$(select_runtime "$metrics")
    echo "$bodies $fixed_nodes $fixed_threads $runtime" >> "$data_bodies_file"
    echo "$bodies,$fixed_nodes,$fixed_threads,$runtime" >> "$data_bodies_csv"
done
echo "Phase 1 completed."

# =======================
# Phase 2: Runtime vs. OpenMP Threads
# =======================
echo "Starting Phase 2: Runtime vs. OpenMP Threads"
threads_base_time=""
for threads in "${thread_counts[@]}"; do
    metrics=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$threads" "$fixed_param")
    runtime=$(select_runtime "$metrics")
    if [ -z "$threads_base_time" ] && [ "$runtime" != "na" ]; then
        threads_base_time="$runtime"
    fi
    speedup="na"
    efficiency="na"
    if [ -n "$threads_base_time" ] && [ "$threads_base_time" != "na" ] && [ "$runtime" != "na" ]; then
        if ! speedup=$(
python3 - "$threads_base_time" "$runtime" <<'PY' 2>/dev/null
import sys
try:
    base = float(sys.argv[1])
    current = float(sys.argv[2])
    if current == 0.0:
        raise ZeroDivisionError
    print(f"{base / current:.6f}")
except Exception:
    raise SystemExit(1)
PY
        ); then
            speedup="na"
        fi
        if [ "$speedup" != "na" ]; then
            if ! efficiency=$(
python3 - "$speedup" "$threads" <<'PY' 2>/dev/null
import sys
try:
    speedup = float(sys.argv[1])
    threads = float(sys.argv[2])
    if threads == 0.0:
        raise ZeroDivisionError
    print(f"{(speedup / threads) * 100.0:.6f}")
except Exception:
    raise SystemExit(1)
PY
            ); then
                efficiency="na"
            fi
        fi
    fi
    echo "$fixed_nodes $threads $runtime $speedup $efficiency" >> "$data_threads_file"
    echo "$fixed_nodes,$threads,$runtime,$speedup,$efficiency" >> "$data_threads_csv"
done
echo "Phase 2 completed."

# =======================
# Phase 3: Runtime vs. MPI Nodes (fixed threads per rank)
# =======================
echo "Starting Phase 3: Runtime vs. MPI Nodes (fixed threads/rank=${fixed_threads})"
nodes_base_time=""
for nodes in "${node_counts[@]}"; do
    metrics=$(run_simulation "$fixed_bodies" "$nodes" "$fixed_threads" "$fixed_param")
    runtime=$(select_runtime "$metrics")
    if [ -z "$nodes_base_time" ] && [ "$runtime" != "na" ]; then
        nodes_base_time="$runtime"
    fi
    speedup="na"
    efficiency="na"
    if [ -n "$nodes_base_time" ] && [ "$nodes_base_time" != "na" ] && [ "$runtime" != "na" ]; then
        if ! speedup=$(
python3 - "$nodes_base_time" "$runtime" <<'PY' 2>/dev/null
import sys
try:
    base = float(sys.argv[1])
    current = float(sys.argv[2])
    if current == 0.0:
        raise ZeroDivisionError
    print(f"{base / current:.6f}")
except Exception:
            raise SystemExit(1)
PY
        ); then
            speedup="na"
        fi
        if [ "$speedup" != "na" ]; then
            if ! efficiency=$(
python3 - "$speedup" "$nodes" <<'PY' 2>/dev/null
import sys
try:
    speedup = float(sys.argv[1])
    nodes = float(sys.argv[2])
    if nodes == 0.0:
        raise ZeroDivisionError
    print(f"{(speedup / nodes) * 100.0:.6f}")
except Exception:
    raise SystemExit(1)
PY
            ); then
                efficiency="na"
            fi
        fi
    fi
    echo "$fixed_threads $nodes $runtime $speedup $efficiency" >> "$data_nodes_file"
    echo "$fixed_threads,$nodes,$runtime,$speedup,$efficiency" >> "$data_nodes_csv"
done
echo "Phase 3 completed."

# =======================
# Phase 3b: Weak Scaling (fixed threads per rank, bodies ∝ total threads)
# =======================
if [ "$weak_scale_enabled" != "0" ]; then
    echo "Starting Phase 3b: Weak Scaling (bodies per thread=$weak_bodies_per_thread)"
    for nodes in "${node_counts[@]}"; do
        total_threads=$((nodes * fixed_threads))
        bodies=$((total_threads * weak_bodies_per_thread))
        if [ "$bodies" -lt 1 ]; then
            echo "Skipping nodes=$nodes (computed bodies < 1)." >&2
            continue
        fi
        metrics=$(run_simulation "$bodies" "$nodes" "$fixed_threads" "$fixed_param")
        runtime=$(select_runtime "$metrics")
        echo "$nodes $fixed_threads $bodies $runtime" >> "$data_weak_file"
    done
    echo "Phase 3b completed."
fi

# =======================
# Optional Phase 3c: Uniform vs Adaptive FMM runtime comparison
# =======================
if [ "$method" = "fmm" ] && [ "$compare_fmm_modes" != "0" ]; then
    echo "Starting Phase 3c: Uniform vs Adaptive FMM runtime comparison"

    # Bodies sweep (fixed nodes/threads)
    for bodies in "${body_counts[@]}"; do
        metrics_uniform=$(run_simulation "$bodies" "$fixed_nodes" "$fixed_threads" "$fixed_param" 0 1)
        runtime_uniform=$(select_runtime "$metrics_uniform")
        echo "$bodies $fixed_nodes $fixed_threads $runtime_uniform" >> "$data_bodies_uniform_file"

        metrics_adaptive=$(run_simulation "$bodies" "$fixed_nodes" "$fixed_threads" "$fixed_param" 1 1 "$fmm_adaptive_theta")
        runtime_adaptive=$(select_runtime "$metrics_adaptive")
        echo "$bodies $fixed_nodes $fixed_threads $runtime_adaptive" >> "$data_bodies_adaptive_file"
    done

    # Threads sweep (fixed bodies/nodes)
    threads_base_time_uniform=""
    threads_base_time_adaptive=""
    for threads in "${thread_counts[@]}"; do
        metrics_uniform=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$threads" "$fixed_param" 0 1)
        runtime_uniform=$(select_runtime "$metrics_uniform")
        if [ -z "$threads_base_time_uniform" ] && [ "$runtime_uniform" != "na" ]; then
            threads_base_time_uniform="$runtime_uniform"
        fi
        speedup_uniform="na"
        efficiency_uniform="na"
        if [ -n "$threads_base_time_uniform" ] && [ "$threads_base_time_uniform" != "na" ] && [ "$runtime_uniform" != "na" ]; then
            if speedup_uniform=$(python3 - "$threads_base_time_uniform" "$runtime_uniform" <<'PY' 2>/dev/null
import sys
try:
    base = float(sys.argv[1])
    current = float(sys.argv[2])
    if current == 0.0:
        raise ZeroDivisionError
    print(f"{base / current:.6f}")
except Exception:
    raise SystemExit(1)
PY
            ); then
                efficiency_uniform=$(python3 - "$speedup_uniform" "$threads" <<'PY' 2>/dev/null
import sys
try:
    speedup = float(sys.argv[1])
    threads = float(sys.argv[2])
    if threads == 0.0:
        raise ZeroDivisionError
    print(f"{(speedup / threads) * 100.0:.6f}")
except Exception:
    raise SystemExit(1)
PY
                )
            else
                speedup_uniform="na"
                efficiency_uniform="na"
            fi
        fi
        echo "$fixed_nodes $threads $runtime_uniform $speedup_uniform $efficiency_uniform" >> "$data_threads_uniform_file"

        metrics_adaptive=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$threads" "$fixed_param" 1 1 "$fmm_adaptive_theta")
        runtime_adaptive=$(select_runtime "$metrics_adaptive")
        if [ -z "$threads_base_time_adaptive" ] && [ "$runtime_adaptive" != "na" ]; then
            threads_base_time_adaptive="$runtime_adaptive"
        fi
        speedup_adaptive="na"
        efficiency_adaptive="na"
        if [ -n "$threads_base_time_adaptive" ] && [ "$threads_base_time_adaptive" != "na" ] && [ "$runtime_adaptive" != "na" ]; then
            if speedup_adaptive=$(python3 - "$threads_base_time_adaptive" "$runtime_adaptive" <<'PY' 2>/dev/null
import sys
try:
    base = float(sys.argv[1])
    current = float(sys.argv[2])
    if current == 0.0:
        raise ZeroDivisionError
    print(f"{base / current:.6f}")
except Exception:
    raise SystemExit(1)
PY
            ); then
                efficiency_adaptive=$(python3 - "$speedup_adaptive" "$threads" <<'PY' 2>/dev/null
import sys
try:
    speedup = float(sys.argv[1])
    threads = float(sys.argv[2])
    if threads == 0.0:
        raise ZeroDivisionError
    print(f"{(speedup / threads) * 100.0:.6f}")
except Exception:
    raise SystemExit(1)
PY
                )
            else
                speedup_adaptive="na"
                efficiency_adaptive="na"
            fi
        fi
        echo "$fixed_nodes $threads $runtime_adaptive $speedup_adaptive $efficiency_adaptive" >> "$data_threads_adaptive_file"
    done

    # Nodes sweep (fixed bodies/threads)
    nodes_base_time_uniform=""
    nodes_base_time_adaptive=""
    for nodes in "${node_counts[@]}"; do
        metrics_uniform=$(run_simulation "$fixed_bodies" "$nodes" "$fixed_threads" "$fixed_param" 0 1)
        runtime_uniform=$(select_runtime "$metrics_uniform")
        if [ -z "$nodes_base_time_uniform" ] && [ "$runtime_uniform" != "na" ]; then
            nodes_base_time_uniform="$runtime_uniform"
        fi
        speedup_uniform="na"
        efficiency_uniform="na"
        if [ -n "$nodes_base_time_uniform" ] && [ "$nodes_base_time_uniform" != "na" ] && [ "$runtime_uniform" != "na" ]; then
            if speedup_uniform=$(python3 - "$nodes_base_time_uniform" "$runtime_uniform" <<'PY' 2>/dev/null
import sys
try:
    base = float(sys.argv[1])
    current = float(sys.argv[2])
    if current == 0.0:
        raise ZeroDivisionError
    print(f"{base / current:.6f}")
except Exception:
    raise SystemExit(1)
PY
            ); then
                efficiency_uniform=$(python3 - "$speedup_uniform" "$nodes" <<'PY' 2>/dev/null
import sys
try:
    speedup = float(sys.argv[1])
    nodes = float(sys.argv[2])
    if nodes == 0.0:
        raise ZeroDivisionError
    print(f"{(speedup / nodes) * 100.0:.6f}")
except Exception:
    raise SystemExit(1)
PY
                )
            else
                speedup_uniform="na"
                efficiency_uniform="na"
            fi
        fi
        echo "$fixed_threads $nodes $runtime_uniform $speedup_uniform $efficiency_uniform" >> "$data_nodes_uniform_file"

        metrics_adaptive=$(run_simulation "$fixed_bodies" "$nodes" "$fixed_threads" "$fixed_param" 1 1 "$fmm_adaptive_theta")
        runtime_adaptive=$(select_runtime "$metrics_adaptive")
        if [ -z "$nodes_base_time_adaptive" ] && [ "$runtime_adaptive" != "na" ]; then
            nodes_base_time_adaptive="$runtime_adaptive"
        fi
        speedup_adaptive="na"
        efficiency_adaptive="na"
        if [ -n "$nodes_base_time_adaptive" ] && [ "$nodes_base_time_adaptive" != "na" ] && [ "$runtime_adaptive" != "na" ]; then
            if speedup_adaptive=$(python3 - "$nodes_base_time_adaptive" "$runtime_adaptive" <<'PY' 2>/dev/null
import sys
try:
    base = float(sys.argv[1])
    current = float(sys.argv[2])
    if current == 0.0:
        raise ZeroDivisionError
    print(f"{base / current:.6f}")
except Exception:
    raise SystemExit(1)
PY
            ); then
                efficiency_adaptive=$(python3 - "$speedup_adaptive" "$nodes" <<'PY' 2>/dev/null
import sys
try:
    speedup = float(sys.argv[1])
    nodes = float(sys.argv[2])
    if nodes == 0.0:
        raise ZeroDivisionError
    print(f"{(speedup / nodes) * 100.0:.6f}")
except Exception:
    raise SystemExit(1)
PY
                )
            else
                speedup_adaptive="na"
                efficiency_adaptive="na"
            fi
        fi
        echo "$fixed_threads $nodes $runtime_adaptive $speedup_adaptive $efficiency_adaptive" >> "$data_nodes_adaptive_file"
    done

    echo "Phase 3c completed."
fi

# =======================
# Phase 4: Runtime and Energy Drift vs. Accuracy
# =======================
echo "Starting Phase 4: Runtime and Energy Drift vs. $accuracy_label"

# Sort accuracy values
sorted_accuracy_values=($(printf "%s\n" "${accuracy_values[@]}" | sort -n))

# Choose reference (smallest theta or largest FMM order)
if [ "$method" = "bh" ]; then
    reference_param=${sorted_accuracy_values[0]}
    attempt_values=("${sorted_accuracy_values[@]}")
    echo "Reference $accuracy_label: $reference_param"
    echo "Note: Very small theta values make the simulation much slower (close to O(N²) complexity)."
else
    last_index=$((${#sorted_accuracy_values[@]} - 1))
    reference_param=${sorted_accuracy_values[$last_index]}
    attempt_values=()
    for ((i=last_index; i>=0; i--)); do
        attempt_values+=("${sorted_accuracy_values[$i]}")
    done
    echo "Reference $accuracy_label: $reference_param"
    echo "Note: Higher expansion orders are more accurate but slower."
fi

# Try to run the reference simulation, but allow fallback to next value if it fails
reference_found=false
for attempt_param in "${attempt_values[@]}"; do
    echo "Attempting reference run with $accuracy_label: $attempt_param"
    metrics_ref=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$attempt_param" "$fmm_adaptive_default" 1)
    simulation_time_ref=$(echo "$metrics_ref" | awk '{print $1}')
    total_time_ref=$(echo "$metrics_ref" | awk '{print $2}')
    runtime_ref=$(select_runtime "$metrics_ref")
    initial_energy_ref=$(echo "$metrics_ref" | awk '{print $3}')
    final_energy_ref=$(echo "$metrics_ref" | awk '{print $4}')
    energy_drift_ref=$(echo "$metrics_ref" | awk '{print $5}')
    
    if [ "$runtime_ref" != "na" ] && [ "$energy_drift_ref" != "na" ]; then
        reference_param=$attempt_param
        reference_found=true
        echo "Reference run successful with $accuracy_label: $reference_param"
        break
    else
        echo "Warning: Reference run failed for $accuracy_label=$attempt_param, trying next value..." >&2
    fi
done

if [ "$reference_found" = false ]; then
    echo "Error: Could not find a valid reference run. All attempts failed." >&2
    echo "Suggestions:" >&2
    echo "  - Reduce the number of bodies or simulation time" >&2
    echo "  - Check if the simulation binary exists and runs correctly" >&2
    echo "  - Verify input file exists: $file" >&2
    exit 1
fi

echo "Reference run completed: $accuracy_label=$reference_param, RUNTIME=$runtime_ref, ENERGY_DRIFT=$energy_drift_ref"

# Compute direct-sum sampled accuracy for the reference configuration.
if [ "$method" = "fmm" ]; then
    if [ "$fmm_adaptive_default" != "0" ]; then
        validate_leaf="$fmm_leaf_adaptive"
        validate_depth="$fmm_depth_adaptive"
    else
        validate_leaf="$fmm_leaf"
        validate_depth="$fmm_depth"
    fi
else
    validate_leaf="$fmm_leaf"
    validate_depth="$fmm_depth"
fi
mean_rel_err_ref=$(compute_accuracy_error "$method" "$reference_param" "$validate_leaf" "$validate_depth" "$fmm_adaptive_default" "$fmm_adaptive_theta")

# Record reference metrics with baseline errors (relative error = 1.0 for baseline)
echo "$reference_param $runtime_ref $mean_rel_err_ref $energy_drift_ref 1.0" >> "$data_accuracy_file"
if [ "$method" = "fmm" ] && [ "$compare_fmm_modes" != "0" ]; then
    echo "$reference_param $runtime_ref $mean_rel_err_ref $energy_drift_ref 1.0" >> "$data_accuracy_uniform_file"
fi

# Run simulations for other accuracy values (skip the reference since we already ran it)
for current_param in "${sorted_accuracy_values[@]}"; do
    if [ "$current_param" = "$reference_param" ]; then
        continue
    fi
    echo "Running benchmark simulation with $accuracy_label: $current_param"

    metrics=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$current_param" "$fmm_adaptive_default" 1)
    simulation_time=$(echo "$metrics" | awk '{print $1}')
    total_time=$(echo "$metrics" | awk '{print $2}')
    runtime=$(select_runtime "$metrics")
    initial_energy=$(echo "$metrics" | awk '{print $3}')
    final_energy=$(echo "$metrics" | awk '{print $4}')
    energy_drift=$(echo "$metrics" | awk '{print $5}')

    if [ "$energy_drift" != "na" ] && [ "$energy_drift_ref" != "na" ]; then
        if ! relative_error=$(
python3 - "$energy_drift" "$energy_drift_ref" <<'PY' 2>/dev/null
import sys
try:
    current = float(sys.argv[1])
    reference = float(sys.argv[2])
    if reference == 0.0:
        raise ZeroDivisionError
    print(f"{current / reference:.6f}")
except Exception:
    raise SystemExit(1)
PY
        ); then
            relative_error="na"
        fi
    else
        relative_error="na"
    fi

    if [ "$runtime" = "na" ] || [ "$energy_drift" = "na" ]; then
        relative_error="na"
    fi

    mean_rel_err=$(compute_accuracy_error "$method" "$current_param" "$validate_leaf" "$validate_depth" "$fmm_adaptive_default" "$fmm_adaptive_theta")

    echo "$accuracy_label: $current_param, RUNTIME: $runtime, Mean Rel Err: $mean_rel_err, Energy Drift: $energy_drift, Relative Error: $relative_error"

    echo "$current_param $runtime $mean_rel_err $energy_drift $relative_error" >> "$data_accuracy_file"
    if [ "$method" = "fmm" ] && [ "$compare_fmm_modes" != "0" ]; then
        echo "$current_param $runtime $mean_rel_err $energy_drift $relative_error" >> "$data_accuracy_uniform_file"
    fi
done

echo "Phase 4 completed."

# =======================
# Optional Phase 4b: Accuracy sweep for adaptive FMM (separate plots)
# =======================
if [ "$method" = "fmm" ] && [ "$compare_fmm_modes" != "0" ]; then
    echo "Starting Phase 4b: Runtime and Error vs. order (adaptive FMM)"

    sorted_accuracy_values=($(printf "%s\n" "${accuracy_values[@]}" | sort -n))
    last_index=$((${#sorted_accuracy_values[@]} - 1))
    reference_param=${sorted_accuracy_values[$last_index]}
    attempt_values=()
    for ((i=last_index; i>=0; i--)); do
        attempt_values+=("${sorted_accuracy_values[$i]}")
    done

    reference_found=false
    for attempt_param in "${attempt_values[@]}"; do
        echo "Attempting adaptive reference run with order=$attempt_param"
        metrics_ref=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$attempt_param" 1 1 "$fmm_adaptive_theta")
        runtime_ref=$(select_runtime "$metrics_ref")
        energy_drift_ref=$(echo "$metrics_ref" | awk '{print $5}')
        if [ "$runtime_ref" != "na" ] && [ "$energy_drift_ref" != "na" ]; then
            reference_param=$attempt_param
            reference_found=true
            break
        fi
        echo "Warning: adaptive reference run failed for order=$attempt_param, trying next value..." >&2
    done

    if [ "$reference_found" = false ]; then
        echo "Error: Could not find a valid adaptive reference run." >&2
        exit 1
    fi

    mean_rel_err_ref=$(compute_accuracy_error "fmm" "$reference_param" "$fmm_leaf_adaptive" "$fmm_depth_adaptive" 1 "$fmm_adaptive_theta")
    echo "$reference_param $runtime_ref $mean_rel_err_ref $energy_drift_ref 1.0" >> "$data_accuracy_adaptive_file"

    for current_param in "${sorted_accuracy_values[@]}"; do
        if [ "$current_param" = "$reference_param" ]; then
            continue
        fi
        echo "Running adaptive accuracy sweep with order=$current_param"
        metrics=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$current_param" 1 1 "$fmm_adaptive_theta")
        runtime=$(select_runtime "$metrics")
        energy_drift=$(echo "$metrics" | awk '{print $5}')

        relative_error="na"
        if [ "$energy_drift" != "na" ] && [ "$energy_drift_ref" != "na" ]; then
            if ! relative_error=$(python3 - "$energy_drift" "$energy_drift_ref" <<'PY' 2>/dev/null
import sys
try:
    current = float(sys.argv[1])
    reference = float(sys.argv[2])
    if reference == 0.0:
        raise ZeroDivisionError
    print(f"{current / reference:.6f}")
except Exception:
    raise SystemExit(1)
PY
            ); then
                relative_error="na"
            fi
        fi

        mean_rel_err=$(compute_accuracy_error "fmm" "$current_param" "$fmm_leaf_adaptive" "$fmm_depth_adaptive" 1 "$fmm_adaptive_theta")
        echo "$current_param $runtime $mean_rel_err $energy_drift $relative_error" >> "$data_accuracy_adaptive_file"
    done

    echo "Phase 4b completed."
fi

# =======================
# Optional: Small-N direct validation for FMM
# =======================
if [ "$method" = "fmm" ]; then
    validate_binary="$BUILD_DIR/validate_fmm"
    if [ -x "$validate_binary" ]; then
        validate_n=${VALIDATE_N:-256}
        validate_seed=${VALIDATE_SEED:-42}
        validate_softening=${SOFTENING:-"1e-11"}
        validate_log="$benchmark_dir/validate_fmm.log"
        validate_data="$benchmark_dir/data_fmm_direct.dat"

        "$validate_binary" \
            --n "$validate_n" \
            --p "$fmm_order" \
            --leaf "$fmm_leaf" \
            --depth "$fmm_depth" \
            --softening "$validate_softening" \
            --box 1.0 \
            --seed "$validate_seed" > "$validate_log" 2>&1

        python3 - "$validate_log" "$validate_data" "$validate_n" "$fmm_order" "$fmm_leaf" "$fmm_depth" "$validate_softening" <<'PY'
import re
import sys

log_path, out_path, n, p, leaf, depth, soft = sys.argv[1:]
mean = "na"
max_rel = "na"
mean_abs = "na"

try:
    with open(log_path, "r", encoding="utf-8") as handle:
        for line in handle:
            if "mean |a_fmm-a_dir|" in line:
                match = re.search(r"= ([0-9.eE+-]+), max = ([0-9.eE+-]+), mean abs = ([0-9.eE+-]+)", line)
                if match:
                    mean, max_rel, mean_abs = match.groups()
except Exception:
    pass

with open(out_path, "w", encoding="utf-8") as handle:
    handle.write("n p leaf depth softening mean_rel max_rel mean_abs\n")
    handle.write(f"{n} {p} {leaf} {depth} {soft} {mean} {max_rel} {mean_abs}\n")
PY
    else
        echo "Warning: validate_fmm binary not found; skipping direct validation." >&2
    fi
fi

# =======================
# Optional Phase 5: Runtime and Error vs. FMM Leaf Size
# =======================
if [ "$method" = "fmm" ] && [ "$sweep_fmm_leaf" != "0" ]; then
    echo "Starting Phase 5: Runtime and Energy Drift vs. FMM leaf size (fixed p=$fmm_order, depth=$fmm_depth)"

    original_fmm_leaf="$fmm_leaf"
    sorted_leaf_values=($(printf "%s\n" "${fmm_leaf_values[@]}" | sort -n))

    # Reference: smallest leaf (usually most accurate, but can be slower)
    leaf_reference_found=false
    for attempt_leaf in "${sorted_leaf_values[@]}"; do
        echo "Attempting leaf reference run with leaf=$attempt_leaf"
        fmm_leaf="$attempt_leaf"
        metrics_ref=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$fmm_order" "$fmm_adaptive_default" 1)
        simulation_time_ref=$(echo "$metrics_ref" | awk '{print $1}')
        total_time_ref=$(echo "$metrics_ref" | awk '{print $2}')
        runtime_ref=$(select_runtime "$metrics_ref")
        energy_drift_ref=$(echo "$metrics_ref" | awk '{print $5}')
        if [ "$runtime_ref" != "na" ] && [ "$energy_drift_ref" != "na" ]; then
            leaf_reference_param="$attempt_leaf"
            leaf_reference_found=true
            break
        fi
        echo "Warning: leaf reference run failed for leaf=$attempt_leaf, trying next value..." >&2
    done

    if [ "$leaf_reference_found" = false ]; then
        echo "Error: Could not find a valid reference run for leaf sweep." >&2
        exit 1
    fi

    mean_rel_err_ref=$(compute_accuracy_error "fmm" "$fmm_order" "$leaf_reference_param" "$fmm_depth" "$fmm_adaptive_default" "$fmm_adaptive_theta")
    echo "$leaf_reference_param $runtime_ref $mean_rel_err_ref $energy_drift_ref 1.0" >> "$data_leaf_file"

    for current_leaf in "${sorted_leaf_values[@]}"; do
        if [ "$current_leaf" = "$leaf_reference_param" ]; then
            continue
        fi
        echo "Running leaf sweep with leaf=$current_leaf"
        fmm_leaf="$current_leaf"

        metrics=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$fmm_order" "$fmm_adaptive_default" 1)
        total_time=$(echo "$metrics" | awk '{print $2}')
        runtime=$(select_runtime "$metrics")
        energy_drift=$(echo "$metrics" | awk '{print $5}')

        relative_error="na"
        if [ "$energy_drift" != "na" ] && [ "$energy_drift_ref" != "na" ]; then
            if ! relative_error=$(python3 - "$energy_drift" "$energy_drift_ref" <<'PY' 2>/dev/null
import sys
try:
    current = float(sys.argv[1])
    reference = float(sys.argv[2])
    if reference == 0.0:
        raise ZeroDivisionError
    print(f"{current / reference:.6f}")
except Exception:
    raise SystemExit(1)
PY
            ); then
                relative_error="na"
            fi
        fi

        mean_rel_err=$(compute_accuracy_error "fmm" "$fmm_order" "$current_leaf" "$fmm_depth" "$fmm_adaptive_default" "$fmm_adaptive_theta")
        echo "$current_leaf $runtime $mean_rel_err $energy_drift $relative_error" >> "$data_leaf_file"
    done

    fmm_leaf="$original_fmm_leaf"
    echo "Phase 5 completed."
fi

# =======================
# Optional Phase 6: Runtime and Error vs. FMM Fixed Depth
# =======================
if [ "$method" = "fmm" ] && [ "$sweep_fmm_depth" != "0" ]; then
    echo "Starting Phase 6: Runtime and Energy Drift vs. FMM fixed depth (fixed p=$fmm_order, leaf=$fmm_leaf)"

    original_fmm_depth="$fmm_depth"
    sorted_depth_values=($(printf "%s\n" "${fmm_depth_values[@]}" | sort -n))

    # Reference: deepest fixed depth (largest value), skipping -1 if present.
    depth_reference_found=false
    for ((i=${#sorted_depth_values[@]}-1; i>=0; i--)); do
        attempt_depth="${sorted_depth_values[$i]}"
        if [ "$attempt_depth" = "-1" ]; then
            continue
        fi
        echo "Attempting depth reference run with depth=$attempt_depth"
        fmm_depth="$attempt_depth"
        metrics_ref=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$fmm_order" "$fmm_adaptive_default" 1)
        simulation_time_ref=$(echo "$metrics_ref" | awk '{print $1}')
        total_time_ref=$(echo "$metrics_ref" | awk '{print $2}')
        runtime_ref=$(select_runtime "$metrics_ref")
        energy_drift_ref=$(echo "$metrics_ref" | awk '{print $5}')
        if [ "$runtime_ref" != "na" ] && [ "$energy_drift_ref" != "na" ]; then
            depth_reference_param="$attempt_depth"
            depth_reference_found=true
            break
        fi
        echo "Warning: depth reference run failed for depth=$attempt_depth, trying next value..." >&2
    done

    # Fallback: allow -1 auto depth as reference if no fixed-depth reference worked.
    if [ "$depth_reference_found" = false ] && printf "%s\n" "${sorted_depth_values[@]}" | grep -qx "-1"; then
        echo "Falling back to depth=-1 (auto) as reference"
        fmm_depth="-1"
        metrics_ref=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$fmm_order" "$fmm_adaptive_default" 1)
        simulation_time_ref=$(echo "$metrics_ref" | awk '{print $1}')
        total_time_ref=$(echo "$metrics_ref" | awk '{print $2}')
        runtime_ref=$(select_runtime "$metrics_ref")
        energy_drift_ref=$(echo "$metrics_ref" | awk '{print $5}')
        if [ "$runtime_ref" != "na" ] && [ "$energy_drift_ref" != "na" ]; then
            depth_reference_param="-1"
            depth_reference_found=true
        fi
    fi

    if [ "$depth_reference_found" = false ]; then
        echo "Error: Could not find a valid reference run for depth sweep." >&2
        exit 1
    fi

    mean_rel_err_ref=$(compute_accuracy_error "fmm" "$fmm_order" "$fmm_leaf" "$depth_reference_param" "$fmm_adaptive_default" "$fmm_adaptive_theta")
    echo "$depth_reference_param $runtime_ref $mean_rel_err_ref $energy_drift_ref 1.0" >> "$data_depth_file"

    for current_depth in "${sorted_depth_values[@]}"; do
        if [ "$current_depth" = "$depth_reference_param" ]; then
            continue
        fi
        echo "Running depth sweep with depth=$current_depth"
        fmm_depth="$current_depth"

        metrics=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$fmm_order" "$fmm_adaptive_default" 1)
        total_time=$(echo "$metrics" | awk '{print $2}')
        runtime=$(select_runtime "$metrics")
        energy_drift=$(echo "$metrics" | awk '{print $5}')

        relative_error="na"
        if [ "$energy_drift" != "na" ] && [ "$energy_drift_ref" != "na" ]; then
            if ! relative_error=$(python3 - "$energy_drift" "$energy_drift_ref" <<'PY' 2>/dev/null
import sys
try:
    current = float(sys.argv[1])
    reference = float(sys.argv[2])
    if reference == 0.0:
        raise ZeroDivisionError
    print(f"{current / reference:.6f}")
except Exception:
    raise SystemExit(1)
PY
            ); then
                relative_error="na"
            fi
        fi

        mean_rel_err=$(compute_accuracy_error "fmm" "$fmm_order" "$fmm_leaf" "$current_depth" "$fmm_adaptive_default" "$fmm_adaptive_theta")
        echo "$current_depth $runtime $mean_rel_err $energy_drift $relative_error" >> "$data_depth_file"
    done

    fmm_depth="$original_fmm_depth"
    echo "Phase 6 completed."
fi

# =======================
# Optional Phase 7: Runtime and Error vs. (p, leaf) grid
# =======================
if [ "$method" = "fmm" ] && [ "$sweep_fmm_grid" != "0" ]; then
    echo "Starting Phase 7: Runtime and Energy Drift vs. (p, leaf) grid (depth=$fmm_depth)"

    original_fmm_leaf="$fmm_leaf"
    sorted_leaf_values=($(printf "%s\n" "${fmm_leaf_values[@]}" | sort -n))
    sorted_order_values=($(printf "%s\n" "${fmm_order_values[@]}" | sort -n))

    # Reference: highest order + smallest leaf (most accurate, usually slowest)
    grid_reference_found=false
    for ((i=${#sorted_order_values[@]}-1; i>=0; i--)); do
        attempt_order="${sorted_order_values[$i]}"
        for attempt_leaf in "${sorted_leaf_values[@]}"; do
            echo "Attempting grid reference run with order=$attempt_order leaf=$attempt_leaf"
            fmm_leaf="$attempt_leaf"
            metrics_ref=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$attempt_order" "$fmm_adaptive_default" 1)
            runtime_ref=$(select_runtime "$metrics_ref")
            energy_drift_ref=$(echo "$metrics_ref" | awk '{print $5}')
            if [ "$runtime_ref" != "na" ] && [ "$energy_drift_ref" != "na" ]; then
                grid_reference_order="$attempt_order"
                grid_reference_leaf="$attempt_leaf"
                grid_reference_found=true
                break 2
            fi
            echo "Warning: grid reference run failed for order=$attempt_order leaf=$attempt_leaf, trying next value..." >&2
        done
    done

    if [ "$grid_reference_found" = false ]; then
        echo "Error: Could not find a valid reference run for grid sweep." >&2
        exit 1
    fi

    mean_rel_err_ref=$(compute_accuracy_error "fmm" "$grid_reference_order" "$grid_reference_leaf" "$fmm_depth" "$fmm_adaptive_default" "$fmm_adaptive_theta")
    echo "$grid_reference_order $grid_reference_leaf $runtime_ref $mean_rel_err_ref $energy_drift_ref 1.0" >> "$data_grid_file"

    for current_order in "${sorted_order_values[@]}"; do
        for current_leaf in "${sorted_leaf_values[@]}"; do
            if [ "$current_order" = "$grid_reference_order" ] && [ "$current_leaf" = "$grid_reference_leaf" ]; then
                continue
            fi
            echo "Running grid sweep with order=$current_order leaf=$current_leaf"
            fmm_leaf="$current_leaf"

            metrics=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$current_order" "$fmm_adaptive_default" 1)
            runtime=$(select_runtime "$metrics")
            energy_drift=$(echo "$metrics" | awk '{print $5}')

            relative_error="na"
            if [ "$energy_drift" != "na" ] && [ "$energy_drift_ref" != "na" ]; then
                if ! relative_error=$(python3 - "$energy_drift" "$energy_drift_ref" <<'PY' 2>/dev/null
import sys
try:
    current = float(sys.argv[1])
    reference = float(sys.argv[2])
    if reference == 0.0:
        raise ZeroDivisionError
    print(f"{current / reference:.6f}")
except Exception:
    raise SystemExit(1)
PY
                ); then
                    relative_error="na"
                fi
            fi

            mean_rel_err=$(compute_accuracy_error "fmm" "$current_order" "$current_leaf" "$fmm_depth" "$fmm_adaptive_default" "$fmm_adaptive_theta")
            echo "$current_order $current_leaf $runtime $mean_rel_err $energy_drift $relative_error" >> "$data_grid_file"
        done
    done

    fmm_leaf="$original_fmm_leaf"
    echo "Phase 7 completed."
fi

# =======================
# Optional Phase 7b: Recommend FMM (p, leaf) from grid sweep
# =======================
if [ "$method" = "fmm" ] && [ -f "$data_grid_file" ]; then
    max_dist=${TUNE_MAX_DIST:-""}
    max_drift=${TUNE_MAX_DRIFT:-""}
    python3 - "$data_grid_file" "$max_dist" "$max_drift" <<'PY'
import sys

path, max_dist, max_drift = sys.argv[1:]
max_dist = float(max_dist) if max_dist not in ("", "na") else None
max_drift = float(max_drift) if max_drift not in ("", "na") else None

best = None
best_any = None

with open(path, "r", encoding="utf-8") as f:
    f.readline()
    for line in f:
        parts = line.strip().split()
        if len(parts) < 5:
            continue
        order, leaf, runtime, dist, drift = parts[:5]
        try:
            order = int(float(order))
            leaf = int(float(leaf))
            runtime = float(runtime)
            dist = float(dist)
            drift = float(drift)
        except Exception:
            continue

        if best_any is None or runtime < best_any[0]:
            best_any = (runtime, order, leaf, dist, drift)

        ok = True
        if max_dist is not None and dist > max_dist:
            ok = False
        if max_drift is not None and drift > max_drift:
            ok = False
        if ok:
            if best is None or runtime < best[0]:
                best = (runtime, order, leaf, dist, drift)

if best is not None:
    runtime, order, leaf, dist, drift = best
    print(f"TUNE_RESULT: best runtime={runtime:.4f}s at p={order}, leaf={leaf}, dist={dist:.3e}, drift={drift:.3e}")
elif best_any is not None:
    runtime, order, leaf, dist, drift = best_any
    print("TUNE_RESULT: no config met constraints; fastest overall:")
    print(f"  runtime={runtime:.4f}s at p={order}, leaf={leaf}, dist={dist:.3e}, drift={drift:.3e}")
PY
fi

# =======================
# Optional Phase 8: Runtime and Error vs. Adaptive FMM
# =======================
if [ "$method" = "fmm" ] && [ "$sweep_fmm_adaptive" != "0" ]; then
    echo "Starting Phase 8: Runtime and Energy Drift vs. adaptive theta (p=$fmm_order, leaf=$fmm_leaf_adaptive, depth=$fmm_depth_adaptive)"

    sorted_adaptive_values=($(printf "%s\n" "${fmm_adaptive_values[@]}" | sort -n))

    adaptive_reference_found=false
    for attempt_adaptive in "${sorted_adaptive_values[@]}"; do
        if [ "$attempt_adaptive" = "0" ]; then
            echo "Attempting adaptive reference run with uniform baseline"
            metrics_ref=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$fmm_order" 0 1)
        else
            echo "Attempting adaptive reference run with adaptive_theta=$attempt_adaptive"
            metrics_ref=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$fmm_order" 1 1 "$attempt_adaptive")
        fi
        runtime_ref=$(select_runtime "$metrics_ref")
        energy_drift_ref=$(echo "$metrics_ref" | awk '{print $5}')
        if [ "$runtime_ref" != "na" ] && [ "$energy_drift_ref" != "na" ]; then
            adaptive_reference_param="$attempt_adaptive"
            adaptive_reference_found=true
            break
        fi
        echo "Warning: adaptive reference run failed for adaptive_theta=$attempt_adaptive, trying next value..." >&2
    done

    if [ "$adaptive_reference_found" = false ]; then
        echo "Error: Could not find a valid reference run for adaptive sweep." >&2
        exit 1
    fi

    if [ "$adaptive_reference_param" = "0" ]; then
        mean_rel_err_ref=$(compute_accuracy_error "fmm" "$fmm_order" "$fmm_leaf" "$fmm_depth" 0 "$fmm_adaptive_theta")
    else
        mean_rel_err_ref=$(compute_accuracy_error "fmm" "$fmm_order" "$fmm_leaf_adaptive" "$fmm_depth_adaptive" 1 "$adaptive_reference_param")
    fi
    echo "$adaptive_reference_param $runtime_ref $mean_rel_err_ref $energy_drift_ref 1.0" >> "$data_adaptive_file"

    for current_adaptive in "${sorted_adaptive_values[@]}"; do
        if [ "$current_adaptive" = "$adaptive_reference_param" ]; then
            continue
        fi
        if [ "$current_adaptive" = "0" ]; then
            echo "Running adaptive sweep with uniform baseline"
            metrics=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$fmm_order" 0 1)
        else
            echo "Running adaptive sweep with adaptive_theta=$current_adaptive"
            metrics=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$fmm_order" 1 1 "$current_adaptive")
        fi
        runtime=$(select_runtime "$metrics")
        energy_drift=$(echo "$metrics" | awk '{print $5}')

        relative_error="na"
        if [ "$energy_drift" != "na" ] && [ "$energy_drift_ref" != "na" ]; then
            if ! relative_error=$(python3 - "$energy_drift" "$energy_drift_ref" <<'PY' 2>/dev/null
import sys
try:
    current = float(sys.argv[1])
    reference = float(sys.argv[2])
    if reference == 0.0:
        raise ZeroDivisionError
    print(f"{current / reference:.6f}")
except Exception:
    raise SystemExit(1)
PY
            ); then
                relative_error="na"
            fi
        fi

        if [ "$current_adaptive" = "0" ]; then
            mean_rel_err=$(compute_accuracy_error "fmm" "$fmm_order" "$fmm_leaf" "$fmm_depth" 0 "$fmm_adaptive_theta")
        else
            mean_rel_err=$(compute_accuracy_error "fmm" "$fmm_order" "$fmm_leaf_adaptive" "$fmm_depth_adaptive" 1 "$current_adaptive")
        fi
        echo "$current_adaptive $runtime $mean_rel_err $energy_drift $relative_error" >> "$data_adaptive_file"
    done

    echo "Phase 8 completed."
fi

# =======================
# Generate Plots using GNUplot
# =======================

echo "Generating Plots..."

# Ensure we're in project root
cd "$PROJECT_ROOT"

# Enhanced Python plotter path
PLOT_SCRIPT="$PROJECT_ROOT/benchmark/plot_enhanced.py"

# 1. Runtime vs. Number of Bodies
if [ -f "$data_bodies_file" ] && [ $(wc -l < "$data_bodies_file") -gt 1 ]; then
    # Try enhanced Python plotter first, fallback to gnuplot
    if command -v python3 &> /dev/null && python3 -c "import matplotlib, numpy" 2>/dev/null && [ -f "$PLOT_SCRIPT" ]; then
        python3 "$PLOT_SCRIPT" "$benchmark_dir" 2>/dev/null && \
        echo "Enhanced plot generated: $plot_bodies_file" || {
            # Fallback to gnuplot
            gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_bodies_file"
set title "Runtime vs. Number of Bodies\n(MPI Nodes: $fixed_nodes, OpenMP Threads: $fixed_threads, ${accuracy_label}: $fixed_param)"
set xlabel "Number of Bodies"
set ylabel "Simulation Time (s)"
set grid
set key top left
set logscale x

plot "$data_bodies_file" using 1:4 with linespoints title "Runtime" lc rgb "blue" pt 7 ps 1.5
EOF
            echo "Plot generated: $plot_bodies_file"
        }
    else
        # Use gnuplot
        gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_bodies_file"
set title "Runtime vs. Number of Bodies\n(MPI Nodes: $fixed_nodes, OpenMP Threads: $fixed_threads, ${accuracy_label}: $fixed_param)"
set xlabel "Number of Bodies"
set ylabel "Simulation Time (s)"
set grid
set key top left
set logscale x

plot "$data_bodies_file" using 1:4 with linespoints title "Runtime" lc rgb "blue" pt 7 ps 1.5
EOF
        echo "Plot generated: $plot_bodies_file"
    fi
else
    echo "Warning: Insufficient data for bodies plot"
fi

# 2. Runtime vs. OpenMP Threads
if [ -f "$data_threads_file" ] && [ $(wc -l < "$data_threads_file") -gt 1 ]; then
    # Enhanced plotter already called above for all plots, just verify
    if [ ! -f "$plot_threads_file" ]; then
        # Fallback to gnuplot if enhanced plotter didn't generate it
        gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_threads_file"
set title "Speedup & Efficiency vs. OpenMP Threads\n(MPI Nodes: $fixed_nodes, Bodies: $fixed_bodies, ${accuracy_label}: $fixed_param)"
set xlabel "OpenMP Threads"
set ylabel "Speedup"
set y2label "Efficiency (%)"
set grid
set key outside
set ytics nomirror
set y2tics
        set logscale y

plot "$data_threads_file" using 2:4 with linespoints title "Speedup" lc rgb "blue" pt 7 ps 1.5, \
     "$data_threads_file" using 2:5 axes x1y2 with linespoints title "Efficiency (%)" lc rgb "red" pt 7 ps 1.5
EOF
        echo "Plot generated: $plot_threads_file"
    fi
else
    echo "Warning: Insufficient data for threads plot"
fi

# 3. Runtime vs. MPI Nodes
if [ -f "$data_nodes_file" ] && [ $(wc -l < "$data_nodes_file") -gt 1 ]; then
    # Enhanced plotter already called above for all plots, just verify
    if [ ! -f "$plot_nodes_file" ]; then
        # Fallback to gnuplot if enhanced plotter didn't generate it
        gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_nodes_file"
set title "Speedup & Efficiency vs. MPI Nodes\n(OpenMP Threads: $fixed_threads, Bodies: $fixed_bodies, ${accuracy_label}: $fixed_param)"
set xlabel "MPI Nodes"
set ylabel "Speedup"
set y2label "Efficiency (%)"
set grid
set key outside
set ytics nomirror
set y2tics
        set logscale y

plot "$data_nodes_file" using 2:4 with linespoints title "Speedup" lc rgb "blue" pt 7 ps 1.5, \
     "$data_nodes_file" using 2:5 axes x1y2 with linespoints title "Efficiency (%)" lc rgb "red" pt 7 ps 1.5
EOF
        echo "Plot generated: $plot_nodes_file"
    fi
else
    echo "Warning: Insufficient data for nodes plot"
fi

# Separate accuracy plots for uniform/adaptive FMM sweeps
if [ "$method" = "fmm" ] && [ "$compare_fmm_modes" != "0" ]; then
    if [ -f "$data_accuracy_uniform_file" ] && [ $(wc -l < "$data_accuracy_uniform_file") -gt 1 ]; then
        gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_accuracy_uniform_file"
set title "Uniform FMM: Runtime & Mean Rel Error vs Order"
set xlabel "order"
set ylabel "Runtime (s)"
set y2label "Mean Rel Err / Energy / Relative Error"
set grid
set key outside
set ytics nomirror
set y2tics
plot "$data_accuracy_uniform_file" using 1:2 with linespoints title "Runtime" lc rgb "blue" pt 7 ps 1.5, \
     "$data_accuracy_uniform_file" using 1:3 axes x1y2 with linespoints title "Mean Rel Err" lc rgb "purple" pt 7 ps 1.5, \
     "$data_accuracy_uniform_file" using 1:4 axes x1y2 with linespoints title "Energy Drift" lc rgb "red" pt 7 ps 1.5, \
     "$data_accuracy_uniform_file" using 1:5 axes x1y2 with linespoints title "Relative Energy Error" lc rgb "green" pt 7 ps 1.5
EOF
    fi

    if [ -f "$data_accuracy_adaptive_file" ] && [ $(wc -l < "$data_accuracy_adaptive_file") -gt 1 ]; then
        gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_accuracy_adaptive_file"
set title "Adaptive FMM: Runtime & Mean Rel Error vs Order (theta=$fmm_adaptive_theta)"
set xlabel "order"
set ylabel "Runtime (s)"
set y2label "Mean Rel Err / Energy / Relative Error"
set grid
set key outside
set ytics nomirror
set y2tics
plot "$data_accuracy_adaptive_file" using 1:2 with linespoints title "Runtime" lc rgb "blue" pt 7 ps 1.5, \
     "$data_accuracy_adaptive_file" using 1:3 axes x1y2 with linespoints title "Mean Rel Err" lc rgb "purple" pt 7 ps 1.5, \
     "$data_accuracy_adaptive_file" using 1:4 axes x1y2 with linespoints title "Energy Drift" lc rgb "red" pt 7 ps 1.5, \
     "$data_accuracy_adaptive_file" using 1:5 axes x1y2 with linespoints title "Relative Energy Error" lc rgb "green" pt 7 ps 1.5
EOF
    fi
fi

# Uniform vs Adaptive FMM comparison plots
if [ "$method" = "fmm" ] && [ "$compare_fmm_modes" != "0" ]; then
    if [ -f "$data_bodies_uniform_file" ] && [ -f "$data_bodies_adaptive_file" ]; then
    gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_bodies_uniform_file"
set title "Uniform FMM: Runtime vs Bodies\n(MPI Nodes: $fixed_nodes, OpenMP Threads: $fixed_threads, p=$fixed_param)"
set xlabel "Number of Bodies"
set ylabel "Simulation Time (s)"
set grid
set key top left
set logscale x
set logscale y
plot "$data_bodies_uniform_file" using 1:4 with linespoints title "Uniform FMM" lc rgb "blue" pt 7 ps 1.5
EOF

    gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_bodies_adaptive_file"
set title "Adaptive FMM: Runtime vs Bodies\n(MPI Nodes: $fixed_nodes, OpenMP Threads: $fixed_threads, p=$fixed_param, theta=$fmm_adaptive_theta)"
set xlabel "Number of Bodies"
set ylabel "Simulation Time (s)"
set grid
set key top left
set logscale x
set logscale y
plot "$data_bodies_adaptive_file" using 1:4 with linespoints title "Adaptive FMM" lc rgb "red" pt 7 ps 1.5
EOF

        gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_bodies_compare_file"
set title "FMM Uniform vs Adaptive: Runtime vs Bodies\n(MPI Nodes: $fixed_nodes, OpenMP Threads: $fixed_threads, p=$fixed_param)"
set xlabel "Number of Bodies"
set ylabel "Simulation Time (s)"
set grid
set key top left
set logscale x
set logscale y
plot "$data_bodies_uniform_file" using 1:4 with linespoints title "Uniform FMM" lc rgb "blue" pt 7 ps 1.5, \
     "$data_bodies_adaptive_file" using 1:4 with linespoints title "Adaptive FMM" lc rgb "red" pt 7 ps 1.5
EOF
    fi

    if [ -f "$data_threads_uniform_file" ] && [ -f "$data_threads_adaptive_file" ]; then
        gnuplot <<EOF
    set terminal pngcairo size 1200,800 enhanced font "Arial,12"
    set output "$plot_threads_uniform_file"
    set title "Uniform FMM: Runtime vs Threads\n(MPI Nodes: $fixed_nodes, Bodies: $fixed_bodies, p=$fixed_param)"
    set xlabel "OpenMP Threads"
    set ylabel "Simulation Time (s)"
    set grid
    set key top right
    plot "$data_threads_uniform_file" using 2:3 with linespoints title "Uniform FMM" lc rgb "blue" pt 7 ps 1.5
    EOF

        gnuplot <<EOF
    set terminal pngcairo size 1200,800 enhanced font "Arial,12"
    set output "$plot_threads_adaptive_file"
    set title "Adaptive FMM: Runtime vs Threads\n(MPI Nodes: $fixed_nodes, Bodies: $fixed_bodies, p=$fixed_param, theta=$fmm_adaptive_theta)"
    set xlabel "OpenMP Threads"
    set ylabel "Simulation Time (s)"
    set grid
    set key top right
    plot "$data_threads_adaptive_file" using 2:3 with linespoints title "Adaptive FMM" lc rgb "red" pt 7 ps 1.5
    EOF

        gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_threads_compare_file"
set title "FMM Uniform vs Adaptive: Runtime vs Threads\n(MPI Nodes: $fixed_nodes, Bodies: $fixed_bodies, p=$fixed_param)"
set xlabel "OpenMP Threads"
set ylabel "Simulation Time (s)"
set grid
set key top right
plot "$data_threads_uniform_file" using 2:3 with linespoints title "Uniform FMM" lc rgb "blue" pt 7 ps 1.5, \
     "$data_threads_adaptive_file" using 2:3 with linespoints title "Adaptive FMM" lc rgb "red" pt 7 ps 1.5
EOF
    fi

    if [ -f "$data_nodes_uniform_file" ] && [ -f "$data_nodes_adaptive_file" ]; then
        gnuplot <<EOF
    set terminal pngcairo size 1200,800 enhanced font "Arial,12"
    set output "$plot_nodes_uniform_file"
    set title "Uniform FMM: Runtime vs Nodes\n(Threads: $fixed_threads, Bodies: $fixed_bodies, p=$fixed_param)"
    set xlabel "MPI Nodes"
    set ylabel "Simulation Time (s)"
    set grid
    set key top right
    plot "$data_nodes_uniform_file" using 2:3 with linespoints title "Uniform FMM" lc rgb "blue" pt 7 ps 1.5
    EOF

        gnuplot <<EOF
    set terminal pngcairo size 1200,800 enhanced font "Arial,12"
    set output "$plot_nodes_adaptive_file"
    set title "Adaptive FMM: Runtime vs Nodes\n(Threads: $fixed_threads, Bodies: $fixed_bodies, p=$fixed_param, theta=$fmm_adaptive_theta)"
    set xlabel "MPI Nodes"
    set ylabel "Simulation Time (s)"
    set grid
    set key top right
    plot "$data_nodes_adaptive_file" using 2:3 with linespoints title "Adaptive FMM" lc rgb "red" pt 7 ps 1.5
    EOF

        gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_nodes_compare_file"
set title "FMM Uniform vs Adaptive: Runtime vs Nodes\n(Threads: $fixed_threads, Bodies: $fixed_bodies, p=$fixed_param)"
set xlabel "MPI Nodes"
set ylabel "Simulation Time (s)"
set grid
set key top right
plot "$data_nodes_uniform_file" using 2:3 with linespoints title "Uniform FMM" lc rgb "blue" pt 7 ps 1.5, \
     "$data_nodes_adaptive_file" using 2:3 with linespoints title "Adaptive FMM" lc rgb "red" pt 7 ps 1.5
EOF
    fi
fi

# 3b. Weak Scaling
if [ "$weak_scale_enabled" != "0" ] && [ -f "$data_weak_file" ] && [ $(wc -l < "$data_weak_file") -gt 1 ]; then
    if [ ! -f "$plot_weak_file" ]; then
        gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_weak_file"
set title "Weak Scaling Runtime\n(OpenMP Threads: $fixed_threads, Bodies per thread: $weak_bodies_per_thread)"
set xlabel "MPI Nodes"
set ylabel "Simulation Time (s)"
set grid
set key top left
set logscale y

plot "$data_weak_file" using 1:4 with linespoints title "Runtime" lc rgb "dark-green" pt 7 ps 1.5
EOF
        echo "Plot generated: $plot_weak_file"
    fi
fi

# 4. Runtime and Energy Drift vs. Accuracy
if [ -f "$data_accuracy_file" ] && [ $(wc -l < "$data_accuracy_file") -gt 1 ]; then
    # Enhanced plotter already called above for all plots, just verify
    if [ ! -f "$plot_theta_file" ]; then
        # Fallback to gnuplot if enhanced plotter didn't generate it
        gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_theta_file"
set title "Runtime and Energy Drift vs. ${accuracy_label}\n(Bodies: $fixed_bodies, Nodes: $fixed_nodes, Threads: $fixed_threads)"
set xlabel "${accuracy_label}"
set ylabel "Simulation Time (s)"
set y2label "Mean Rel Err / Energy / Relative Error"
set grid
set key outside
set ytics nomirror
set y2tics

plot "$data_accuracy_file" using 1:2 with linespoints title "Runtime" lc rgb "blue" pt 7 ps 1.5, \
    "$data_accuracy_file" using 1:3 axes x1y2 with linespoints title "Mean Rel Err" lc rgb "purple" pt 7 ps 1.5, \
     "$data_accuracy_file" using 1:4 axes x1y2 with linespoints title "Energy Drift" lc rgb "red" pt 7 ps 1.5, \
     "$data_accuracy_file" using 1:5 axes x1y2 with linespoints title "Relative Energy Error" lc rgb "green" pt 7 ps 1.5
EOF
        echo "Plot generated: $plot_theta_file"
    fi
else
    echo "Warning: Insufficient data for accuracy plot"
fi

# 5. Runtime and Energy Drift vs. FMM Leaf
if [ "$method" = "fmm" ] && [ "$sweep_fmm_leaf" != "0" ] && [ -f "$data_leaf_file" ] && [ $(wc -l < "$data_leaf_file") -gt 1 ]; then
    if [ ! -f "$plot_leaf_file" ]; then
        gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_leaf_file"
set title "Runtime and Error vs. FMM Leaf Size\n(Bodies: $fixed_bodies, Nodes: $fixed_nodes, Threads: $fixed_threads, p: $fmm_order)"
set xlabel "leaf"
set ylabel "Simulation Time (s)"
set y2label "Mean Rel Err / Energy / Relative Error"
set grid
set key outside
set ytics nomirror
set y2tics

plot "$data_leaf_file" using 1:2 with linespoints title "Runtime" lc rgb "blue" pt 7 ps 1.5, \
    "$data_leaf_file" using 1:3 axes x1y2 with linespoints title "Mean Rel Err" lc rgb "purple" pt 7 ps 1.5, \
     "$data_leaf_file" using 1:4 axes x1y2 with linespoints title "Energy Drift" lc rgb "red" pt 7 ps 1.5, \
     "$data_leaf_file" using 1:5 axes x1y2 with linespoints title "Relative Energy Error" lc rgb "green" pt 7 ps 1.5
EOF
        echo "Plot generated: $plot_leaf_file"
    fi
fi

# 6. Runtime and Energy Drift vs. FMM Depth
if [ "$method" = "fmm" ] && [ "$sweep_fmm_depth" != "0" ] && [ -f "$data_depth_file" ] && [ $(wc -l < "$data_depth_file") -gt 1 ]; then
    if [ ! -f "$plot_depth_file" ]; then
        gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_depth_file"
set title "Runtime and Error vs. FMM Fixed Depth\n(Bodies: $fixed_bodies, Nodes: $fixed_nodes, Threads: $fixed_threads, p: $fmm_order, leaf: $fmm_leaf)"
set xlabel "depth"
set ylabel "Simulation Time (s)"
set y2label "Mean Rel Err / Energy / Relative Error"
set grid
set key outside
set ytics nomirror
set y2tics

plot "$data_depth_file" using 1:2 with linespoints title "Runtime" lc rgb "blue" pt 7 ps 1.5, \
    "$data_depth_file" using 1:3 axes x1y2 with linespoints title "Mean Rel Err" lc rgb "purple" pt 7 ps 1.5, \
     "$data_depth_file" using 1:4 axes x1y2 with linespoints title "Energy Drift" lc rgb "red" pt 7 ps 1.5, \
     "$data_depth_file" using 1:5 axes x1y2 with linespoints title "Relative Energy Error" lc rgb "green" pt 7 ps 1.5
EOF
        echo "Plot generated: $plot_depth_file"
    fi
fi

# 7. Runtime and Energy Drift vs. Adaptive FMM
if [ "$method" = "fmm" ] && [ "$sweep_fmm_adaptive" != "0" ] && [ -f "$data_adaptive_file" ] && [ $(wc -l < "$data_adaptive_file") -gt 1 ]; then
    if [ ! -f "$plot_adaptive_file" ]; then
        gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_adaptive_file"
set title "Runtime and Error vs. Adaptive Theta\n(Bodies: $fixed_bodies, Nodes: $fixed_nodes, Threads: $fixed_threads, p: $fmm_order, leaf: $fmm_leaf_adaptive)"
set xlabel "adaptive_theta (0 = uniform baseline)"
set ylabel "Simulation Time (s)"
set y2label "Mean Rel Err / Energy / Relative Error"
set grid
set key outside
set ytics nomirror
set y2tics
plot "$data_adaptive_file" using 1:2 with linespoints title "Runtime" lc rgb "blue" pt 7 ps 1.5, \
    "$data_adaptive_file" using 1:3 axes x1y2 with linespoints title "Mean Rel Err" lc rgb "purple" pt 7 ps 1.5, \
     "$data_adaptive_file" using 1:4 axes x1y2 with linespoints title "Energy Drift" lc rgb "red" pt 7 ps 1.5, \
     "$data_adaptive_file" using 1:5 axes x1y2 with linespoints title "Relative Energy Error" lc rgb "green" pt 7 ps 1.5
EOF
        echo "Plot generated: $plot_adaptive_file"
    fi
fi

# 8. Combined (p, leaf) grid plot
if [ "$method" = "fmm" ] && [ "$sweep_fmm_grid" != "0" ] && [ -f "$data_grid_file" ] && [ $(wc -l < "$data_grid_file") -gt 1 ]; then
    # Prefer the enhanced Python plotter; if unavailable, leave the data file for manual plotting.
    if [ ! -f "$plot_grid_file" ]; then
        if command -v python3 &> /dev/null && python3 -c "import matplotlib, numpy" 2>/dev/null && [ -f "$PLOT_SCRIPT" ]; then
            python3 "$PLOT_SCRIPT" "$benchmark_dir" 2>/dev/null || true
        fi
    fi
fi

echo ""
echo "=============================================================================="
echo "Benchmark Complete!"
echo "=============================================================================="
echo "All plots and data files have been generated in:"
echo "  $benchmark_dir"
echo ""
echo "Files generated:"
echo "  - Data files: *.dat"
echo "  - Plot files: *.png"
echo "  - Visualization outputs: vs_outputs/"
echo "=============================================================================="
at"
echo "  - Plot files: *.png"
echo "  - Visualization outputs: vs_outputs/"
echo "=============================================================================="
