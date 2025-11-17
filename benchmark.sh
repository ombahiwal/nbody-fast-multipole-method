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
#   - Theta parameter
#
# Usage:
#   sbatch benchmark/benchmark.sh [input_file] [dt] [t_end] [vs] [theta]
#
# Defaults:
#   input_file: data/scenario2_909981.csv
#   dt: 1h
#   t_end: 1d
#   vs: 1d
#   theta: 1.05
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
file=${1:-"data/scenario2_909981.csv"}
dt=${2:-"1h"}
t_end=${3:-"1d"}
vs=${4:-"1d"}
theta=${5:-"1.05"}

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

# Setup Benchmark Directory (absolute paths)
sanitized_file=$(basename "$file" .csv | tr -c 'A-Za-z0-9' '_')
timestamp=$(date +%Y%m%d_%H%M%S)
benchmark_dir="$PROJECT_ROOT/benchmark/${sanitized_file}_dt_${dt}_tend_${t_end}_vs_${vs}_theta_${theta}"
mkdir -p "$benchmark_dir/vs_outputs"

# Data and Plot Files (absolute paths)
data_bodies_file="$benchmark_dir/data_bodies.dat"
plot_bodies_file="$benchmark_dir/plot_bodies.png"

data_threads_file="$benchmark_dir/data_threads.dat"
plot_threads_file="$benchmark_dir/plot_threads.png"

data_nodes_file="$benchmark_dir/data_nodes.dat"
plot_nodes_file="$benchmark_dir/plot_nodes.png"

data_theta_file="$benchmark_dir/data_theta.dat"
plot_theta_file="$benchmark_dir/plot_theta.png"

# Final-state storage for theta comparisons
final_states_dir="$benchmark_dir/final_states"
mkdir -p "$final_states_dir"
distance_sample_limit=${THETA_DIFF_SAMPLE:-0}

# Helpers --------------------------------------------------------------------
determine_save_file() {
    local input_path="$1"
    local dir
    dir=$(dirname "$input_path")
    local stem
    stem=$(basename "$input_path")
    stem="${stem%.*}"
    local scenario_name="$stem"
    if [[ "$stem" == scenario1* ]]; then
        scenario_name="scenario1"
    elif [[ "$stem" == scenario2* ]]; then
        scenario_name="scenario2"
    fi
    echo "${dir}/${scenario_name}_save.csv"
}

sanitize_label() {
    echo "$1" | tr '.' '_' | tr ':' '_'
}

copy_final_state() {
    local destination="$1"
    if [ ! -f "$save_file_path" ]; then
        echo "Warning: final state file not found at $save_file_path" >&2
        return 1
    fi
    cp "$save_file_path" "$destination"
}

distance_sum_from_files() {
    local reference_file="$1"
    local candidate_file="$2"
    local limit="$3"
    python3 - "$reference_file" "$candidate_file" "$limit" <<'PY'
import csv
import math
import sys

ref_path, cand_path, limit = sys.argv[1], sys.argv[2], int(sys.argv[3])

def load_states(path, limit):
    states = {}
    with open(path, newline='') as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            name = row["name"]
            states[name] = (float(row["x"]), float(row["y"]), float(row["z"]))
            if limit and len(states) >= limit:
                break
    return states

reference = load_states(ref_path, limit)
total = 0.0
count = 0
with open(cand_path, newline='') as fh:
    reader = csv.DictReader(fh)
    for row in reader:
        name = row["name"]
        if name not in reference:
            continue
        ref_pos = reference[name]
        cand_pos = (float(row["x"]), float(row["y"]), float(row["z"]))
        total += math.sqrt(
            (cand_pos[0] - ref_pos[0]) ** 2 +
            (cand_pos[1] - ref_pos[1]) ** 2 +
            (cand_pos[2] - ref_pos[2]) ** 2
        )
        count += 1
        if limit and count >= limit:
            break

print(f"{total:.9f}")
PY
}

save_file_path=$(determine_save_file "$file")

# Initialize data files with headers
echo "bodies nodes threads total_time" > "$data_bodies_file"
echo "nodes threads total_time" > "$data_threads_file"
echo "threads nodes total_time" > "$data_nodes_file"
echo "theta runtime distance_sum_diff energy_drift relative_energy_error" > "$data_theta_file"

# Parameter Ranges
body_counts=(1000 10000 50000 100000 300000 910000)
node_counts=(1 2 3 4)
thread_counts=(2 8 16 32 48)
theta_values=(0.1 0.5 1.05 1.2 1.5 2.0)

# Check if we're on cluster (SLURM) or local
if [ -n "$SLURM_JOB_ID" ]; then
    RUN_CMD="srun --exclusive -N"
    IS_CLUSTER=true
else
    RUN_CMD="mpirun -np"
    IS_CLUSTER=false
    echo "Warning: Not running on SLURM cluster. Using local MPI."
    echo "For proper benchmarks, submit via: sbatch benchmark.sh"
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
#   4. theta
# Returns:
#   simulation_time total_time initial_energy final_energy energy_drift
run_simulation() {
    local bodies=$1
    local nodes=$2
    local threads=$3
    local current_theta=$4

    # Set the number of OpenMP threads
    export OMP_NUM_THREADS=$threads

    # Run the simulation and capture output
    local exit_code=0
    if [ "$IS_CLUSTER" = true ]; then
        # Change to build directory for execution
        cd "$BUILD_DIR"
        simulation_output=$($RUN_CMD "$nodes" "$simulate_binary" \
            --file "$file" --dt "$dt" --t_end "$t_end" --vs "$vs" \
            --vs_dir "$benchmark_dir/vs_outputs" --theta "$current_theta" --bodies "$bodies" --log 2>&1) || exit_code=$?
        cd "$PROJECT_ROOT"
    else
        # Local MPI: nodes parameter is ignored, use -np 1 for single process
        cd "$BUILD_DIR"
        simulation_output=$($RUN_CMD 1 "$simulate_binary" \
            --file "$file" --dt "$dt" --t_end "$t_end" --vs "$vs" \
            --vs_dir "$benchmark_dir/vs_outputs" --theta "$current_theta" --bodies "$bodies" 2>&1) || exit_code=$?
        cd "$PROJECT_ROOT"
    fi

    # Check if simulation failed
    if [ $exit_code -ne 0 ]; then
        echo "Warning: Simulation failed with exit code $exit_code for theta=$current_theta" >&2
        echo "Last 20 lines of output:" >&2
        echo "$simulation_output" | tail -20 >&2
    fi

    # Extract SIMULATION_TIME, TOTAL_TIME, and energy metrics
    simulation_time=$(echo "$simulation_output" | grep "SIMULATION_TIME" | awk '{print $2}')
    total_time=$(echo "$simulation_output" | grep "TOTAL_TIME" | awk '{print $2}')
    initial_energy=$(echo "$simulation_output" | grep "INITIAL_ENERGY" | awk '{print $2}')
    final_energy=$(echo "$simulation_output" | grep "FINAL_ENERGY" | awk '{print $2}')
    energy_drift=$(echo "$simulation_output" | grep "ENERGY_DRIFT" | awk '{print $2}')

    # Handle cases where metrics aren't found
    simulation_time=${simulation_time:-na}
    total_time=${total_time:-na}
    initial_energy=${initial_energy:-na}
    final_energy=${final_energy:-na}
    energy_drift=${energy_drift:-na}

    # Debug output if metrics are missing
    if [ "$simulation_time" = "na" ] || [ "$total_time" = "na" ] || [ "$energy_drift" = "na" ]; then
        echo "Warning: Missing metrics for bodies=$bodies nodes=$nodes threads=$threads theta=$current_theta" >&2
        echo "SIMULATION_TIME found: $simulation_time" >&2
        echo "TOTAL_TIME found: $total_time" >&2
        echo "ENERGY_DRIFT found: $energy_drift" >&2
        if [ "$energy_drift" = "na" ]; then
            echo "Last 10 lines of simulation output:" >&2
            echo "$simulation_output" | tail -10 >&2
        fi
    fi

    echo "$simulation_time $total_time $initial_energy $final_energy $energy_drift"
}

# =======================
# Phase 1: Runtime vs. Number of Bodies
# =======================
fixed_nodes=4
fixed_threads=8
fixed_theta=1.05
# Extract body count from filename if possible, otherwise use default
if [[ "$file" =~ scenario2_([0-9]+)\.csv ]]; then
    fixed_bodies=${BASH_REMATCH[1]}
    echo "Auto-detected body count from filename: $fixed_bodies"
else
    fixed_bodies=910000  # Default for new dataset
fi

echo "Starting Phase 1: Runtime vs. Number of Bodies"
for bodies in "${body_counts[@]}"; do
    metrics=$(run_simulation "$bodies" "$fixed_nodes" "$fixed_threads" "$fixed_theta")
    total_time=$(echo "$metrics" | awk '{print $2}')
    echo "$bodies $fixed_nodes $fixed_threads $total_time" >> "$data_bodies_file"
done
echo "Phase 1 completed."

# =======================
# Phase 2: Runtime vs. OpenMP Threads
# =======================
echo "Starting Phase 2: Runtime vs. OpenMP Threads"
for threads in "${thread_counts[@]}"; do
    metrics=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$threads" "$fixed_theta")
    total_time=$(echo "$metrics" | awk '{print $2}')
    echo "$fixed_nodes $threads $total_time" >> "$data_threads_file"
done
echo "Phase 2 completed."

# =======================
# Phase 3: Runtime vs. MPI Nodes
# =======================
echo "Starting Phase 3: Runtime vs. MPI Nodes"
for nodes in "${node_counts[@]}"; do
    metrics=$(run_simulation "$fixed_bodies" "$nodes" "$fixed_threads" "$fixed_theta")
    total_time=$(echo "$metrics" | awk '{print $2}')
    echo "$fixed_threads $nodes $total_time" >> "$data_nodes_file"
done
echo "Phase 3 completed."

# =======================
# Phase 4: Runtime and Distance Sum vs. Theta
# =======================
echo "Starting Phase 4: Runtime and Distance Sum vs. Theta"

# Sort theta_values in ascending order to identify the smallest theta
sorted_theta_values=($(printf "%s\n" "${theta_values[@]}" | sort -n))

# Extract the smallest theta as the reference
reference_theta=${sorted_theta_values[0]}
echo "Reference theta: $reference_theta"
echo "Note: Very small theta values (like 0.01) make the simulation much slower (close to O(N²) complexity)"
echo "      This may cause timeouts or very long runtimes."

# Try to run the reference simulation, but allow fallback to next theta if it fails
reference_found=false
reference_state_file="$final_states_dir/reference_theta.csv"
for attempt_theta in "${sorted_theta_values[@]}"; do
    echo "Attempting reference run with theta: $attempt_theta"
    metrics_ref=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$attempt_theta")
    simulation_time_ref=$(echo "$metrics_ref" | awk '{print $1}')
    total_time_ref=$(echo "$metrics_ref" | awk '{print $2}')
    initial_energy_ref=$(echo "$metrics_ref" | awk '{print $3}')
    final_energy_ref=$(echo "$metrics_ref" | awk '{print $4}')
    energy_drift_ref=$(echo "$metrics_ref" | awk '{print $5}')
    
    # Validate reference metrics
    if [ "$simulation_time_ref" != "na" ] && [ "$total_time_ref" != "na" ] && \
       [ "$energy_drift_ref" != "na" ]; then
        reference_theta=$attempt_theta
        reference_found=true
        copy_final_state "$reference_state_file"
        echo "Reference run successful with theta: $reference_theta"
        break
    else
        echo "Warning: Reference run failed for theta=$attempt_theta, trying next value..." >&2
    fi
done

# If no reference found, abort
if [ "$reference_found" = false ]; then
    echo "Error: Could not find a valid reference theta. All attempts failed." >&2
    echo "This usually means:" >&2
    echo "  1. The simulation failed or crashed for all theta values" >&2
    echo "  2. The simulations timed out (very small theta values are extremely slow)" >&2
    echo "  3. The simulation didn't produce expected output" >&2
    echo "" >&2
    echo "Suggestions:" >&2
    echo "  - Remove very small theta values (e.g., 0.01) from theta_values array" >&2
    echo "  - Reduce the number of bodies or simulation time" >&2
    echo "  - Check if the simulation binary exists and runs correctly" >&2
    echo "  - Verify input file exists: $file" >&2
    exit 1
fi

echo "Reference run completed: Theta=$reference_theta, TOTAL_TIME=$total_time_ref, ENERGY_DRIFT=$energy_drift_ref"

# Record reference metrics with baseline errors
echo "$reference_theta $total_time_ref 0.0 $energy_drift_ref 1.0" >> "$data_theta_file"

# Run simulations for other thetas and compute distance_sum_diff
# Skip the reference theta since we already ran it
for current_theta in "${sorted_theta_values[@]}"; do
    # Skip if this is the reference theta (already recorded)
    if [ "$current_theta" = "$reference_theta" ]; then
        continue
    fi
    echo "Running benchmark simulation with Theta: $current_theta"

    metrics=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$current_theta")
    simulation_time=$(echo "$metrics" | awk '{print $1}')
    total_time=$(echo "$metrics" | awk '{print $2}')
    initial_energy=$(echo "$metrics" | awk '{print $3}')
    final_energy=$(echo "$metrics" | awk '{print $4}')
    energy_drift=$(echo "$metrics" | awk '{print $5}')

    # Compute relative error vs reference theta (slides requirement)
    # Relative error = current_drift / reference_drift
    if [ "$energy_drift" != "na" ] && [ "$energy_drift_ref" != "na" ] && (( $(echo "$energy_drift_ref > 0" | bc -l) )); then
        relative_error=$(echo "scale=6; $energy_drift / $energy_drift_ref" | bc -l)
    else
        relative_error="na"
    fi

    if [ "$simulation_time" = "na" ] || [ "$total_time" = "na" ] || [ "$energy_drift" = "na" ]; then
        relative_error="na"
    fi

    theta_label=$(sanitize_label "$current_theta")
    state_copy="$final_states_dir/theta_${theta_label}.csv"
    copy_final_state "$state_copy"

    if [ -f "$reference_state_file" ] && [ -f "$state_copy" ]; then
        distance_sum_diff=$(distance_sum_from_files "$reference_state_file" "$state_copy" "$distance_sample_limit")
    else
        distance_sum_diff="na"
    fi

    echo "Theta: $current_theta, TOTAL_TIME: $total_time, Energy Drift: $energy_drift, Relative Error: $relative_error, Distance Sum Diff: $distance_sum_diff"

    # Record the metrics
    echo "$current_theta $total_time $distance_sum_diff $energy_drift $relative_error" >> "$data_theta_file"
done

echo "Phase 4 completed."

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
set title "Runtime vs. Number of Bodies\n(MPI Nodes: $fixed_nodes, OpenMP Threads: $fixed_threads, θ: $fixed_theta)"
set xlabel "Number of Bodies"
set ylabel "Total Time (s)"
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
set title "Runtime vs. Number of Bodies\n(MPI Nodes: $fixed_nodes, OpenMP Threads: $fixed_threads, θ: $fixed_theta)"
set xlabel "Number of Bodies"
set ylabel "Total Time (s)"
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
set title "Runtime vs. OpenMP Threads\n(MPI Nodes: $fixed_nodes, Bodies: $fixed_bodies, θ: $fixed_theta)"
set xlabel "OpenMP Threads"
set ylabel "Total Time (s)"
set grid
set key top right

plot "$data_threads_file" using 2:3 with linespoints title "Runtime" lc rgb "green" pt 7 ps 1.5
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
set title "Runtime vs. MPI Nodes\n(OpenMP Threads: $fixed_threads, Bodies: $fixed_bodies, θ: $fixed_theta)"
set xlabel "MPI Nodes"
set ylabel "Total Time (s)"
set grid
set key top right

plot "$data_nodes_file" using 2:3 with linespoints title "Runtime" lc rgb "red" pt 7 ps 1.5
EOF
        echo "Plot generated: $plot_nodes_file"
    fi
else
    echo "Warning: Insufficient data for nodes plot"
fi

# 4. Runtime and Distance Sum Difference vs. Theta
if [ -f "$data_theta_file" ] && [ $(wc -l < "$data_theta_file") -gt 1 ]; then
    # Enhanced plotter already called above for all plots, just verify
    if [ ! -f "$plot_theta_file" ]; then
        # Fallback to gnuplot if enhanced plotter didn't generate it
        gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_theta_file"
set title "Runtime and Distance Sum Difference vs. Theta (θ)\n(Bodies: $fixed_bodies, Nodes: $fixed_nodes, Threads: $fixed_threads)"
set xlabel "Theta (θ)"
set ylabel "Runtime (s)"
set y2label "Distance Sum Difference"
set grid
set key outside
set ytics nomirror
set y2tics

plot "$data_theta_file" using 1:2 with linespoints title "Runtime" lc rgb "blue" pt 7 ps 1.5, \
     "$data_theta_file" using 1:3 axes x1y2 with linespoints title "Distance Sum Diff" lc rgb "red" pt 7 ps 1.5
EOF
        echo "Plot generated: $plot_theta_file"
    fi
else
    echo "Warning: Insufficient data for theta plot"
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