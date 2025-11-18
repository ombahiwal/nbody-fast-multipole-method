#!/bin/bash

#SBATCH --partition=all
#SBATCH --nodelist=simcl1n[1-2]
#SBATCH --job-name="bnchmrk_2nodes"
#SBATCH --output=benchmark_2nodes_output.out
#SBATCH --error=benchmark_2nodes_error.err
#SBATCH --time=02:00:00
#SBATCH --nodes=2
#SBATCH --exclusive

set -e
set -x

# =============================================================================
# Benchmark Script (2-node variant) - N-body Simulation Performance Testing
# =============================================================================
# This script mirrors benchmark.sh but constrains every run to at most two MPI
# nodes. Use it when only two nodes are available or when reproducing Phase 1
# requirements on smaller allocations.
# =============================================================================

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

file=${1:-"data/scenario2_909981.csv"}
dt=${2:-"1h"}
t_end=${3:-"1d"}
vs=${4:-"1d"}
theta=${5:-"1.05"}

if [[ "$file" != /* ]]; then
    file="$PROJECT_ROOT/$file"
fi

if [ ! -f "$file" ]; then
    echo "Error: Input file not found: $file" >&2
    exit 1
fi

sanitized_file=$(basename "$file" .csv | tr -c 'A-Za-z0-9' '_')
timestamp=$(date +%Y%m%d_%H%M%S)
benchmark_dir="$PROJECT_ROOT/benchmark/${sanitized_file}_2nodes_dt_${dt}_tend_${t_end}_vs_${vs}_theta_${theta}_$timestamp"
mkdir -p "$benchmark_dir/vs_outputs"

data_bodies_file="$benchmark_dir/data_bodies.dat"
plot_bodies_file="$benchmark_dir/plot_bodies.png"

data_threads_file="$benchmark_dir/data_threads.dat"
plot_threads_file="$benchmark_dir/plot_threads.png"

data_nodes_file="$benchmark_dir/data_nodes.dat"
plot_nodes_file="$benchmark_dir/plot_nodes.png"

data_theta_file="$benchmark_dir/data_theta.dat"
plot_theta_file="$benchmark_dir/plot_theta.png"

echo "bodies nodes threads total_time" > "$data_bodies_file"
echo "nodes threads total_time" > "$data_threads_file"
echo "threads nodes total_time" > "$data_nodes_file"
echo "theta runtime energy_drift relative_energy_error" > "$data_theta_file"

body_counts=(1000 10000 50000 100000 300000 910000)
node_counts=(1 2)
thread_counts=(2 8 16 32 48)
theta_values=(0.1 0.5 1.05 1.2 1.5 2.0)

if [ -n "$SLURM_JOB_ID" ]; then
    RUN_CMD="srun --exclusive -N"
    IS_CLUSTER=true
else
    RUN_CMD="mpirun -np"
    IS_CLUSTER=false
    echo "Warning: Not running on SLURM cluster. Using local MPI."
fi

BUILD_DIR="$PROJECT_ROOT/build"
if [ ! -d "$BUILD_DIR" ]; then
    echo "Error: Build directory not found: $BUILD_DIR" >&2
    exit 1
fi

simulate_binary="$BUILD_DIR/simulate"
if [ ! -x "$simulate_binary" ]; then
    echo "Error: Simulation binary '$simulate_binary' not found or not executable."
    exit 1
fi

run_simulation() {
    local bodies=$1
    local nodes=$2
    local threads=$3
    local current_theta=$4

    export OMP_NUM_THREADS=$threads

    local exit_code=0
    if [ "$IS_CLUSTER" = true ]; then
        cd "$BUILD_DIR"
        simulation_output=$($RUN_CMD "$nodes" "$simulate_binary" \
            --file "$file" --dt "$dt" --t_end "$t_end" --vs "$vs" \
            --vs_dir "$benchmark_dir/vs_outputs" --theta "$current_theta" --bodies "$bodies" --log 2>&1) || exit_code=$?
        cd "$PROJECT_ROOT"
    else
        cd "$BUILD_DIR"
        simulation_output=$($RUN_CMD 1 "$simulate_binary" \
            --file "$file" --dt "$dt" --t_end "$t_end" --vs "$vs" \
            --vs_dir "$benchmark_dir/vs_outputs" --theta "$current_theta" --bodies "$bodies" 2>&1) || exit_code=$?
        cd "$PROJECT_ROOT"
    fi

    if [ $exit_code -ne 0 ]; then
        echo "Warning: Simulation failed with exit code $exit_code for theta=$current_theta" >&2
        echo "$simulation_output" | tail -20 >&2
    fi

    simulation_time=$(echo "$simulation_output" | grep "SIMULATION_TIME" | awk '{print $2}')
    total_time=$(echo "$simulation_output" | grep "TOTAL_TIME" | awk '{print $2}')
    initial_energy=$(echo "$simulation_output" | grep "INITIAL_ENERGY" | awk '{print $2}')
    final_energy=$(echo "$simulation_output" | grep "FINAL_ENERGY" | awk '{print $2}')
    energy_drift=$(echo "$simulation_output" | grep "ENERGY_DRIFT" | awk '{print $2}')

    simulation_time=${simulation_time:-na}
    total_time=${total_time:-na}
    initial_energy=${initial_energy:-na}
    final_energy=${final_energy:-na}
    energy_drift=${energy_drift:-na}

    if [ "$simulation_time" = "na" ] || [ "$total_time" = "na" ] || [ "$energy_drift" = "na" ]; then
        echo "Warning: Missing metrics for bodies=$bodies nodes=$nodes threads=$threads theta=$current_theta" >&2
        echo "$simulation_output" | tail -10 >&2
    fi

    echo "$simulation_time $total_time $initial_energy $final_energy $energy_drift"
}

fixed_nodes=2
fixed_threads=8
fixed_theta=1.05
if [[ "$file" =~ scenario2_([0-9]+)\.csv ]]; then
    fixed_bodies=${BASH_REMATCH[1]}
else
    fixed_bodies=910000
fi

echo "Starting Phase 1: Runtime vs. Number of Bodies"
for bodies in "${body_counts[@]}"; do
    metrics=$(run_simulation "$bodies" "$fixed_nodes" "$fixed_threads" "$fixed_theta")
    total_time=$(echo "$metrics" | awk '{print $2}')
    echo "$bodies $fixed_nodes $fixed_threads $total_time" >> "$data_bodies_file"
done
echo "Phase 1 completed."

echo "Starting Phase 2: Runtime vs. OpenMP Threads"
for threads in "${thread_counts[@]}"; do
    metrics=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$threads" "$fixed_theta")
    total_time=$(echo "$metrics" | awk '{print $2}')
    echo "$fixed_nodes $threads $total_time" >> "$data_threads_file"
done
echo "Phase 2 completed."

echo "Starting Phase 3: Runtime vs. MPI Nodes (1-2 nodes only)"
for nodes in "${node_counts[@]}"; do
    metrics=$(run_simulation "$fixed_bodies" "$nodes" "$fixed_threads" "$fixed_theta")
    total_time=$(echo "$metrics" | awk '{print $2}')
    echo "$fixed_threads $nodes $total_time" >> "$data_nodes_file"
done
echo "Phase 3 completed."

echo "Starting Phase 4: Runtime and Energy Drift vs. Theta"
sorted_theta_values=($(printf "%s\n" "${theta_values[@]}" | sort -n))
reference_theta=${sorted_theta_values[0]}
reference_found=false
for attempt_theta in "${sorted_theta_values[@]}"; do
    metrics_ref=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$attempt_theta")
    simulation_time_ref=$(echo "$metrics_ref" | awk '{print $1}')
    total_time_ref=$(echo "$metrics_ref" | awk '{print $2}')
    energy_drift_ref=$(echo "$metrics_ref" | awk '{print $5}')
    if [ "$simulation_time_ref" != "na" ] && [ "$total_time_ref" != "na" ] && \
       [ "$energy_drift_ref" != "na" ]; then
        reference_theta=$attempt_theta
        reference_found=true
        break
    fi
done

if [ "$reference_found" = false ]; then
    echo "Error: Could not find a valid reference theta." >&2
    exit 1
fi

echo "$reference_theta $total_time_ref $energy_drift_ref 1.0" >> "$data_theta_file"
for current_theta in "${sorted_theta_values[@]}"; do
    if [ "$current_theta" = "$reference_theta" ]; then
        continue
    fi
    metrics=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$current_theta")
    total_time=$(echo "$metrics" | awk '{print $2}')
    energy_drift=$(echo "$metrics" | awk '{print $5}')
    if [ "$energy_drift" != "na" ] && [ "$energy_drift_ref" != "na" ] && \
       (( $(echo "$energy_drift_ref > 0" | bc -l) )); then
        relative_error=$(echo "scale=6; $energy_drift / $energy_drift_ref" | bc -l)
    else
        relative_error="na"
    fi
    echo "$current_theta $total_time $energy_drift $relative_error" >> "$data_theta_file"
done

echo "Generating plots..."
cd "$PROJECT_ROOT"
PLOT_SCRIPT="$PROJECT_ROOT/benchmark/plot_enhanced.py"

if [ -f "$data_bodies_file" ] && [ $(wc -l < "$data_bodies_file") -gt 1 ]; then
    if command -v python3 &> /dev/null && python3 -c "import matplotlib" 2>/dev/null && [ -f "$PLOT_SCRIPT" ]; then
        python3 "$PLOT_SCRIPT" "$benchmark_dir" 2>/dev/null && echo "Enhanced plots generated"
    else
        gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_bodies_file"
set title "Runtime vs. Number of Bodies (2 nodes)"
set xlabel "Number of Bodies"
set ylabel "Total Time (s)"
set grid
set key top left
set logscale x
plot "$data_bodies_file" using 1:4 with linespoints title "Runtime" lc rgb "blue" pt 7 ps 1.5
EOF
    fi
fi

if [ -f "$data_threads_file" ] && [ $(wc -l < "$data_threads_file") -gt 1 ]; then
    gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_threads_file"
set title "Runtime vs. OpenMP Threads (2 nodes)"
set xlabel "OpenMP Threads"
set ylabel "Total Time (s)"
set grid
set key top right
plot "$data_threads_file" using 2:3 with linespoints title "Runtime" lc rgb "green" pt 7 ps 1.5
EOF
fi

if [ -f "$data_nodes_file" ] && [ $(wc -l < "$data_nodes_file") -gt 1 ]; then
    gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_nodes_file"
set title "Runtime vs. MPI Nodes (<=2)"
set xlabel "MPI Nodes"
set ylabel "Total Time (s)"
set grid
set key top right
plot "$data_nodes_file" using 2:3 with linespoints title "Runtime" lc rgb "red" pt 7 ps 1.5
EOF
fi

if [ -f "$data_theta_file" ] && [ $(wc -l < "$data_theta_file") -gt 1 ]; then
    gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_theta_file"
set title "Runtime and Energy Drift vs. Theta (2 nodes)"
set xlabel "Theta (θ)"
set ylabel "Runtime (s)"
set y2label "Energy Drift"
set grid
set key outside
set ytics nomirror
set y2tics
plot "$data_theta_file" using 1:2 with linespoints title "Runtime" lc rgb "blue" pt 7 ps 1.5, \
     "$data_theta_file" using 1:3 axes x1y2 with linespoints title "Energy Drift" lc rgb "red" pt 7 ps 1.5
EOF
fi

echo "Benchmark (2 nodes) complete. Results in $benchmark_dir"
