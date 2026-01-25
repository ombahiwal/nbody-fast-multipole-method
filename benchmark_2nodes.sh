#!/bin/bash

#SBATCH --partition=all
#SBATCH --nodelist=simcl1n[3,4]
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

file=${1:-"data/scenario2_300000.csv"}
dt=${2:-"1h"}
t_end=${3:-"1d"}
vs=${4:-"1d"}
theta=${5:-"1.05"}
method=${6:-${METHOD:-"fmm"}}
fmm_order=${7:-${FMM_ORDER:-"3"}}
fmm_leaf=${8:-${FMM_LEAF:-"100"}}
fmm_depth=${9:-${FMM_DEPTH:-"-1"}}

# Optional FMM-only sweeps (disabled by default)
sweep_fmm_leaf=${SWEEP_FMM_LEAF:-0}
sweep_fmm_depth=${SWEEP_FMM_DEPTH:-0}
sweep_fmm_grid=${SWEEP_FMM_GRID:-0}
fmm_leaf_values=(${FMM_LEAF_VALUES:-"25 50 100 200"})
fmm_depth_values=(${FMM_DEPTH_VALUES:-"-1 3 4 5"})
fmm_order_values=(${FMM_ORDER_VALUES:-"2 3 4 5 6 7"})

method=$(echo "$method" | tr '[:upper:]' '[:lower:]')
if [ "$method" = "bh" ]; then
    echo "Error: benchmark_2nodes.sh is FMM-only. Use benchmark/benchmark_compare_methods.sh for BH vs FMM comparisons." >&2
    exit 1
fi
accuracy_label="order"
fixed_accuracy="$fmm_order"

if [[ "$file" != /* ]]; then
    file="$PROJECT_ROOT/$file"
fi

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

sanitized_file=$(basename "$file" .csv | tr -c 'A-Za-z0-9' '_')
timestamp=$(date +%Y%m%d_%H%M%S)
if [ "$method" = "bh" ]; then
    accuracy_tag="theta_${theta}"
else
    accuracy_tag="p_${fmm_order}"
fi
benchmark_dir="$PROJECT_ROOT/benchmark/${sanitized_file}_2nodes_dt_${dt}_tend_${t_end}_vs_${vs}_${method}_${accuracy_tag}_$timestamp"
mkdir -p "$benchmark_dir/vs_outputs"

data_bodies_file="$benchmark_dir/data_bodies.dat"
plot_bodies_file="$benchmark_dir/plot_bodies.png"

data_threads_file="$benchmark_dir/data_threads.dat"
plot_threads_file="$benchmark_dir/plot_threads.png"

data_nodes_file="$benchmark_dir/data_nodes.dat"
plot_nodes_file="$benchmark_dir/plot_nodes.png"

if [ "$method" = "bh" ]; then
    data_accuracy_file="$benchmark_dir/data_theta.dat"
else
    data_accuracy_file="$benchmark_dir/data_order.dat"
fi
plot_theta_file="$benchmark_dir/plot_theta.png"
reference_state_file="$benchmark_dir/${scenario_base}_${accuracy_label}_reference.csv"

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

echo "bodies nodes threads total_time" > "$data_bodies_file"
echo "nodes threads total_time speedup efficiency" > "$data_threads_file"
echo "threads nodes total_time speedup efficiency" > "$data_nodes_file"
if [ "$method" = "bh" ]; then
    echo "theta runtime distance_error energy_drift relative_energy_error" > "$data_accuracy_file"
else
    echo "order runtime distance_error energy_drift relative_energy_error" > "$data_accuracy_file"
fi

if [ "$method" = "fmm" ] && [ "$sweep_fmm_leaf" != "0" ]; then
    echo "leaf runtime distance_error energy_drift relative_energy_error" > "$data_leaf_file"
fi

if [ "$method" = "fmm" ] && [ "$sweep_fmm_depth" != "0" ]; then
    echo "depth runtime distance_error energy_drift relative_energy_error" > "$data_depth_file"
fi

if [ "$method" = "fmm" ] && [ "$sweep_fmm_grid" != "0" ]; then
    echo "order leaf runtime distance_error energy_drift relative_energy_error" > "$data_grid_file"
fi

body_counts=(1000 10000 50000 100000 200000 300000)
node_counts=(1 2)
thread_counts=(2 4 8 12 16 24 28 32)
if [ "$method" = "bh" ]; then
    accuracy_values=(0.7 0.9 1.05 1.2 1.4 1.5 2.0)
else
    accuracy_values=(2 3 4 5 6)
fi

if [ -n "$SLURM_JOB_ID" ]; then
    # Launch 1 MPI rank per node; threads are handled via OMP_NUM_THREADS.
    RUN_CMD="srun --export=ALL --exclusive"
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
    local current_param=$4

    export OMP_NUM_THREADS=$threads

    local algo_args=""
    if [ "$method" = "bh" ]; then
        algo_args="--method bh --theta $current_param"
    else
        algo_args="--method fmm --fmm-p $current_param --fmm-leaf $fmm_leaf --fmm-depth $fmm_depth"
    fi

    local exit_code=0
    if [ "$IS_CLUSTER" = true ]; then
        cd "$BUILD_DIR"
        simulation_output=$($RUN_CMD \
            --nodes "$nodes" \
            --ntasks "$nodes" \
            --ntasks-per-node 1 \
            --cpus-per-task "$threads" \
            "$simulate_binary" \
            --file "$file" --dt "$dt" --t_end "$t_end" --vs "$vs" \
            --vs_dir "$benchmark_dir/vs_outputs" $algo_args --bodies "$bodies" --log 2>&1) || exit_code=$?
        cd "$PROJECT_ROOT"
    else
        cd "$BUILD_DIR"
        simulation_output=$($RUN_CMD 1 "$simulate_binary" \
            --file "$file" --dt "$dt" --t_end "$t_end" --vs "$vs" \
            --vs_dir "$benchmark_dir/vs_outputs" $algo_args --bodies "$bodies" 2>&1) || exit_code=$?
        cd "$PROJECT_ROOT"
    fi

    if [ $exit_code -ne 0 ]; then
        echo "Warning: Simulation failed with exit code $exit_code for ${accuracy_label}=$current_param" >&2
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
        echo "Warning: Missing metrics for bodies=$bodies nodes=$nodes threads=$threads ${accuracy_label}=$current_param" >&2
        echo "$simulation_output" | tail -10 >&2
    fi

    echo "$simulation_time $total_time $initial_energy $final_energy $energy_drift"
}

compute_distance_error() {
    local reference_file=$1
    local current_file=$2

    if [ ! -f "$reference_file" ]; then
        echo "Error: Reference state file not found: $reference_file" >&2
        exit 1
    fi

    if [ ! -f "$current_file" ]; then
        echo "Error: Current state file not found: $current_file" >&2
        exit 1
    fi

    python3 - "$reference_file" "$current_file" <<'PY'
import csv
import math
import sys

ref_path, current_path = sys.argv[1:3]

required_columns = {"name", "x", "y", "z"}

def load(path):
    data = {}
    with open(path, newline='') as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise SystemExit(f"Error: File {path} has no header.")
        missing_cols = required_columns - set(reader.fieldnames)
        if missing_cols:
            raise SystemExit(f"Error: File {path} missing columns: {', '.join(sorted(missing_cols))}")
        for row in reader:
            name = row["name"]
            data[name] = (
                float(row["x"]),
                float(row["y"]),
                float(row["z"]),
            )
    return data

reference = load(ref_path)
current = load(current_path)

missing_in_ref = sorted(name for name in current.keys() if name not in reference)
missing_in_current = sorted(name for name in reference.keys() if name not in current)

if missing_in_ref:
    raise SystemExit(
        f"Error: {len(missing_in_ref)} bodies present in current state but missing in reference. "
        f"Examples: {', '.join(missing_in_ref[:5])}"
    )

if missing_in_current:
    raise SystemExit(
        f"Error: {len(missing_in_current)} bodies present in reference but missing in current state. "
        f"Examples: {', '.join(missing_in_current[:5])}"
    )

total_distance = 0.0
for name, (cx, cy, cz) in current.items():
    rx, ry, rz = reference[name]
    dx = cx - rx
    dy = cy - ry
    dz = cz - rz
    total_distance += math.sqrt(dx * dx + dy * dy + dz * dz)

print(f"{total_distance:.15e}")
PY
}

fixed_nodes=2
fixed_threads=32
fixed_param="$fixed_accuracy"
if [[ "$file" =~ scenario2_([0-9]+)\.csv ]]; then
    fixed_bodies=${BASH_REMATCH[1]}
else
    fixed_bodies=300000
fi

cat > "$benchmark_dir/benchmark_meta.json" <<EOF
{
  "method": "$method",
  "accuracy_label": "$accuracy_label",
  "accuracy_value": "$fixed_param",
  "fixed_nodes": $fixed_nodes,
  "fixed_threads": $fixed_threads,
  "fixed_bodies": $fixed_bodies
}
EOF

echo "Starting Phase 1: Runtime vs. Number of Bodies"
for bodies in "${body_counts[@]}"; do
    metrics=$(run_simulation "$bodies" "$fixed_nodes" "$fixed_threads" "$fixed_param")
    total_time=$(echo "$metrics" | awk '{print $2}')
    echo "$bodies $fixed_nodes $fixed_threads $total_time" >> "$data_bodies_file"
done
echo "Phase 1 completed."

echo "Starting Phase 2: Runtime vs. OpenMP Threads"
threads_base_time=""
for threads in "${thread_counts[@]}"; do
    metrics=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$threads" "$fixed_param")
    total_time=$(echo "$metrics" | awk '{print $2}')
    if [ -z "$threads_base_time" ] && [ "$total_time" != "na" ]; then
        threads_base_time="$total_time"
    fi
    speedup="na"
    efficiency="na"
    if [ -n "$threads_base_time" ] && [ "$threads_base_time" != "na" ] && [ "$total_time" != "na" ]; then
        if ! speedup=$(
python3 - "$threads_base_time" "$total_time" <<'PY' 2>/dev/null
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
    echo "$fixed_nodes $threads $total_time $speedup $efficiency" >> "$data_threads_file"
done
echo "Phase 2 completed."

echo "Starting Phase 3: Runtime vs. MPI Nodes (1-2 nodes only)"
nodes_base_time=""
for nodes in "${node_counts[@]}"; do
    metrics=$(run_simulation "$fixed_bodies" "$nodes" "$fixed_threads" "$fixed_param")
    total_time=$(echo "$metrics" | awk '{print $2}')
    if [ -z "$nodes_base_time" ] && [ "$total_time" != "na" ]; then
        nodes_base_time="$total_time"
    fi
    speedup="na"
    efficiency="na"
    if [ -n "$nodes_base_time" ] && [ "$nodes_base_time" != "na" ] && [ "$total_time" != "na" ]; then
        if ! speedup=$(
python3 - "$nodes_base_time" "$total_time" <<'PY' 2>/dev/null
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
    echo "$fixed_threads $nodes $total_time $speedup $efficiency" >> "$data_nodes_file"
done
echo "Phase 3 completed."

echo "Starting Phase 4: Runtime and Energy Drift vs. $accuracy_label"
sorted_accuracy_values=($(printf "%s\n" "${accuracy_values[@]}" | sort -n))
if [ "$method" = "bh" ]; then
    reference_param=${sorted_accuracy_values[0]}
    attempt_values=("${sorted_accuracy_values[@]}")
else
    last_index=$((${#sorted_accuracy_values[@]} - 1))
    reference_param=${sorted_accuracy_values[$last_index]}
    attempt_values=()
    for ((i=last_index; i>=0; i--)); do
        attempt_values+=("${sorted_accuracy_values[$i]}")
    done
fi

reference_found=false
for attempt_param in "${attempt_values[@]}"; do
    metrics_ref=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$attempt_param")
    simulation_time_ref=$(echo "$metrics_ref" | awk '{print $1}')
    total_time_ref=$(echo "$metrics_ref" | awk '{print $2}')
    energy_drift_ref=$(echo "$metrics_ref" | awk '{print $5}')
    if [ "$simulation_time_ref" != "na" ] && [ "$total_time_ref" != "na" ] && \
       [ "$energy_drift_ref" != "na" ]; then
        reference_param=$attempt_param
        reference_found=true
        break
    fi
done

if [ "$reference_found" = false ]; then
    echo "Error: Could not find a valid reference run." >&2
    exit 1
fi

if [ ! -f "$scenario_save_path" ]; then
    echo "Error: Expected final state file not found after reference run: $scenario_save_path" >&2
    exit 1
fi
cp "$scenario_save_path" "$reference_state_file"
distance_error_ref="0.0"
echo "$reference_param $total_time_ref $distance_error_ref $energy_drift_ref 1.0" >> "$data_accuracy_file"

for current_param in "${sorted_accuracy_values[@]}"; do
    if [ "$current_param" = "$reference_param" ]; then
        continue
    fi
    metrics=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$current_param")
    total_time=$(echo "$metrics" | awk '{print $2}')
    energy_drift=$(echo "$metrics" | awk '{print $5}')
    if [ ! -f "$scenario_save_path" ]; then
        echo "Error: Expected final state file not found after ${accuracy_label}=$current_param run: $scenario_save_path" >&2
        exit 1
    fi
    distance_error=$(compute_distance_error "$reference_state_file" "$scenario_save_path")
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
    echo "$current_param $total_time $distance_error $energy_drift $relative_error" >> "$data_accuracy_file"
done

# =======================
# Optional Phase 5: Runtime and Error vs. FMM Leaf Size
# =======================
if [ "$method" = "fmm" ] && [ "$sweep_fmm_leaf" != "0" ]; then
    echo "Starting Phase 5: Runtime and Energy Drift vs. FMM leaf size (2 nodes; fixed p=$fmm_order, depth=$fmm_depth)"

    original_fmm_leaf="$fmm_leaf"
    sorted_leaf_values=($(printf "%s\n" "${fmm_leaf_values[@]}" | sort -n))

    leaf_reference_found=false
    for attempt_leaf in "${sorted_leaf_values[@]}"; do
        fmm_leaf="$attempt_leaf"
        metrics_ref=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$fmm_order")
        simulation_time_ref=$(echo "$metrics_ref" | awk '{print $1}')
        total_time_ref=$(echo "$metrics_ref" | awk '{print $2}')
        energy_drift_ref=$(echo "$metrics_ref" | awk '{print $5}')
        if [ "$simulation_time_ref" != "na" ] && [ "$total_time_ref" != "na" ] && [ "$energy_drift_ref" != "na" ]; then
            leaf_reference_param="$attempt_leaf"
            leaf_reference_found=true
            break
        fi
    done

    if [ "$leaf_reference_found" = false ]; then
        echo "Error: Could not find a valid reference run for leaf sweep." >&2
        exit 1
    fi

    if [ ! -f "$scenario_save_path" ]; then
        echo "Error: Expected final state file not found after leaf reference run: $scenario_save_path" >&2
        exit 1
    fi
    cp "$scenario_save_path" "$reference_leaf_state_file"
    echo "$leaf_reference_param $total_time_ref 0.0 $energy_drift_ref 1.0" >> "$data_leaf_file"

    for current_leaf in "${sorted_leaf_values[@]}"; do
        if [ "$current_leaf" = "$leaf_reference_param" ]; then
            continue
        fi
        fmm_leaf="$current_leaf"
        metrics=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$fmm_order")
        total_time=$(echo "$metrics" | awk '{print $2}')
        energy_drift=$(echo "$metrics" | awk '{print $5}')

        if [ ! -f "$scenario_save_path" ]; then
            echo "Error: Expected final state file not found after leaf=$current_leaf run: $scenario_save_path" >&2
            exit 1
        fi
        distance_error=$(compute_distance_error "$reference_leaf_state_file" "$scenario_save_path")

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

        echo "$current_leaf $total_time $distance_error $energy_drift $relative_error" >> "$data_leaf_file"
    done
    fmm_leaf="$original_fmm_leaf"
fi

# =======================
# Optional Phase 6: Runtime and Error vs. FMM Fixed Depth
# =======================
if [ "$method" = "fmm" ] && [ "$sweep_fmm_depth" != "0" ]; then
    echo "Starting Phase 6: Runtime and Energy Drift vs. FMM fixed depth (2 nodes; fixed p=$fmm_order, leaf=$fmm_leaf)"

    original_fmm_depth="$fmm_depth"
    sorted_depth_values=($(printf "%s\n" "${fmm_depth_values[@]}" | sort -n))

    depth_reference_found=false
    for ((i=${#sorted_depth_values[@]}-1; i>=0; i--)); do
        attempt_depth="${sorted_depth_values[$i]}"
        if [ "$attempt_depth" = "-1" ]; then
            continue
        fi
        fmm_depth="$attempt_depth"
        metrics_ref=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$fmm_order")
        simulation_time_ref=$(echo "$metrics_ref" | awk '{print $1}')
        total_time_ref=$(echo "$metrics_ref" | awk '{print $2}')
        energy_drift_ref=$(echo "$metrics_ref" | awk '{print $5}')
        if [ "$simulation_time_ref" != "na" ] && [ "$total_time_ref" != "na" ] && [ "$energy_drift_ref" != "na" ]; then
            depth_reference_param="$attempt_depth"
            depth_reference_found=true
            break
        fi
    done

    if [ "$depth_reference_found" = false ] && printf "%s\n" "${sorted_depth_values[@]}" | grep -qx "-1"; then
        fmm_depth="-1"
        metrics_ref=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$fmm_order")
        simulation_time_ref=$(echo "$metrics_ref" | awk '{print $1}')
        total_time_ref=$(echo "$metrics_ref" | awk '{print $2}')
        energy_drift_ref=$(echo "$metrics_ref" | awk '{print $5}')
        if [ "$simulation_time_ref" != "na" ] && [ "$total_time_ref" != "na" ] && [ "$energy_drift_ref" != "na" ]; then
            depth_reference_param="-1"
            depth_reference_found=true
        fi
    fi

    if [ "$depth_reference_found" = false ]; then
        echo "Error: Could not find a valid reference run for depth sweep." >&2
        exit 1
    fi

    if [ ! -f "$scenario_save_path" ]; then
        echo "Error: Expected final state file not found after depth reference run: $scenario_save_path" >&2
        exit 1
    fi
    cp "$scenario_save_path" "$reference_depth_state_file"
    echo "$depth_reference_param $total_time_ref 0.0 $energy_drift_ref 1.0" >> "$data_depth_file"

    for current_depth in "${sorted_depth_values[@]}"; do
        if [ "$current_depth" = "$depth_reference_param" ]; then
            continue
        fi
        fmm_depth="$current_depth"
        metrics=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$fmm_order")
        total_time=$(echo "$metrics" | awk '{print $2}')
        energy_drift=$(echo "$metrics" | awk '{print $5}')

        if [ ! -f "$scenario_save_path" ]; then
            echo "Error: Expected final state file not found after depth=$current_depth run: $scenario_save_path" >&2
            exit 1
        fi
        distance_error=$(compute_distance_error "$reference_depth_state_file" "$scenario_save_path")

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

        echo "$current_depth $total_time $distance_error $energy_drift $relative_error" >> "$data_depth_file"
    done
    fmm_depth="$original_fmm_depth"
fi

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
set title "Speedup & Efficiency vs. OpenMP Threads (2 nodes)"
set xlabel "OpenMP Threads"
set ylabel "Speedup"
set y2label "Efficiency (%)"
set grid
set key outside
set ytics nomirror
set y2tics
plot "$data_threads_file" using 2:4 with linespoints title "Speedup" lc rgb "blue" pt 7 ps 1.5, \
     "$data_threads_file" using 2:5 axes x1y2 with linespoints title "Efficiency (%)" lc rgb "red" pt 7 ps 1.5
EOF
fi

if [ -f "$data_nodes_file" ] && [ $(wc -l < "$data_nodes_file") -gt 1 ]; then
    gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_nodes_file"
set title "Speedup & Efficiency vs. MPI Nodes (<=2)"
set xlabel "MPI Nodes"
set ylabel "Speedup"
set y2label "Efficiency (%)"
set grid
set key outside
set ytics nomirror
set y2tics
plot "$data_nodes_file" using 2:4 with linespoints title "Speedup" lc rgb "blue" pt 7 ps 1.5, \
     "$data_nodes_file" using 2:5 axes x1y2 with linespoints title "Efficiency (%)" lc rgb "red" pt 7 ps 1.5
EOF
fi

if [ -f "$data_accuracy_file" ] && [ $(wc -l < "$data_accuracy_file") -gt 1 ]; then
    gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_theta_file"
set title "Runtime, Distance & Error vs. ${accuracy_label} (2 nodes)"
set xlabel "${accuracy_label}"
set ylabel "Runtime (s)"
set y2label "Distance / Energy / Relative Error"
set grid
set key outside
set ytics nomirror
set y2tics
plot "$data_accuracy_file" using 1:2 with linespoints title "Runtime" lc rgb "blue" pt 7 ps 1.5, \
     "$data_accuracy_file" using 1:3 axes x1y2 with linespoints title "Distance Error" lc rgb "purple" pt 7 ps 1.5, \
     "$data_accuracy_file" using 1:4 axes x1y2 with linespoints title "Energy Drift" lc rgb "red" pt 7 ps 1.5, \
     "$data_accuracy_file" using 1:5 axes x1y2 with linespoints title "Relative Energy Error" lc rgb "green" pt 7 ps 1.5
EOF
fi

if [ "$method" = "fmm" ] && [ "$sweep_fmm_leaf" != "0" ] && [ -f "$data_leaf_file" ] && [ $(wc -l < "$data_leaf_file") -gt 1 ]; then
    gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_leaf_file"
set title "Runtime, Distance & Error vs. FMM Leaf Size (2 nodes)"
set xlabel "leaf"
set ylabel "Runtime (s)"
set y2label "Distance / Energy / Relative Error"
set grid
set key outside
set ytics nomirror
set y2tics
plot "$data_leaf_file" using 1:2 with linespoints title "Runtime" lc rgb "blue" pt 7 ps 1.5, \
     "$data_leaf_file" using 1:3 axes x1y2 with linespoints title "Distance Error" lc rgb "purple" pt 7 ps 1.5, \
     "$data_leaf_file" using 1:4 axes x1y2 with linespoints title "Energy Drift" lc rgb "red" pt 7 ps 1.5, \
     "$data_leaf_file" using 1:5 axes x1y2 with linespoints title "Relative Energy Error" lc rgb "green" pt 7 ps 1.5
EOF
fi

if [ "$method" = "fmm" ] && [ "$sweep_fmm_depth" != "0" ] && [ -f "$data_depth_file" ] && [ $(wc -l < "$data_depth_file") -gt 1 ]; then
    gnuplot <<EOF
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output "$plot_depth_file"
set title "Runtime, Distance & Error vs. FMM Fixed Depth (2 nodes)"
set xlabel "depth"
set ylabel "Runtime (s)"
set y2label "Distance / Energy / Relative Error"
set grid
set key outside
set ytics nomirror
set y2tics
plot "$data_depth_file" using 1:2 with linespoints title "Runtime" lc rgb "blue" pt 7 ps 1.5, \
     "$data_depth_file" using 1:3 axes x1y2 with linespoints title "Distance Error" lc rgb "purple" pt 7 ps 1.5, \
     "$data_depth_file" using 1:4 axes x1y2 with linespoints title "Energy Drift" lc rgb "red" pt 7 ps 1.5, \
     "$data_depth_file" using 1:5 axes x1y2 with linespoints title "Relative Energy Error" lc rgb "green" pt 7 ps 1.5
EOF
fi

if [ "$method" = "fmm" ] && [ "$sweep_fmm_grid" != "0" ]; then
    echo "Starting Phase 7: Combined FMM sweep over (p, leaf) (2 nodes)"

    original_fmm_leaf="$fmm_leaf"
    sorted_p_values=($(printf "%s\n" "${fmm_order_values[@]}" | sort -n))
    sorted_leaf_values=($(printf "%s\n" "${fmm_leaf_values[@]}" | sort -n))

    grid_reference_found=false
    for ((ip=${#sorted_p_values[@]}-1; ip>=0; ip--)); do
        ref_p="${sorted_p_values[$ip]}"
        for ref_leaf in "${sorted_leaf_values[@]}"; do
            fmm_leaf="$ref_leaf"
            metrics_ref=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$ref_p")
            simulation_time_ref=$(echo "$metrics_ref" | awk '{print $1}')
            total_time_ref=$(echo "$metrics_ref" | awk '{print $2}')
            energy_drift_ref=$(echo "$metrics_ref" | awk '{print $5}')
            if [ "$simulation_time_ref" != "na" ] && [ "$total_time_ref" != "na" ] && [ "$energy_drift_ref" != "na" ]; then
                grid_reference_p="$ref_p"
                grid_reference_leaf="$ref_leaf"
                grid_reference_found=true
                break
            fi
        done
        if [ "$grid_reference_found" = true ]; then
            break
        fi
    done

    if [ "$grid_reference_found" = false ]; then
        echo "Error: Could not find a valid reference run for grid sweep." >&2
        exit 1
    fi

    if [ ! -f "$scenario_save_path" ]; then
        echo "Error: Expected final state file not found after grid reference run: $scenario_save_path" >&2
        exit 1
    fi
    cp "$scenario_save_path" "$reference_grid_state_file"
    echo "$grid_reference_p $grid_reference_leaf $total_time_ref 0.0 $energy_drift_ref 1.0" >> "$data_grid_file"

    for p in "${sorted_p_values[@]}"; do
        for leaf in "${sorted_leaf_values[@]}"; do
            if [ "$p" = "$grid_reference_p" ] && [ "$leaf" = "$grid_reference_leaf" ]; then
                continue
            fi
            fmm_leaf="$leaf"
            metrics=$(run_simulation "$fixed_bodies" "$fixed_nodes" "$fixed_threads" "$p")
            total_time=$(echo "$metrics" | awk '{print $2}')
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

            if [ ! -f "$scenario_save_path" ]; then
                echo "Error: Expected final state file not found after p=$p leaf=$leaf run: $scenario_save_path" >&2
                exit 1
            fi
            distance_error=$(compute_distance_error "$reference_grid_state_file" "$scenario_save_path")
            echo "$p $leaf $total_time $distance_error $energy_drift $relative_error" >> "$data_grid_file"
        done
    done
    fmm_leaf="$original_fmm_leaf"
fi

if [ "$method" = "fmm" ] && [ "$sweep_fmm_grid" != "0" ] && [ -f "$data_grid_file" ] && [ $(wc -l < "$data_grid_file") -gt 1 ]; then
    if [ ! -f "$plot_grid_file" ]; then
        if command -v python3 &> /dev/null && python3 -c "import matplotlib, numpy" 2>/dev/null && [ -f "$PLOT_SCRIPT" ]; then
            python3 "$PLOT_SCRIPT" "$benchmark_dir" 2>/dev/null || true
        fi
    fi
fi

echo "Benchmark (2 nodes) complete. Results in $benchmark_dir"
