#!/bin/bash
# =============================================================================
# Scenario 2: Maximum Bodies Simulation
# =============================================================================
# This script runs Scenario 2 simulation as specified in the project PDF.
# 
# Usage:
#   On cluster: sbatch run_scenario2_1node.sh
#   Direct run: srun --exclusive -N 1 bash run_scenario2_1node.sh
#
# Requirements:
#   - Must be run from project root directory
#   - Build directory must exist with compiled executables
#   - Input file: data/scenario2_{num_bodies}.csv (e.g., scenario2_300000.csv)
#
# Output:
#   - Run-isolated outputs under: sim_s2_1node_outputs/<input>_<run_tag>/
#   - Existing outputs are not overwritten by default
# =============================================================================

# SLURM directives for resource allocation
#SBATCH --job-name=scene2
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --time=24:00:00
#SBATCH --output=scenario2_%j.out
#SBATCH --error=scenario2_%j.err

set -e  # Exit on error

# Script directory (project root)
# Get absolute path to script directory, handling both direct execution and sbatch
if [ -n "$SLURM_SUBMIT_DIR" ]; then
    # Running under SLURM - use submission directory
    SCRIPT_DIR="$SLURM_SUBMIT_DIR"
elif [ -n "${BASH_SOURCE[0]}" ]; then
    # Direct execution - get script directory
    SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
else
    # Fallback to current directory
    SCRIPT_DIR="$(pwd)"
fi

# Change to project root directory
cd "$SCRIPT_DIR" || {
    echo "Error: Cannot change to script directory: $SCRIPT_DIR" >&2
    exit 1
}

# Color codes for output
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
RED='\033[0;31m'
NC='\033[0m' # No Color

echo "=============================================================================="
echo "Scenario 2: Maximum Bodies Simulation"
echo "=============================================================================="
echo ""
echo "Working directory: $(pwd)"
echo ""

# Verify we're in the project root
if [ ! -f "CMakeLists.txt" ]; then
    echo -e "${RED}Error: Must run from project root directory${NC}"
    echo "Current directory: $(pwd)"
    echo "Expected file: CMakeLists.txt"
    echo "Script directory: $SCRIPT_DIR"
    exit 1
fi

# Verify build directory exists
if [ ! -d "build" ]; then
    echo -e "${RED}Error: Build directory not found. Please build the project first:${NC}"
    echo "  mkdir build && cd build && cmake .. && make"
    exit 1
fi

# Verify executable exists
if [ ! -f "build/simulate" ]; then
    echo -e "${RED}Error: Executable not found. Please build the project first:${NC}"
    echo "  cd build && cmake .. && make"
    exit 1
fi

# Find scenario2 input file (supports scenario2_{num_bodies}.csv pattern)
INPUT_FILE=""
if [ -n "$1" ]; then
    # If file provided as argument, use it
    if [ -f "$1" ]; then
        INPUT_FILE="$1"
    else
        echo -e "${RED}Error: Specified file not found: $1${NC}"
        exit 1
    fi
else
    # Default to the latest regenerated catalog (~300k bodies)
    DEFAULT_FILE="data/scenario2_300000.csv"
    if [ -f "$DEFAULT_FILE" ]; then
        INPUT_FILE="$DEFAULT_FILE"
        echo "Using default input file: $INPUT_FILE"
    else
        # Fallback: Auto-detect scenario2 file (largest number)
        SCENARIO2_FILES=$(ls -1 data/scenario2_*.csv 2>/dev/null | grep -E "scenario2_[0-9]+\.csv$" | sort -V | tail -1)
        if [ -n "$SCENARIO2_FILES" ]; then
            INPUT_FILE="$SCENARIO2_FILES"
            echo "Auto-detected input file: $INPUT_FILE"
        else
            echo -e "${YELLOW}Warning: No scenario2_{num_bodies}.csv file found${NC}"
            echo "Looking for files matching pattern: data/scenario2_*.csv"
            echo ""
            echo "Available files:"
            ls -1 data/scenario2*.csv 2>/dev/null || echo "  (none found)"
            echo ""
            echo "Please specify input file:"
            echo "  $0 data/scenario2_300000.csv"
            exit 1
        fi
    fi
fi

# Verify input file exists
if [ ! -f "$INPUT_FILE" ]; then
    echo -e "${RED}Error: Input file not found: $INPUT_FILE${NC}"
    exit 1
fi

# Extract body count from filename (scenario2_{num_bodies}.csv)
BODY_COUNT=$(basename "$INPUT_FILE" | sed 's/scenario2_\([0-9]*\)\.csv/\1/')
if [ -z "$BODY_COUNT" ] || [ "$BODY_COUNT" = "$(basename "$INPUT_FILE")" ]; then
    # Fallback: count bodies in file
    BODY_COUNT=$(tail -n +2 "$INPUT_FILE" 2>/dev/null | wc -l | tr -d ' ')
    echo "Body count from file: $BODY_COUNT"
else
    echo "Body count from filename: $BODY_COUNT"
fi

# Use the allocated CPUs per task if available; otherwise fall back to a sane local default.
if [ -n "${SLURM_CPUS_PER_TASK:-}" ]; then
    CPUS_PER_TASK="$SLURM_CPUS_PER_TASK"
elif [ -n "${OMP_NUM_THREADS:-}" ]; then
    CPUS_PER_TASK="$OMP_NUM_THREADS"
else
    CPUS_PER_TASK="$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)"
fi

# Set OpenMP environment for optimal performance
export OMP_NUM_THREADS="$CPUS_PER_TASK"
export OMP_PROC_BIND=close
export OMP_PLACES=cores

echo ""
echo "Configuration:"
echo "  Input file:     $INPUT_FILE"
echo "  Bodies:         $BODY_COUNT"
echo "  Nodes:          1"
echo "  Threads/node:   $CPUS_PER_TASK"
echo "  Total threads:  $((CPUS_PER_TASK * 1))"
echo "  dt:             1h"
echo "  t_end:          1y"
echo "  vs:             7d"
echo "  method:         fmm"
echo "  softening:      0"
echo "  fmm_p:          ${FMM_ORDER:-5}"
echo "  fmm_leaf:       ${FMM_LEAF:-100}"
echo "  fmm_depth:      ${FMM_DEPTH:-6}"
echo "  fmm_near_radius:${FMM_NEAR_RADIUS:-2}"
echo "  fmm_depth_bias: ${FMM_DEPTH_BIAS:-0}"
echo "  fmm_adapt_theta:${FMM_ADAPTIVE_THETA:-0.8}"
INPUT_STEM=$(basename "$INPUT_FILE" .csv)
INPUT_BASENAME=$(basename "$INPUT_FILE" .csv)
RUN_TAG="${RUN_TAG:-$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-$$}}"
OUTPUT_ROOT_BASE="$SCRIPT_DIR/sim_s2_1node_outputs/${INPUT_STEM}_${RUN_TAG}"
OUTPUT_ROOT="$OUTPUT_ROOT_BASE"
RUN_DIR_SUFFIX=1
while [ -e "$OUTPUT_ROOT" ]; do
    OUTPUT_ROOT="${OUTPUT_ROOT_BASE}_${RUN_DIR_SUFFIX}"
    RUN_DIR_SUFFIX=$((RUN_DIR_SUFFIX + 1))
done
SIM_INPUT_FILE="$OUTPUT_ROOT/${INPUT_BASENAME}_${RUN_TAG}.csv"
SIM_INPUT_STEM=$(basename "$SIM_INPUT_FILE" .csv)
echo "  run_tag:        $RUN_TAG"
echo "  output_root:    $OUTPUT_ROOT"
echo "  sim_input_file: $SIM_INPUT_FILE"
echo ""

preflight_cluster() {
    if [ -n "${SLURM_JOB_ID:-}" ]; then
        if ! command -v srun >/dev/null 2>&1; then
            echo -e "${RED}Error: srun not found in PATH while running under SLURM.${NC}" >&2
            exit 1
        fi
        local nodes_req=1
        local nodes_alloc=${SLURM_JOB_NUM_NODES:-${SLURM_NNODES:-0}}
        if [ "$nodes_alloc" -gt 0 ] && [ "$nodes_alloc" -lt "$nodes_req" ]; then
            echo -e "${RED}Error: SLURM allocation has $nodes_alloc nodes, but script requires $nodes_req.${NC}" >&2
            exit 1
        fi
        if [ -z "${SLURM_CPUS_PER_TASK:-}" ] || [ "$SLURM_CPUS_PER_TASK" -le 0 ]; then
            echo -e "${YELLOW}Warning: SLURM_CPUS_PER_TASK not set; using detected CPU count.${NC}" >&2
        fi
    fi
}

ensure_writable_dir() {
    local dir="$1"
    mkdir -p "$dir"
    local probe="$dir/.write_test_$$"
    if ! ( : > "$probe" ) 2>/dev/null; then
        echo -e "${RED}Error: Cannot write to output directory: $dir${NC}" >&2
        exit 1
    fi
    rm -f "$probe"
}

unique_target_path() {
    local base="$1"
    if [ ! -e "$base" ]; then
        echo "$base"
        return
    fi
    local stem="${base%.*}"
    local ext=""
    if [ "$stem" != "$base" ]; then
        ext=".${base##*.}"
    fi
    local i=1
    while [ -e "${stem}_$i${ext}" ]; do
        i=$((i + 1))
    done
    echo "${stem}_$i${ext}"
}

# Enforce FMM-only runs
if [ -n "${METHOD:-}" ] && [ "$METHOD" != "fmm" ]; then
    echo -e "${YELLOW}Warning: METHOD=$METHOD ignored; Scenario 2 is FMM-only.${NC}"
fi

ensure_writable_dir "$OUTPUT_ROOT"
cp -f "$INPUT_FILE" "$SIM_INPUT_FILE"

preflight_cluster

# Navigate to build directory
cd build

echo "=============================================================================="
echo "Starting Simulation"
echo "=============================================================================="

ADAPTIVE_RUNS=(0)
declare -a RUN_LABELS
declare -a RUN_ELAPSED
declare -a RUN_PVD
declare -a RUN_CSV
declare -a RUN_BODIES
declare -a RUN_VTP
declare -a RUN_STATUS
for RUN_ADAPTIVE in "${ADAPTIVE_RUNS[@]}"; do
    ADAPTIVE_FLAG=""
    RUN_LABEL="adaptive_$RUN_ADAPTIVE"
    RUN_SUFFIX="uniform"
    if [ "$RUN_ADAPTIVE" = "1" ]; then
        RUN_SUFFIX="adaptive"
    fi
    VS_DIR="$OUTPUT_ROOT/vs_${RUN_SUFFIX}"
    ADAPTIVE_THETA_FLAG=""
    if [ "$RUN_ADAPTIVE" = "1" ]; then
        ADAPTIVE_FLAG="--fmm-adaptive"
        ADAPTIVE_THETA_FLAG="--fmm-adaptive-theta ${FMM_ADAPTIVE_THETA:-0.8}"
    fi

    # Create output directory for this run and verify it is writable
    ensure_writable_dir "$VS_DIR"

    echo "Adaptive run: $RUN_ADAPTIVE"
    echo "Command:"
    cat <<EOF
    srun --export=ALL --exclusive --nodes 1 --ntasks 1 --ntasks-per-node 1 --cpus-per-task $CPUS_PER_TASK ./simulate \
        --file $SIM_INPUT_FILE \
        --dt 1h \
        --t_end 1y \
        --vs 7d \
        --vs_dir $VS_DIR \
        --method fmm --softening 0 --fmm-p ${FMM_ORDER:-5} --fmm-leaf ${FMM_LEAF:-100} --fmm-depth ${FMM_DEPTH:-6} --fmm-near-radius ${FMM_NEAR_RADIUS:-2} --fmm-depth-bias ${FMM_DEPTH_BIAS:-0} \
        $ADAPTIVE_FLAG $ADAPTIVE_THETA_FLAG
EOF
    echo ""

    # Run simulation with timing
    # Always launch 1 MPI rank on 1 node + $CPUS_PER_TASK OpenMP threads.
    START_TIME=$(date +%s)
    srun --export=ALL --exclusive \
        --nodes 1 \
        --ntasks 1 \
        --ntasks-per-node 1 \
        --cpus-per-task "$CPUS_PER_TASK" \
        ./simulate \
        --file "$SIM_INPUT_FILE" \
        --dt 1h \
        --t_end 1y \
        --vs 7d \
        --vs_dir "$VS_DIR" \
        --method fmm --softening 0 --fmm-p ${FMM_ORDER:-5} --fmm-leaf ${FMM_LEAF:-100} --fmm-depth ${FMM_DEPTH:-6} --fmm-near-radius ${FMM_NEAR_RADIUS:-2} --fmm-depth-bias ${FMM_DEPTH_BIAS:-0} \
        $ADAPTIVE_FLAG $ADAPTIVE_THETA_FLAG
    EXIT_CODE=$?
    END_TIME=$(date +%s)
    ELAPSED=$((END_TIME - START_TIME))

    echo ""
    echo "=============================================================================="
    if [ $EXIT_CODE -eq 0 ]; then
        echo -e "${GREEN}Simulation Completed Successfully${NC}"
        RUN_STATUS+=("ok")
    else
        echo -e "${RED}Simulation Failed with exit code $EXIT_CODE${NC}"
        RUN_STATUS+=("fail")
        exit $EXIT_CODE
    fi
    echo "=============================================================================="
    echo ""

    # Verify output files for this run
    echo "Verifying Output Files (adaptive=$RUN_ADAPTIVE):"
    echo ""

    FINAL_CSV="$OUTPUT_ROOT/scenario2_save.csv"
    FINAL_CSV_TARGET="$OUTPUT_ROOT/scenario2_save_${RUN_SUFFIX}.csv"
    OUTPUT_BODIES=""
    if [ -f "$FINAL_CSV" ]; then
        FINAL_CSV_TARGET=$(unique_target_path "$FINAL_CSV_TARGET")
        mv "$FINAL_CSV" "$FINAL_CSV_TARGET"
        FINAL_CSV="$FINAL_CSV_TARGET"
        echo -e "${GREEN} Final state CSV: $FINAL_CSV${NC}"
        OUTPUT_BODIES=$(tail -n +2 "$FINAL_CSV" 2>/dev/null | wc -l | tr -d ' ')
        echo "   Bodies: $OUTPUT_BODIES"
        if [ "$OUTPUT_BODIES" != "$BODY_COUNT" ]; then
            echo -e "${YELLOW}   Warning: Body count mismatch (input: $BODY_COUNT, output: $OUTPUT_BODIES)${NC}"
        fi
    else
        echo -e "${YELLOW}⚠️  Warning: Final state CSV not found: $FINAL_CSV${NC}"
    fi

    PVD_FILE="sim_${SIM_INPUT_STEM}_dt1h_tend1y_vs7d_bodies${BODY_COUNT}.pvd"
    PVD_TARGET="$OUTPUT_ROOT/${PVD_FILE%.pvd}_${RUN_SUFFIX}.pvd"
    VTP_COUNT="0"
    if [ -f "$PVD_FILE" ]; then
        PVD_TARGET=$(unique_target_path "$PVD_TARGET")
        mv "$PVD_FILE" "$PVD_TARGET"
        PVD_FILE="$PVD_TARGET"
        echo -e "${GREEN} PVD file: $PVD_FILE${NC}"
        VTP_COUNT=$(find "$VS_DIR" -name "*.vtp" 2>/dev/null | wc -l | tr -d ' ')
        echo "   VTP files: $VTP_COUNT"
        EXPECTED_VTP=$((8760 / 168 + 1))
        if [ "$VTP_COUNT" -lt $((EXPECTED_VTP - 5)) ]; then
            echo -e "${YELLOW}   Warning: Expected ~$EXPECTED_VTP VTP files, found $VTP_COUNT${NC}"
        fi
    else
        echo -e "${YELLOW}⚠️  Warning: PVD file not found: $PVD_FILE${NC}"
        echo "   Looking in: $(pwd)"
        echo "   Available PVD files:"
        ls -1 sim_*.pvd 2>/dev/null | head -5 || echo "   (none found)"
    fi

    RUN_LABELS+=("$RUN_LABEL")
    RUN_ELAPSED+=("$ELAPSED")
    RUN_PVD+=("$PVD_FILE")
    RUN_CSV+=("$FINAL_CSV")
    RUN_BODIES+=("$BODY_COUNT")
    RUN_VTP+=("$VTP_COUNT")
    echo ""
done

# Verify output files
echo "Verifying Output Files:"
echo "=============================================================================="
echo "  Bodies:         $BODY_COUNT"
echo "  Runtime:        ${ELAPSED}s ($(($ELAPSED / 60)) minutes)"
echo "  Bodies:         $BODY_COUNT"
for i in "${!RUN_LABELS[@]}"; do
    echo "  Run:            ${RUN_LABELS[$i]} (${RUN_STATUS[$i]})"
    echo "  Runtime:        ${RUN_ELAPSED[$i]}s ($((${RUN_ELAPSED[$i]} / 60)) minutes)"
    echo "  Output CSV:     ${RUN_CSV[$i]}"
    echo "  Visualization:  ${RUN_PVD[$i]}"
    echo "  VTP files:      ${RUN_VTP[$i]}"
    if [ "$BODY_COUNT" -gt 0 ] && [ "${RUN_ELAPSED[$i]}" -gt 0 ]; then
        TIME_PER_BODY=$(echo "scale=2; ${RUN_ELAPSED[$i]} * 1000000 / $BODY_COUNT / 8760" | bc 2>/dev/null || echo "N/A")
        echo "  Performance:    $TIME_PER_BODY μs per body per timestep"
    fi
    echo ""
done
echo ""
echo "=============================================================================="
echo -e "${GREEN}Scenario 2 Complete!${NC}"
echo "Outputs saved under: $OUTPUT_ROOT"
echo "=============================================================================="
