#!/bin/bash
# =============================================================================
# Scenario 1: Solar System Simulation
# =============================================================================
# This script runs Scenario 1 simulation as specified in the project PDF.
# 
# Usage:
#   On cluster: sbatch run_scenario1.sh
#   Direct run: srun --exclusive -N 4 bash run_scenario1.sh
#
# Requirements:
#   - Must be run from project root directory
#   - Build directory must exist with compiled executables
#   - Input file: data/scenario1.csv
#
# Output:
#   - Final state CSV: data/scenario1_save.csv
#   - Visualization files: build/sim_s1/*.pvd and build/sim_s1/*.vtp
# =============================================================================

# SLURM directives for resource allocation
#SBATCH --job-name=scene1
#SBATCH --nodes=4
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=12
#SBATCH --time=24:00:00
#SBATCH --output=scenario1_%j.out
#SBATCH --error=scenario1_%j.err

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
echo "Scenario 1: Solar System Simulation"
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

# Verify input file exists
INPUT_FILE="data/scenario1.csv"
if [ ! -f "$INPUT_FILE" ]; then
    echo -e "${RED}Error: Input file not found: $INPUT_FILE${NC}"
    exit 1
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

echo "Configuration:"
echo "  Input file:     $INPUT_FILE"
echo "  Nodes:          4"
echo "  Threads/node:   $CPUS_PER_TASK"
echo "  Total threads:  $((CPUS_PER_TASK * 4))"
echo "  dt:             1h"
echo "  t_end:          12y"
echo "  vs:             2d"
echo "  vs_dir:         sim_s1"
echo "  method:         fmm"
echo "  fmm_p:          ${FMM_ORDER:-4}"
echo "  fmm_leaf:       ${FMM_LEAF:-100}"
echo "  fmm_depth_bias: ${FMM_DEPTH_BIAS:-0}"
echo "  fmm_adapt_theta:${FMM_ADAPTIVE_THETA:-0.8}"
echo ""

preflight_cluster() {
    if [ -n "${SLURM_JOB_ID:-}" ]; then
        if ! command -v srun >/dev/null 2>&1; then
            echo -e "${RED}Error: srun not found in PATH while running under SLURM.${NC}" >&2
            exit 1
        fi
        local nodes_req=4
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

# Enforce FMM-only runs
if [ -n "${METHOD:-}" ] && [ "$METHOD" != "fmm" ]; then
    echo -e "${YELLOW}Warning: METHOD=$METHOD ignored; Scenario 1 is FMM-only.${NC}"
fi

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
    VS_DIR="$SCRIPT_DIR/sim_s1_${RUN_SUFFIX}"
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
    srun --export=ALL --exclusive --nodes 4 --ntasks 4 --ntasks-per-node 1 --cpus-per-task $CPUS_PER_TASK ./simulate \
        --file ../$INPUT_FILE \
        --dt 1h \
        --t_end 12y \
        --vs 2d \
        --vs_dir $VS_DIR \
        --method fmm --fmm-p ${FMM_ORDER:-4} --fmm-leaf ${FMM_LEAF:-100} --fmm-depth-bias ${FMM_DEPTH_BIAS:-0} \
        $ADAPTIVE_FLAG $ADAPTIVE_THETA_FLAG
EOF
    echo ""

    # Run simulation with timing
    # Always launch 1 MPI rank per node (4 total) + $CPUS_PER_TASK OpenMP threads per rank.
    START_TIME=$(date +%s)
    srun --export=ALL --exclusive \
        --nodes 4 \
        --ntasks 4 \
        --ntasks-per-node 1 \
        --cpus-per-task "$CPUS_PER_TASK" \
        ./simulate \
        --file "../$INPUT_FILE" \
        --dt 1h \
        --t_end 12y \
        --vs 2d \
        --vs_dir "$VS_DIR" \
        --method fmm --fmm-p ${FMM_ORDER:-4} --fmm-leaf ${FMM_LEAF:-100} --fmm-depth-bias ${FMM_DEPTH_BIAS:-0} \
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

    FINAL_CSV="../data/scenario1_save.csv"
    FINAL_CSV_TARGET="../data/scenario1_save_${RUN_SUFFIX}.csv"
    BODY_COUNT=""
    if [ -f "$FINAL_CSV" ]; then
        mv -f "$FINAL_CSV" "$FINAL_CSV_TARGET"
        FINAL_CSV="$FINAL_CSV_TARGET"
        echo -e "${GREEN}✅ Final state CSV: $FINAL_CSV${NC}"
        BODY_COUNT=$(tail -n +2 "$FINAL_CSV" 2>/dev/null | wc -l | tr -d ' ')
        echo "   Bodies: $BODY_COUNT"
    else
        echo -e "${YELLOW}⚠️  Warning: Final state CSV not found: $FINAL_CSV${NC}"
        BODY_COUNT=$(tail -n +2 "../$INPUT_FILE" 2>/dev/null | wc -l | tr -d ' ')
    fi

    INPUT_STEM=$(basename "$INPUT_FILE" .csv)
    PVD_FILE="sim_${INPUT_STEM}_dt1h_tend12y_vs2d_bodies${BODY_COUNT}.pvd"
    PVD_TARGET="${PVD_FILE%.pvd}_${RUN_SUFFIX}.pvd"
    VTP_COUNT="0"
    if [ -f "$PVD_FILE" ]; then
        mv -f "$PVD_FILE" "$PVD_TARGET"
        PVD_FILE="$PVD_TARGET"
        echo -e "${GREEN}✅ PVD file: $PVD_FILE${NC}"
        VTP_COUNT=$(find "$VS_DIR" -name "*.vtp" 2>/dev/null | wc -l | tr -d ' ')
        echo "   VTP files: $VTP_COUNT"
        EXPECTED_VTP=$((105120 / 48 + 1))
        if [ "$VTP_COUNT" -lt $((EXPECTED_VTP - 50)) ]; then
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

echo "=============================================================================="
echo "Summary"
echo "=============================================================================="
for i in "${!RUN_LABELS[@]}"; do
    echo "  Run:            ${RUN_LABELS[$i]} (${RUN_STATUS[$i]})"
    echo "  Runtime:        ${RUN_ELAPSED[$i]}s ($((${RUN_ELAPSED[$i]} / 60)) minutes)"
    echo "  Output CSV:     ${RUN_CSV[$i]}"
    echo "  Visualization:  ${RUN_PVD[$i]}"
    echo "  Bodies:         ${RUN_BODIES[$i]}"
    echo "  VTP files:      ${RUN_VTP[$i]}"
    echo ""
done
echo ""
echo "=============================================================================="
echo -e "${GREEN}Scenario 1 Complete!${NC}"
echo "=============================================================================="
