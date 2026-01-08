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

# Set OpenMP environment for optimal performance
export OMP_NUM_THREADS=12
export OMP_PROC_BIND=close
export OMP_PLACES=cores

echo "Configuration:"
echo "  Input file:     $INPUT_FILE"
echo "  Nodes:          4"
echo "  Threads/node:   12"
echo "  Total threads:  48"
echo "  dt:             1h"
echo "  t_end:          12y"
echo "  vs:             2d"
echo "  vs_dir:         sim_s1"
echo "  method:         fmm"
echo "  fmm_p:          4"
echo "  fmm_leaf:       100"
echo ""

# Create output directory if it doesn't exist
mkdir -p build/sim_s1

# Navigate to build directory
cd build

echo "=============================================================================="
echo "Starting Simulation"
echo "=============================================================================="
echo "Command:"
if [ -n "$SLURM_JOB_ID" ]; then
    echo "  srun ./simulate \\"
else
    echo "  srun --exclusive -N 4 ./simulate \\"
fi
echo "    --file ../$INPUT_FILE \\"
echo "    --dt 1h \\"
echo "    --t_end 12y \\"
echo "    --vs 2d \\"
echo "    --vs_dir sim_s1 \\"
echo "    --method fmm --fmm-p 4 --fmm-leaf 100"
echo ""

# Run simulation with timing
# When running via sbatch, srun will use the allocated nodes from #SBATCH directives
# When running directly, use explicit -N 4 flag
if [ -n "$SLURM_JOB_ID" ]; then
    # Running under SLURM - use allocated nodes
    START_TIME=$(date +%s)
    srun ./simulate \
        --file "../$INPUT_FILE" \
        --dt 1h \
        --t_end 12y \
        --vs 2d \
        --vs_dir sim_s1 \
        --method fmm --fmm-p 4 --fmm-leaf 100
    EXIT_CODE=$?
else
    # Direct execution - explicitly request 4 nodes
    START_TIME=$(date +%s)
    srun --exclusive -N 4 ./simulate \
        --file "../$INPUT_FILE" \
        --dt 1h \
        --t_end 12y \
        --vs 2d \
        --vs_dir sim_s1 \
        --method fmm --fmm-p 4 --fmm-leaf 100
    EXIT_CODE=$?
fi
END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))

echo ""
echo "=============================================================================="
if [ $EXIT_CODE -eq 0 ]; then
    echo -e "${GREEN}Simulation Completed Successfully${NC}"
else
    echo -e "${RED}Simulation Failed with exit code $EXIT_CODE${NC}"
    exit $EXIT_CODE
fi
echo "=============================================================================="
echo ""

# Verify output files
echo "Verifying Output Files:"
echo ""

# Check final state CSV
FINAL_CSV="../data/scenario1_save.csv"
if [ -f "$FINAL_CSV" ]; then
    echo -e "${GREEN}✅ Final state CSV: $FINAL_CSV${NC}"
    # Count lines (bodies + header)
    BODY_COUNT=$(tail -n +2 "$FINAL_CSV" 2>/dev/null | wc -l | tr -d ' ')
    echo "   Bodies: $BODY_COUNT"
else
    echo -e "${YELLOW}⚠️  Warning: Final state CSV not found: $FINAL_CSV${NC}"
    # Try to get body count from input file as fallback
    BODY_COUNT=$(tail -n +2 "../$INPUT_FILE" 2>/dev/null | wc -l | tr -d ' ')
fi

# Check PVD file (construct filename matching main.cpp pattern)
# Pattern: sim_{input_stem}_dt{dt}_tend{t_end}_vs{vs}_bodies{num_bodies}.pvd
INPUT_STEM=$(basename "$INPUT_FILE" .csv)
PVD_FILE="sim_${INPUT_STEM}_dt1h_tend12y_vs2d_bodies${BODY_COUNT}.pvd"
if [ -f "$PVD_FILE" ]; then
    echo -e "${GREEN}✅ PVD file: $PVD_FILE${NC}"
    # Count VTP files
    VTP_COUNT=$(find sim_s1 -name "*.vtp" 2>/dev/null | wc -l | tr -d ' ')
    echo "   VTP files: $VTP_COUNT"
    # Expected VTP files (12 years / 2 days = ~2190 files + 1 initial)
    EXPECTED_VTP=$((105120 / 48 + 1))  # 12 years / 2 days in hours
    if [ "$VTP_COUNT" -lt $((EXPECTED_VTP - 50)) ]; then
        echo -e "${YELLOW}   Warning: Expected ~$EXPECTED_VTP VTP files, found $VTP_COUNT${NC}"
    fi
else
    echo -e "${YELLOW}⚠️  Warning: PVD file not found: $PVD_FILE${NC}"
    echo "   Looking in: $(pwd)"
    echo "   Available PVD files:"
    ls -1 sim_*.pvd 2>/dev/null | head -5 || echo "   (none found)"
fi

echo ""
echo "=============================================================================="
echo "Summary"
echo "=============================================================================="
echo "  Runtime:        ${ELAPSED}s ($(($ELAPSED / 60)) minutes)"
echo "  Output CSV:     $FINAL_CSV"
echo "  Visualization:  $PVD_FILE"
echo ""
echo "=============================================================================="
echo -e "${GREEN}Scenario 1 Complete!${NC}"
echo "=============================================================================="
