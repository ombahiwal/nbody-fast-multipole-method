# Parallel N-body Simulation - Barnes-Hut Algorithm

## Building the Project

To build the project, run:

```bash
mkdir build
cd build
cmake ..
make
```

This builds the executable (`simulate`) and orbital converter (`orbital_converter`), along with tests. Run tests using `ctest` or check coverage with `make coverage`.

---

## Algorithm Overview

This is a gravitational N-body simulation using the **Barnes-Hut algorithm** for efficient O(N log N) force calculations.

### Key Components

**Barnes-Hut Approximation:**
- Spatial octree decomposition groups distant bodies
- Theta parameter (θ) controls accuracy vs. speed tradeoff
- **Critical:** Theta criterion uses geometric distance (NOT softened distance)
- Smaller θ → more accurate but slower; larger θ → faster but less accurate
- Octree is rebuilt from scratch every timestep (required for correctness)

**Leapfrog Integration:**
- Symplectic 2nd-order time integrator (Velocity Verlet method)
- Conserves energy over long timescales
- Two half-step velocity updates per timestep

**Parallelization Strategy:**
- **MPI**: Bodies distributed across nodes, global position synchronization via `MPI_Allgatherv`
- **OpenMP**: Force calculations, integration, and octree operations parallelized per node
- Each rank maintains complete octree copy for independent force calculations

**Physical Accuracy:**
- Gravitational constant: G = 6.67430×10⁻¹¹ m³/(kg·s²), scaled to AU³/(kg·day²)
- Softening parameter: ε = 1×10⁻¹¹ AU (prevents singularities in force calculation only)
- Energy conservation error metric validates simulation accuracy

---

## Results

The datasets (CSV files) for both scenarios are in the `data` folder. Final state CSV files and visualization outputs are generated during simulation.

### Scenario 1

**Solar System Simulation** (~19,054 bodies)

Use the provided script:
```bash
./run_scenario1.sh
```

Or manually:
```bash
cd build
srun --exclusive -N 4 ./simulate --file ../data/scenario1.csv --dt 1h --t_end 12y --vs 2d --vs_dir sim_s1 --theta 1.05
```

**Performance**: Runtime depends on configuration and number of bodies. See benchmark documentation for details.

**Output**: 
- Final state: `data/scenario1_save.csv`
- Visualization: `build/sim_scenario1_dt1h_tend12y_vs2d_bodies<count>.pvd` (in `build/` directory)

### Scenario 2

**Maximum Bodies Simulation** (~909,981 bodies by default)

Use the provided script:
```bash
./run_scenario2.sh [data/scenario2_<num_bodies>.csv]
```

The script defaults to `scenario2_909981.csv` if no file is specified. This dataset targets ~30 minutes runtime for a 1-year simulation.

Or manually:
```bash
cd build
srun --exclusive -N 4 ./simulate --file ../data/scenario2_909981.csv --dt 1h --t_end 1y --vs 7d --vs_dir sim_s2 --theta 1.05
```

**Performance**: Runtime depends on configuration and number of bodies. See benchmark documentation for details.

**Output**:
- Final state: `data/scenario2_save.csv`
- Visualization: `build/sim_s2/sim_scenario2_909981_dt1h_tend1y_vs7d_bodies909981.pvd`


## Performance Analysis and Benchmarks

### Key Performance Insights

- **Optimal Configuration**: 4 MPI nodes with OpenMP threads per node
- **θ Parameter**: Trade-off between speed and accuracy - smaller values more accurate but slower
- **Scaling**: Performance scales with number of bodies following O(N log N) complexity

### Benchmarking

The [LCOV code coverage report](/coverage.info.pdf) is saved as a pdf  

### Benchmark Script

`
./benchmark.sh
`
Benchmark scripts are located in the `benchmark/` directory. For detailed performance analysis, see [documentation/benchmarks.md](/benchmark/benchmarks.md).

## Directory Structure

```
implementation/
├── README.md                  # This file
├── run_scenario1.sh           # Scenario 1 execution script
├── run_scenario2.sh           # Scenario 2 execution script
├── submission.sh              # Submission script
├── benchmark.sh               # Benchmark script
├── data/                      # Input and output CSV files
│   ├── scenario1.csv         # Scenario 1 input
│   ├── scenario2_<N>.csv     # Scenario 2 input (e.g., scenario2_909981.csv)
│   └── original_data/        # Original input data files (not included / in .gitignore)
│       ├── scenario1/         # Scenario 1 original data
│       └── scenario2/         # Scenario 2 original data
├── src/                       # Source code
├── include/                   # Header files
├── tests/                     # Unit tests
├── benchmark/                 # Benchmark scripts and results
│   ├── benchmarks.md          # Performance analysis and benchmarks
│   ├── compare_benchmarks.py  # Benchmark comparison scripts
│   ├── enhanced_benchmark.py  # Enhanced benchmarking tools
│   └── scenario2_<N>__dt_1h_tend_1d_vs_1d_theta_1.05/  # Benchmark result folders
│       ├── data_*.dat         # Benchmark data files
│       └── plot_*.png         # Benchmark plots
├── build/                     # Build directory (generated)
│   ├── simulate              # Main executable
│   ├── orbital_converter     # Orbital elements converter
│   └── tests/                # Test executables
├── energy_plots/              # Energy analysis and plots
│   ├── energyplots.py        # Energy extraction and plotting script
│   ├── energyplots.md        # Energy plots documentation
│   ├── scenario1/            # Scenario 1 energy plots and CSV
│   └── scenario2/            # Scenario 2 energy plots and CSV
├── final_states/              # Final simulation states and outputs as a part of submittion
│   ├── scenario1_save.csv    # Scenario 1 final state
│   ├── scenario2_save.csv    # Scenario 2 final state
│   └── *.out, *.png, *.avi   # Additional output files for submission
```
