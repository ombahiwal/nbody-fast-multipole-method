# Phase 1 Parallel N-body Simulation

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

## Approach

The simulation uses a hybrid MPI + OpenMP parallelization strategy:

- **MPI Distribution**: Bodies are distributed across MPI ranks using `MPI_Scatterv`. Each rank maintains a complete copy of the octree for force calculations. Global positions are gathered every timestep using `MPI_Iallgatherv` (non-blocking) with communication overlapped with computation.
- **OpenMP Parallelization**: Acceleration calculations, position/velocity updates, and octree operations are parallelized within each MPI rank using 8 threads per node (found to be optimal configuration). Thread affinity is configured for optimal cache performance.
- **Simulation Loop**: Each timestep performs leapfrog integration (position update, velocity half-step, acceleration calculation, velocity half-step) with global position synchronization via non-blocking `MPI_Iallgatherv` overlapped with acceleration reset.
- **Barnes-Hut Algorithm**: O(N log N) force calculation using spatial octree decomposition with incremental updates (O(N) center-of-mass updates instead of full rebuilds).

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

**Performance**: ~25 minutes (1,488 seconds) for 12 years of simulation on last run.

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

**Performance**: ~30min (1799.35s) for 1 year of simulation with 909,981 bodies on the latest run.

**Output**:
- Final state: `data/scenario2_save.csv`
- Visualization: `build/sim_s2/sim_scenario2_909981_dt1h_tend1y_vs7d_bodies909981.pvd`


## Performance Analysis and Benchmarks

### Key Performance Insights

- **Optimal Configuration**: 4 MPI nodes × 8 OpenMP threads per node (32 total threads)
- **Thread Count**: 8 threads per node optimal (memory bandwidth limits scaling beyond 8)
- **Node Scaling**: 88% efficiency (1→2 nodes), 89% efficiency (2→3 nodes)
- **θ Parameter**: θ = 1.05 provides best balance between speed and accuracy
- **Scaling**: Near-linear scaling with number of bodies (O(N log N) complexity)

### Profiling / Optimizations over code from previous semester

I profiled the code to identify bottlenecks and made several optimizations:

**Major Bottlenecks Found:**
1. **Octree rebuild overhead**: The octree was being rebuilt every timestep (O(N log N) cost), which was a major bottleneck.
2. **MPI communication blocking**: Blocking MPI calls were waiting idly while communication happened.
3. **Memory allocation overhead**: Frequent allocation/deallocation of octree nodes caused performance issues.
4. **Redundant computations**: Accelerations were being reset twice per timestep.

**Optimizations :**
1. **Incremental octree updates**: Instead of rebuilding the octree every timestep, it nwo updates center-of-mass values incrementally (which is O(N) instead of O(N log N)). This provides significant speedup for large simulations.
2. **MPI communication overlap**: Switched to non-blocking `MPI_Iallgatherv` and overlap communication with local computation (accelerations reset) to hide communication latency.
3. **Memory pool for octree nodes**: Implemented a memory pool to reuse octree nodes, reducing allocation overhead.
4. **Removed redundant work**: Eliminated duplicate acceleration resets and optimized OpenMP scheduling for better load balancing.

These optimizations resulted in substantial performance improvements, especially for simulation with 300k+ bodies.

### Code coverage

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
