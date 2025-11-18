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

### Scenario Data & Verification

- Regenerating `scenario*.csv` is documented in [`SCENARIO_GUIDE.md`](SCENARIO_GUIDE.md).
  The current catalogs were produced on Nov 2025 with:
  ```bash
  # Scenario 1 (18 983 bodies, MBA ≥ 10 km)
  build/orbital_converter \
    --planets  data/raw/planets_and_moons.csv \
    --asteroids data/raw/scenario1_without_planets_and_moons.csv \
    --output   data/scenario1.csv \
    --filter-mba \
    --exclude-classes TNO,CEN,AST

  # Scenario 2 (capped to ~300k bodies → 300 000 after filtering duplicates)
  build/orbital_converter \
    --planets  data/raw/planets_and_moons.csv \
    --asteroids data/raw/original_data/scenario2/sbdb_query_results.csv \
    --output   data/scenario2_200000.csv \
    --exclude-classes TNO,CEN,AST,SAT \
    --max-bodies 200000
  ```
  The converter adds the Sun (`STA` class) automatically and renames the Scenario 2 file to `data/scenario2_300000.csv` after duplicate filtering so the body count in the filename matches reality.
- After conversion run `ctest -R test_reference_positions`. The test compares the
  ephemeris of Sun, Earth, Jupiter, and Saturn against the slide reference so we can
  no longer “accidentally” ship a Jupiter that starts in the wrong orbit.
- The simulator now writes the visualization frame for `t = 0` before the first
  integration step, which matches the slides’ ParaView screenshot and satisfies the
  submission checklist.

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

### Automated Testing & CI

- Build + unit tests: `cmake -S . -B build && cmake --build build && (cd build && ctest --output-on-failure)`.
- There are 13+ tests covering CSV parsing, integration, MPI reductions, and the new
  scenario ephemeris checks. The GitLab pipeline now fails immediately if any test
  fails—no more `|| true` masking errors.
- The bundled `third_party/gtestlite` harness is ABI-compatible with GoogleTest but
  ships in-repo, so the cluster can run the suite without internet access.

### Development Notes

Supplementary analyses (action plans, comparison studies, professor feedback responses, etc.) live under the
`development/` directory so the submission root stays lean. None of those files are required to build
or run the simulator, but they remain in-repo for transparency.
---

## Results

The datasets (CSV files) for both scenarios are in the `data` folder. Final state CSV files and visualization outputs are generated during simulation.

### Scenario 1

**Solar System Simulation** (18 983 bodies: Sun + planets/dwarf planets/moons + MBA ≥ 10 km)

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

**Maximum Bodies Simulation** (~300 000 bodies in the current catalog; regenerate with a higher `--max-bodies` if you need more)

Use the provided script:
```bash
./run_scenario2.sh [data/scenario2_<num_bodies>.csv]
```

The script defaults to `scenario2_300000.csv` (auto-detected if multiple files exist). Pass a different file path if you regenerate the catalog with a new body count.

Or manually:
```bash
cd build
srun --exclusive -N 4 ./simulate --file ../data/scenario2_300000.csv --dt 1h --t_end 1y --vs 7d --vs_dir sim_s2 --theta 1.05
```

**Performance**: Runtime depends on configuration and number of bodies. See benchmark documentation for details.

**Output**:
- Final state: `data/scenario2_save.csv`
- Visualization: `build/sim_s2/sim_scenario2_300000_dt1h_tend1y_vs7d_bodies300000.pvd`


## Performance Analysis and Benchmarks

### Key Performance Insights

- **Optimal Configuration**: 4 MPI nodes with OpenMP threads per node
- **θ Parameter**: Trade-off between speed and accuracy - smaller values more accurate but slower
- **Scaling**: Performance scales with number of bodies following O(N log N) complexity

### Benchmarking

The [LCOV code coverage report](/coverage.info.pdf) is saved as a pdf  

- `./benchmark.sh` now automates all four diagrams from slide 14. Phase 4 logs runtime,
  energy drift, and the raw `SUMMED_DIST` vector that the slides require for θ sweeps.
- `benchmark/plot_enhanced.py` produces 1200×800 PNGs and renders θ ≤ 0.6 in a zoomed
  inset so the interesting region remains readable.
- Example cluster run: `sbatch benchmark.sh data/scenario2_300000.csv 1h 1d 1d 1.05`.
- Optional: set `THETA_DIFF_SAMPLE=200000` to limit the distance calculation to the
  first N bodies when experimenting with >1 M asteroids.

### Benchmark Script

`
./benchmark.sh
`
Benchmark scripts are located in the `benchmark/` directory. For detailed performance analysis, see [documentation/benchmarks.md](/benchmark/benchmarks.md).

## Directory Structure

```
implementation/
├── README.md                  # This file
├── SCENARIO_GUIDE.md          # Reproduce and validate scenario catalogs
├── run_scenario1.sh           # Scenario 1 execution script
├── run_scenario2.sh           # Scenario 2 execution script
├── submission.sh              # Submission script
├── benchmark.sh               # Benchmark script
├── development/               # Internal notes (action plans, analyses, change logs, etc.)
├── data/                      # Input and output CSV files
│   ├── scenario1.csv         # Scenario 1 input (18 983 bodies, regenerated Nov 2025)
│   ├── scenario2_<N>.csv     # Scenario 2 inputs (e.g., scenario2_300000.csv)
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
