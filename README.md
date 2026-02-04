# Phase 2 Submission

[![Pipeline Status](https://gitlab-sim.informatik.uni-stuttgart.de/bahiwaor/phase-two/badges/main/pipeline.svg)](https://gitlab-sim.informatik.uni-stuttgart.de/bahiwaor/phase-two/-/commits/main)

**Omkar Bahiwal 3632501**

Parallel FMM + Barnes–Hut Simulator

- Fast multipole method (3D Laplace, Cartesian multipole/local expansions) is the default force solver; Barnes–Hut remains available via `--method bh` for comparison.
- Leapfrog integration with an initial barycentric velocity correction so the center of mass is at rest.
- MPI + OpenMP execution: each MPI rank stores the full tree, OpenMP parallelizes local loops, and every rank writes its own `.vtp` slice plus global energy metadata.

---

## 1. Build and Test

```bash
# Configure + build
cmake -S . -B build
cmake --build build

# Run the full GoogleTest suite
(cd build && ctest --output-on-failure)

# Collect coverage for the submission archive
cmake -S . -B build-coverage -DCMAKE_BUILD_TYPE=Debug -DENABLE_COVERAGE=ON
cmake --build build-coverage --target coverage
```

### Debug/Release builds (validation + performance)

```bash
# Debug (assertions + M2L pair stats in uniform FMM)
cmake -S . -B build-debug -DCMAKE_BUILD_TYPE=Debug
cmake --build build-debug -j 8

# Release (performance)
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release
cmake --build build-release -j 8
```

**Note:** coverage flags are only enabled when `-DENABLE_COVERAGE=ON`. Release builds are coverage‑free by default.

### API documentation (Doxygen)

```bash
# Generate API docs (requires doxygen)
doxygen Doxyfile
# or via CMake:
cmake --build build --target doxygen
```

Docs are written to `docs/doxygen/html/index.html`.

### Validation & regression (uniform GR FMM)

```bash
# Small‑N direct‑sum checks (p=3, uniform)
OMP_NUM_THREADS=1 build-debug/validate_fmm --n 50  --p 3 --leaf 100 --depth -1 --near-radius 1 --softening 1e-11 --seed 42
OMP_NUM_THREADS=1 build-debug/validate_fmm --n 200 --p 3 --leaf 100 --depth -1 --near-radius 1 --softening 1e-11 --seed 42

# Regression dump with vectors (CSV mode)
build-release/validate_fmm --csv data/scenario1.csv --n 200 --dump 50 --dump-vectors \
  --p 3 --leaf 100 --depth -1 --near-radius 1 --softening 1e-11 --seed 42

# Compare two dumps (baseline vs new)
python3 tools/compare_regression.py tools_out/new_dump.txt tools_out/baseline_dump.txt
```

### Comparisons (BH + adaptive=true)

```bash
# Barnes–Hut vs direct (small N)
OMP_NUM_THREADS=1 build-debug/validate_fmm --n 200 --p 3 --leaf 100 --depth -1 --near-radius 1 \
  --softening 1e-11 --seed 42 --bh-compare

# Adaptive FMM vs direct (small N)
OMP_NUM_THREADS=1 build-debug/validate_fmm --n 200 --p 3 --leaf 100 --depth -1 --near-radius 1 \
  --softening 1e-11 --seed 42 --adaptive
```

Or run the full suite:

```bash
bash tools/run_validation_suite.sh
```

### N=300k evaluation timing (uniform / BH / adaptive)

```bash
# Uniform FMM (force eval only)
for t in 1 2 4 8; do OMP_NUM_THREADS=$t build-release/validate_fmm \
  --csv-runtime --csv data/scenario2_300000.csv --n 300000 --p 3 --leaf 100 --depth -1 --near-radius 1 --softening 1e-11 --seed 42; done

# Barnes–Hut (force eval only)
for t in 1 2 4 8; do OMP_NUM_THREADS=$t build-release/validate_fmm \
  --csv-runtime --bh-runtime --csv data/scenario2_300000.csv --n 300000 --p 3 --leaf 100 --depth -1 --near-radius 1 --softening 1e-11 --seed 42; done

# Adaptive FMM (force eval only)
for t in 1 2 4 8; do OMP_NUM_THREADS=$t build-release/validate_fmm \
  --csv-runtime --adaptive --csv data/scenario2_300000.csv --n 300000 --p 3 --leaf 100 --depth -1 --near-radius 1 --softening 1e-11 --seed 42; done
```

### 4‑node MPI example (uniform FMM)

```bash
# 4 nodes × 1 rank/node × 8 threads (adjust to your cluster)
srun --exclusive -N 4 --ntasks-per-node=1 --cpus-per-task=8 \
  build/simulate --file data/scenario2_300000.csv --dt 1h --t_end 1d --vs 1d \
  --method fmm --fmm-p 3 --fmm-leaf 100 --log
```

The build produces two binaries: `simulate` (main solver) and `orbital_converter` (scenario generator). Coverage reports land in `build-coverage/tests/coverage/` and the PDF copy at `LCOV - coverage.info.pdf`.

---

## 2. Scenario inputs

Reproduce them with:

```bash
# Scenario 1 – planets, dwarf planets, moons, MBA ≥ 10 km (18 983 bodies)
build/orbital_converter \
  --planets  data/raw/planets_and_moons.csv \
  --asteroids data/raw/scenario1_without_planets_and_moons.csv \
  --output   data/scenario1.csv \
  --filter-mba --exclude-classes TNO,CEN,AST

# Scenario 2 – NASA SBDB export, ~300 k asteroids
build/orbital_converter \
  --planets  data/raw/planets_and_moons.csv \
  --asteroids data/raw/original_data/scenario2/sbdb_query_results.csv \
  --output   data/scenario2_300000.csv \
  --exclude-classes TNO,CEN,AST,SAT \
  --max-bodies 300000
```

The converter appends the Sun automatically and removes duplicate bodies (based on position) before writing the final CSV.

---

## 3. Running the Scenarios

Both scenarios are scripted and match the requirements (`dt = 1h`, visualization before the first step, barycentric initialization, energy logging). The default solver is FMM; Barnes–Hut is still available via `--method bh --theta <value>` for comparisons.

### Scenario 1

12‑year Solar System ( ~19k bodies)

```bash
./run_scenario1.sh           # default settings from Slides
# or manually
cd build
srun --exclusive -N 4 ./simulate \
  --file ../data/scenario1.csv \
  --dt 1h --t_end 12y \
  --vs 2d --vs_dir sim_s1 \
  --method fmm --fmm-p 3 --fmm-leaf 100
```

Outputs

- Final state CSV: `data/scenario1_save.csv`
- ParaView : `build/sim_s1/` + `build/sim_scenario1_dt1h_tend12y_vs2d_bodies18983.pvd`

### Scenario 2

1‑year Maximum Bodies (~300 k bodies)

```bash
./run_scenario2.sh                 # auto
./run_scenario2.sh data/scenario2_*.csv   # to run a regenerated catalog

# manual 
cd build
srun --exclusive -N 4 ./simulate \
  --file ../data/scenario2_300000.csv \
  --dt 1h --t_end 1y \
  --vs 7d --vs_dir sim_s2 \
  --method fmm --fmm-p 3 --fmm-leaf 100
```

Outputs mirror Scenario 1 (`data/scenario2_save.csv`, `build/sim_s2/…`, energy CSV/plots under `energy_plots/`).

ParaView: open the generated `.pvd`, enable “Apply” once, and animate—rank partitions load transparently because the `.pvd` references each rank’s `.vtp` file.

---

## 4. Energy / anomalies

1. **Potential-energy “bumps”** – The Barnes–Hut approximation opens or collapses octree nodes based on θ and the instantaneous geometry. When large clusters cross the θ threshold the potential energy shows step-like changes. This is expected and stays within the energy-drift budget; FMM runs typically smooth these transitions.
2. **Timestamp offset (e.g., 4382.04 days)** – It record visualization frames immediately after completing the 1 h integration step. If a cadence boundary is hit (e.g., 4382 days for Scenario 1) the stored time includes the extra hour. This matches the requirement (“dump whenever `t ≥ n·vs`”) even though the value is not an exact multiple of `vs`.

(outside of Paraview) Energy CSV + plots for both scenarios are produced with:

```bash
python energy_plots/energyplots.py build/sim_scenario1_*.pvd energy_plots/
python energy_plots/energyplots.py build/sim_scenario2_*.pvd energy_plots/
```

---

## 5. Verification

- `ctest --output-on-failure` (14 suites: CSV, IO, Barnes–Hut, FMM, MPI, OpenMP, reference ephemerides)
- `cmake --build build-coverage --target coverage` (91.6 % lines / 84 % functions; pdf `LCOV - coverage.info.pdf`)
- Scenario runs (`run_scenario1.sh`, `run_scenario2.sh`, final CSVs stored under `final_states/` for quick access)
- Visualization files (`build/sim_s1`, `build/sim_s2`, `.pvd` files,
- Energy plots from paraview saved under `energy_plots/`)
- Benchmarks (`benchmark.sh` + `benchmark/benchmarks.md` capturing runtime, accuracy sweep, node/thread scaling)

---

## 6. Benchmarks

(see `benchmark/benchmarks.md` for figures)

- `benchmark.sh <csv> <dt> <t_end> <vs> <theta>` automates runtime vs bodies, threads, nodes, and an accuracy sweep. Use `METHOD=bh` for a θ sweep or `METHOD=fmm` to sweep FMM order.
- Standard run (FMM): `METHOD=fmm FMM_ORDER=4 sbatch benchmark.sh data/scenario2_300000.csv 1h 1d 1d 1.05` (4 nodes × 8 threads).

---

## 7. Uniform FMM Benchmarking (cluster ready)

See [docs/BENCHMARKING.md](docs/BENCHMARKING.md) for the uniform‑FMM benchmarking script, scaling studies, tuning sweeps, and plotting instructions.

---

## 8. Runtime Performance

- **Scenario1** 1541s (25 minutes)
- **Scenario2** 1684s (28 minutes)

the latest `sbatch` job outputs are in `final_state` folder

## 9. Repository Layout

```
README.md                       # This document
SCENARIO_GUIDE.md               # How to regenerate Scenario 1 & 2 CSV files
run_scenario1.sh / run_scenario2.sh # Run and time scenarios
submission.sh                   
benchmark.sh & benchmark/       # Scaling scripts + plots
energy_plots/                   # Energy extraction script + per-scenario outputs
final_states/                   # Ready-to-ship CSVs and logs
data/                           # scenario1.csv, scenario2_300000.csv, raw inputs
include/                        # Headers (FMM, Barnes-Hut, integration, IO, etc.)
src/                            # Implementation files
tests/ & third_party            # 13 GoogleTest suites
```

---

## 10. Documentation

### Simulation loop

1. **MPI broadcast** – masses, positions, velocities, and orbit classes are broadcast so each rank starts with the same state (`src/main.cpp`).
2. **Barycentric correction** – before any scatter we subtract `(Σ m·v)/(Σ m)` from every velocity so the center of mass is at rest.
3. **Distribution** – `MPI_Scatterv` hands contiguous body ranges to ranks; names ride in padded char buffers along with orbit classes so each process can write `.vtp` metadata.
4. **Tree rebuild** – every timestep, every rank rebuilds its FMM tree (default) or Barnes–Hut octree (when `--method bh` is chosen). Deterministic tie-breaking protects against coincident bodies; the optional node pool auto-disables when OpenMP uses more than one thread to avoid freelist races.
5. **Force & energy** – θ uses geometric distance only. Softening (ε = 1e‑11 AU) is added to the force and potential denominators, so both kernels divide by `sqrt(|Δr|² + ε²)` even though the acceptance test remains unsoftened. Energies are logged at t = 0, each visualization step, and before teardown.
6. **Leapfrog** – `leapfrogIntegration` performs the first half-step and drift; the main loop recalculates accelerations and applies the second half-step.
7. **Visualization** – `write_visualization_step(0.0)` dumps the initial state; subsequent frames follow `--vs`. Each `.vtp` contains id, mass, position/velocity/acceleration, orbit class, name, and energy/virial metrics; rank 0 updates the `.pvd`.
8. **Final state & metrics** – output CSVs include names plus state vectors, and the run reports runtime, relative energy drift, and the Σ position metric required.
9. **Automation** – `benchmark.sh` regenerates all four slide 14 plots (bodies, nodes, threads, θ) with the corrected Σ‖p_bad − p_ref‖ distance metric.

### FMM implementation (classical GR)

The FMM in this project follows the classical Greengard–Rokhlin structure with Cartesian expansions:

1. **Uniform octree build (default)** – A cubic root box encloses all bodies; a leaf level is chosen automatically (or fixed via `--fmm-depth`). When `--fmm-adaptive` is set, the tree refines by leaf occupancy and is 2:1 balanced.
2. **Upward pass (M2M)** – Leaf multipoles are accumulated from particle offsets, then shifted and summed to parents using binomial translation.
3. **Interaction list (M2L)** – For each target box, the parent 3×3×3 neighborhood is scanned and the children of those parents outside the near zone (|dx|,|dy|,|dz| ≤ 1) form the classic GR interaction list.
4. **Downward pass (L2L)** – Parent local expansions are translated to children.
5. **Evaluation** – Far-field is evaluated from local expansions; near-field is computed directly from neighbor leaves (27 neighbors in uniform mode).

Notes:
- Cartesian Taylor coefficients are used for multipole/local expansions (multipoles are factorial‑scaled by `1/alpha!`); kernel series are precomputed per level for M2L using offsets `d = target − source`.
- Softening (ε = 1e‑11 AU) is applied in both FMM and direct kernels for consistency.
- Adaptive mode builds U/V/W/X lists from a MAC-based dual-tree traversal (`--fmm-adaptive-theta`), then applies M2L on V/W/X and direct P2P on U.
- Uniform M2L uses a table-driven microkernel with specialized kernels for `p ∈ {3,4,5,6}` (generic fallback otherwise).
- **Experimental:** `--fmm-uniform-mac` keeps the uniform tree but uses MAC-built U/V/W/X lists for testing. This deviates from classical GR lists and is not the default path.
- Distributed/broadcast FMM still expects a uniform tree (adaptive is local-only).

### Expected numerical differences

- **Visualization timestamps** – Because we snapshot immediately after the 1 h leapfrog update, cadence boundaries appear as `n·vs + 1h` (e.g., Scenario 1 ends at 4382.04 days). This matches the “dump when `t ≥ n·vs`” rule.
- **Final-state drift** – After 12 y (Scenario 1) or 1 y with >300 k bodies (Scenario 2) planets do not return exactly to their CSV entries due to barycentric framing, multi-body perturbations, and approximation error from the chosen solver (θ for Barnes–Hut or order p for FMM). Energy drift stays within tolerance, so these offsets are considered normal behavior.
