# Phase 1 Parallel N-body Simulation

## Building the Project

To build the project, run:

```bash
mkdir build
cd build
cmake ..
make
```

This builds the executable and tests, which you can run using `ctest`. To check test coverage, run
`
make coverage
`

---

## Approach

- The root process broadcasts the total number of bodies, their masses, initial positions, and velocities to all MPI ranks using `MPI_Bcast`, so all ranks start with the same global data.  
- Masses, positions, velocities, names, and orbit classes are distributed to MPI ranks using `MPI_Scatterv`, giving each rank a subset of bodies to handle.  
- Each rank calculates the initial accelerations for its assigned bodies using their local data and global data (like positions and masses of all bodies) before entering the simulation loop.  

Inside the simulation loop:

- Each rank performs a full-step position update and a half-step velocity update for its assigned bodies.  
- Updated positions are gathered globally across all ranks using `MPI_Allgatherv`, ensuring that every rank has the full updated state of all bodies needed for the next computation.  
- A second half-step velocity update is performed to finalize the integration step.  
- Accelerations are calculated for each body based on the updated global positions using the Barnes-Hut algorithm. 
- Global kinetic and potential energies are calculated by summing contributions from all ranks using `MPI_Allreduce`.  
- Each rank writes VTP files for its assigned bodies, while the root rank manages updates to the PVD file that aggregates all outputs. 

The acceleration calculations, position, and velocity updates are parallelized with OpenMP. We tried parallel octree construction on multiple threads but didn't see performance gains (performs similarly or slightly worse). The implementation is included in this project.

---

## Results

The datasets (CSV) for Scenario 1 and Scenario 2 are in the `data` folder. The animation for scenario 1, the final timestep CSV files for both scenarios, along with screenshots from ParaView (with energy plot), are also in the same folder.

### Scenario 1

```bash
srun --exclusive -N 4 ./simulate --file ../data/scenario1.csv --dt 1h --t_end 12y --vs 2d --vs_dir sim_s1 --theta 1.05 --log
```
The simulation took 25 minutes for ~19,000 bodies (1488.58 seconds for 19,054 bodies).

**Note:** Use the `--log` option to monitor the simulation's progress. To limit the number of bodies, use the `--bodies` option. To get more information, use `--help`.

### Scenario 2

```bash
srun --exclusive -N 4 ./simulate --file ../data/scenario2_306051.csv --dt 1h --t_end 1y --vs 7d --vs_dir sim_s2 --theta 1.05
```

managed to simulate up to 300,000 bodies in under 30 minutes (1889 seconds for 306,051 bodies).

## Further Documentation

- [Benchmarks](./documentation/benchmarks.md)
- [Energy Plots / Trajectories](./documentation/energyplots.md)

### Regenerate plots

Generate Scenario 1 Runtime plots (example)

```bash
sbatch benchmark.sh ../data/scenario1.csv 1h 1d 1d 1.05
```

Generate Scenario 2 Runtime plots (default)

```bash
sbatch benchmark.sh
```

Generate energy plots for scenario 1 and 2

```bash
python energy_plots/energyplots.py ./build/sim_s1 ./energy_plots/sim_s1
```

```bash
python energy_plots/energyplots.py ./build/sim_s2 ./energy_plots/sim_s2
```

# Parallel N-body Simulation

[![pipeline status](https://gitlab-sim.informatik.uni-stuttgart.de/bahiwaor/implementation/-/badges/main/pipeline.svg)](https://gitlab.com/<NAMESPACE>/<PROJECT>/pipelines)
[![coverage report](https://gitlab-sim.informatik.uni-stuttgart.de/bahiwaor/implementation/-/badges/main/coverage.svg)](https://gitlab.com/<NAMESPACE>/<PROJECT>/-/pipelines)

## Directory Structure

```
Phase1_Submission/
├── submission.sh              # Clone & checkout script for automated grading
├── README.md                  # Project overview and instructions
├── data/                      # Input and final-state CSV files
│   ├── scenario1_<N>.csv      # Provided Scenario 1 input
│   ├── scenario1_save.csv     # Scenario 1 final-state output
│   ├── scenario2_<M>.csv      # Custom Scenario 2 input
│   └── scenario2_save.csv     # Scenario 2 final-state output
├── code/                      # Source code and utilities
│   ├── CMakeLists.txt         # Build configuration
│   ├── simulate.cpp           # N-body simulation implementation
│   ├── benchmark.sh           # SLURM script for performance benchmarks
│   └── energyplots.py         # Energy extraction and plotting tool
├── benchmark/                 # Scenario 2 performance outputs
│   └── scenario2_<…>/
│       ├── vs_outputs/        # VTK output files (.pvd, .vtp) when running the benchmark script
│       ├── plot_bodies.png
│       ├── plot_threads.png
│       ├── plot_nodes.png
│       └── plot_theta.png
├── energy_plots/              # Energy vs. time plots for both scenarios
│   ├── scenario1/             # Scenario 1 energy outputs
│   └── scenario2/             # Scenario 2 energy outputs
└── figures/                   # Visualization assets
    ├── snapshots/             # ParaView final-step images
    └── trajectories/          # Optional spatial trajectory plots
```
