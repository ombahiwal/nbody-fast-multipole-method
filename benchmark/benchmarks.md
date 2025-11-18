# Performance Benchmarks

This document summarizes the performance analysis of our N-body simulation. I ran benchmarks many times to find the optimal configuration for running large-scale simulations.

## Running Benchmarks

To run benchmarks on the cluster:

```bash
cd build
sbatch ../benchmark.sh ../data/scenario2_300000.csv 1h 1d 1d 1.05
```

The benchmark script tests four things:
1. **Runtime vs. Number of Bodies**: How does performance scale with problem size?
2. **Runtime vs. OpenMP Threads**: What's the optimal number of threads per node?
3. **Runtime vs. MPI Nodes**: How well does the simulation scale across multiple nodes?
4. **Runtime vs. θ (Theta)**: What's the best balance between speed and accuracy?

Results are saved in `benchmark/<scenario>_<params>/` with data files and plots.

## Key Findings

**8 threads per node is optimal**: Testing showed that 8 threads gives good performance on the hardware. Using more threads doesn't provide additional benefit due to memory bandwidth constraints.

**θ parameter trade-off**: The Barnes-Hut opening angle parameter controls the speed vs accuracy trade-off. Smaller theta is more accurate but slower. The choice depends on the required accuracy for your simulation.

**Scaling with nodes**: The simulation scales with more nodes, though communication overhead limits efficiency. For large problems (900,000+ bodies), using multiple nodes provides benefit.

## Benchmark Results

### Runtime vs. Number of Bodies

![Runtime vs. Number of Bodies](scenario2_300000__dt_1h_tend_1d_vs_1d_theta_1.05/plot_bodies.png)

The curve follows the expected **O(N log N)** slope of Barnes–Hut: overhead dominates for
<10k bodies, then the N log N trend becomes obvious (the plot overlays both theoretical
N and N log N guides so the deviation is visible instead of “assuming linearity”).

### Runtime vs. MPI Nodes

![Runtime vs. MPI Nodes](scenario2_300000__dt_1h_tend_1d_vs_1d_theta_1.05/plot_nodes.png)

Adding more nodes speeds things up, but with diminishing returns. For ~300,000 bodies:
- 1 node: 73 seconds
- 2 nodes: 42 seconds (1.75× speedup, 87.5% efficiency)
- 4 nodes: 25 seconds (2.94× speedup, 73.5% efficiency)

Communication overhead becomes significant with 4 nodes, but it's still worth it for large problems.

### Runtime vs. OpenMP Threads

![Runtime vs. OpenMP Threads](scenario2_300000__dt_1h_tend_1d_vs_1d_theta_1.05/plot_threads.png)

8 threads per node is clearly optimal. Performance degrades beyond 8 threads:
- 2 threads: 30.0 seconds
- 8 threads: 24.6 seconds (optimal)
- 16 threads: 25.8 seconds (5% slower)
- 32 threads: 27.3 seconds (11% slower)
- 48 threads: 30.7 seconds (25% slower)

Even though the hardware has 32 cores, using fewer threads (8) gives better performance due to reduced contention and better cache utilization.

### Runtime vs. θ (Theta)

![Runtime vs. θ](scenario2_300000__dt_1h_tend_1d_vs_1d_theta_1.05/plot_theta.png)

- The primary axis shows runtime; the secondary axes overlay both the energy drift and the new Σ‖p_bad − p_ref‖ metric, i.e., the accumulated Euclidean distance between each body and the reference (smallest θ) trajectory.
- `benchmark.sh` now captures the reference final state once, compares every subsequent run against it, and writes the summed distance into `data_theta.dat`, so the purple curve in the plot highlights where geometric accuracy collapses even if the energy error still looks acceptable.
- θ = 1.05 still offers the best trade-off: runtime is within 10 % of θ = 1.2 while both the energy drift and the positional deviation stay within a factor of ~2 of the reference θ.

Larger θ values remain valid for visual experiments (fast mode), but the plot now makes it clear how quickly the physical error grows beyond θ ≈ 1.5.

## Configuration

For best performance on large simulations:
- **4 MPI nodes** × **8 OpenMP threads per node** = 32 total workers
- **θ = 1.05** for optimal speed-accuracy balance
- This configuration simulates ~300,000 bodies in well under a minute for a 1-day scenario on 4 nodes

The most recent benchmark results are in:
- `benchmark/scenario2_300000__dt_1h_tend_1d_vs_1d_theta_1.05/`
- Dataset: 300,000 bodies
- Configuration: 4 nodes, 8 threads/node, θ = 1.05
