# Performance Benchmarks

This document summarizes the performance analysis of our N-body simulation. 

## Running Benchmarks

To run benchmarks on the cluster:

```bash
sbatch benchmark.sh ./data/scenario2_300000.csv 1h 1d 1d 1.05
```

The benchmark script tests four things:
1. **Runtime vs. Number of Bodies**: How does performance scale with problem size?
2. **Runtime vs. OpenMP Threads**: How runtime varies with number of threads per node?
3. **Runtime vs. MPI Nodes**: How well does the simulation scale across multiple nodes?
4. **Runtime vs. θ (Theta)**: What's the best balance between speed and accuracy?

Results are saved in `benchmark/<scenario>_<params>/` with data files and plots.

## Analysis

- **θ trade-off** – Going from θ = 0.5 (reference) to θ = 1.05 cuts runtime from ~36 s to ~10 s while keeping Σ‖p_bad−p_ref‖ in the 10⁻⁶ AU range. Past θ≈1.2 the positional error jumps two orders of magnitude.
- **Nodes vs. runtime** – 4 nodes reduce turnaround from 25.4 s (1 node) to 10.0 s (2.54× speedup, 64 % efficiency). Communication overhead is noticeable but the gain is still worthwhile for 300 k bodies.
- **Threads vs. runtime** – Every OpenMP setting between 2 and 32 threads finishes in ~10 s. Once each MPI rank has a couple of threads the socket is bandwidth-bound, so extra threads neither help nor harm much.

## Benchmark Results

### Runtime vs. Number of Bodies

![Runtime vs. Number of Bodies](scenario2_300000__dt_1h_tend_1d_vs_1d_theta_1.05/plot_bodies.png)

Measured runtimes for 1 k → 300 k bodies were 0.055 s, 0.26 s, 1.27 s, 2.91 s, 6.10 s, and 10.24 s (4 nodes × 8 threads, θ = 1.05). Below ~10 k bodies the fixed costs dominate; above that the curve matches the expected O(N log N) slope.

### Runtime vs. MPI Nodes

![Runtime vs. MPI Nodes](scenario2_300000__dt_1h_tend_1d_vs_1d_theta_1.05/plot_nodes.png)

Results for the 300 k-body scenario (8 threads/rank):

| Nodes | Runtime (s) | Speedup | Efficiency |
|-------|-------------|---------|------------|
| 1     | 25.42       | 1.00×   | 100 %      |
| 2     | 15.15       | 1.68×   | 83.9 %     |
| 3     | 11.69       | 2.18×   | 72.5 %     |
| 4     | 10.01       | 2.54×   | 63.5 %     |

Communication begins to dominate after 3–4 nodes, but even so the turnaround time is cut by more than 50 %.

### Runtime vs. OpenMP Threads

![Runtime vs. OpenMP Threads](scenario2_300000__dt_1h_tend_1d_vs_1d_theta_1.05/plot_threads.png)

Each configuration between 2 and 32 threads per rank finished in ~10 s:

| Threads | Runtime (s) |
|---------|-------------|
| 2       | 10.01       |
| 4       | 10.04       |
| 8       | 10.11       |
| 12      | 10.06       |
| 16      | 10.07       |
| 20      | 10.09       |
| 24      | 10.07       |
| 28      | 10.16       |
| 32      | 10.06       |

The flat line indicates that after ~2 threads per rank the computation becomes memory-bandwidth limited, so adding threads neither helps nor hurts.

### Runtime vs. θ (Theta)

![Runtime vs. θ](scenario2_300000__dt_1h_tend_1d_vs_1d_theta_1.05/plot_theta.png)

The blue curve (log runtime axis) shows the steep drop from 36 s (θ = 0.5) to ~10 s (θ ≈ 1.0). The orange curve shows Σ‖p_bad − p_ref‖ on a log scale. Until θ≈1.0 the positional error stays below 10⁻⁶ AU; beyond 1.2 it jumps to 10⁻⁴–10⁻¹ AU. That makes θ ≈ 1.0 the sweet spot for accuracy vs. speed, while larger θ values are only suitable for “fast but approximate” exploratory runs.

## Configuration

- **4 MPI nodes** × **8 OpenMP threads per node** 
- **θ = 1.05**
- **dt = 1 h, t_end = 1 d** 

The most recent benchmark results are in:
- `benchmark/scenario2_300000__dt_1h_tend_1d_vs_1d_theta_1.05/`
- Dataset: 300,000 bodies
- Configuration: 4 nodes, 8 threads/node, θ = 1.05, plus node/thread/θ 
