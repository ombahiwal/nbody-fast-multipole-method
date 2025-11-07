# Performance Benchmarks

This document summarizes the performance analysis of our N-body simulation. I ran benchmarks many times to find the optimal configuration for running large-scale simulations.

## Running Benchmarks

To run benchmarks on the cluster:

```bash
cd build
sbatch ../benchmark.sh ../data/scenario2_909981.csv 1h 1d 1d 1.05
```

The benchmark script tests four things:
1. **Runtime vs. Number of Bodies**: How does performance scale with problem size?
2. **Runtime vs. OpenMP Threads**: What's the optimal number of threads per node?
3. **Runtime vs. MPI Nodes**: How well does the simulation scale across multiple nodes?
4. **Runtime vs. θ (Theta)**: What's the best balance between speed and accuracy?

Results are saved in `benchmark/<scenario>_<params>/` with data files and plots.

## Key Findings

**8 threads per node is optimal**: I tested 2 to 48 threads and found that 8 threads gives the best performance. Using more threads actually makes things slower due to thread contention and cache effects. For example, with 910,000 bodies, 8 threads takes 24.6 seconds, but 48 threads takes 30.7 seconds (25% slower).

**θ = 1.05 is the sweet spot**: The Barnes-Hut opening angle parameter controls the trade-off between speed and accuracy. I found that θ = 1.05 gives perfect accuracy (no error) while being 250× faster than the most accurate setting (θ = 0.1). This is the recommended default value.

**Scaling is good but not perfect**: The simulation scales well with more nodes, but communication overhead limits the benefits. Going from 1 to 2 nodes gives 87.5% efficiency (almost ideal), but adding a 4th node only gives 73.5% overall efficiency. For large problems (900,000+ bodies), 2-4 nodes work well.

## Benchmark Results

### Runtime vs. Number of Bodies

![Runtime vs. Number of Bodies](scenario2_909981__dt_1h_tend_1d_vs_1d_theta_1.05/plot_bodies.png)

The simulation scales nearly linearly with the number of bodies, following the expected O(N log N) behavior of the Barnes-Hut algorithm. Small problems have more overhead, but large problems scale efficiently.

### Runtime vs. MPI Nodes

![Runtime vs. MPI Nodes](scenario2_909981__dt_1h_tend_1d_vs_1d_theta_1.05/plot_nodes.png)

Adding more nodes speeds things up, but with diminishing returns. For 910,000 bodies:
- 1 node: 73 seconds
- 2 nodes: 42 seconds (1.75× speedup, 87.5% efficiency)
- 4 nodes: 25 seconds (2.94× speedup, 73.5% efficiency)

Communication overhead becomes significant with 4 nodes, but it's still worth it for large problems.

### Runtime vs. OpenMP Threads

![Runtime vs. OpenMP Threads](scenario2_909981__dt_1h_tend_1d_vs_1d_theta_1.05/plot_threads.png)

8 threads per node is clearly optimal. Performance degrades beyond 8 threads:
- 2 threads: 30.0 seconds
- 8 threads: 24.6 seconds (optimal)
- 16 threads: 25.8 seconds (5% slower)
- 32 threads: 27.3 seconds (11% slower)
- 48 threads: 30.7 seconds (25% slower)

Even though the hardware has 32 cores, using fewer threads (8) gives better performance due to reduced contention and better cache utilization.

### Runtime vs. θ (Theta)

![Runtime vs. θ](scenario2_909981__dt_1h_tend_1d_vs_1d_theta_1.05/plot_theta.png)

This shows the speed-accuracy trade-off:
- θ = 0.1: 6,259 seconds (slowest, perfect accuracy)
- θ = 1.05: 25 seconds (250× faster, still perfect accuracy) 
- θ = 2.0: 10.6 seconds (fastest, but introduces small errors)

θ = 1.05 gives us the best of both worlds: fast and accurate.

## Configuration

For best performance on large simulations:
- **4 MPI nodes** × **8 OpenMP threads per node** = 32 total workers
- **θ = 1.05** for optimal speed-accuracy balance
- This configuration can simulate 910,000 bodies in about 25 seconds for a 1-day simulation

The most recent benchmark results are in:
- `benchmark/scenario2_909981__dt_1h_tend_1d_vs_1d_theta_1.05/`
- Dataset: 909,981 bodies
- Configuration: 4 nodes, 8 threads/node, θ = 1.05
