# Benchmarks

Four plots (bodies, threads, nodes, θ). Everything below comes from the regenerated Scenario 2 sweep stored in `benchmark/scenario2_300000__dt_1h_tend_1d_vs_1d_theta_1.05/` (see `.dat` files and `.png` figures).

---

## How to reproduce

```bash
# bodies_csv  dt  t_end  vs  theta
sbatch benchmark.sh data/scenario2_300000.csv 1h 1d 1d 1.05
```

The script emits `data_*.dat` plus plots under `benchmark/<scenario>__dt_<dt>_tend_<t_end>_vs_<vs>_theta_<theta>/`.

---

## Measured results

(from the `.dat` files)

- **Bodies** (`data_bodies.dat`, 4 nodes × 8 threads) – runtime rises from **0.85 s** at 1 k bodies to **6.47 s** at 300 k, matching the expected O(N log N) trend.
	![Bodies sweep](scenario2_300000__dt_1h_tend_1d_vs_1d_theta_1.05/plot_bodies.png)
- **Nodes** (`data_nodes.dat`, 8 threads/rank) – scaling from 1 → 4 nodes reduces runtime from **10.53 s** to **6.68 s** (1.58× speedup, 39 % efficiency); communication dominates beyond 3 nodes.
	![Nodes sweep](scenario2_300000__dt_1h_tend_1d_vs_1d_theta_1.05/plot_nodes.png)
- **Threads** (`data_threads.dat`, 4 nodes) – best wall time **5.91 s** occurs around 12 threads/rank; more threads are bandwidth-bound and hover between 6–6.6 s.
	![Threads sweep](scenario2_300000__dt_1h_tend_1d_vs_1d_theta_1.05/plot_threads.png)
- **Theta** (`data_theta.dat`, 4 nodes × 8 threads) – θ = 0.7–1.05 runs in **6–9 s** with Σ‖p_bad − p_ref‖ ≤ 1.1×10⁻⁶ AU; larger θ values speed up slightly but inflate distance error to 10⁻⁴–10⁻¹ AU.
	![Theta sweep](scenario2_300000__dt_1h_tend_1d_vs_1d_theta_1.05/plot_theta.png)

---

## Configuration

- Dataset: `data/scenario2_300000.csv` (regenerated Nov 2025)
- Default run: 4 MPI nodes × 8 OpenMP threads, `dt = 1h`, `t_end = 1d`, `vs = 1d`, `theta = 1.05`
- θ sweep reuses the same layout while varying the acceptance parameter only.
