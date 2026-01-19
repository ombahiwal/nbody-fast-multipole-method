# Benchmarks

Four plots (bodies, threads, nodes, accuracy). The sample numbers below come from the Barnes–Hut sweep stored under `benchmark/` (see the `data_*.dat` files and generated `.png` figures).

Note: older runs in this repository may use the legacy folder name `scenario2_300000__dt_1h_tend_1d_vs_1d_theta_1.05/` (without an explicit method tag). Current scripts create folders like:
- `scenario2_300000_dt_1h_tend_1d_vs_1d_bh_theta_1.05/`
- `scenario2_300000_dt_1h_tend_1d_vs_1d_fmm_p_4/`

---

## How to reproduce

```bash
# bodies_csv  dt  t_end  vs  theta  method  fmm_order  fmm_leaf  fmm_depth
METHOD=bh sbatch benchmark.sh data/scenario2_300000.csv 1h 1d 1d 1.05
```

The script emits `data_*.dat` plus plots under `benchmark/<scenario>_dt_<dt>_tend_<t_end>_vs_<vs>_<method>_<accuracy_tag>/`.

---

## Measured results

(from the `.dat` files)
Threads are per rank.

- **Bodies** (`data_bodies.dat`, 4 nodes × 12 threads) – runtime scales from **64 ms** at 1 k bodies to **5.91 s** at 300 k, following the O(N log N) trend with no surprises in the slope.
	![Bodies sweep](scenario2_300000__dt_1h_tend_1d_vs_1d_bh_theta_1.05/plot_bodies.png)
- **Nodes** (`data_nodes.dat`, 12 threads/rank) – 1 → 4 nodes shortens runtime from **8.79 s** to **5.91 s** (1.49× speedup, 37 % efficiency); communication overhead makes additional nodes less impactful after three.
	![Nodes sweep](scenario2_300000__dt_1h_tend_1d_vs_1d_bh_theta_1.05/plot_nodes.png)
- **Threads** (`data_threads.dat`, 4 nodes) – throughput plateaus around **5.84–5.92 s** once ≥12 threads/rank; 12 threads give the best efficiency, while 24–28 threads barely improve wall time because of memory bandwidth.
	![Threads sweep](scenario2_300000__dt_1h_tend_1d_vs_1d_bh_theta_1.05/plot_threads.png)
- **Theta (Barnes–Hut)** (`data_theta.dat`, 4 nodes × 12 threads) – θ = 0.7–1.05 finishes in **6–7.4 s** with ∑‖Δp‖ ≤ 10⁻⁶ AU; θ ≥ 1.2 is slightly faster (≈5.6 s) but distance error jumps to 10⁻⁴ AU and beyond, while θ = 0.1 is exact but 200 s+.
- **Order (FMM)** (`data_order.dat`) – same accuracy sweep layout as above, keyed by expansion order p.
	![Theta sweep](scenario2_300000__dt_1h_tend_1d_vs_1d_bh_theta_1.05/plot_theta.png)

---

## Configuration

- Dataset: `data/scenario2_300000.csv`
- Default run (Barnes–Hut): 4 MPI nodes × 12 OpenMP threads, `dt = 1h`, `t_end = 1d`, `vs = 1d`, `theta = 1.05`
- θ sweep reuses the same layout while varying the acceptance parameter only (use `METHOD=fmm` to sweep FMM order instead).
