# Benchmarks (WS25/6 Phase 2)

This note summarizes benchmark outputs present in the repository and the methodology used by the scripts. Some runs are partial; results below reflect whatever data files and plots exist on disk.

---

## Benchmark methodology

**Primary scripts**
- `benchmark.sh`: main scenario sweeps (bodies/threads/nodes/weak scaling) and optional method comparisons.
- `scripts/benchmark_uniform_fmm.sh`: uniform-only strong/weak scaling and tuning (default: `WARMUP=0`, `REPS=1`).
- `benchmark_compare_methods.sh`: overlay plots when uniform/adaptive/BH outputs exist.
- `benchmark_2.sh`: caveats run (accuracy sanity checks, CSV summaries).

**Definitions**
- **Strong scaling:** fixed N, vary threads/ranks/nodes.
- **Weak scaling:** N scales with total cores (work per core ~constant).

**Metrics**
- Per-step evaluation time (`FMM_EVAL_TIME`), per-step M2L time (`FMM_UNIFORM_M2L_TIME`), and per-step total simulation time.
- Multi-rank runs sometimes omit `FMM_EVAL_TIME`; evaluation metrics are most reliable for single-rank results.

**Data provenance (used in this summary)**
- `benchmark/uniform_fmm_20260204_082046/results.csv`
- `benchmark/scenario2_300000__dt_1h_tend_1d_vs_1d_fmm_p_3/data_*.dat`
- `benchmark/scenario2_300000__dt_1h_tend_1d_vs_1d_fmm_p_3/plot_*`
- `benchmark/scenario2_300000__dt_1h_tend_1d_vs_1d_fmm_p_4/data_*.dat`, `data_*.csv`
- `benchmark/scenario2_300000__dt_1h_tend_1d_vs_1d_bh_theta_1.05/data_*.dat`
- `benchmark/caveats/20260204_082006/*.csv`

---

## Performance benchmarks (available data)

### Uniform FMM strong scaling (results.csv)
Source: `benchmark/uniform_fmm_20260204_082046/results.csv`

- **Scenario:** N=300k, dt=1h, t_end=10h, p=3, leaf=64 (uniform, adaptive=false).
- **Single-node scaling:** eval time improves ~16.4× from 1→32 threads, but full sim time improves only ~3.9×, indicating tree-build and overheads dominate end-to-end time.
- **Best observed single-node configuration:** 32 threads (sim_ms ≈ 2472 ms/step).

Plot:
- `benchmark/uniform_fmm_20260204_082046/plots/strong_scaling_threads_uniform_p3_leaf64.png`
- ![Uniform strong scaling](uniform_fmm_20260204_082046/plots/strong_scaling_threads_uniform_p3_leaf64.png)

### Uniform FMM scenario sweep (p=4)
Source: `benchmark/scenario2_300000__dt_1h_tend_1d_vs_1d_fmm_p_4/`

- **Bodies sweep (uniform-only):** 10k→300k bodies increases runtime **6.16 s → 34.92 s** (~5.67× for 30× N).
- **Threads sweep:** speedup 6.46× at 32 threads (efficiency ~20%).
- **Nodes sweep:** speedup < 1 (runtime increases), indicating distributed overheads.
- **Weak scaling:** runtime increases with nodes; time-per-body decreases but is not flat.

Plot:
- `benchmark/scenario2_300000__dt_1h_tend_1d_vs_1d_fmm_p_4/plot_bodies_uniform_only_fmm_p4.png`
- ![Uniform bodies sweep](scenario2_300000__dt_1h_tend_1d_vs_1d_fmm_p_4/plot_bodies_uniform_only_fmm_p4.png)

### Uniform FMM order sweep (p=3 dataset, uniform-only)
Source: `benchmark/scenario2_300000__dt_1h_tend_1d_vs_1d_fmm_p_3/`

- Runtime grows steeply with order (≈20.2 s at p=2 → 287 s at p=7).
- Mean relative error is **non‑monotonic**; lowest in this sweep occurs at p=3.
- Energy drift is lowest at p=4 in this sweep.

Plot:
- `benchmark/scenario2_300000__dt_1h_tend_1d_vs_1d_fmm_p_3/plot_order_uniform.png`
- ![Uniform order sweep](scenario2_300000__dt_1h_tend_1d_vs_1d_fmm_p_3/plot_order_uniform.png)

### Barnes–Hut baseline (Scenario 2, θ=1.05)
Source: `benchmark/scenario2_300000__dt_1h_tend_1d_vs_1d_bh_theta_1.05/`

- Bodies sweep: 0.676 s → 5.198 s (10k → 300k).
- Threads sweep: best runtime at 24 threads (4.741 s, speedup 2.41×).
- Nodes sweep: 1→4 nodes improves 5.96 s → 5.22 s (1.14× speedup).

Plots:
- `plot_bodies.png`, `plot_threads.png`, `plot_nodes.png`, `plot_theta.png`, `plot_weak.png`

### Uniform vs adaptive comparison (Scenario 2, p=3)
Source: `benchmark/scenario2_300000__dt_1h_tend_1d_vs_1d_fmm_p_3/`

- **Bodies sweep:** adaptive is faster for most N (e.g., 300k: 20.43 s vs 23.37 s), but nearly identical at 200k.
- **Threads sweep:** adaptive is slower at low threads (1–8), but slightly faster beyond ~10 threads.
- **Nodes sweep:** both scale poorly (speedup < 1), with adaptive faster at each node count.

Plots:
- `plot_bodies_fmm_compare.png`
- ![Uniform vs adaptive bodies](scenario2_300000__dt_1h_tend_1d_vs_1d_fmm_p_3/plot_bodies_fmm_compare.png)
- `plot_threads_fmm_compare.png`
- ![Uniform vs adaptive threads](scenario2_300000__dt_1h_tend_1d_vs_1d_fmm_p_3/plot_threads_fmm_compare.png)
- `plot_nodes.png` (uniform/adaptive overlay)
- ![Uniform vs adaptive nodes](scenario2_300000__dt_1h_tend_1d_vs_1d_fmm_p_3/plot_nodes.png)

---

## Verification & validation (available evidence)

- **Energy drift (uniform benchmark logs):** `ENERGY_DRIFT = 2.07463e-05` for N=300k, dt=1h, t_end=10h, p=3, leaf=64 (from `benchmark/uniform_fmm_20260204_082046/logs`).
- **BH drift (accuracy sweep):** at θ=1.05, `energy_drift = 3.77e-07` (from `data_theta.dat`).
- **Caveats run:** aggregated mean relative error `~5.54e-02` (uniform) and `~4.06e-02` (adaptive), but the CSVs collapse multiple parameter values into single rows, so these are coarse sanity checks only.

---

## Limitations (current data)

- Several p=4 sweep files are header-only (`data_order*.dat`, `data_fmm_leaf.dat`, `data_fmm_depth.dat`).
- In the p=4 directory, `data_bodies_uniform.dat` and `data_bodies_adaptive.dat` are truncated relative to `data_bodies.csv`.
- Multi-rank runs often omit `FMM_EVAL_TIME`, so evaluation metrics are not comparable across ranks.
- Some runs were interrupted by cluster time limits.

---

## Future work

- Complete missing sweeps (order/leaf/depth) and ensure `.dat`/`.csv` outputs are consistent.
- Record evaluation counters for multi-rank runs.
- Add automated accuracy matching across BH and FMM.
- Improve distributed scaling (communication overlap + tree-build cost).
- Separate plotting into a post-processing step to avoid cluster plotting issues.
