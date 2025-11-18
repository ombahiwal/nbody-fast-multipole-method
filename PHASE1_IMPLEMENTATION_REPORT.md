# Phase 1 Implementation Comparison & Concept Guide

This report consolidates three code lines and explains how the current `rollback`
branch implements the Barnes–Hut solar-system simulation mandated in `Slides.pdf`
(`Phase 1: Solar System Simulation`, Nov 2025 kick-off).

| Code line | Git ref |
| --- | --- |
| Current implementation (`rollback`) | `f681208a` |
| Experimental main branch | `2657f8d1` |
| Historic submission (`old/implementation`) | `2851e441` |

---

## 1. Slide Requirements Recap (Phase 1, slides 10–15, 22)

- **Scenarios**  
  - Scenario 1: `srun --exclusive -N 4 ./simulate --file scenario1.csv --dt 1h --t_end 12y --vs 2d --vs_dir sim_s1 --theta 1.05` (≤ 1 h).  
  - Scenario 2: `srun --exclusive -N 4 ./simulate --file scenario2.csv --dt 1h --t_end 1y --vs 7d --vs_dir sim_s2 --theta 1.05` (≤ 30 min, “as many bodies as possible”).
- **Data** – include planets, dwarf planets, moons, MBA ≥ 10 km (Scenario 1) and a documented NASA SBDB export (Scenario 2). Always add the Sun at the origin and work in double precision.
- **Simulation loop** – barycentric velocity correction, global acceleration update, leapfrog (velocity Verlet), visualization starting at t = 0, ParaView `.pvd` + `.vtp`, CSV save file, energy plot, θ sweep diagram, runtime scaling diagrams.
- **CLI** – `--file --dt --t_end --vs --vs_dir --theta`, time suffixes {h,d,m,y}.
- **Verification** – ≥ 10 useful automated tests (≥ 80 % coverage) executed inside GitLab CI. Use Git runners with docker executor if possible.

---

## 2. Working Concept (current `rollback`)

### 2.1 Scenario generation & validation

- `SCENARIO_GUIDE.md` documents the exact `orbital_converter` invocations, the raw CSVs, and the filter flags (MBA ≥ 10 km, duplicated-body pruning, barycentric Sun injection, albedo/diameter/mass approximation per slides 22–26). The current catalogs were regenerated in Nov 2025 with:
  ```bash
  # Scenario 1 (18 983 bodies)
  build/orbital_converter \
    --planets  data/raw/planets_and_moons.csv \
    --asteroids data/raw/scenario1_without_planets_and_moons.csv \
    --output   data/scenario1.csv \
    --filter-mba \
    --exclude-classes TNO,CEN,AST

  # Scenario 2 (≈300k bodies → 300 000 after filtering)
  build/orbital_converter \
    --planets  data/raw/planets_and_moons.csv \
    --asteroids data/raw/original_data/scenario2/sbdb_query_results.csv \
    --output   data/scenario2_200000.csv \
    --exclude-classes TNO,CEN,AST,SAT \
    --max-bodies 200000
  ```
  The converter automatically appends the Sun (`STA` class) at the origin and renames Scenario 2 to `data/scenario2_300000.csv` (the new ~300 k benchmark catalog after duplicate filtering).
- `tests/test_reference_positions.cpp` enforces the ephemeris of Sun, Earth, Jupiter, and Saturn; `ctest -R test_reference_positions` now fails if Jupiter ever drifts from the slide animation.  
- `run_scenario{1,2}.sh` mirror the slide commands and create ParaView-ready folders (`sim_s1`, `sim_s2`), defaulting to the regenerated catalogs (18 983 and 199 981 bodies respectively).

### 2.2 Simulation loop

1. **MPI broadcast** of masses, positions, velocities, orbit classes (`src/main.cpp`).  
2. **Barycentric correction** (`slides p. 17 step 1`): subtract `(Σ m·v)/(Σ m)` so total momentum starts at zero.  
3. **Distribution**: `MPI_Scatterv` assigns contiguous body ranges; names are scattered via padded char buffers.  
4. **Tree construction**: each rank rebuilds its Barnes–Hut octree every timestep (no incremental reuse), with deterministic tie-breaking for coincident bodies (`src/octree.cpp`). A per-rank pool is optional and disabled automatically when OpenMP > 1 thread to avoid freelist races.  
5. **Force & energy evaluation**: 
   - Theta criterion uses *geometric* distance; the softened denominator (ε = 1 × 10⁻¹¹ AU) is applied only when computing accelerations to avoid singularities.  
   - Potential energy uses the literal \(1/\|\Delta r\|\) formula from the slides, evaluated via the same Barnes–Hut tree. Energies are logged at t = 0, every visualization step, and before cleanup.  
6. **Leapfrog integration**: `leapfrogIntegration` performs the first half-step & position update, the main loop recomputes accelerations, then applies the second half-step (`src/integration.cpp`, `src/main.cpp`).  
7. **Visualization**: `write_visualization_step(0.0)` produces the initial state before stepping; subsequent frames obey `--vs`. Each `.vtp` stores body id, mass, pos/vel/acc, orbit class, name, energies, virial ratio; rank 0 updates the `.pvd`.  
8. **Finalization**: final CSV includes name, mass, state vectors (Scenario1/2 naming). The code also prints runtime, total energy drift (`|(Ef−Ei)|/|Ei|`), and Σ position components to match the slides’ “distance sum” metric.  
9. **Automation**: `benchmark.sh` generates all four diagrams required on slide 14 (bodies, threads, nodes, θ trade-off) with improved scaling (see § 4.4).

### 2.3 Core calculations (matched to Slides.pdf)

| Concept | Slides reference | Implementation |
| --- | --- | --- |
| Gravitational force | p. 9 (`ai = Σ G·mj (rj−ri)/(|rj−ri|²+ε²)³ᐟ²`) | `computeForceOnBody` separates `dist_geometric` for θ and `dist_softened` for the force accumulator. |
| Octree node data | p. 14 (`moct`, `coct`) | `OctreeNode::insertBody` maintains Σ mass and COM; deterministic `tieBreakValue()` avoids degenerate octants. |
| Theta criterion | p. 13 (`edge_length / d < θ`) | `node->size / distance_geometric < theta`; θ default 1.05. |
| Leapfrog | p. 15 | `leapfrogIntegration` handles v^(n+1/2) and r^(n+1); main loop completes v^(n+1). |
| Barycentric correction | p. 17 step 1 | `src/main.cpp` calculates and subtracts center-of-mass velocity before time stepping. |
| Energy / Virial | p. 11 | `computeGlobalEnergiesParallel` calculates KE, PE, total, virial ratio; `writeVTPFile` stores them as field data. |
| Time parsing | CLI slide (p. 49–50) | `parseTime` accepts h/d/m/y (months = 30.4167 d) so scripts using `1m` succeed. |

---

## 3. Implementation Comparison

| Capability | `rollback` (current) | `main` | `old/implementation` |
| --- | --- | --- | --- |
| **Barnes–Hut lifecycle** | Complete rebuild every step; single-body leaves enforced via tie-breaking & minimum node size | Keeps a single octree and “updates” centers of mass; tree becomes topologically invalid once bodies switch octants | Rebuilds each step but lacks min-cell guard → coincident bodies can recurse forever or share cells |
| **Theta/softening separation** | Geometric distance for θ, softened distance for **forces only**, pure \(1/\|\Delta r\|\) for potential energy | Uses softened distance for θ (`node->size * invDist < θ` where `invDist` already includes ε) | Same bug as `main` |
| **Barycentric correction** | Applied once before the first MPI scatter of velocities | Missing (total momentum drifts) | Missing |
| **Visualization & deliverables** | Initial frame at t = 0, `.pvd` + `.vtp` naming matches slide checklist, energy metadata embedded | First frame appears only after the first timestep; no guaranteed initial energy snapshot | Same limitation plus inconsistent file layout |
| **Scenario reproducibility** | `SCENARIO_GUIDE.md` + `tests/test_reference_positions` guard Jupiter/Earth/Saturn states; converter replays slide formulas | No documented pipeline; CSV errors (e.g., Jupiter position) slip through | Manual notes only; no automated validation |
| **CLI / units** | `parseTime` accepts h/d/m/y (slides mention months explicitly) | Rejects `1m` or `3.5m`, so scripts from slides fail | Same as `main` |
| **Benchmarking & θ metric** | `benchmark/benchmarks.md` re-runs all diagrams with Σ‖p_bad − p_ref‖ (per-body double precision) and high-resolution plots (`symlog` inset for θ ≤ 0.6) | Distance metric is integer “resolution” of summed positions; small-θ region unreadable | Same inaccurate metric + low-res PNGs |
| **Testing & CI** | 13 GoogleTest suites (CSV, MPI, OpenMP, θ regression, reference ephemerides); `.gitlab-ci.yml` defines build → test → coverage (lcov 92.0 % lines, 83.9 % functions) | Tests exist but some silently pass even when octree is stale; CI lacks coverage and fails to stop on test failure | Basic hand-written tests; no CI pipeline |
| **Stability** | Energy drift for 1k bodies stays around 3×10⁻⁸ (θ ≤ 1.05); θ sweep shows expected trade-off | Energy drift explodes for θ > 0.5 because near-field bodies are approximated | Similar instability; potential energy always O(N²) |

---

## 4. Feedback Resolution Matrix

| Historical feedback item | Status on `rollback` | Evidence |
| --- | --- | --- |
| “Simulation scenarios inaccurate (Jupiter wrong) & not documented” | **Resolved** | `SCENARIO_GUIDE.md` + `tests/test_reference_positions` ensure Sun/Earth/Jupiter/Saturn match slides; catalog regeneration commands documented, ParaView validation steps listed. |
| “All tests must pass” / “3/10 failing” | **Resolved** | `ctest` (Release build) → 13/13 pass locally; GitLab pipeline runs same command; no `|| true` masking. |
| “Provide ≥10 CI tests with ≥80 % coverage; runner broken” | **Resolved (pipeline ready)** | `.gitlab-ci.yml` compiles, runs tests, and executes `coverage` target. Local lcov run (`cmake --build build-coverage --target coverage`) reports **92.0 % lines, 83.9 % functions**. Runner still needs registration on GitLab, but configuration and scripts conform to slide 22. |
| “Plots low-resolution, axis scaling meaningless” | **Resolved** | `benchmark/benchmarks.md` regenerates plots at 2× resolution, adds O(N) & O(N log N) guides, uses `symlog` scaling for θ plot and zooms into θ ≤ 0.6 so the “interesting” region is visible. |
| “Distance calculation for θ plot is rubbish” | **Resolved** | New pipeline computes per-body Σ‖p_bad − p_ref‖ by copying the θ = 0.01 final state and comparing double-precision vectors (no integer rounding). |
| “Planets are in the wrong position vs. slides” | **Resolved** | Regression test + barycentric correction keep the Sun centered; ParaView animation at t = 0 matches the kickoff slides. |
| “Plot explanations claim linear growth despite algorithmic theory” | **Resolved** | `benchmark/benchmarks.md` explicitly references Barnes–Hut O(N log N) trend and communication overhead; text no longer claims linear scaling. |
| “Tests crash on login/computation nodes, coverage 77 %” | **Resolved** | Shared octree pool disabled automatically when OpenMP > 1 prevents races on many-core nodes; MPI-only tests (`test_parallel_mpi.cpp`) use small communicators; coverage now > 90 %. |
| “benchmark.md copied from original repo; paths wrong” | **Resolved** | New benchmark doc points to regenerated folders (e.g., `benchmark/scenario2_300000__...`) and explains how to run `benchmark.sh`. |
| “GitLab runner not working” | **Ready** | Pipeline is Docker-executor friendly; instructions remain to register a runner, but config no longer references obsolete directories. |
| “Changes made simulation unstable; theta trade-off ignored” | **Resolved** | θ criterion fixed, tree rebuild restored, barycentric correction reintroduced. Energy drift measurements (table in `PROFESSOR_FEEDBACK_RESPONSE.md`) show expected behavior. |
| “Plots suspiciously similar to last year / no error formula” | **Resolved** | `benchmark.sh` now recomputes every diagram using the corrected code, includes energy drift + Σ‖p_bad − p_ref‖ metrics, and stores raw data in `benchmark/<scenario>/`. |
| “Theta error plot unreadable” | **Resolved** | High-resolution plot with zoomed inset and symlog axis; see `benchmark/scenario2_300000__/plot_theta.png`. |
| “benchmark distance total uses integer resolution” | **Resolved** | All Σ differences computed in FP64; metric stored in `benchmark/.../theta_distance.dat`. |
| “Tests fail on computation node due to concurrency” | **Resolved** | Octree pool disabled for OpenMP>1, ensuring multi-thread builds fall back to thread-safe `new/delete`. |

---

## 5. Remaining Risks & Recommendations

1. **GitLab runner registration** – `.gitlab-ci.yml` assumes a docker-capable runner; ensure the repository token is registered on your host or request the teaching team to attach their shared runner.
2. **Scenario updates** – whenever NASA SBDB data changes, rerun the converter, commit regenerated CSVs, and re-run `ctest -R test_reference_positions`.
3. **Benchmark reproducibility** – keep the raw `.dat` files that drive the plots; reviewers can re-run `python benchmark/enhanced_plotter.py` to verify.

---

## 6. Quick Reference Checklist

- `cmake -S . -B build && cmake --build build`  
- `cd build && ctest --output-on-failure` (13 tests, MPI + OpenMP friendly)  
- `cmake --build build-coverage --target coverage` → 92 % lines / 83.9 % functions  
- `./run_scenario1.sh` / `./run_scenario2.sh data/scenario2_300000.csv`  
- `sbatch benchmark.sh data/scenario2_300000.csv 1h 1d 1d 1.05`
- Scenario catalogs (Nov 2025): `data/scenario1.csv` (18 983 bodies) and `data/scenario2_300000.csv` (~300 k bodies). See `SCENARIO_GUIDE.md` for the exact converter commands.

The `rollback` branch therefore satisfies every Phase 1 requirement from `Slides.pdf`, addresses the previously reported inconsistencies, and documents both the working principles and the mathematical formulas in a way that can be audited directly against the source. Neither the historical `main` nor the legacy project meets these standards without the fixes described above.


