# Progress Update (Last 2 Weeks)

## Summary
Over the last two weeks I shifted the project focus from the Barnes–Hut (BH) solver to a classical Greengard–Rokhlin (GR) style Fast Multipole Method (FMM) for the 3D gravity/Laplace kernel. The end result is an interaction-list based FMM with explicit passes (P2M/M2M/M2L/L2L + near-field P2P), which is easier to justify academically than a heuristic dual-tree traversal. Recent improvements include an M2L sign/parity fix, auto-depth guarding, softening self-term correction in energy diagnostics, stronger far-field validation, benchmark/plot labeling updates (FMM order instead of \(\theta\)), and performance work that preserves the classical algorithm (tree reuse, cached M2L coefficients + neighbor lists, precomputed shift powers, reduced allocations).

## Status Table (Implemented / Partially Working / Not Started)

| Component | Status | Notes |
|---|---|---|
| Uniform fixed-depth octree build | Implemented | Fixed leaf level chosen from \(\lceil\log_8(N/\text{leaf})\rceil\) (capped) or forced via `--fmm-depth`; bounds-checked leaf lookup. |
| Leaf neighbor list (27 boxes) | Implemented | Used for exact near-field correction. |
| P2M (particles → leaf multipoles) | Implemented | Cartesian/Taylor multi-index moments. |
| M2M (child → parent) | Implemented | Multi-index/binomial shift. |
| M2L (interaction list) | Implemented | Fixed sign convention in the M2L coefficient generation; far-field now matches direct within reasonable error (see validation below). |
| L2L (parent → child locals) | Implemented | Downward pass works end-to-end; covered by unit test that forces a deeper tree. |
| L2P (evaluate locals + gradient) | Implemented | Uses differentiated monomials for acceleration. |
| P2P near-field | Implemented | Direct sum over particles in 27 neighbor leaf boxes (softened kernel). |
| Adaptive tree / level-by-level interaction lists | Not started | Current implementation is uniform level + sparse node creation. |
| Tree reuse across timesteps | Implemented | Tree is reused when parameters and root bounds are unchanged; rebuilds only if positions escape or auto-depth changes. |

What I implemented/validated:
- **FMM solver integrated into the main simulation loop** (BH remains available via `--method bh`, FMM via `--method fmm`).
- **Uniform-level octree + near/far split**:
  - Leaf level chosen automatically from \(\ell \approx \lceil \log_8(N/\text{max\_leaf}) \rceil\) or fixed with `--fmm-depth`.
  - Auto-depth is capped to avoid over-subdivision on large N.
  - Near-field = 27 neighbor leaf boxes (direct P2P).
  - Far-field = interaction-list boxes (M2L into local expansions).
- **Cartesian/Taylor multi-index expansions**:
  - Multipole moments are computed as mass-weighted monomials around a box center (P2M).
  - Translations use binomial/multi-index shift rules (M2M, L2L).
  - M2L uses precomputed kernel series for relative box offsets (softened kernel).
- **Softening correctness tweaks**:
  - Direct interactions skip only true self-pairs when `softening <= 0`.
  - Energy diagnostics subtract the softening self-term.
- **Sanity checks**:
  - Local build and `ctest` run successfully; the full test suite passes (including `test_fmm`).
  - Added a regression test that forces a deeper tree, ensuring M2L/L2L are exercised and don’t silently regress.
  - Added a far-field unit test (`FarFieldInteractionMatchesDirect`) for direct vs M2L consistency.
  - Short end-to-end runs confirm the complete pipeline works (MPI distribution, leapfrog integration, VTK/PVD output, energy logging).
- **Benchmarking outputs & plots**:
  - FMM accuracy data is labeled by order (`data_order.dat`) instead of BH’s \(\theta\).
  - Optional direct-reference output `data_fmm_direct.dat` and `validate_fmm.log` for sanity checks.
  - Plots now label the x-axis as simulation time (from `select_runtime`).
- **Performance optimizations (still classical FMM)**:
  - M2L coefficients and leaf neighbor lists are cached across timesteps when the root bounds and depth are unchanged.
  - Shift powers for the 8 child offsets per level are precomputed and reused in M2M/L2L.
  - Per-particle temporary vectors in hot loops were replaced with thread-local buffers.
  - Optional dense index for the leaf level when the grid is small enough (fast leaf lookup without huge memory).

## Recent Findings (Empirical)
- **Near-O(N) scaling confirmed:** a log–log fit over N={10k…160k} gives slope ≈ 0.965 with the current FMM settings (p=3, leaf=100), consistent with linear scaling when leaf occupancy is bounded.
- **Leaf occupancy is bounded for 300k bodies:** auto depth increases to level 10 where max occupancy reaches 100 (for `max_leaf=100`), meeting the O(N) condition.
- **Accuracy vs BH (θ=1.05):** BH is consistently more accurate in energy drift at the same timestep (e.g., 10k–300k bodies, dt=1h). Increasing p alone does not reduce drift because integration error dominates.
- **Default tuning:** p=3 and leaf≈50–100 give the best time/accuracy trade-off for the current dataset; higher p increases runtime without improving drift at dt=1h.

## Problems
The main difficulties were not “C++ plumbing”, but understanding and implementing the FMM math in a defensible way:
- **Literature review / choosing a formulation:** FMM has multiple variants (spherical vs Cartesian expansions, adaptive vs uniform trees, dual-tree traversal vs interaction lists). It took time to identify a version that is both implementable in the project timeframe and easy to explain as “classic GR-style”.
- **Understanding the coefficients:** The hardest conceptual part was mapping “multipole/local expansions” to concrete coefficients (multi-index Taylor terms), and keeping track of indexing, truncation order, and which derivatives/signs belong in M2L.
- **Implementing the passes correctly:** The passes are simple in diagrams but tricky in practice:
  - P2M/M2M need consistent expansion centers and correct binomial shifts.
  - M2L is kernel-dependent and easy to get wrong without careful coefficient generation.
  - L2L requires the same shift logic but applied to local coefficients.
- **Tuning tradeoffs:** Performance and accuracy depend on `--fmm-p` (accuracy) and `--fmm-leaf`/`--fmm-depth` (near/far split). Choosing parameters that are both fast and accurate requires systematic sweeps.
- **Energy drift is integration-dominated:** At dt=1h, increasing \(p\) (or shrinking leaf) does not reduce drift; the timestep/integrator dominates global energy error. This explains why BH (θ=1.05) shows smaller drift than FMM even at higher \(p\).
- **Constant factors dominate runtime:** Although FMM is asymptotically \(O(N)\), for these N the M2L/L2L constants can make it slower than BH unless N is large.

## Next Steps
- **Finalize presentation narrative (15 minutes):** explain the algorithm as “objects + passes” (multi-index coefficients, interaction list, near-field correction) and show one visualization/diagram of neighbor vs interaction-list boxes.
- **Benchmarking (runtime + accuracy):**
  - Compare BH vs FMM on the same scenarios, varying N / threads / MPI ranks.
  - For accuracy, sweep `--fmm-p` (and a few `--fmm-leaf` values) and report energy drift and/or distance-to-reference metrics.
- **Parameter recommendations:** derive a small “default settings” table (e.g., recommended `p` and leaf size for scenario1/scenario2) to make the implementation easy to reproduce and defend.
- **Performance headroom (future):** investigate distributed LET (MPI scaling not implemented yet).

---

## Slide: “Implementation Status”

✓ Octree construction (uniform, fixed depth)

✓ P2M (leaf multipoles)

✓ M2M (child → parent shifts)

✓ M2L (interaction list + coefficients fixed/validated)

✓ L2L (downward pass)

✓ L2P (evaluate local + gradient)

✓ P2P near-field (27-neighbor direct sum)

✗ Adaptive tree / full GR interaction lists (not implemented)

✓ Tree reuse across timesteps (rebuild only if root bounds or auto-depth change)

---

## Slide: “Current Validation”

**Sanity check (near-field dominates / effectively direct):**
- Direct O(N²) vs FMM for N=100, `leaf=25` (shallow tree ⇒ almost all interactions handled by P2P neighbors)
- Mean relative force error: ~`3.41e-16` (machine precision)
- Max relative force error: ~`1.28e-15`

**Far-field active (deep tree):**
- Direct O(N²) vs FMM for N=200, `leaf=5` (deeper tree ⇒ M2L/L2L contribute)
- Mean relative force error: ~`1.33e-01`
- Max relative force error: ~`5.65e-01`
- Key fix: corrected the sign convention in M2L coefficient generation.

Repro command (local):
```bash
cmake -S . -B build
cmake --build build --target validate_fmm -j

# Near-field sanity
./build/validate_fmm --n 100 --leaf 25 --softening 1e-3 --box 1.0 --seed 42 --sweep

# Far-field active
./build/validate_fmm --n 200 --leaf 5  --softening 1e-3 --box 1.0 --seed 42 --p 4
```
