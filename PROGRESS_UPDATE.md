# Progress Update (Last 2 Weeks)

## Summary
In the last 2 weeks I transitioned the project’s default solver from Barnes–Hut (BH) to a classical Greengard–Rokhlin (GR) style Fast Multipole Method (FMM) for the 3D Laplace/gravity kernel. This achieved my previous goal of having a “classic and defendable” FMM implementation (interaction-list based, explicit passes) rather than an adaptive dual-tree traversal.

Below is how the current implementation works (code: `src/fmm.cpp`, wired via `src/main.cpp`).

### 1) Hierarchical boxes (octree levels)
- **Bounding box:** Compute a cubic root box that contains all particles.
- **Uniform depth selection:** Choose a fixed leaf level (depth) either from `--fmm-depth` or automatically from the ratio `N / max_leaf_bodies` (so leaf occupancy is controlled globally).
- **Level-wise structure:** The tree is represented level-by-level as a uniform grid; **only non-empty boxes are instantiated**. Each node stores:
  - integer grid coordinates `(ix, iy, iz)` at its level,
  - center and size,
  - particle indices (only at leaves),
  - multipole coefficients `M` and local coefficients `L`.

### 2) Upward pass (leaf moments P2M + aggregation M2M)
- **Leaf P2M:** For each leaf box, compute Cartesian multipole coefficients using Taylor/monomial moments:
  - Build powers of offsets `(dx, dy, dz)` from particle to box center.
  - For each multi-index `α = (αx, αy, αz)` with `|α| <= p`, accumulate
    `M_α += m * dx^αx * dy^αy * dz^αz`.
- **M2M translation:** For internal nodes, shift each child multipole to the parent center and sum across children.
  - This uses standard **binomial-based shift rules** (translation between expansion centers), implemented by precomputed multi-index lists and binomial coefficients.

### 3) Interaction list (M2L)
- The implementation follows the classic GR interaction-list concept at each level:
  - For each target box at level `l`, look at the **3×3×3 neighborhood of its parent** (27 parent boxes).
  - For each of those parents, iterate over their 8 children boxes.
  - For every source child that is **not** a near neighbor of the target (exclude `|dx|,|dy|,|dz| <= 1` at level `l`), apply **M2L**.
- **Kernel precomputation:** To make M2L efficient, the code precomputes the kernel’s Taylor series coefficients for relative offsets within `[-3, 3]^3` (excluding near neighbors) and reuses them for all boxes at that level.
  - The kernel is the softened gravity/Laplace kernel `1/sqrt(r^2 + ε^2)`.
  - Series coefficients are generated once using algebra on multi-index polynomials (this is the “kernel-dependent” part of the FMM).

### 4) Downward pass (L2L)
- After M2L has filled each box’s local expansion contributions, local expansions are shifted from parent to child centers (again using the same binomial/multi-index translation machinery).
- This propagates far-field information down to leaf boxes.

### 5) Evaluation split (far-field local expansion + near-field direct P2P)
- For each target particle:
  - **Far field:** Evaluate the local expansion of its leaf box at the particle offset `(dx, dy, dz)` to get the potential and its gradient.
  - **Near field:** Directly sum contributions from particles in the **27 neighboring leaf boxes** (including its own box), with softening and self-interaction protection.
- Acceleration is computed as `a = -G ∇φ`.

### Sanity checks (working state)
- Local build and unit tests were run successfully:
  - `cmake --build build`
  - `(cd build && ctest --output-on-failure)`
  - All 14 tests passed, including `test_fmm`.
- I also ran short end-to-end runs of both BH and FMM to confirm the full pipeline (integration + visualization + energy logging) works.

## Problems
- **Adaptive dual-tree traversal vs “classic GR”:** The earlier adaptive/dual-tree traversal approach was harder to justify as a classical GR FMM and harder to validate (more corner cases and heuristics). I replaced it with the interaction-list formulation.
- **Correctness details in M2L:** Implementing a stable and correct M2L with Cartesian coefficients required careful handling of multi-index bookkeeping, translation coefficients, and sign/derivative conventions.
- **Uniform tree tradeoff:** The fixed-depth (uniform) tree is simpler and defendable, but can be less work-efficient for highly non-uniform particle distributions (empty boxes, imbalance).
- **Parameter sensitivity:** Accuracy/performance depends on the expansion order `p` and leaf size (`--fmm-leaf`), and these need systematic tuning.

## Next Steps
- Benchmark and compare FMM vs Barnes–Hut on identical datasets:
  - runtime vs `N` and runtime scaling vs threads/ranks,
  - accuracy metrics (including energy drift, and for small `N` also compare to direct-sum reference).
- Run parameter sweeps:
  - BH: `theta` sweep,
  - FMM: `p` and `leaf` sweeps,
  and summarize the accuracy/runtime tradeoffs.
- Package results into a clean, defendable narrative for the course: algorithm overview (GR interaction list + passes), implementation details, and comparison plots vs Barnes–Hut.
