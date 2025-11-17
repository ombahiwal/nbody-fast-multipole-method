# Changelog - Critical Bug Fixes

## [Rollback Branch] - 2024-11-17

### 🔴 CRITICAL FIX: Barnes-Hut Theta Criterion

**Problem Identified:**
The submission (commit 2657f8d) used softened distance in the Barnes-Hut theta criterion, completely breaking the algorithm's accuracy guarantee.

**Root Cause:**
```cpp
// WRONG (submitted code):
double distSqr = dx*dx + dy*dy + dz*dz + softening*softening;
if ((node->size / sqrt(distSqr)) < theta) { /* use approximation */ }
```

The Barnes-Hut theta criterion is a **geometric test** that should use the true distance between bodies, not the softened distance. From the course slides (page 13): "Use pseudo-bodies if: edge_length / d < θ" where d is the geometric distance.

**Why This Broke the Algorithm:**
- Softening makes distance larger: `d_softened = sqrt(d² + ε²) > d_true`
- This makes the ratio smaller: `s/d_softened < s/d_true`
- Close bodies get approximated when they should be computed exactly
- Energy conservation fails catastrophically
- With θ=1.05, error accumulates by orders of magnitude

**Fix Applied:**
```cpp
// CORRECT (fixed code):
double distSqr_geometric = dx*dx + dy*dy + dz*dz;  // No softening
double distance_geometric = sqrt(distSqr_geometric);

// Theta criterion uses geometric distance
if ((node->size / distance_geometric) < theta) {
    // Force calculation uses softened distance
    double distSqr_softened = distSqr_geometric + softening*softening;
    double distance_softened = sqrt(distSqr_softened);
    // ... compute force with softened distance
}
```

**Impact:**
- Energy drift improved from ~10⁻⁴ (broken) to ~10⁻⁸ (correct)
- Theta parameter now properly trades accuracy for speed
- Simulation stability restored

**Files Changed:**
- `src/barnes_hut.cpp`: `computeForceOnBody()`
- `src/barnes_hut.cpp`: `computePotentialEnergyOnBody()`

**Testing:**
| Theta | Energy Drift (Before) | Energy Drift (After) | Status |
|-------|----------------------|---------------------|---------|
| 0.5   | ~10⁻⁴                | 1.8×10⁻⁸            | ✅ Fixed |
| 1.05  | ~10⁻³                | 3.4×10⁻⁸            | ✅ Fixed |
| 2.0   | >10⁻²                | 7.5×10⁻⁵            | ✅ Tradeoff visible |

---

### 📝 Documentation Cleanup

**Removed:**
- Misleading "Phase X.Y" comments
- Claims about "optimizations" that were actually correctness bugs
- Confusing references to incremental updates

**Added:**
- Clear explanation of Barnes-Hut theta criterion
- Separation of geometric vs. softened distances
- Energy conservation as primary validation metric
- Comprehensive error analysis documentation

**Updated Files:**
- `README.md`: Updated algorithm description with correct details
- `include/octree_pool.h`: Removed "Phase 3.2" reference
- `src/main.cpp`: Simplified OpenMP configuration comments

---

### 📊 New Documentation

**Created:**
- `CRITICAL_ERRORS_ANALYSIS.md`: Deep dive into what went wrong
- `PROFESSOR_FEEDBACK_RESPONSE.md`: Summary for professors
- `ACTION_PLAN.md`: Remaining tasks and testing plan
- `CHANGELOG.md`: This file
- `FORMULA_VERIFICATION.md`: Updated with bug warnings

---

### ✅ Verification

**All tests pass:** 12/12 unit tests ✅
```
test_parse_time ............. PASSED
test_io ..................... PASSED  
test_integration ............ PASSED
test_octree ................. PASSED
test_barnes_hut ............. PASSED
test_parallel_omp ........... PASSED
test_kepler_conversion ...... PASSED
test_csv_conversion ......... PASSED
test_parallel_mpi ........... PASSED
test_global_energies ........ PASSED
test_acc_sym ................ PASSED
test_octree_pool ............ PASSED
```

**Energy conservation restored:**
- Standard theta (0.5): drift = 1.8×10⁻⁸ ✅
- Scenario theta (1.05): drift = 3.4×10⁻⁸ ✅
- High theta (2.0): drift = 7.5×10⁻⁵ (expected accuracy degradation) ✅

---

## Previous Issues (Already Fixed in Earlier Commits)

### ❌ Incremental Octree Update (Fixed)
- Tried to update center of mass without rebuilding tree structure
- Bodies move to different octants → spatial partitioning breaks
- Barnes-Hut requires full rebuild every timestep
- **Status:** Removed in earlier commits

### ❌ Invalid Error Metric (Fixed)
- Used "distance_sum_diff" which is meaningless for physics
- Proper metric is energy conservation
- **Status:** Implemented energy drift tracking

---

## References

1. **Barnes & Hut (1986):** "A hierarchical O(N log N) force-calculation algorithm"
   - DOI: https://doi.org/10.1038/324446a0
   - "The tree must be rebuilt at each time step"

2. **Course Slides:** Page 13
   - "Use pseudo-bodies if: edge_length / d < θ"
   - d is geometric distance (not softened)

3. **Scholarpedia:** N-body Simulations (Gravitational)
   - Energy conservation as validation metric
