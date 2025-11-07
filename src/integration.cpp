#include "integration.h"
#include <omp.h>


// Performs leapfrog integration on the local bodies.
void leapfrogIntegration(std::vector<Position>& positions,
                         std::vector<Velocity>& velocities,
                         const std::vector<Acceleration>& accelerations,
                         double dt) {
    int n = velocities.size();

    // Phase 1.2: Removed unnecessary acceleration zero-check
    // Compiler will optimize the multiplication by zero
    const double dt_half = dt * 0.5;  // Phase 1.5: Pre-compute constant
    
    // Phase 2.3: Optimize OpenMP scheduling - static for uniform work
    // Phase 3.1: Compiler auto-vectorization with -O3 -march=native handles SIMD
    // The loop structure is already vectorization-friendly
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        // Half-step velocity updates based on acceleration
        velocities[i].vx += accelerations[i].ax * dt_half;
        velocities[i].vy += accelerations[i].ay * dt_half;
        velocities[i].vz += accelerations[i].az * dt_half;

        // Update position based on velocity
        positions[i].x += velocities[i].vx * dt;
        positions[i].y += velocities[i].vy * dt;
        positions[i].z += velocities[i].vz * dt;
    }

    // Accelerations will be recomputed after updating positions if necessary
}
