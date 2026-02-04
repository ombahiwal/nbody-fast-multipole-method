/**
 * @file integration.cpp
 * @brief Time integration implementation (leapfrog).
 */
#include "integration.h"
#include <omp.h>


// Performs leapfrog integration on the local bodies.
// NOTE: This function only performs the FIRST HALF-STEP of the leapfrog integration.
// The second half-step velocity update must be done AFTER computing new accelerations.
void leapfrogIntegration(std::vector<Position>& positions,
                         std::vector<Velocity>& velocities,
                         const std::vector<Acceleration>& accelerations,
                         double dt) {
    int n = velocities.size();
    const double dt_half = dt * 0.5;
    
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        // Half-step velocity update (v^(n+1/2) = v^n + a^n * dt/2)
        velocities[i].vx += accelerations[i].ax * dt_half;
        velocities[i].vy += accelerations[i].ay * dt_half;
        velocities[i].vz += accelerations[i].az * dt_half;

        // Full-step position update (x^(n+1) = x^n + v^(n+1/2) * dt)
        positions[i].x += velocities[i].vx * dt;
        positions[i].y += velocities[i].vy * dt;
        positions[i].z += velocities[i].vz * dt;
    }

    // After this, accelerations must be recomputed at new positions,
    // then second half-step velocity update: v^(n+1) = v^(n+1/2) + a^(n+1) * dt/2
}
