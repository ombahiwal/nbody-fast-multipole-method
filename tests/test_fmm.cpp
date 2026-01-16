// tests/test_fmm.cpp
#include <gtest/gtest.h>
#include <vector>
#include <cmath>
#include "fmm.h"

namespace {
Acceleration directAcceleration(const std::vector<double>& masses,
                                const std::vector<Position>& positions,
                                int target,
                                double G,
                                double softening) {
    Acceleration acc{0.0, 0.0, 0.0};
    const auto& p = positions[target];
    for (size_t j = 0; j < masses.size(); ++j) {
        if (static_cast<int>(j) == target) {
            continue;
        }
        double dx = positions[j].x - p.x;
        double dy = positions[j].y - p.y;
        double dz = positions[j].z - p.z;
        double dist2 = dx * dx + dy * dy + dz * dz + softening * softening;
        if (dist2 <= 0.0) {
            continue;
        }
        double inv = 1.0 / std::sqrt(dist2);
        double inv3 = inv * inv * inv;
        double m = masses[j];
        acc.ax += G * m * dx * inv3;
        acc.ay += G * m * dy * inv3;
        acc.az += G * m * dz * inv3;
    }
    return acc;
}

double directPotential(const std::vector<double>& masses,
                       const std::vector<Position>& positions,
                       const Position& target,
                       double softening) {
    double phi = 0.0;
    for (size_t j = 0; j < masses.size(); ++j) {
        double dx = positions[j].x - target.x;
        double dy = positions[j].y - target.y;
        double dz = positions[j].z - target.z;
        double dist2 = dx * dx + dy * dy + dz * dz + softening * softening;
        if (dist2 <= 0.0) {
            continue;
        }
        phi += masses[j] / std::sqrt(dist2);
    }
    return phi;
}
}  // namespace

TEST(FMMTest, SmallSystemMatchesDirect) {
    std::vector<double> masses = {1.0, 2.0, 0.5, 1.5};
    std::vector<Position> positions = {
        {0.0, 0.0, 0.0},
        {1.0, 0.2, -0.1},
        {0.0, 2.0, 0.3},
        {0.0, 0.0, 3.0},
    };

    std::vector<double> local_masses = masses;
    std::vector<Position> local_positions = positions;
    std::vector<Acceleration> local_accelerations(local_positions.size());

    FmmTree* tree = nullptr;
    FmmParameters params;
    params.order = 4;
    params.max_leaf_bodies = 1;
    params.max_depth = -1;
    params.softening = 1e-3;

    double G = 1.0;
    computeAccelerationsFMM(masses, positions, local_masses, local_positions,
                            local_accelerations, G, tree, params);

    const double tol = 1e-3;
    for (size_t i = 0; i < positions.size(); ++i) {
        Acceleration ref = directAcceleration(masses, positions, static_cast<int>(i), G, params.softening);
        double dx = local_accelerations[i].ax - ref.ax;
        double dy = local_accelerations[i].ay - ref.ay;
        double dz = local_accelerations[i].az - ref.az;
        double err = std::sqrt(dx * dx + dy * dy + dz * dz);
        double ref_norm = std::sqrt(ref.ax * ref.ax + ref.ay * ref.ay + ref.az * ref.az);
        EXPECT_LE(err, tol * (1.0 + ref_norm));
    }

    destroyFmmTree(tree);
}

TEST(FMMTest, ExternalTargetInEmptyLeafMatchesDirect) {
    std::vector<double> masses = {1.0, 2.0, 0.5, 1.5};
    std::vector<Position> positions = {
        {0.0, 0.0, 0.0},
        {1.0, 0.0, 0.0},
        {0.0, 1.0, 0.0},
        {0.0, 0.0, 1.0},
    };

    std::vector<Position> targets = {
        {0.75, 0.75, 0.75},
    };

    FmmTree* tree = nullptr;
    FmmParameters params;
    params.order = 4;
    params.max_leaf_bodies = 1;
    params.max_depth = -1;
    params.softening = 1e-3;

    std::vector<Acceleration> local_accelerations(targets.size());
    computeAccelerationsFMM(masses, positions, masses, targets,
                            local_accelerations, 1.0, tree, params);

    std::vector<double> potentials;
    computePotentialsFMM(targets, potentials, tree);

    const double tol = 1e-8;
    double expected = directPotential(masses, positions, targets[0], params.softening);
    EXPECT_NEAR(potentials[0], expected, tol);

    destroyFmmTree(tree);
}
