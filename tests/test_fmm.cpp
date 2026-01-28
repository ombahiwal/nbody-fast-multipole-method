// tests/test_fmm.cpp
#include <gtest/gtest.h>
#include <vector>
#include <cmath>
#include <random>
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

Acceleration directAccelerationAt(const std::vector<double>& masses,
                                  const std::vector<Position>& positions,
                                  const Position& target,
                                  double G,
                                  double softening) {
    Acceleration acc{0.0, 0.0, 0.0};
    for (size_t j = 0; j < masses.size(); ++j) {
        double dx = positions[j].x - target.x;
        double dy = positions[j].y - target.y;
        double dz = positions[j].z - target.z;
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
    params.adaptive = false;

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
    params.adaptive = false;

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

TEST(FMMTest, FarFieldInteractionMatchesDirect) {
    std::vector<double> masses = {1.0, 2.0};
    std::vector<Position> positions = {
        {0.0, 0.0, 0.0},
        {3.0, 3.0, 3.0},
    };

    FmmTree* tree = nullptr;
    FmmParameters params;
    params.order = 4;
    params.max_leaf_bodies = 1;
    params.max_depth = 2;
    params.softening = 1e-6;
    params.adaptive = false;

    std::vector<Acceleration> local_accelerations(positions.size());
    computeAccelerationsFMM(masses, positions, masses, positions,
                            local_accelerations, 1.0, tree, params);

    const double tol = 1e-3;
    for (size_t i = 0; i < positions.size(); ++i) {
        Acceleration ref = directAcceleration(masses, positions, static_cast<int>(i), 1.0, params.softening);
        double dx = local_accelerations[i].ax - ref.ax;
        double dy = local_accelerations[i].ay - ref.ay;
        double dz = local_accelerations[i].az - ref.az;
        double err = std::sqrt(dx * dx + dy * dy + dz * dz);
        double ref_norm = std::sqrt(ref.ax * ref.ax + ref.ay * ref.ay + ref.az * ref.az);
        EXPECT_LE(err, tol * (1.0 + ref_norm));
    }

    destroyFmmTree(tree);
}

TEST(FMMTest, DeeperTreeFarFieldIsReasonable) {
    const int n = 128;
    const double G = 1.0;

    std::mt19937 rng(123);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    std::uniform_real_distribution<double> mass_dist(0.5, 2.0);

    std::vector<double> masses(static_cast<size_t>(n));
    std::vector<Position> positions(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        masses[static_cast<size_t>(i)] = mass_dist(rng);
        positions[static_cast<size_t>(i)] = Position{dist(rng), dist(rng), dist(rng)};
    }

    FmmParameters params;
    params.order = 4;
    params.max_leaf_bodies = 4;  // forces a deeper tree for n=128
    params.max_depth = -1;
    params.softening = 1e-3;
    params.adaptive = false;

    std::vector<Acceleration> a_fmm(positions.size());
    FmmTree* tree = nullptr;
    computeAccelerationsFMM(masses, positions, masses, positions, a_fmm, G, tree, params);

    double rel_sum = 0.0;
    double rel_max = 0.0;
    for (int i = 0; i < n; ++i) {
        Acceleration ref = directAcceleration(masses, positions, i, G, params.softening);
        const auto& got = a_fmm[static_cast<size_t>(i)];
        double dx = got.ax - ref.ax;
        double dy = got.ay - ref.ay;
        double dz = got.az - ref.az;
        double abs_err = std::sqrt(dx * dx + dy * dy + dz * dz);
        double ref_norm = std::sqrt(ref.ax * ref.ax + ref.ay * ref.ay + ref.az * ref.az);
        double rel_err = abs_err / (ref_norm + 1e-18);
        rel_sum += rel_err;
        rel_max = std::max(rel_max, rel_err);
    }
    double mean_rel = rel_sum / static_cast<double>(n);

    EXPECT_LT(mean_rel, 0.3);
    EXPECT_LT(rel_max, 2.0);

    destroyFmmTree(tree);
}

TEST(FMMTest, AdaptiveFarFieldTargetsMatchDirect) {
    const int n = 128;
    const double G = 1.0;

    std::mt19937 rng(321);
    std::uniform_real_distribution<double> tight(-0.1, 0.1);
    std::uniform_real_distribution<double> mass_dist(0.5, 2.0);

    std::vector<double> masses(static_cast<size_t>(n));
    std::vector<Position> positions(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        masses[static_cast<size_t>(i)] = mass_dist(rng);
        positions[static_cast<size_t>(i)] = Position{tight(rng), tight(rng), tight(rng)};
    }

    std::vector<Position> targets = {
        {2.0, 2.0, 2.0},
        {-2.0, -1.5, 2.5},
        {3.0, -2.0, -1.0},
    };

    FmmParameters params;
    params.order = 4;
    params.max_leaf_bodies = 4;
    params.max_depth = -1;
    params.softening = 1e-3;
    params.adaptive = true;

    std::vector<Acceleration> a_fmm(targets.size());
    FmmTree* tree = nullptr;
    computeAccelerationsFMM(masses, positions, masses, targets, a_fmm, G, tree, params);

    const double tol = 1e-3;
    for (size_t i = 0; i < targets.size(); ++i) {
        Acceleration ref = directAccelerationAt(masses, positions, targets[i], G, params.softening);
        double dx = a_fmm[i].ax - ref.ax;
        double dy = a_fmm[i].ay - ref.ay;
        double dz = a_fmm[i].az - ref.az;
        double err = std::sqrt(dx * dx + dy * dy + dz * dz);
        double ref_norm = std::sqrt(ref.ax * ref.ax + ref.ay * ref.ay + ref.az * ref.az);
        EXPECT_LE(err, tol * (1.0 + ref_norm));
    }

    destroyFmmTree(tree);
}
