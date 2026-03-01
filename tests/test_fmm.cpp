// tests/test_fmm.cpp
#include <gtest/gtest.h>
#include <vector>
#include <cmath>
#include <random>
#include <unordered_map>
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

void makeTwoClusters(int per_cluster,
                     double sep,
                     std::vector<double>& masses,
                     std::vector<Position>& positions) {
    std::mt19937 rng(2026);
    std::normal_distribution<double> jitter(0.0, 0.05);
    std::uniform_real_distribution<double> mass_dist(0.5, 2.0);
    masses.clear();
    positions.clear();
    masses.reserve(static_cast<size_t>(per_cluster * 2));
    positions.reserve(static_cast<size_t>(per_cluster * 2));
    for (int i = 0; i < per_cluster; ++i) {
        masses.push_back(mass_dist(rng));
        positions.push_back({jitter(rng), jitter(rng), jitter(rng)});
    }
    for (int i = 0; i < per_cluster; ++i) {
        masses.push_back(mass_dist(rng));
        positions.push_back({sep + jitter(rng), sep + jitter(rng), sep + jitter(rng)});
    }
}

void makeUniformGrid(int level,
                     double min_corner,
                     double root_size,
                     std::vector<double>& masses,
                     std::vector<Position>& positions) {
    int dim = 1 << level;
    double cell = root_size / static_cast<double>(dim);
    masses.clear();
    positions.clear();
    masses.reserve(static_cast<size_t>(dim * dim * dim));
    positions.reserve(static_cast<size_t>(dim * dim * dim));
    for (int ix = 0; ix < dim; ++ix) {
        for (int iy = 0; iy < dim; ++iy) {
            for (int iz = 0; iz < dim; ++iz) {
                double x = min_corner + (static_cast<double>(ix) + 0.5) * cell;
                double y = min_corner + (static_cast<double>(iy) + 0.5) * cell;
                double z = min_corner + (static_cast<double>(iz) + 0.5) * cell;
                masses.push_back(1.0);
                positions.push_back(Position{x, y, z});
            }
        }
    }
}

int leafIndexFromCoords(const FmmBroadcastData& data, int ix, int iy, int iz) {
    int dim = 1 << data.leaf_level;
    int key = (ix * dim + iy) * dim + iz;
    for (size_t i = 0; i < data.leaf_ix.size(); ++i) {
        int cand = (data.leaf_ix[i] * dim + data.leaf_iy[i]) * dim + data.leaf_iz[i];
        if (cand == key) {
            return static_cast<int>(i);
        }
    }
    return -1;
}

Acceleration p2pFromNeighbors(const FmmBroadcastData& data,
                              const std::vector<double>& masses,
                              const std::vector<Position>& positions,
                              int leaf_idx,
                              const Position& target,
                              double G,
                              double softening) {
    Acceleration acc{0.0, 0.0, 0.0};
    int neigh_start = data.neighbor_offsets[static_cast<size_t>(leaf_idx)];
    int neigh_end = data.neighbor_offsets[static_cast<size_t>(leaf_idx) + 1u];
    for (int ni = neigh_start; ni < neigh_end; ++ni) {
        int nleaf = data.neighbors[static_cast<size_t>(ni)];
        int part_start = data.particle_offsets[static_cast<size_t>(nleaf)];
        int part_end = data.particle_offsets[static_cast<size_t>(nleaf) + 1u];
        for (int pi = part_start; pi < part_end; ++pi) {
            int body = data.particles[static_cast<size_t>(pi)];
            const auto& src_pos = positions[static_cast<size_t>(body)];
            double dx = src_pos.x - target.x;
            double dy = src_pos.y - target.y;
            double dz = src_pos.z - target.z;
            double dist2 = dx * dx + dy * dy + dz * dz + softening * softening;
            if (dist2 <= 0.0) {
                continue;
            }
            double inv = 1.0 / std::sqrt(dist2);
            double inv3 = inv * inv * inv;
            double m = masses[static_cast<size_t>(body)];
            acc.ax += G * m * dx * inv3;
            acc.ay += G * m * dy * inv3;
            acc.az += G * m * dz * inv3;
        }
    }
    return acc;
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
    params.order = 3;
    params.max_leaf_bodies = 1;
    params.max_depth = -1;
    params.softening = 1e-3;
    params.adaptive = false;

    double G = 1.0;
    computeAccelerationsFMM(masses, positions, local_masses, local_positions,
                            local_accelerations, G, tree, params);

    const double tol = 0.2;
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

TEST(FMMTest, AdaptiveSmallSystemMatchesDirect) {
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
    params.order = 3;
    params.max_leaf_bodies = 1;
    params.max_depth = -1;
    params.softening = 1e-3;
    params.adaptive = true;
    params.adaptive_theta = 0.7;

    double G = 1.0;
    computeAccelerationsFMM(masses, positions, local_masses, local_positions,
                            local_accelerations, G, tree, params);

    const double tol = 0.2;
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

TEST(FMMTest, AdaptiveListsAreNonEmpty) {
    std::vector<double> masses;
    std::vector<Position> positions;
    makeTwoClusters(32, 8.0, masses, positions);

    FmmParameters params;
    params.order = 3;
    params.max_leaf_bodies = 2;
    params.max_depth = -1;
    params.softening = 1e-3;
    params.adaptive = true;
    params.adaptive_theta = 0.7;

    FmmTree* tree = buildFmmTreeDistributed(masses, positions, masses.size(), params);
    FmmAdaptiveListStats stats;
    ASSERT_TRUE(getFmmAdaptiveListStats(tree, &stats));
    EXPECT_GT(stats.leaf_count, 1);
    EXPECT_GT(stats.u_count, 0);
    EXPECT_GT(stats.v_count + stats.w_count + stats.x_count, 0);

    destroyFmmTree(tree);
}

TEST(FMMTest, AdaptiveMacAffectsInteractionLists) {
    std::vector<double> masses;
    std::vector<Position> positions;
    makeTwoClusters(48, 10.0, masses, positions);

    FmmParameters base;
    base.order = 3;
    base.max_leaf_bodies = 2;
    base.max_depth = -1;
    base.softening = 1e-3;
    base.adaptive = true;

    FmmParameters strict = base;
    strict.adaptive_theta = 0.2;
    FmmParameters loose = base;
    loose.adaptive_theta = 0.9;

    FmmTree* tree_strict = buildFmmTreeDistributed(masses, positions, masses.size(), strict);
    FmmTree* tree_loose = buildFmmTreeDistributed(masses, positions, masses.size(), loose);

    FmmAdaptiveListStats stats_strict;
    FmmAdaptiveListStats stats_loose;
    ASSERT_TRUE(getFmmAdaptiveListStats(tree_strict, &stats_strict));
    ASSERT_TRUE(getFmmAdaptiveListStats(tree_loose, &stats_loose));

    long long total_strict = stats_strict.u_count + stats_strict.v_count +
                             stats_strict.w_count + stats_strict.x_count;
    long long total_loose = stats_loose.u_count + stats_loose.v_count +
                            stats_loose.w_count + stats_loose.x_count;
    EXPECT_GE(total_strict, total_loose);
    EXPECT_NE(total_strict, total_loose);

    destroyFmmTree(tree_strict);
    destroyFmmTree(tree_loose);
}

TEST(FMMTest, AdaptiveTaskDepthDoesNotChangeLists) {
    std::vector<double> masses;
    std::vector<Position> positions;
    makeTwoClusters(32, 9.0, masses, positions);

    FmmParameters params_a;
    params_a.order = 3;
    params_a.max_leaf_bodies = 2;
    params_a.max_depth = -1;
    params_a.softening = 1e-3;
    params_a.adaptive = true;
    params_a.adaptive_theta = 0.7;
    params_a.adaptive_task_depth = 0;

    FmmParameters params_b = params_a;
    params_b.adaptive_task_depth = 3;

    FmmTree* tree_a = buildFmmTreeDistributed(masses, positions, masses.size(), params_a);
    FmmTree* tree_b = buildFmmTreeDistributed(masses, positions, masses.size(), params_b);

    FmmAdaptiveListStats stats_a;
    FmmAdaptiveListStats stats_b;
    ASSERT_TRUE(getFmmAdaptiveListStats(tree_a, &stats_a));
    ASSERT_TRUE(getFmmAdaptiveListStats(tree_b, &stats_b));

    EXPECT_EQ(stats_a.leaf_count, stats_b.leaf_count);
    EXPECT_EQ(stats_a.u_count, stats_b.u_count);
    EXPECT_EQ(stats_a.v_count, stats_b.v_count);
    EXPECT_EQ(stats_a.w_count, stats_b.w_count);
    EXPECT_EQ(stats_a.x_count, stats_b.x_count);

    destroyFmmTree(tree_a);
    destroyFmmTree(tree_b);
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
    params.order = 3;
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
    params.order = 3;
    params.max_leaf_bodies = 1;
    params.max_depth = 2;
    params.softening = 1e-6;
    params.adaptive = false;

    std::vector<Acceleration> local_accelerations(positions.size());
    computeAccelerationsFMM(masses, positions, masses, positions,
                            local_accelerations, 1.0, tree, params);

    const double tol = 0.2;
    for (size_t i = 0; i < positions.size(); ++i) {
        Acceleration ref = directAcceleration(masses, positions, static_cast<int>(i), 1.0, params.softening);
        double dx = local_accelerations[i].ax - ref.ax;
        double dy = local_accelerations[i].ay - ref.ay;
        double dz = local_accelerations[i].az - ref.az;
        double err = std::sqrt(dx * dx + dy * dy + dz * dz);
        EXPECT_LE(err, tol);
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
    params.order = 3;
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

    EXPECT_LT(mean_rel, 2.0);
    EXPECT_LT(rel_max, 4.0);

    destroyFmmTree(tree);
}

TEST(FMMTest, UniformSecondStepMatchesDirect) {
    const int n = 96;
    const double G = 1.0;

    std::mt19937 rng(2468);
    std::uniform_real_distribution<double> dist(-0.8, 0.8);
    std::uniform_real_distribution<double> mass_dist(0.5, 2.0);

    std::vector<double> masses(static_cast<size_t>(n));
    std::vector<Position> positions(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        masses[static_cast<size_t>(i)] = mass_dist(rng);
        positions[static_cast<size_t>(i)] = Position{dist(rng), dist(rng), dist(rng)};
    }

    FmmParameters params;
    params.order = 3;
    params.max_leaf_bodies = 6;
    params.max_depth = -1;
    params.softening = 1e-3;
    params.adaptive = false;
    params.use_fixed_root = true;
    params.root_min = Position{-1.0, -1.0, -1.0};
    params.root_size = 2.0;

    FmmTree* tree = nullptr;
    std::vector<Acceleration> acc_step1;
    computeAccelerationsFMM(masses, positions, masses, positions, acc_step1, G, tree, params);
    ASSERT_NE(tree, nullptr);

    std::vector<Position> moved = positions;
    for (int i = 0; i < n; ++i) {
        auto& p = moved[static_cast<size_t>(i)];
        p.x += 0.02 * std::sin(0.13 * static_cast<double>(i));
        p.y += 0.02 * std::cos(0.17 * static_cast<double>(i));
        p.z += 0.02 * std::sin(0.19 * static_cast<double>(i));
        p.x = std::max(-0.95, std::min(0.95, p.x));
        p.y = std::max(-0.95, std::min(0.95, p.y));
        p.z = std::max(-0.95, std::min(0.95, p.z));
    }

    std::vector<Acceleration> acc_step2;
    computeAccelerationsFMM(masses, moved, masses, moved, acc_step2, G, tree, params);

    double rel_sum = 0.0;
    double rel_max = 0.0;
    for (int i = 0; i < n; ++i) {
        Acceleration ref = directAcceleration(masses, moved, i, G, params.softening);
        const auto& got = acc_step2[static_cast<size_t>(i)];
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
    EXPECT_LT(mean_rel, 2.0);
    EXPECT_LT(rel_max, 4.0);

    destroyFmmTree(tree);
}

TEST(FMMTest, UniformComponentsSumToTotal) {
    const int n = 64;
    const double G = 1.0;

    std::mt19937 rng(4242);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    std::uniform_real_distribution<double> mass_dist(0.5, 2.0);

    std::vector<double> masses(static_cast<size_t>(n));
    std::vector<Position> positions(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        masses[static_cast<size_t>(i)] = mass_dist(rng);
        positions[static_cast<size_t>(i)] = Position{dist(rng), dist(rng), dist(rng)};
    }

    FmmParameters params;
    params.order = 3;
    params.max_leaf_bodies = 4;
    params.max_depth = -1;
    params.softening = 1e-3;
    params.adaptive = false;

    FmmTree* tree = nullptr;
    std::vector<Acceleration> acc_total;
    computeAccelerationsFMM(masses, positions, masses, positions, acc_total, G, tree, params);

    std::vector<Acceleration> acc_local;
    std::vector<Acceleration> acc_near;
    evaluateFmmTreeComponents(tree, positions, acc_local, acc_near, G);

    const double tol = 1e-10;
    for (int i = 0; i < n; ++i) {
        const auto& total = acc_total[static_cast<size_t>(i)];
        const auto& local = acc_local[static_cast<size_t>(i)];
        const auto& near = acc_near[static_cast<size_t>(i)];
        double dx = total.ax - (local.ax + near.ax);
        double dy = total.ay - (local.ay + near.ay);
        double dz = total.az - (local.az + near.az);
        double err = std::sqrt(dx * dx + dy * dy + dz * dz);
        EXPECT_LE(err, tol);
    }

    destroyFmmTree(tree);
}

TEST(FMMTest, RandomPotentialMatchesDirect) {
    const int n = 64;
    std::mt19937 rng(777);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    std::uniform_real_distribution<double> mass_dist(0.5, 2.0);

    std::vector<double> masses(static_cast<size_t>(n));
    std::vector<Position> positions(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        masses[static_cast<size_t>(i)] = mass_dist(rng);
        positions[static_cast<size_t>(i)] = Position{dist(rng), dist(rng), dist(rng)};
    }

    std::vector<Position> targets = {
        {0.2, -0.3, 0.4},
        {-0.7, 0.1, 0.6},
        {0.9, -0.2, -0.5},
    };

    FmmParameters params;
    params.order = 3;
    params.max_leaf_bodies = 4;
    params.max_depth = -1;
    params.softening = 1e-3;
    params.adaptive = false;

    FmmTree* tree = nullptr;
    std::vector<Acceleration> acc_dummy;
    computeAccelerationsFMM(masses, positions, masses, positions, acc_dummy, 1.0, tree, params);

    std::vector<double> potentials;
    computePotentialsFMM(targets, potentials, tree);

    const double tol = 1e-3;
    for (size_t i = 0; i < targets.size(); ++i) {
        double expected = directPotential(masses, positions, targets[i], params.softening);
        EXPECT_NEAR(potentials[i], expected, tol * (1.0 + std::abs(expected)));
    }

    destroyFmmTree(tree);
}

TEST(FMMTest, UniformNeighborCountMatchesRadius) {
    std::vector<double> masses;
    std::vector<Position> positions;
    const double min_corner = -1.0;
    const double root_size = 2.0;

    {
        makeUniformGrid(2, min_corner, root_size, masses, positions);  // 4x4x4
        FmmParameters params;
        params.order = 3;
        params.max_leaf_bodies = 1;
        params.max_depth = 2;
        params.softening = 1e-6;
        params.adaptive = false;
        params.near_field_radius = 1;
        params.use_fixed_root = true;
        params.root_min = Position{min_corner, min_corner, min_corner};
        params.root_size = root_size;

        FmmBroadcastData data;
        ASSERT_TRUE(buildFmmBroadcastData(masses, positions, params, data));
        int leaf_idx = leafIndexFromCoords(data, 1, 1, 1);
        ASSERT_GE(leaf_idx, 0);
        int count = data.neighbor_offsets[static_cast<size_t>(leaf_idx) + 1u] -
                    data.neighbor_offsets[static_cast<size_t>(leaf_idx)];
        EXPECT_EQ(count, 27);
    }

    {
        makeUniformGrid(3, min_corner, root_size, masses, positions);  // 8x8x8
        FmmParameters params;
        params.order = 3;
        params.max_leaf_bodies = 1;
        params.max_depth = 3;
        params.softening = 1e-6;
        params.adaptive = false;
        params.near_field_radius = 2;
        params.use_fixed_root = true;
        params.root_min = Position{min_corner, min_corner, min_corner};
        params.root_size = root_size;

        FmmBroadcastData data;
        ASSERT_TRUE(buildFmmBroadcastData(masses, positions, params, data));
        int leaf_idx = leafIndexFromCoords(data, 3, 3, 3);
        ASSERT_GE(leaf_idx, 0);
        int count = data.neighbor_offsets[static_cast<size_t>(leaf_idx) + 1u] -
                    data.neighbor_offsets[static_cast<size_t>(leaf_idx)];
        EXPECT_EQ(count, 125);
    }
}

TEST(FMMTest, UniformNearFieldMatchesNeighborP2P) {
    std::vector<double> masses;
    std::vector<Position> positions;
    const double min_corner = -1.0;
    const double root_size = 2.0;
    makeUniformGrid(2, min_corner, root_size, masses, positions);

    FmmParameters params;
    params.order = 3;
    params.max_leaf_bodies = 1;
    params.max_depth = 2;
    params.softening = 1e-6;
    params.adaptive = false;
    params.near_field_radius = 1;
    params.use_fixed_root = true;
    params.root_min = Position{min_corner, min_corner, min_corner};
    params.root_size = root_size;

    FmmTree* tree = nullptr;
    std::vector<Acceleration> acc_total;
    computeAccelerationsFMM(masses, positions, masses, positions, acc_total, 1.0, tree, params);

    std::vector<Acceleration> acc_local;
    std::vector<Acceleration> acc_near;
    evaluateFmmTreeComponents(tree, positions, acc_local, acc_near, 1.0);

    FmmBroadcastData data;
    ASSERT_TRUE(buildFmmBroadcastData(masses, positions, params, data));

    const Position& target = positions[0];
    int dim = 1 << data.leaf_level;
    double cell = root_size / static_cast<double>(dim);
    int ix = static_cast<int>(std::floor((target.x - min_corner) / cell));
    int iy = static_cast<int>(std::floor((target.y - min_corner) / cell));
    int iz = static_cast<int>(std::floor((target.z - min_corner) / cell));
    int leaf_idx = leafIndexFromCoords(data, ix, iy, iz);
    ASSERT_GE(leaf_idx, 0);

    Acceleration p2p = p2pFromNeighbors(data, masses, positions, leaf_idx, target, 1.0, params.softening);
    const auto& near = acc_near[0];
    double dx = near.ax - p2p.ax;
    double dy = near.ay - p2p.ay;
    double dz = near.az - p2p.az;
    double err = std::sqrt(dx * dx + dy * dy + dz * dz);
    EXPECT_LE(err, 1e-10);

    destroyFmmTree(tree);
}

TEST(FMMTest, UniformThetaIsIgnoredInListsAndLocals) {
    std::vector<double> masses;
    std::vector<Position> positions;
    const double min_corner = -1.0;
    const double root_size = 2.0;
    makeUniformGrid(2, min_corner, root_size, masses, positions);

    FmmParameters params_a;
    params_a.order = 3;
    params_a.max_leaf_bodies = 1;
    params_a.max_depth = 2;
    params_a.softening = 1e-6;
    params_a.adaptive = false;
    params_a.near_field_radius = 1;
    params_a.use_fixed_root = true;
    params_a.root_min = Position{min_corner, min_corner, min_corner};
    params_a.root_size = root_size;
    params_a.theta = 0.2;

    FmmParameters params_b = params_a;
    params_b.theta = 0.9;

    FmmBroadcastData data_a;
    FmmBroadcastData data_b;
    ASSERT_TRUE(buildFmmBroadcastData(masses, positions, params_a, data_a));
    ASSERT_TRUE(buildFmmBroadcastData(masses, positions, params_b, data_b));

    EXPECT_EQ(data_a.leaf_level, data_b.leaf_level);
    ASSERT_EQ(data_a.leaf_ix.size(), data_b.leaf_ix.size());
    ASSERT_EQ(data_a.leaf_iy.size(), data_b.leaf_iy.size());
    ASSERT_EQ(data_a.leaf_iz.size(), data_b.leaf_iz.size());
    ASSERT_EQ(data_a.neighbor_offsets.size(), data_b.neighbor_offsets.size());
    ASSERT_EQ(data_a.neighbors.size(), data_b.neighbors.size());
    ASSERT_EQ(data_a.particle_offsets.size(), data_b.particle_offsets.size());
    ASSERT_EQ(data_a.particles.size(), data_b.particles.size());
    for (size_t i = 0; i < data_a.leaf_ix.size(); ++i) {
        EXPECT_EQ(data_a.leaf_ix[i], data_b.leaf_ix[i]);
        EXPECT_EQ(data_a.leaf_iy[i], data_b.leaf_iy[i]);
        EXPECT_EQ(data_a.leaf_iz[i], data_b.leaf_iz[i]);
    }
    for (size_t i = 0; i < data_a.neighbor_offsets.size(); ++i) {
        EXPECT_EQ(data_a.neighbor_offsets[i], data_b.neighbor_offsets[i]);
    }
    for (size_t i = 0; i < data_a.neighbors.size(); ++i) {
        EXPECT_EQ(data_a.neighbors[i], data_b.neighbors[i]);
    }
    for (size_t i = 0; i < data_a.particle_offsets.size(); ++i) {
        EXPECT_EQ(data_a.particle_offsets[i], data_b.particle_offsets[i]);
    }
    for (size_t i = 0; i < data_a.particles.size(); ++i) {
        EXPECT_EQ(data_a.particles[i], data_b.particles[i]);
    }
    ASSERT_EQ(data_a.leaf_local.size(), data_b.leaf_local.size());
    for (size_t i = 0; i < data_a.leaf_local.size(); ++i) {
        EXPECT_DOUBLE_EQ(data_a.leaf_local[i], data_b.leaf_local[i]);
    }
}

TEST(FMMTest, AdaptiveLetExportMonotonicWithTheta) {
    std::vector<double> masses;
    std::vector<Position> positions;
    makeTwoClusters(32, 8.0, masses, positions);

    FmmParameters params;
    params.order = 3;
    params.max_leaf_bodies = 2;
    params.max_depth = -1;
    params.softening = 1e-3;
    params.adaptive = true;
    params.adaptive_theta = 0.7;

    FmmTree* tree = buildFmmTreeDistributed(masses, positions, masses.size(), params);

    Position region_center{8.0, 8.0, 8.0};
    double region_radius = 2.0;

    std::vector<int> keys_strict;
    std::vector<double> coeffs_strict;
    std::vector<int> keys_loose;
    std::vector<double> coeffs_loose;

    exportFmmAdaptiveMultipolesForRegion(tree, region_center, region_radius, 0.2,
                                         keys_strict, coeffs_strict);
    exportFmmAdaptiveMultipolesForRegion(tree, region_center, region_radius, 0.9,
                                         keys_loose, coeffs_loose);

    EXPECT_GE(keys_strict.size(), keys_loose.size());
    EXPECT_GE(coeffs_strict.size(), coeffs_loose.size());

    destroyFmmTree(tree);
}
