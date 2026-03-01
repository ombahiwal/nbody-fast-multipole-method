#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>
#include <vector>

#include "fmm.h"

namespace {

std::vector<Position> makePositions(int n, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> dist(-0.9, 0.9);
    std::vector<Position> pos(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        pos[static_cast<size_t>(i)] = Position{dist(rng), dist(rng), dist(rng)};
    }
    return pos;
}

std::vector<double> makeMasses(int n, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> m(0.5, 2.0);
    std::vector<double> masses(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        masses[static_cast<size_t>(i)] = m(rng);
    }
    return masses;
}

void movePositions(std::vector<Position>& pos, int step) {
    const double t = static_cast<double>(step);
    for (size_t i = 0; i < pos.size(); ++i) {
        double id = static_cast<double>(i);
        pos[i].x += 0.004 * std::sin(0.017 * id + 0.11 * t);
        pos[i].y += 0.004 * std::cos(0.013 * id + 0.09 * t);
        pos[i].z += 0.004 * std::sin(0.019 * id + 0.07 * t);
        pos[i].x = std::max(-0.98, std::min(0.98, pos[i].x));
        pos[i].y = std::max(-0.98, std::min(0.98, pos[i].y));
        pos[i].z = std::max(-0.98, std::min(0.98, pos[i].z));
    }
}

double runCase(const std::vector<double>& masses,
               const std::vector<Position>& initial,
               int steps,
               const FmmParameters& params,
               bool forceRebuild) {
    std::vector<Position> positions = initial;
    std::vector<Acceleration> acc;
    FmmTree* tree = nullptr;

    auto t0 = std::chrono::high_resolution_clock::now();
    for (int s = 0; s < steps; ++s) {
        if (forceRebuild) {
            destroyFmmTree(tree);
            tree = nullptr;
        }
        computeAccelerationsFMM(masses, positions, masses, positions, acc, 1.0, tree, params);
        movePositions(positions, s + 1);
    }
    auto t1 = std::chrono::high_resolution_clock::now();

    destroyFmmTree(tree);
    std::chrono::duration<double> dt = t1 - t0;
    return dt.count();
}

}  // namespace

int main(int argc, char** argv) {
    int n = 20000;
    int steps = 20;
    if (argc > 1) {
        n = std::atoi(argv[1]);
    }
    if (argc > 2) {
        steps = std::atoi(argv[2]);
    }

    std::vector<double> masses = makeMasses(n, 2026);
    std::vector<Position> initial = makePositions(n, 1337);

    FmmParameters params;
    params.order = 4;
    params.max_leaf_bodies = 100;
    params.max_depth = -1;
    params.adaptive = false;
    params.softening = 1e-6;
    params.near_field_radius = 1;
    params.use_fixed_root = true;
    params.root_min = Position{-1.0, -1.0, -1.0};
    params.root_size = 2.0;

    (void)runCase(masses, initial, 2, params, false);  // Warmup.

    double t_rebuild = runCase(masses, initial, steps, params, true);
    double t_reuse = runCase(masses, initial, steps, params, false);
    double speedup = (t_reuse > 0.0) ? (t_rebuild / t_reuse) : 0.0;

    std::cout << "N=" << n << " steps=" << steps << "\n";
    std::cout << "forced_rebuild_s=" << t_rebuild << "\n";
    std::cout << "reuse_s=" << t_reuse << "\n";
    std::cout << "speedup=" << speedup << "\n";
    return 0;
}

