#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "fmm.h"

namespace {

double safeNorm(const Acceleration& a) {
    return std::sqrt(a.ax * a.ax + a.ay * a.ay + a.az * a.az);
}

Acceleration directAcceleration(const std::vector<double>& masses,
                                const std::vector<Position>& positions,
                                int target,
                                double G,
                                double softening) {
    Acceleration acc{0.0, 0.0, 0.0};
    const auto& p = positions[static_cast<size_t>(target)];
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

struct Stats {
    double mean_rel_err = 0.0;
    double max_rel_err = 0.0;
    double mean_abs_err = 0.0;
};

Stats compareFmmVsDirect(int n, int order, int leaf, int depth, double box, double softening, int seed) {
    const double G = 1.0;

    std::mt19937 rng(static_cast<uint32_t>(seed));
    std::uniform_real_distribution<double> dist(-box, box);
    std::uniform_real_distribution<double> mass_dist(0.5, 2.0);

    std::vector<double> masses(static_cast<size_t>(n));
    std::vector<Position> positions(static_cast<size_t>(n));

    for (int i = 0; i < n; ++i) {
        masses[static_cast<size_t>(i)] = mass_dist(rng);
        positions[static_cast<size_t>(i)] = Position{dist(rng), dist(rng), dist(rng)};
    }

    FmmParameters params;
    params.order = order;
    params.max_leaf_bodies = leaf;
    params.max_depth = depth;
    params.softening = softening;

    std::vector<Acceleration> a_fmm(static_cast<size_t>(n));
    FmmTree* tree = nullptr;

    auto t0 = std::chrono::high_resolution_clock::now();
    computeAccelerationsFMM(masses, positions, masses, positions, a_fmm, G, tree, params);
    auto t1 = std::chrono::high_resolution_clock::now();

    auto tfmm_ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();

    double rel_sum = 0.0;
    double abs_sum = 0.0;
    double rel_max = 0.0;

    auto t2 = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < n; ++i) {
        Acceleration ref = directAcceleration(masses, positions, i, G, softening);
        const auto& got = a_fmm[static_cast<size_t>(i)];

        double dx = got.ax - ref.ax;
        double dy = got.ay - ref.ay;
        double dz = got.az - ref.az;
        double abs_err = std::sqrt(dx * dx + dy * dy + dz * dz);
        double ref_norm = safeNorm(ref);
        double rel_err = abs_err / (ref_norm + 1e-18);

        abs_sum += abs_err;
        rel_sum += rel_err;
        rel_max = std::max(rel_max, rel_err);
    }
    auto t3 = std::chrono::high_resolution_clock::now();

    auto tdir_ms = std::chrono::duration_cast<std::chrono::milliseconds>(t3 - t2).count();

    Stats s;
    s.mean_rel_err = rel_sum / static_cast<double>(n);
    s.max_rel_err = rel_max;
    s.mean_abs_err = abs_sum / static_cast<double>(n);

    std::cout << "N=" << n
              << " p=" << order
              << " leaf=" << leaf
              << " depth=" << depth
              << " soft=" << std::scientific << softening << std::defaultfloat
              << " seed=" << seed
              << " | runtime: FMM " << tfmm_ms << " ms, direct " << tdir_ms << " ms\n";

    destroyFmmTree(tree);
    return s;
}

int parseIntArg(const std::vector<std::string>& args, const std::string& key, int defaultValue) {
    for (size_t i = 0; i + 1 < args.size(); ++i) {
        if (args[i] == key) {
            return std::stoi(args[i + 1]);
        }
    }
    return defaultValue;
}

double parseDoubleArg(const std::vector<std::string>& args, const std::string& key, double defaultValue) {
    for (size_t i = 0; i + 1 < args.size(); ++i) {
        if (args[i] == key) {
            return std::stod(args[i + 1]);
        }
    }
    return defaultValue;
}

bool hasFlag(const std::vector<std::string>& args, const std::string& flag) {
    return std::find(args.begin(), args.end(), flag) != args.end();
}

void printUsage(const char* argv0) {
    std::cout << "Usage: " << argv0 << " [--n N] [--p P] [--leaf L] [--depth D] [--softening eps] [--box B] [--seed S] [--sweep]\n";
    std::cout << "  Compares direct O(N^2) vs FMM accelerations on random particles.\n";
    std::cout << "  --sweep runs p in {2,4,6,8} (overrides --p).\n";
}

}  // namespace

int main(int argc, char** argv) {
    std::vector<std::string> args;
    args.reserve(static_cast<size_t>(argc));
    for (int i = 0; i < argc; ++i) {
        args.emplace_back(argv[i]);
    }

    if (hasFlag(args, "--help") || hasFlag(args, "-h")) {
        printUsage(argv[0]);
        return 0;
    }

    int n = parseIntArg(args, "--n", 100);
    int p = parseIntArg(args, "--p", 4);
    int leaf = parseIntArg(args, "--leaf", 25);
    int depth = parseIntArg(args, "--depth", -1);
    int seed = parseIntArg(args, "--seed", 42);
    double softening = parseDoubleArg(args, "--softening", 1e-3);
    double box = parseDoubleArg(args, "--box", 1.0);

    std::cout << std::fixed << std::setprecision(6);

    auto runOne = [&](int order) {
        Stats s = compareFmmVsDirect(n, order, leaf, depth, box, softening, seed);
        std::cout << "  mean |a_fmm-a_dir| / |a_dir| = " << std::scientific << s.mean_rel_err
                  << ", max = " << s.max_rel_err
                  << ", mean abs = " << s.mean_abs_err << std::defaultfloat << "\n";
        return s;
    };

    if (hasFlag(args, "--sweep")) {
        for (int order : {2, 4, 6, 8}) {
            runOne(order);
        }
        return 0;
    }

    runOne(p);
    return 0;
}
