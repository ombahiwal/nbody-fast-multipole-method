#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "barnes_hut.h"
#include "io.h"
#include "fmm.h"

namespace {
bool g_adaptive = false;
double g_adaptive_theta = 0.5;
int g_adaptive_task_depth = -1;
bool g_bh_compare = false;

double safeNorm(const Acceleration& a) {
    return std::sqrt(a.ax * a.ax + a.ay * a.ay + a.az * a.az);
}
    
    bool readCSVMinimal(const std::string& filename,
                        std::vector<double>& masses,
                        std::vector<Position>& positions,
                        int max_bodies) {
        std::ifstream file(filename);
        if (!file.is_open()) {
            std::cerr << "error opening csv file: " << filename << "\n";
            return false;
        }
    
        std::string line;
        if (!std::getline(file, line)) {
            std::cerr << "empty file or error reading csv: " << filename << "\n";
            return false;
        }
    
        std::istringstream headerStream(line);
        std::vector<std::string> headers;
        {
            std::string h;
            while (std::getline(headerStream, h, ',')) {
                headers.push_back(h);
            }
        }
    
        std::unordered_map<std::string, int> headerMap;
        for (size_t i = 0; i < headers.size(); i++) {
            headerMap[headers[i]] = static_cast<int>(i);
        }
    
        std::vector<std::string> required = {"mass", "pos_x", "pos_y", "pos_z"};
        for (const auto& r : required) {
            if (headerMap.find(r) == headerMap.end()) {
                std::cerr << "missing required header: " << r << "\n";
                return false;
            }
        }
    
        masses.clear();
        positions.clear();
    
        int count = 0;
        while (std::getline(file, line)) {
            if (line.empty()) {
                continue;
            }
            std::istringstream iss(line);
            std::vector<std::string> tokens;
            std::string token;
            while (std::getline(iss, token, ',')) {
                tokens.push_back(token);
            }
            if (tokens.size() < 6) {
                continue;
            }
            try {
                double m = std::stod(tokens.at(headerMap.at("mass")));
                double x = std::stod(tokens.at(headerMap.at("pos_x")));
                double y = std::stod(tokens.at(headerMap.at("pos_y")));
                double z = std::stod(tokens.at(headerMap.at("pos_z")));
                masses.push_back(m);
                positions.push_back({x, y, z});
                ++count;
                if (max_bodies > 0 && count >= max_bodies) {
                    break;
                }
            } catch (...) {
                continue;
            }
        }
        return true;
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

struct MethodStats {
    Stats fmm;
    Stats bh;
    long fmm_ms = 0;
    long bh_ms = 0;
    long direct_ms = 0;
};

struct MultiIndex {
    int x;
    int y;
    int z;
    int order;
};

std::vector<MultiIndex> buildMultiIndices(int max_order) {
    std::vector<MultiIndex> indices;
    for (int n = 0; n <= max_order; ++n) {
        for (int x = 0; x <= n; ++x) {
            for (int y = 0; y <= (n - x); ++y) {
                int z = n - x - y;
                indices.push_back({x, y, z, n});
            }
        }
    }
    return indices;
}

std::vector<int> buildIndexMap(int max_order, const std::vector<MultiIndex>& indices) {
    int dim = max_order + 1;
    std::vector<int> map(dim * dim * dim, -1);
    for (size_t i = 0; i < indices.size(); ++i) {
        const auto& mi = indices[i];
        map[(mi.x * dim + mi.y) * dim + mi.z] = static_cast<int>(i);
    }
    return map;
}

int indexOf(const std::vector<int>& map, int max_order, int x, int y, int z) {
    int dim = max_order + 1;
    return map[(x * dim + y) * dim + z];
}

int gridIndex(int level, int ix, int iy, int iz) {
    int dim = 1 << level;
    return (ix * dim + iy) * dim + iz;
}

int coordToIndex(double coord, double min_coord, double root_size, int dim) {
    double u = (coord - min_coord) / root_size;
    if (u < 0.0) {
        u = 0.0;
    }
    if (u >= 1.0) {
        u = std::nextafter(1.0, 0.0);
    }
    int idx = static_cast<int>(u * static_cast<double>(dim));
    if (idx < 0) {
        idx = 0;
    }
    if (idx >= dim) {
        idx = dim - 1;
    }
    return idx;
}

double factorial(int n) {
    double f = 1.0;
    for (int i = 2; i <= n; ++i) {
        f *= static_cast<double>(i);
    }
    return f;
}

double evalKernel(double x, double y, double z, double soft) {
    double r2 = x * x + y * y + z * z + soft * soft;
    return 1.0 / std::sqrt(r2);
}

constexpr double kPi = 3.14159265358979323846;

double assocLegendre(int l, int m, double x) {
    if (m < 0 || m > l) {
        return 0.0;
    }
    double pmm = 1.0;
    if (m > 0) {
        double somx2 = std::sqrt(std::max(0.0, 1.0 - x * x));
        double fact = 1.0;
        for (int i = 1; i <= m; ++i) {
            pmm *= -(fact) * somx2;
            fact += 2.0;
        }
    }
    if (l == m) {
        return pmm;
    }
    double pmmp1 = x * (2.0 * m + 1.0) * pmm;
    if (l == m + 1) {
        return pmmp1;
    }
    double pll = 0.0;
    for (int ll = m + 2; ll <= l; ++ll) {
        pll = ((2.0 * ll - 1.0) * x * pmmp1 - (ll + m - 1.0) * pmm) /
              static_cast<double>(ll - m);
        pmm = pmmp1;
        pmmp1 = pll;
    }
    return pll;
}

std::complex<double> sphericalYlm(int l,
                                  int m,
                                  double theta,
                                  double phi,
                                  const std::vector<double>& fact) {
    double x = std::cos(theta);
    double plm = assocLegendre(l, m, x);
    double num = fact[static_cast<size_t>(l - m)];
    double den = fact[static_cast<size_t>(l + m)];
    double k = std::sqrt((2.0 * l + 1.0) / (4.0 * kPi) * (num / den));
    std::complex<double> phase = std::polar(1.0, static_cast<double>(m) * phi);
    return k * plm * phase;
}

double numericDerivative(int gx, int gy, int gz, double x, double y, double z, double soft, double h) {
    if (gx == 0 && gy == 0 && gz == 0) {
        return evalKernel(x, y, z, soft);
    }
    if (gx > 0) {
        double fp = numericDerivative(gx - 1, gy, gz, x + h, y, z, soft, h);
        double fm = numericDerivative(gx - 1, gy, gz, x - h, y, z, soft, h);
        return (fp - fm) / (2.0 * h);
    }
    if (gy > 0) {
        double fp = numericDerivative(gx, gy - 1, gz, x, y + h, z, soft, h);
        double fm = numericDerivative(gx, gy - 1, gz, x, y - h, z, soft, h);
        return (fp - fm) / (2.0 * h);
    }
    double fp = numericDerivative(gx, gy, gz - 1, x, y, z + h, soft, h);
    double fm = numericDerivative(gx, gy, gz - 1, x, y, z - h, soft, h);
    return (fp - fm) / (2.0 * h);
}

Stats compareFmmVsDirect(int n, int order, int leaf, int depth, int near_radius, double box, double softening, int seed, double theta) {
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
    params.near_field_radius = near_radius;
    params.softening = softening;
    params.adaptive = g_adaptive;
    params.adaptive_theta = g_adaptive_theta;
    params.adaptive_task_depth = g_adaptive_task_depth;

    std::vector<Acceleration> a_fmm(static_cast<size_t>(n));
    FmmTree* tree = nullptr;

    auto t0 = std::chrono::high_resolution_clock::now();
    computeAccelerationsFMM(masses, positions, masses, positions, a_fmm, G, tree, params);
    auto t1 = std::chrono::high_resolution_clock::now();

    auto tfmm_ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();

    double rel_sum = 0.0;
    double abs_sum = 0.0;
    double rel_max = 0.0;

    std::vector<Acceleration> a_bh;
    OctreeNode* root = nullptr;
    long tbh_ms = 0;
    double rel_sum_bh = 0.0;
    double abs_sum_bh = 0.0;
    double rel_max_bh = 0.0;
    if (g_bh_compare) {
        a_bh.assign(static_cast<size_t>(n), Acceleration{0.0, 0.0, 0.0});
        auto tbh0 = std::chrono::high_resolution_clock::now();
        computeAccelerations(masses, positions, masses, positions, a_bh, G, theta, softening, root, nullptr);
        auto tbh1 = std::chrono::high_resolution_clock::now();
        tbh_ms = std::chrono::duration_cast<std::chrono::milliseconds>(tbh1 - tbh0).count();
    }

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

        if (g_bh_compare) {
            const auto& got_bh = a_bh[static_cast<size_t>(i)];
            double dbx = got_bh.ax - ref.ax;
            double dby = got_bh.ay - ref.ay;
            double dbz = got_bh.az - ref.az;
            double abs_err_bh = std::sqrt(dbx * dbx + dby * dby + dbz * dbz);
            double rel_err_bh = abs_err_bh / (ref_norm + 1e-18);
            abs_sum_bh += abs_err_bh;
            rel_sum_bh += rel_err_bh;
            rel_max_bh = std::max(rel_max_bh, rel_err_bh);
        }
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
              << " | runtime: FMM " << tfmm_ms << " ms";
    if (g_bh_compare) {
        std::cout << ", BH " << tbh_ms << " ms";
    }
    std::cout << ", direct " << tdir_ms << " ms\n";

    if (g_bh_compare) {
        double mean_rel_bh = rel_sum_bh / static_cast<double>(n);
        double mean_abs_bh = abs_sum_bh / static_cast<double>(n);
        std::cout << "  BH : mean |a_bh-a_dir| / |a_dir| = " << std::scientific << mean_rel_bh
                  << ", max = " << rel_max_bh
                  << ", mean abs = " << mean_abs_bh
                  << std::defaultfloat << "\n";
    }

    destroyFmmTree(tree);
    delete root;
    return s;
}

void leafLocalCheck(int n,
                    int order,
                    int leaf,
                    int depth,
                    int near_radius,
                    double box,
                    double softening,
                    int seed,
                    int sample_leaves,
                    int top_k) {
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
    params.near_field_radius = near_radius;
    params.softening = softening;

    FmmBroadcastData data;
    if (!buildFmmBroadcastData(masses, positions, params, data)) {
        std::cerr << "leaf-local-check: failed to build broadcast data\n";
        return;
    }

    int p = data.order;
    int ncoeff = (p + 1) * (p + 2) * (p + 3) / 6;
    int leaf_level = data.leaf_level;
    int dim = 1 << leaf_level;

    std::vector<MultiIndex> multi = buildMultiIndices(p);
    std::vector<MultiIndex> multi2 = buildMultiIndices(2 * p);
    std::vector<int> map2 = buildIndexMap(2 * p, multi2);

    std::unordered_map<int, int> leaf_map;
    leaf_map.reserve(data.leaf_ix.size());
    for (size_t i = 0; i < data.leaf_ix.size(); ++i) {
        int key = gridIndex(leaf_level, data.leaf_ix[i], data.leaf_iy[i], data.leaf_iz[i]);
        leaf_map[key] = static_cast<int>(i);
    }

    std::vector<int> particle_leaf(masses.size(), -1);
    for (size_t i = 0; i < positions.size(); ++i) {
        int ix = coordToIndex(positions[i].x, data.min_corner.x, data.root_size, dim);
        int iy = coordToIndex(positions[i].y, data.min_corner.y, data.root_size, dim);
        int iz = coordToIndex(positions[i].z, data.min_corner.z, data.root_size, dim);
        int key = gridIndex(leaf_level, ix, iy, iz);
        auto it = leaf_map.find(key);
        if (it != leaf_map.end()) {
            particle_leaf[i] = it->second;
        }
    }

    std::vector<int> leaf_indices(static_cast<size_t>(data.leaf_ix.size()));
    for (size_t i = 0; i < leaf_indices.size(); ++i) {
        leaf_indices[i] = static_cast<int>(i);
    }
    std::shuffle(leaf_indices.begin(), leaf_indices.end(), rng);
    if (sample_leaves <= 0 || sample_leaves > static_cast<int>(leaf_indices.size())) {
        sample_leaves = std::min(5, static_cast<int>(leaf_indices.size()));
    }
    leaf_indices.resize(static_cast<size_t>(sample_leaves));

    std::vector<char> near_mask(data.leaf_ix.size(), 0);
    std::vector<double> direct_local(static_cast<size_t>(ncoeff), 0.0);

    int idx_x = -1;
    int idx_y = -1;
    int idx_z = -1;
    for (int i = 0; i < ncoeff; ++i) {
        const auto& mi = multi[static_cast<size_t>(i)];
        if (mi.x == 1 && mi.y == 0 && mi.z == 0) idx_x = i;
        if (mi.x == 0 && mi.y == 1 && mi.z == 0) idx_y = i;
        if (mi.x == 0 && mi.y == 0 && mi.z == 1) idx_z = i;
    }

    std::cout << "LEAF-LOCAL CHECK: n=" << n << " p=" << p
              << " leaf=" << leaf << " depth=" << depth
              << " sample_leaves=" << sample_leaves << "\n";

    for (int leaf_idx : leaf_indices) {
        std::fill(near_mask.begin(), near_mask.end(), 0);
        int neigh_start = data.neighbor_offsets[static_cast<size_t>(leaf_idx)];
        int neigh_end = data.neighbor_offsets[static_cast<size_t>(leaf_idx) + 1u];
        for (int ni = neigh_start; ni < neigh_end; ++ni) {
            int nleaf = data.neighbors[static_cast<size_t>(ni)];
            if (nleaf >= 0 && nleaf < static_cast<int>(near_mask.size())) {
                near_mask[static_cast<size_t>(nleaf)] = 1;
            }
        }

        std::fill(direct_local.begin(), direct_local.end(), 0.0);
        double cx = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u];
        double cy = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u + 1u];
        double cz = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u + 2u];

        for (size_t j = 0; j < masses.size(); ++j) {
            int src_leaf = particle_leaf[j];
            if (src_leaf >= 0 && near_mask[static_cast<size_t>(src_leaf)]) {
                continue;
            }
            double dx = cx - positions[j].x;
            double dy = cy - positions[j].y;
            double dz = cz - positions[j].z;
            std::vector<double> series = computeKernelSeriesPublic(dx, dy, dz, softening, p);
            double m = masses[j];
            for (int beta_idx = 0; beta_idx < ncoeff; ++beta_idx) {
                const auto& beta = multi[static_cast<size_t>(beta_idx)];
                int gamma_idx = indexOf(map2, 2 * p, beta.x, beta.y, beta.z);
                direct_local[static_cast<size_t>(beta_idx)] += m * series[static_cast<size_t>(gamma_idx)];
            }
        }
        for (int beta_idx = 0; beta_idx < ncoeff; ++beta_idx) {
            if (multi[static_cast<size_t>(beta_idx)].order % 2 != 0) {
                direct_local[static_cast<size_t>(beta_idx)] *= -1.0;
            }
        }

        const double* fmm_local = data.leaf_local.data() +
            static_cast<size_t>(leaf_idx) * static_cast<size_t>(ncoeff);

        double rel_sum = 0.0;
        double rel_max = 0.0;
        double rel_sum_scaled = 0.0;
        double rel_max_scaled = 0.0;
        std::vector<std::pair<double, int>> rel_rank;
        if (top_k > 0) {
            rel_rank.reserve(static_cast<size_t>(ncoeff));
        }
        for (int beta_idx = 0; beta_idx < ncoeff; ++beta_idx) {
            double ref = direct_local[static_cast<size_t>(beta_idx)];
            double got = fmm_local[beta_idx];
            double err = std::abs(got - ref);
            double rel = err / (std::abs(ref) + 1e-18);
            rel_sum += rel;
            rel_max = std::max(rel_max, rel);
            if (top_k > 0) {
                rel_rank.emplace_back(rel, beta_idx);
            }

            const auto& beta = multi[static_cast<size_t>(beta_idx)];
            double beta_fact = factorial(beta.x) * factorial(beta.y) * factorial(beta.z);
            double ref_scaled = ref * beta_fact;
            double err_scaled = std::abs(got - ref_scaled);
            double rel_scaled = err_scaled / (std::abs(ref_scaled) + 1e-18);
            rel_sum_scaled += rel_scaled;
            rel_max_scaled = std::max(rel_max_scaled, rel_scaled);
        }
        double mean_rel = rel_sum / static_cast<double>(ncoeff);
        double mean_rel_scaled = rel_sum_scaled / static_cast<double>(ncoeff);
        double l0_ref = direct_local[0];
        double l0_got = fmm_local[0];
        double l0_rel = std::abs(l0_got - l0_ref) / (std::abs(l0_ref) + 1e-18);
        double l1_rel = 0.0;
        int l1_count = 0;
        if (idx_x >= 0) {
            double ref = direct_local[static_cast<size_t>(idx_x)];
            double got = fmm_local[idx_x];
            l1_rel += std::abs(got - ref) / (std::abs(ref) + 1e-18);
            ++l1_count;
        }
        if (idx_y >= 0) {
            double ref = direct_local[static_cast<size_t>(idx_y)];
            double got = fmm_local[idx_y];
            l1_rel += std::abs(got - ref) / (std::abs(ref) + 1e-18);
            ++l1_count;
        }
        if (idx_z >= 0) {
            double ref = direct_local[static_cast<size_t>(idx_z)];
            double got = fmm_local[idx_z];
            l1_rel += std::abs(got - ref) / (std::abs(ref) + 1e-18);
            ++l1_count;
        }
        if (l1_count > 0) {
            l1_rel /= static_cast<double>(l1_count);
        }
        std::cout << "  leaf=" << leaf_idx
                  << " L0_rel=" << std::scientific << l0_rel
                  << " L1_rel=" << l1_rel
                  << " mean_rel=" << mean_rel
                  << " max_rel=" << rel_max
                  << " mean_rel_scaled=" << mean_rel_scaled
                  << " max_rel_scaled=" << rel_max_scaled
                  << std::defaultfloat << "\n";
        if (top_k > 0 && !rel_rank.empty()) {
            std::partial_sort(rel_rank.begin(),
                              rel_rank.begin() + std::min(top_k, static_cast<int>(rel_rank.size())),
                              rel_rank.end(),
                              [](const auto& a, const auto& b) { return a.first > b.first; });
            int count = std::min(top_k, static_cast<int>(rel_rank.size()));
            std::cout << "    top_rel: ";
            for (int k = 0; k < count; ++k) {
                int idx = rel_rank[static_cast<size_t>(k)].second;
                const auto& mi = multi[static_cast<size_t>(idx)];
                std::cout << "(" << mi.x << "," << mi.y << "," << mi.z << ")"
                          << " rel=" << std::scientific << rel_rank[static_cast<size_t>(k)].first
                          << (k + 1 == count ? "" : ", ");
            }
            std::cout << std::defaultfloat << "\n";
        }
    }
}

void localSignCheck(int n,
                    int order,
                    int leaf,
                    int depth,
                    int near_radius,
                    double box,
                    double softening,
                    int seed,
                    int sample_leaves) {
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
    params.near_field_radius = near_radius;
    params.softening = softening;

    FmmBroadcastData data;
    if (!buildFmmBroadcastData(masses, positions, params, data)) {
        std::cerr << "local-sign-check: failed to build broadcast data\n";
        return;
    }

    int p = data.order;
    int ncoeff = (p + 1) * (p + 2) * (p + 3) / 6;
    int leaf_level = data.leaf_level;
    int dim = 1 << leaf_level;

    std::vector<MultiIndex> multi = buildMultiIndices(p);
    std::vector<MultiIndex> multi2 = buildMultiIndices(2 * p);
    std::vector<int> map2 = buildIndexMap(2 * p, multi2);

    std::unordered_map<int, int> leaf_map;
    leaf_map.reserve(data.leaf_ix.size());
    for (size_t i = 0; i < data.leaf_ix.size(); ++i) {
        int key = gridIndex(leaf_level, data.leaf_ix[i], data.leaf_iy[i], data.leaf_iz[i]);
        leaf_map[key] = static_cast<int>(i);
    }

    std::vector<int> particle_leaf(masses.size(), -1);
    for (size_t i = 0; i < positions.size(); ++i) {
        int ix = coordToIndex(positions[i].x, data.min_corner.x, data.root_size, dim);
        int iy = coordToIndex(positions[i].y, data.min_corner.y, data.root_size, dim);
        int iz = coordToIndex(positions[i].z, data.min_corner.z, data.root_size, dim);
        int key = gridIndex(leaf_level, ix, iy, iz);
        auto it = leaf_map.find(key);
        if (it != leaf_map.end()) {
            particle_leaf[i] = it->second;
        }
    }

    std::vector<int> leaf_indices(static_cast<size_t>(data.leaf_ix.size()));
    for (size_t i = 0; i < leaf_indices.size(); ++i) {
        leaf_indices[i] = static_cast<int>(i);
    }
    std::shuffle(leaf_indices.begin(), leaf_indices.end(), rng);
    if (sample_leaves <= 0 || sample_leaves > static_cast<int>(leaf_indices.size())) {
        sample_leaves = std::min(5, static_cast<int>(leaf_indices.size()));
    }
    leaf_indices.resize(static_cast<size_t>(sample_leaves));

    std::vector<char> near_mask(data.leaf_ix.size(), 0);
    std::vector<double> direct_local(static_cast<size_t>(ncoeff), 0.0);

    std::cout << "LOCAL SIGN CHECK: n=" << n << " p=" << p
              << " leaf=" << leaf << " depth=" << depth
              << " sample_leaves=" << sample_leaves << "\n";

    for (int leaf_idx : leaf_indices) {
        std::fill(near_mask.begin(), near_mask.end(), 0);
        int neigh_start = data.neighbor_offsets[static_cast<size_t>(leaf_idx)];
        int neigh_end = data.neighbor_offsets[static_cast<size_t>(leaf_idx) + 1u];
        for (int ni = neigh_start; ni < neigh_end; ++ni) {
            int nleaf = data.neighbors[static_cast<size_t>(ni)];
            if (nleaf >= 0 && nleaf < static_cast<int>(near_mask.size())) {
                near_mask[static_cast<size_t>(nleaf)] = 1;
            }
        }

        std::fill(direct_local.begin(), direct_local.end(), 0.0);
        double cx = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u];
        double cy = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u + 1u];
        double cz = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u + 2u];

        for (size_t j = 0; j < masses.size(); ++j) {
            int src_leaf = particle_leaf[j];
            if (src_leaf >= 0 && near_mask[static_cast<size_t>(src_leaf)]) {
                continue;
            }
            double dx = cx - positions[j].x;
            double dy = cy - positions[j].y;
            double dz = cz - positions[j].z;
            std::vector<double> series = computeKernelSeriesPublic(dx, dy, dz, softening, p);
            double m = masses[j];
            for (int beta_idx = 0; beta_idx < ncoeff; ++beta_idx) {
                const auto& beta = multi[static_cast<size_t>(beta_idx)];
                int gamma_idx = indexOf(map2, 2 * p, beta.x, beta.y, beta.z);
                direct_local[static_cast<size_t>(beta_idx)] += m * series[static_cast<size_t>(gamma_idx)];
            }
        }
        for (int beta_idx = 0; beta_idx < ncoeff; ++beta_idx) {
            if (multi[static_cast<size_t>(beta_idx)].order % 2 != 0) {
                direct_local[static_cast<size_t>(beta_idx)] *= -1.0;
            }
        }

        const double* fmm_local = data.leaf_local.data() +
            static_cast<size_t>(leaf_idx) * static_cast<size_t>(ncoeff);

        int odd_total = 0;
        int odd_mismatch = 0;
        int even_total = 0;
        int even_mismatch = 0;
        double odd_ratio_sum = 0.0;
        double even_ratio_sum = 0.0;
        int odd_ratio_count = 0;
        int even_ratio_count = 0;

        double max_abs_ref = 0.0;
        for (int beta_idx = 0; beta_idx < ncoeff; ++beta_idx) {
            max_abs_ref = std::max(max_abs_ref, std::abs(direct_local[static_cast<size_t>(beta_idx)]));
        }
        double ref_eps = max_abs_ref * 1e-6;
        for (int beta_idx = 0; beta_idx < ncoeff; ++beta_idx) {
            double ref = direct_local[static_cast<size_t>(beta_idx)];
            double got = fmm_local[beta_idx];
            if (std::abs(ref) < ref_eps) {
                continue;
            }
            const auto& beta = multi[static_cast<size_t>(beta_idx)];
            bool odd = (beta.order % 2) != 0;
            bool mismatch = (ref * got) < 0.0;
            double ratio = got / ref;
            if (odd) {
                ++odd_total;
                if (mismatch) {
                    ++odd_mismatch;
                }
                odd_ratio_sum += ratio;
                ++odd_ratio_count;
            } else {
                ++even_total;
                if (mismatch) {
                    ++even_mismatch;
                }
                even_ratio_sum += ratio;
                ++even_ratio_count;
            }
        }

        double odd_ratio_mean = odd_ratio_count > 0 ? (odd_ratio_sum / odd_ratio_count) : 0.0;
        double even_ratio_mean = even_ratio_count > 0 ? (even_ratio_sum / even_ratio_count) : 0.0;

        std::cout << "  leaf=" << leaf_idx
                  << " odd_mismatch=" << odd_mismatch << "/" << odd_total
                  << " even_mismatch=" << even_mismatch << "/" << even_total
                  << " odd_ratio_mean=" << std::scientific << odd_ratio_mean
                  << " even_ratio_mean=" << even_ratio_mean
                  << std::defaultfloat << "\n";
    }
}

void m2lSingleCellCheck(int n,
                        int order,
                        double cell_size,
                        double offset_cells,
                        double softening,
                        int seed) {
    std::mt19937 rng(static_cast<uint32_t>(seed));
    std::uniform_real_distribution<double> dist(-0.5 * cell_size, 0.5 * cell_size);
    std::uniform_real_distribution<double> mass_dist(0.5, 2.0);

    std::vector<double> masses(static_cast<size_t>(n));
    std::vector<Position> positions(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        masses[static_cast<size_t>(i)] = mass_dist(rng);
        positions[static_cast<size_t>(i)] = Position{dist(rng), dist(rng), dist(rng)};
    }

    int p = std::max(0, order);
    int ncoeff = static_cast<int>(buildMultiIndices(p).size());
    auto multi = buildMultiIndices(p);
    auto multi2 = buildMultiIndices(2 * p);
    auto map2 = buildIndexMap(2 * p, multi2);

    std::vector<double> multipole(static_cast<size_t>(ncoeff), 0.0);
    for (int i = 0; i < n; ++i) {
        const auto& pos = positions[static_cast<size_t>(i)];
        double dx = pos.x;
        double dy = pos.y;
        double dz = pos.z;
        std::vector<double> pow_x(p + 1, 1.0), pow_y(p + 1, 1.0), pow_z(p + 1, 1.0);
        for (int k = 1; k <= p; ++k) {
            pow_x[k] = pow_x[k - 1] * dx;
            pow_y[k] = pow_y[k - 1] * dy;
            pow_z[k] = pow_z[k - 1] * dz;
        }
        double m = masses[static_cast<size_t>(i)];
        for (int mi_idx = 0; mi_idx < ncoeff; ++mi_idx) {
            const auto& mi = multi[static_cast<size_t>(mi_idx)];
            double denom = factorial(mi.x) * factorial(mi.y) * factorial(mi.z);
            multipole[static_cast<size_t>(mi_idx)] +=
                m * pow_x[mi.x] * pow_y[mi.y] * pow_z[mi.z] / denom;
        }
    }

    double rx = offset_cells * cell_size;
    double ry = 0.0;
    double rz = 0.0;
    std::vector<double> kernel_series = computeKernelSeriesPublic(rx, ry, rz, softening, p);

    std::vector<double> local_m2l(static_cast<size_t>(ncoeff), 0.0);
    for (int beta_idx = 0; beta_idx < ncoeff; ++beta_idx) {
        const auto& beta = multi[static_cast<size_t>(beta_idx)];
        double beta_fact = factorial(beta.x) * factorial(beta.y) * factorial(beta.z);
        for (int alpha_idx = 0; alpha_idx < ncoeff; ++alpha_idx) {
            const auto& alpha = multi[static_cast<size_t>(alpha_idx)];
            int gx = alpha.x + beta.x;
            int gy = alpha.y + beta.y;
            int gz = alpha.z + beta.z;
            if (gx + gy + gz > 2 * p) {
                continue;
            }
            int gamma_idx = indexOf(map2, 2 * p, gx, gy, gz);
            double sign = (alpha.order % 2 == 0) ? 1.0 : -1.0;
            const auto& gamma = multi2[static_cast<size_t>(gamma_idx)];
            double gamma_fact = factorial(gamma.x) * factorial(gamma.y) * factorial(gamma.z);
            double coeff = (beta_fact > 0.0) ? (gamma_fact / beta_fact) : 0.0;
            local_m2l[static_cast<size_t>(beta_idx)] +=
                sign * multipole[static_cast<size_t>(alpha_idx)] * coeff *
                kernel_series[static_cast<size_t>(gamma_idx)];
        }
    }

    std::vector<double> local_direct(static_cast<size_t>(ncoeff), 0.0);
    for (int i = 0; i < n; ++i) {
        double dx = rx - positions[static_cast<size_t>(i)].x;
        double dy = ry - positions[static_cast<size_t>(i)].y;
        double dz = rz - positions[static_cast<size_t>(i)].z;
        std::vector<double> series = computeKernelSeriesPublic(dx, dy, dz, softening, p);
        double m = masses[static_cast<size_t>(i)];
        for (int beta_idx = 0; beta_idx < ncoeff; ++beta_idx) {
            const auto& beta = multi[static_cast<size_t>(beta_idx)];
            int gamma_idx = indexOf(map2, 2 * p, beta.x, beta.y, beta.z);
            local_direct[static_cast<size_t>(beta_idx)] += m * series[static_cast<size_t>(gamma_idx)];
        }
    }
    for (int beta_idx = 0; beta_idx < ncoeff; ++beta_idx) {
        if (multi[static_cast<size_t>(beta_idx)].order % 2 != 0) {
            local_direct[static_cast<size_t>(beta_idx)] *= -1.0;
        }
    }

    double rel_sum = 0.0;
    double rel_max = 0.0;
    for (int beta_idx = 0; beta_idx < ncoeff; ++beta_idx) {
        double ref = local_direct[static_cast<size_t>(beta_idx)];
        double got = local_m2l[static_cast<size_t>(beta_idx)];
        double rel = std::abs(got - ref) / (std::abs(ref) + 1e-18);
        rel_sum += rel;
        rel_max = std::max(rel_max, rel);
    }
    double mean_rel = rel_sum / static_cast<double>(ncoeff);
    std::cout << "M2L SINGLE CELL CHECK: n=" << n
              << " p=" << p
              << " cell=" << cell_size
              << " offset=" << offset_cells
              << " mean_rel=" << std::scientific << mean_rel
              << " max_rel=" << rel_max
              << std::defaultfloat << "\n";
}

void leafCenterPotentialCheck(int n,
                              int order,
                              int leaf,
                              int depth,
                              int near_radius,
                              double box,
                              double softening,
                              int seed,
                              int sample_leaves) {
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
    params.near_field_radius = near_radius;
    params.softening = softening;

    FmmBroadcastData data;
    if (!buildFmmBroadcastData(masses, positions, params, data)) {
        std::cerr << "leaf-center-check: failed to build broadcast data\n";
        return;
    }

    int p = data.order;
    int ncoeff = (p + 1) * (p + 2) * (p + 3) / 6;
    int leaf_level = data.leaf_level;
    int dim = 1 << leaf_level;

    std::unordered_map<int, int> leaf_map;
    leaf_map.reserve(data.leaf_ix.size());
    for (size_t i = 0; i < data.leaf_ix.size(); ++i) {
        int key = gridIndex(leaf_level, data.leaf_ix[i], data.leaf_iy[i], data.leaf_iz[i]);
        leaf_map[key] = static_cast<int>(i);
    }

    std::vector<int> particle_leaf(masses.size(), -1);
    for (size_t i = 0; i < positions.size(); ++i) {
        int ix = coordToIndex(positions[i].x, data.min_corner.x, data.root_size, dim);
        int iy = coordToIndex(positions[i].y, data.min_corner.y, data.root_size, dim);
        int iz = coordToIndex(positions[i].z, data.min_corner.z, data.root_size, dim);
        int key = gridIndex(leaf_level, ix, iy, iz);
        auto it = leaf_map.find(key);
        if (it != leaf_map.end()) {
            particle_leaf[i] = it->second;
        }
    }

    std::vector<int> leaf_indices(static_cast<size_t>(data.leaf_ix.size()));
    for (size_t i = 0; i < leaf_indices.size(); ++i) {
        leaf_indices[i] = static_cast<int>(i);
    }
    std::shuffle(leaf_indices.begin(), leaf_indices.end(), rng);
    if (sample_leaves <= 0 || sample_leaves > static_cast<int>(leaf_indices.size())) {
        sample_leaves = std::min(5, static_cast<int>(leaf_indices.size()));
    }
    leaf_indices.resize(static_cast<size_t>(sample_leaves));

    std::cout << "LEAF-CENTER CHECK: n=" << n << " p=" << p
              << " leaf=" << leaf << " depth=" << depth
              << " near_radius=" << near_radius
              << " sample_leaves=" << sample_leaves << "\n";

    for (int leaf_idx : leaf_indices) {
        int ix0 = data.leaf_ix[static_cast<size_t>(leaf_idx)];
        int iy0 = data.leaf_iy[static_cast<size_t>(leaf_idx)];
        int iz0 = data.leaf_iz[static_cast<size_t>(leaf_idx)];

        std::vector<char> near_mask(data.leaf_ix.size(), 0);
        for (int dx = -near_radius; dx <= near_radius; ++dx) {
            int ix = ix0 + dx;
            if (ix < 0 || ix >= dim) continue;
            for (int dy = -near_radius; dy <= near_radius; ++dy) {
                int iy = iy0 + dy;
                if (iy < 0 || iy >= dim) continue;
                for (int dz = -near_radius; dz <= near_radius; ++dz) {
                    int iz = iz0 + dz;
                    if (iz < 0 || iz >= dim) continue;
                    int key = gridIndex(leaf_level, ix, iy, iz);
                    auto it = leaf_map.find(key);
                    if (it != leaf_map.end()) {
                        near_mask[static_cast<size_t>(it->second)] = 1;
                    }
                }
            }
        }

        double cx = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u];
        double cy = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u + 1u];
        double cz = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u + 2u];

        double phi_near = 0.0;
        double phi_far = 0.0;
        for (size_t j = 0; j < masses.size(); ++j) {
            int src_leaf = particle_leaf[j];
            bool is_near = (src_leaf >= 0 && near_mask[static_cast<size_t>(src_leaf)]);
            double rx = positions[j].x - cx;
            double ry = positions[j].y - cy;
            double rz = positions[j].z - cz;
            double dist2 = rx * rx + ry * ry + rz * rz + softening * softening;
            if (dist2 <= 0.0) {
                continue;
            }
            double inv = 1.0 / std::sqrt(dist2);
            double contrib = masses[j] * inv;
            if (is_near) {
                phi_near += contrib;
            } else {
                phi_far += contrib;
            }
        }

        double l0 = data.leaf_local[static_cast<size_t>(leaf_idx) * static_cast<size_t>(ncoeff)];
        double phi_fmm = l0 + phi_near;
        double phi_direct = phi_near + phi_far;
        double rel_far = std::abs(l0 - phi_far) / (std::abs(phi_far) + 1e-18);
        double rel_total = std::abs(phi_fmm - phi_direct) / (std::abs(phi_direct) + 1e-18);

        std::cout << "  leaf=" << leaf_idx
                  << " L0_rel_far=" << std::scientific << rel_far
                  << " total_rel=" << rel_total
                  << std::defaultfloat << "\n";
    }
}

void farFieldCheck(int n,
                   int order,
                   int leaf,
                   int depth,
                   int near_radius,
                   double box,
                   double softening,
                   int seed,
                   int sample_targets,
                   bool normalize_local) {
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
    params.near_field_radius = near_radius;
    params.softening = softening;

    FmmBroadcastData data;
    if (!buildFmmBroadcastData(masses, positions, params, data)) {
        std::cerr << "far-field-check: failed to build broadcast data\n";
        return;
    }

    int p = data.order;
    int ncoeff = (p + 1) * (p + 2) * (p + 3) / 6;
    int leaf_level = data.leaf_level;
    int dim = 1 << leaf_level;
    double cell_size = data.root_size / static_cast<double>(dim);

    std::vector<MultiIndex> multi = buildMultiIndices(p);

    std::unordered_map<int, int> leaf_map;
    leaf_map.reserve(data.leaf_ix.size());
    for (size_t i = 0; i < data.leaf_ix.size(); ++i) {
        int key = gridIndex(leaf_level, data.leaf_ix[i], data.leaf_iy[i], data.leaf_iz[i]);
        leaf_map[key] = static_cast<int>(i);
    }

    std::vector<int> particle_leaf(masses.size(), -1);
    for (size_t i = 0; i < positions.size(); ++i) {
        int ix = coordToIndex(positions[i].x, data.min_corner.x, data.root_size, dim);
        int iy = coordToIndex(positions[i].y, data.min_corner.y, data.root_size, dim);
        int iz = coordToIndex(positions[i].z, data.min_corner.z, data.root_size, dim);
        int key = gridIndex(leaf_level, ix, iy, iz);
        auto it = leaf_map.find(key);
        if (it != leaf_map.end()) {
            particle_leaf[i] = it->second;
        }
    }

    std::vector<int> targets(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        targets[static_cast<size_t>(i)] = i;
    }
    std::shuffle(targets.begin(), targets.end(), rng);
    if (sample_targets <= 0 || sample_targets > n) {
        sample_targets = std::min(200, n);
    }
    targets.resize(static_cast<size_t>(sample_targets));

    std::vector<char> near_mask(data.leaf_ix.size(), 0);
    std::vector<double> pow_x(p + 1, 1.0);
    std::vector<double> pow_y(p + 1, 1.0);
    std::vector<double> pow_z(p + 1, 1.0);
    std::vector<double> pow_ux(p + 1, 1.0);
    std::vector<double> pow_uy(p + 1, 1.0);
    std::vector<double> pow_uz(p + 1, 1.0);
    std::vector<double> hpow(p + 1, 1.0);
    for (int k = 1; k <= p; ++k) {
        hpow[k] = hpow[k - 1] * cell_size;
    }

    double rel_sum = 0.0;
    double rel_max = 0.0;
    double rel_sum_flip = 0.0;
    double rel_max_flip = 0.0;
    double rel_sum_norm = 0.0;
    double rel_max_norm = 0.0;

    for (int target_idx : targets) {
        int leaf_idx = particle_leaf[static_cast<size_t>(target_idx)];
        if (leaf_idx < 0) {
            continue;
        }
        std::fill(near_mask.begin(), near_mask.end(), 0);
        int neigh_start = data.neighbor_offsets[static_cast<size_t>(leaf_idx)];
        int neigh_end = data.neighbor_offsets[static_cast<size_t>(leaf_idx) + 1u];
        for (int ni = neigh_start; ni < neigh_end; ++ni) {
            int nleaf = data.neighbors[static_cast<size_t>(ni)];
            if (nleaf >= 0 && nleaf < static_cast<int>(near_mask.size())) {
                near_mask[static_cast<size_t>(nleaf)] = 1;
            }
        }

        const auto& pos = positions[static_cast<size_t>(target_idx)];
        double cx = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u];
        double cy = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u + 1u];
        double cz = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u + 2u];
        double dx = cx - pos.x;
        double dy = cy - pos.y;
        double dz = cz - pos.z;
        double dx_flip = -dx;
        double dy_flip = -dy;
        double dz_flip = -dz;

        pow_x[0] = 1.0;
        pow_y[0] = 1.0;
        pow_z[0] = 1.0;
        pow_ux[0] = 1.0;
        pow_uy[0] = 1.0;
        pow_uz[0] = 1.0;
        double ux = dx / cell_size;
        double uy = dy / cell_size;
        double uz = dz / cell_size;
        std::vector<double> pow_xf(p + 1, 1.0);
        std::vector<double> pow_yf(p + 1, 1.0);
        std::vector<double> pow_zf(p + 1, 1.0);
        for (int k = 1; k <= p; ++k) {
            pow_x[k] = pow_x[k - 1] * dx;
            pow_y[k] = pow_y[k - 1] * dy;
            pow_z[k] = pow_z[k - 1] * dz;
            pow_ux[k] = pow_ux[k - 1] * ux;
            pow_uy[k] = pow_uy[k - 1] * uy;
            pow_uz[k] = pow_uz[k - 1] * uz;
            pow_xf[k] = pow_xf[k - 1] * dx_flip;
            pow_yf[k] = pow_yf[k - 1] * dy_flip;
            pow_zf[k] = pow_zf[k - 1] * dz_flip;
        }

        double gx_local = 0.0;
        double gy_local = 0.0;
        double gz_local = 0.0;
        double gx_local_flip = 0.0;
        double gy_local_flip = 0.0;
        double gz_local_flip = 0.0;
        double gx_local_norm = 0.0;
        double gy_local_norm = 0.0;
        double gz_local_norm = 0.0;
        const double* local = data.leaf_local.data() +
            static_cast<size_t>(leaf_idx) * static_cast<size_t>(ncoeff);
        for (int mi_idx = 0; mi_idx < ncoeff; ++mi_idx) {
            const auto& mi = multi[static_cast<size_t>(mi_idx)];
            double coeff = local[mi_idx];
            if (mi.x > 0) {
                gx_local += mi.x * coeff * pow_x[mi.x - 1] * pow_y[mi.y] * pow_z[mi.z];
                gx_local_flip += mi.x * coeff * pow_xf[mi.x - 1] * pow_yf[mi.y] * pow_zf[mi.z];
            }
            if (mi.y > 0) {
                gy_local += mi.y * coeff * pow_x[mi.x] * pow_y[mi.y - 1] * pow_z[mi.z];
                gy_local_flip += mi.y * coeff * pow_xf[mi.x] * pow_yf[mi.y - 1] * pow_zf[mi.z];
            }
            if (mi.z > 0) {
                gz_local += mi.z * coeff * pow_x[mi.x] * pow_y[mi.y] * pow_z[mi.z - 1];
                gz_local_flip += mi.z * coeff * pow_xf[mi.x] * pow_yf[mi.y] * pow_zf[mi.z - 1];
            }

            if (normalize_local) {
                double hscale = hpow[mi.x] * hpow[mi.y] * hpow[mi.z];
                double coeff_norm = coeff * hscale;
                if (mi.x > 0) {
                    gx_local_norm += mi.x * coeff_norm * pow_ux[mi.x - 1] * pow_uy[mi.y] * pow_uz[mi.z];
                }
                if (mi.y > 0) {
                    gy_local_norm += mi.y * coeff_norm * pow_ux[mi.x] * pow_uy[mi.y - 1] * pow_uz[mi.z];
                }
                if (mi.z > 0) {
                    gz_local_norm += mi.z * coeff_norm * pow_ux[mi.x] * pow_uy[mi.y] * pow_uz[mi.z - 1];
                }
            }
        }
        if (normalize_local) {
            double inv_h = 1.0 / cell_size;
            gx_local_norm *= inv_h;
            gy_local_norm *= inv_h;
            gz_local_norm *= inv_h;
        }

        double gx_far = 0.0;
        double gy_far = 0.0;
        double gz_far = 0.0;
        for (size_t j = 0; j < masses.size(); ++j) {
            if (static_cast<int>(j) == target_idx) {
                continue;
            }
            int src_leaf = particle_leaf[j];
            if (src_leaf >= 0 && near_mask[static_cast<size_t>(src_leaf)]) {
                continue;
            }
            double rx = positions[j].x - pos.x;
            double ry = positions[j].y - pos.y;
            double rz = positions[j].z - pos.z;
            double dist2 = rx * rx + ry * ry + rz * rz + softening * softening;
            if (dist2 <= 0.0) {
                continue;
            }
            double inv = 1.0 / std::sqrt(dist2);
            double inv3 = inv * inv * inv;
            double m = masses[j];
            gx_far += m * rx * inv3;
            gy_far += m * ry * inv3;
            gz_far += m * rz * inv3;
        }

        double ax_local = -gx_local;
        double ay_local = -gy_local;
        double az_local = -gz_local;
        double ax_local_flip = -gx_local_flip;
        double ay_local_flip = -gy_local_flip;
        double az_local_flip = -gz_local_flip;
        double dx_err = ax_local - gx_far;
        double dy_err = ay_local - gy_far;
        double dz_err = az_local - gz_far;
        double abs_err = std::sqrt(dx_err * dx_err + dy_err * dy_err + dz_err * dz_err);
        double ref_norm = std::sqrt(gx_far * gx_far + gy_far * gy_far + gz_far * gz_far);
        double rel = abs_err / (ref_norm + 1e-18);
        rel_sum += rel;
        rel_max = std::max(rel_max, rel);
        double dxf = ax_local_flip - gx_far;
        double dyf = ay_local_flip - gy_far;
        double dzf = az_local_flip - gz_far;
        double abs_err_f = std::sqrt(dxf * dxf + dyf * dyf + dzf * dzf);
        double rel_f = abs_err_f / (ref_norm + 1e-18);
        rel_sum_flip += rel_f;
        rel_max_flip = std::max(rel_max_flip, rel_f);

        if (normalize_local) {
            double ax_local_norm = -gx_local_norm;
            double ay_local_norm = -gy_local_norm;
            double az_local_norm = -gz_local_norm;
            double dxn = ax_local_norm - gx_far;
            double dyn = ay_local_norm - gy_far;
            double dzn = az_local_norm - gz_far;
            double abs_err_n = std::sqrt(dxn * dxn + dyn * dyn + dzn * dzn);
            double rel_n = abs_err_n / (ref_norm + 1e-18);
            rel_sum_norm += rel_n;
            rel_max_norm = std::max(rel_max_norm, rel_n);
        }
    }

    double mean_rel = rel_sum / static_cast<double>(targets.size());
    std::cout << "FAR-FIELD CHECK: n=" << n
              << " p=" << p
              << " leaf=" << leaf
              << " depth=" << depth
              << " sample=" << targets.size()
              << " mean_rel=" << std::scientific << mean_rel
              << " max_rel=" << rel_max
              << std::defaultfloat << "\n";
    double mean_rel_flip = rel_sum_flip / static_cast<double>(targets.size());
    std::cout << "  flipped-eval: mean_rel=" << std::scientific << mean_rel_flip
              << " max_rel=" << rel_max_flip
              << std::defaultfloat << "\n";
    if (normalize_local) {
        double mean_rel_norm = rel_sum_norm / static_cast<double>(targets.size());
        std::cout << "  normalized locals: mean_rel=" << std::scientific << mean_rel_norm
                  << " max_rel=" << rel_max_norm
                  << std::defaultfloat << "\n";
    }
}

void shPrototype(int n,
                 int order,
                 int targets,
                 double box,
                 double radius,
                 double softening,
                 int seed) {
    std::mt19937 rng(static_cast<uint32_t>(seed));
    std::uniform_real_distribution<double> dist(-box, box);
    std::uniform_real_distribution<double> mass_dist(0.5, 2.0);
    std::uniform_real_distribution<double> uni01(0.0, 1.0);

    std::vector<double> masses(static_cast<size_t>(n));
    std::vector<Position> positions(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        masses[static_cast<size_t>(i)] = mass_dist(rng);
        positions[static_cast<size_t>(i)] = Position{dist(rng), dist(rng), dist(rng)};
    }
    double soft = softening;
    if (softening != 0.0) {
        std::cout << "SH PROTOTYPE: forcing softening=0 for Laplace expansion consistency (was "
                  << std::scientific << softening << std::defaultfloat << ")\n";
        soft = 0.0;
    }

    int p = std::max(0, order);
    std::vector<double> fact(static_cast<size_t>(2 * p + 1), 1.0);
    for (int i = 2; i <= 2 * p; ++i) {
        fact[static_cast<size_t>(i)] = fact[static_cast<size_t>(i - 1)] * static_cast<double>(i);
    }

    auto multi = buildMultiIndices(p);
    auto multi2 = buildMultiIndices(2 * p);
    auto map2 = buildIndexMap(2 * p, multi2);
    std::vector<double> alpha_fact(static_cast<size_t>(multi.size()), 1.0);
    for (size_t i = 0; i < multi.size(); ++i) {
        alpha_fact[i] = fact[static_cast<size_t>(multi[i].x)] *
                        fact[static_cast<size_t>(multi[i].y)] *
                        fact[static_cast<size_t>(multi[i].z)];
    }

    std::vector<double> cart_multipole(multi.size(), 0.0);
    std::vector<std::vector<std::complex<double>>> sh_multipole(
        static_cast<size_t>(p + 1), std::vector<std::complex<double>>(static_cast<size_t>(p + 1), {0.0, 0.0}));

    auto t0 = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < n; ++i) {
        const auto& pos = positions[static_cast<size_t>(i)];
        double dx = pos.x;
        double dy = pos.y;
        double dz = pos.z;
        std::vector<double> pow_x(p + 1, 1.0), pow_y(p + 1, 1.0), pow_z(p + 1, 1.0);
        for (int k = 1; k <= p; ++k) {
            pow_x[k] = pow_x[k - 1] * dx;
            pow_y[k] = pow_y[k - 1] * dy;
            pow_z[k] = pow_z[k - 1] * dz;
        }
        double m = masses[static_cast<size_t>(i)];
        for (size_t mi_idx = 0; mi_idx < multi.size(); ++mi_idx) {
            const auto& mi = multi[mi_idx];
            cart_multipole[mi_idx] += m * pow_x[mi.x] * pow_y[mi.y] * pow_z[mi.z] /
                                      alpha_fact[mi_idx];
        }
    }
    auto t1 = std::chrono::high_resolution_clock::now();

    auto t2 = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < n; ++i) {
        const auto& pos = positions[static_cast<size_t>(i)];
        double r = std::sqrt(pos.x * pos.x + pos.y * pos.y + pos.z * pos.z);
        if (r <= 0.0) {
            continue;
        }
        double theta = std::acos(pos.z / r);
        double phi = std::atan2(pos.y, pos.x);
        double r_pow = 1.0;
        double m = masses[static_cast<size_t>(i)];
        for (int l = 0; l <= p; ++l) {
            for (int m_idx = 0; m_idx <= l; ++m_idx) {
                std::complex<double> ylm = sphericalYlm(l, m_idx, theta, phi, fact);
                sh_multipole[static_cast<size_t>(l)][static_cast<size_t>(m_idx)] +=
                    m * r_pow * std::conj(ylm);
            }
            r_pow *= r;
        }
    }
    auto t3 = std::chrono::high_resolution_clock::now();

    std::vector<Position> targets_pos(static_cast<size_t>(targets));
    for (int i = 0; i < targets; ++i) {
        double u = uni01(rng);
        double v = uni01(rng);
        double cos_theta = 2.0 * u - 1.0;
        double theta = std::acos(cos_theta);
        double phi = 2.0 * kPi * v;
        double sin_theta = std::sin(theta);
        targets_pos[static_cast<size_t>(i)] = Position{
            radius * sin_theta * std::cos(phi),
            radius * sin_theta * std::sin(phi),
            radius * cos_theta
        };
    }

    double cart_rel_sum = 0.0;
    double cart_rel_max = 0.0;
    double sh_rel_sum = 0.0;
    double sh_rel_max = 0.0;

    std::vector<double> phi_direct(targets_pos.size(), 0.0);
    auto t4 = std::chrono::high_resolution_clock::now();
    for (size_t ti = 0; ti < targets_pos.size(); ++ti) {
        const auto& tpos = targets_pos[ti];
        double phi = 0.0;
        for (int i = 0; i < n; ++i) {
            double rx = positions[static_cast<size_t>(i)].x - tpos.x;
            double ry = positions[static_cast<size_t>(i)].y - tpos.y;
            double rz = positions[static_cast<size_t>(i)].z - tpos.z;
            double dist2 = rx * rx + ry * ry + rz * rz + soft * soft;
            if (dist2 <= 0.0) {
                continue;
            }
            phi += masses[static_cast<size_t>(i)] / std::sqrt(dist2);
        }
        phi_direct[ti] = phi;
    }
    auto t5 = std::chrono::high_resolution_clock::now();

    auto t6 = std::chrono::high_resolution_clock::now();
    for (size_t ti = 0; ti < targets_pos.size(); ++ti) {
        const auto& tpos = targets_pos[ti];
        std::vector<double> series = computeKernelSeriesPublic(tpos.x, tpos.y, tpos.z, soft, p);
        double phi_cart = 0.0;
        for (size_t mi_idx = 0; mi_idx < multi.size(); ++mi_idx) {
            const auto& mi = multi[mi_idx];
            int gamma_idx = indexOf(map2, 2 * p, mi.x, mi.y, mi.z);
            double sign = (mi.order % 2 == 0) ? 1.0 : -1.0;
            phi_cart += sign * cart_multipole[mi_idx] * alpha_fact[mi_idx] *
                        series[static_cast<size_t>(gamma_idx)];
        }
        double ref = std::abs(phi_direct[ti]) + 1e-18;
        double rel_cart = std::abs(phi_cart - phi_direct[ti]) / ref;
        cart_rel_sum += rel_cart;
        cart_rel_max = std::max(cart_rel_max, rel_cart);
    }
    auto t7 = std::chrono::high_resolution_clock::now();

    auto t8 = std::chrono::high_resolution_clock::now();
    for (size_t ti = 0; ti < targets_pos.size(); ++ti) {
        const auto& tpos = targets_pos[ti];
        double r = std::sqrt(tpos.x * tpos.x + tpos.y * tpos.y + tpos.z * tpos.z);
        double theta = std::acos(tpos.z / r);
        double phi = std::atan2(tpos.y, tpos.x);
        double inv_r = 1.0 / r;
        double inv_r_pow = inv_r;
        double phi_sh = 0.0;
        for (int l = 0; l <= p; ++l) {
            std::complex<double> sum_l = sh_multipole[static_cast<size_t>(l)][0] *
                sphericalYlm(l, 0, theta, phi, fact);
            for (int m_idx = 1; m_idx <= l; ++m_idx) {
                std::complex<double> ylm = sphericalYlm(l, m_idx, theta, phi, fact);
                sum_l += 2.0 * std::real(sh_multipole[static_cast<size_t>(l)][static_cast<size_t>(m_idx)] * ylm);
            }
            double factor = 4.0 * kPi / (2.0 * l + 1.0);
            phi_sh += factor * std::real(sum_l) * inv_r_pow;
            inv_r_pow *= inv_r;
        }
        double ref = std::abs(phi_direct[ti]) + 1e-18;
        double rel_sh = std::abs(phi_sh - phi_direct[ti]) / ref;
        sh_rel_sum += rel_sh;
        sh_rel_max = std::max(sh_rel_max, rel_sh);
    }
    auto t9 = std::chrono::high_resolution_clock::now();

    auto cart_build_us = std::chrono::duration_cast<std::chrono::microseconds>(t1 - t0).count();
    auto sh_build_us = std::chrono::duration_cast<std::chrono::microseconds>(t3 - t2).count();
    auto direct_us = std::chrono::duration_cast<std::chrono::microseconds>(t5 - t4).count();
    auto cart_eval_us = std::chrono::duration_cast<std::chrono::microseconds>(t7 - t6).count();
    auto sh_eval_us = std::chrono::duration_cast<std::chrono::microseconds>(t9 - t8).count();

    std::cout << "SH PROTOTYPE: n=" << n << " p=" << p
              << " targets=" << targets
              << " radius=" << radius
              << " soft=" << std::scientific << soft
              << std::defaultfloat << "\n";
    std::cout << "  cart multipole build: " << (cart_build_us / 1000.0) << " ms\n";
    std::cout << "  sh multipole build  : " << (sh_build_us / 1000.0) << " ms\n";
    std::cout << "  direct eval: " << (direct_us / 1000.0) << " ms\n";
    std::cout << "  cart eval  : " << (cart_eval_us / 1000.0) << " ms\n";
    std::cout << "  sh eval    : " << (sh_eval_us / 1000.0) << " ms\n";
    std::cout << "  cart rel err: mean=" << std::scientific
              << (cart_rel_sum / static_cast<double>(targets))
              << " max=" << cart_rel_max << "\n";
    std::cout << "  sh   rel err: mean=" << std::scientific
              << (sh_rel_sum / static_cast<double>(targets))
              << " max=" << sh_rel_max << std::defaultfloat << "\n";
}

Stats compareApproxVsDirect(const std::vector<double>& masses,
                            const std::vector<Position>& positions,
                            const std::vector<Acceleration>& approx,
                            const std::vector<int>& targets,
                            double G,
                            double softening,
                            long& direct_ms) {
    double rel_sum = 0.0;
    double abs_sum = 0.0;
    double rel_max = 0.0;

    auto t0 = std::chrono::high_resolution_clock::now();
    for (int target : targets) {
        Acceleration ref = directAcceleration(masses, positions, target, G, softening);
        const auto& got = approx[static_cast<size_t>(target)];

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
    auto t1 = std::chrono::high_resolution_clock::now();
    direct_ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();

    Stats s;
    if (!targets.empty()) {
        s.mean_rel_err = rel_sum / static_cast<double>(targets.size());
        s.max_rel_err = rel_max;
        s.mean_abs_err = abs_sum / static_cast<double>(targets.size());
    }
    return s;
}

MethodStats compareCsvVsDirect(const std::string& filename,
                               int n,
                               int sample,
                               int order,
                               int leaf,
                               int depth,
                               int near_radius,
                               double theta,
                               double softening,
                               int seed) {
    const double G = 1.48812e-34;

    std::vector<double> masses;
    std::vector<Position> positions;
    std::vector<Velocity> velocities;
    std::vector<std::string> names;
    std::vector<int> orbit_classes;

    if (!readCSV(filename, masses, positions, velocities, names, orbit_classes, n)) {
        throw std::runtime_error("Failed to read CSV: " + filename);
    }

    const int total_n = static_cast<int>(masses.size());
    if (total_n == 0) {
        throw std::runtime_error("No bodies loaded from CSV: " + filename);
    }

    std::vector<int> targets;
    targets.reserve(static_cast<size_t>(total_n));
    for (int i = 0; i < total_n; ++i) {
        targets.push_back(i);
    }

    if (sample > 0 && sample < total_n) {
        std::mt19937 rng(static_cast<uint32_t>(seed));
        std::shuffle(targets.begin(), targets.end(), rng);
        targets.resize(static_cast<size_t>(sample));
    }

    MethodStats out;

    std::vector<Acceleration> a_fmm(static_cast<size_t>(total_n));
    std::vector<Acceleration> a_bh(static_cast<size_t>(total_n));

    FmmParameters params;
    params.order = order;
    params.max_leaf_bodies = leaf;
    params.max_depth = depth;
    params.near_field_radius = near_radius;
    params.softening = softening;

    FmmTree* tree = nullptr;
    auto t0 = std::chrono::high_resolution_clock::now();
    computeAccelerationsFMM(masses, positions, masses, positions, a_fmm, G, tree, params);
    auto t1 = std::chrono::high_resolution_clock::now();
    out.fmm_ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();

    OctreeNode* root = nullptr;
    auto t2 = std::chrono::high_resolution_clock::now();
    computeAccelerations(masses, positions, masses, positions, a_bh, G, theta, softening, root, nullptr);
    auto t3 = std::chrono::high_resolution_clock::now();
    out.bh_ms = std::chrono::duration_cast<std::chrono::milliseconds>(t3 - t2).count();

    long direct_ms = 0;
    out.fmm = compareApproxVsDirect(masses, positions, a_fmm, targets, G, softening, direct_ms);
    out.bh = compareApproxVsDirect(masses, positions, a_bh, targets, G, softening, direct_ms);
    out.direct_ms = direct_ms;

    destroyFmmTree(tree);
    delete root;
    return out;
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

bool hasKey(const std::vector<std::string>& args, const std::string& key) {
    for (size_t i = 0; i + 1 < args.size(); ++i) {
        if (args[i] == key) {
            return true;
        }
    }
    return false;
}

std::string parseStringArg(const std::vector<std::string>& args, const std::string& key, const std::string& def) {
    for (size_t i = 0; i + 1 < args.size(); ++i) {
        if (args[i] == key) {
            return args[i + 1];
        }
    }
    return def;
}

void printUsage(const char* argv0) {
    std::cout << "Usage: " << argv0 << " [--n N] [--p P] [--leaf L] [--depth D] [--near-radius R] [--softening eps] [--box B] [--seed S] [--sweep]\n";
    std::cout << "       " << argv0 << " [random mode] --bh-compare enables BH vs direct comparison (uses --theta).\n";
    std::cout << "       " << argv0 << " --csv FILE [--n N] [--sample M] [--theta T] [--p P] [--leaf L] [--depth D] [--near-radius R] [--softening eps] [--seed S] [--dump N] [--dump-vectors]\n";
    std::cout << "       " << argv0 << " --csv FILE --csv-runtime [--n N] [--p P] [--leaf L] [--depth D] [--near-radius R] [--softening eps] [--seed S] [--bh-runtime]\n";
    std::cout << "       " << argv0 << " --adaptive-m2l-bench [--n N] [--p P] [--leaf L] [--depth D] [--softening eps] [--seed S] [--bench-iters I]\n";
    std::cout << "       " << argv0 << " --kernel-check [--p P] [--softening eps] [--kdx X] [--kdy Y] [--kdz Z] [--kh H]\n";
    std::cout << "       " << argv0 << " --pair-check [--p P] [--leaf L] [--depth D] [--near-radius R] [--softening eps]\n";
    std::cout << "       " << argv0 << " --leaf-only-check [--n N] [--p P] [--leaf L] [--depth D] [--near-radius R] [--softening eps] [--box B]\n";
    std::cout << "       " << argv0 << " --leaf-local-check [--n N] [--p P] [--leaf L] [--depth D] [--near-radius R] [--softening eps] [--box B] [--sample M] [--leaf-local-top K]\n";
    std::cout << "       " << argv0 << " --local-sign-check [--n N] [--p P] [--leaf L] [--depth D] [--near-radius R] [--softening eps] [--box B] [--sample M]\n";
    std::cout << "       " << argv0 << " --leaf-center-check [--n N] [--p P] [--leaf L] [--depth D] [--near-radius R] [--softening eps] [--box B] [--sample M]\n";
    std::cout << "       " << argv0 << " --m2l-cell-check [--n N] [--p P] [--softening eps] [--cell-size C] [--offset-cells O]\n";
    std::cout << "       " << argv0 << " --far-field-check [--n N] [--p P] [--leaf L] [--depth D] [--near-radius R] [--softening eps] [--box B] [--sample M] [--normalize-local]\n";
    std::cout << "       " << argv0 << " --sh-prototype [--n N] [--p P] [--box B] [--sh-radius R] [--sh-targets M] [--softening eps]\n";
    std::cout << "       " << argv0 << " --adaptive enables adaptive FMM tree (if supported).\n";
    std::cout << "       " << argv0 << " --adaptive-theta T sets adaptive MAC threshold.\n";
    std::cout << "       " << argv0 << " --adaptive-task-depth K sets adaptive task depth (-1 = auto).\n";
    std::cout << "  Random mode: compares direct O(N^2) vs FMM accelerations on random particles.\n";
    std::cout << "  CSV mode: compares direct O(N^2) vs FMM and BH on a reduced body count.\n";
    std::cout << "  CSV runtime mode: runs FMM only (no direct/BH) for large N.\n";
    std::cout << "  --bh-runtime: in CSV runtime mode, run Barnes-Hut instead of FMM.\n";
    std::cout << "  --dump N prints N target samples with direct vs approx accelerations (CSV mode only).\n";
    std::cout << "  --dump-vectors prints ax/ay/az for regression checks (CSV mode only).\n";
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

    const bool csv_mode = hasKey(args, "--csv");
    const bool csv_runtime = hasFlag(args, "--csv-runtime");
    const bool kernel_check = hasFlag(args, "--kernel-check");
    const bool pair_check = hasFlag(args, "--pair-check");
    const bool leaf_only_check = hasFlag(args, "--leaf-only-check");
    const bool leaf_local_check = hasFlag(args, "--leaf-local-check");
    const bool m2l_cell_check = hasFlag(args, "--m2l-cell-check");
    const bool far_field_check = hasFlag(args, "--far-field-check");
    const bool normalize_local = hasFlag(args, "--normalize-local");
    const bool local_sign_check = hasFlag(args, "--local-sign-check");
    const bool leaf_center_check = hasFlag(args, "--leaf-center-check");
    const bool sh_prototype = hasFlag(args, "--sh-prototype");
    const bool adaptive_m2l_bench = hasFlag(args, "--adaptive-m2l-bench");
    g_bh_compare = hasFlag(args, "--bh-compare");
    const bool bh_runtime = hasFlag(args, "--bh-runtime");
    g_adaptive = hasFlag(args, "--adaptive");
    std::string csv_file = parseStringArg(args, "--csv", "");

    int n = parseIntArg(args, "--n", csv_mode ? 2000 : 100);
    int p = parseIntArg(args, "--p", 4);
    int leaf = parseIntArg(args, "--leaf", 25);
    int depth = parseIntArg(args, "--depth", -1);
    int near_radius = parseIntArg(args, "--near-radius", 1);
    int seed = parseIntArg(args, "--seed", 42);
    int sample = parseIntArg(args, "--sample", csv_mode ? 500 : 0);
    int dump = parseIntArg(args, "--dump", 0);
    const bool dump_vectors = hasFlag(args, "--dump-vectors");
    double theta = parseDoubleArg(args, "--theta", 0.7);
    g_adaptive_theta = parseDoubleArg(args, "--adaptive-theta", g_adaptive_theta);
    g_adaptive_task_depth = parseIntArg(args, "--adaptive-task-depth", g_adaptive_task_depth);
    double kdx = parseDoubleArg(args, "--kdx", 0.3);
    double kdy = parseDoubleArg(args, "--kdy", 0.2);
    double kdz = parseDoubleArg(args, "--kdz", 0.1);
    double kh = parseDoubleArg(args, "--kh", 1e-4);
    double cell_size = parseDoubleArg(args, "--cell-size", 1.0);
    double offset_cells = parseDoubleArg(args, "--offset-cells", 3.0);
    int leaf_local_top = parseIntArg(args, "--leaf-local-top", 0);
    int sh_targets = parseIntArg(args, "--sh-targets", 200);
    double sh_radius = parseDoubleArg(args, "--sh-radius", 3.0);
    int bench_iters = parseIntArg(args, "--bench-iters", 3);

    double softening;
    if (hasKey(args, "--softening")) {
        softening = parseDoubleArg(args, "--softening", 1e-11);
    } else {
        softening = csv_mode ? 1e-11 : 1e-3;
    }
    double box = parseDoubleArg(args, "--box", 1.0);

    std::cout << std::fixed << std::setprecision(6);

    if (adaptive_m2l_bench) {
        if (bench_iters < 1) {
            bench_iters = 1;
        }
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

        auto run_case = [&](bool shared_cache) {
            FmmParameters params;
            params.order = p;
            params.max_leaf_bodies = leaf;
            params.max_depth = depth;
            params.softening = softening;
            params.adaptive = true;
            params.adaptive_theta = g_adaptive_theta;
            params.adaptive_task_depth = g_adaptive_task_depth;
            params.adaptive_shared_cache = shared_cache;

            FmmTree* tree = buildFmmTreeDistributed(masses, positions, positions.size(), params);
            FmmAdaptiveListStats stats;
            getFmmAdaptiveListStats(tree, &stats);
            std::vector<Acceleration> acc_dummy;
            auto t0 = std::chrono::high_resolution_clock::now();
            for (int i = 0; i < bench_iters; ++i) {
                recomputeFmmLocals(tree);
                if (i == 0) {
                    evaluateFmmTreeAccelerations(tree, positions, acc_dummy, G);
                }
            }
            auto t1 = std::chrono::high_resolution_clock::now();
            destroyFmmTree(tree);
            return std::pair<long long, FmmAdaptiveListStats>{
                std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count(), stats};
        };

        auto shared_res = run_case(true);
        auto no_shared_res = run_case(false);
        const auto& stats = shared_res.second;
        std::cout << "ADAPTIVE_M2L_BENCH n=" << n
                  << " p=" << p
                  << " leaf=" << leaf
                  << " depth=" << depth
                  << " iters=" << bench_iters
                  << " theta=" << g_adaptive_theta
                  << " task_depth=" << g_adaptive_task_depth
                  << " | shared_cache " << shared_res.first << " ms"
                  << " | no_shared_cache " << no_shared_res.first << " ms"
                  << " | leaf_level " << stats.leaf_level
                  << " max_depth_limit " << stats.max_depth_limit
                  << " max_leaf " << stats.max_leaf_occupancy
                  << "\n";
        return 0;
    }

    if (leaf_only_check) {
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
        params.order = p;
        params.max_leaf_bodies = leaf;
        params.max_depth = depth;
        params.softening = softening;
        params.adaptive = g_adaptive;
        params.adaptive_theta = g_adaptive_theta;
        params.adaptive_task_depth = g_adaptive_task_depth;

        // Build tree to get leaf level and bounds.
        FmmTree* tree = nullptr;
        std::vector<Acceleration> acc_fmm(static_cast<size_t>(n));
        computeAccelerationsFMM(masses, positions, masses, positions, acc_fmm, G, tree, params);
        int leaf_level = fmmLeafLevel(tree);
        Position min_corner = fmmMinCorner(tree);
        double root_size = fmmRootSize(tree);
        destroyFmmTree(tree);

        int dim = 1 << leaf_level;
        double cell_size = root_size / static_cast<double>(dim);

        auto coordToIndex = [&](double coord, double min_coord) {
            double u = (coord - min_coord) / root_size;
            if (u < 0.0) u = 0.0;
            if (u >= 1.0) u = std::nextafter(1.0, 0.0);
            int idx = static_cast<int>(u * static_cast<double>(dim));
            if (idx < 0) idx = 0;
            if (idx >= dim) idx = dim - 1;
            return idx;
        };

        int ncoeff = static_cast<int>(buildMultiIndices(p).size());
        int ncoeff2 = static_cast<int>(buildMultiIndices(2 * p).size());

        auto alpha_factorial = buildMultiIndices(p);
        std::vector<double> alpha_fact(static_cast<size_t>(ncoeff), 1.0);
        for (int i = 0; i < ncoeff; ++i) {
            alpha_fact[static_cast<size_t>(i)] = factorial(alpha_factorial[static_cast<size_t>(i)].x) *
                                                factorial(alpha_factorial[static_cast<size_t>(i)].y) *
                                                factorial(alpha_factorial[static_cast<size_t>(i)].z);
        }

        // Leaf data
        std::vector<std::vector<int>> leaf_particles(static_cast<size_t>(dim * dim * dim));
        for (int i = 0; i < n; ++i) {
            const auto& pos = positions[static_cast<size_t>(i)];
            int ix = coordToIndex(pos.x, min_corner.x);
            int iy = coordToIndex(pos.y, min_corner.y);
            int iz = coordToIndex(pos.z, min_corner.z);
            int key = (ix * dim + iy) * dim + iz;
            leaf_particles[static_cast<size_t>(key)].push_back(i);
        }

        // Multipoles per leaf
        std::vector<std::vector<double>> multipoles(static_cast<size_t>(dim * dim * dim),
                                                    std::vector<double>(static_cast<size_t>(ncoeff), 0.0));
        for (int ix = 0; ix < dim; ++ix) {
            for (int iy = 0; iy < dim; ++iy) {
                for (int iz = 0; iz < dim; ++iz) {
                    int key = (ix * dim + iy) * dim + iz;
                    auto& M = multipoles[static_cast<size_t>(key)];
                    double cx = min_corner.x + (ix + 0.5) * cell_size;
                    double cy = min_corner.y + (iy + 0.5) * cell_size;
                    double cz = min_corner.z + (iz + 0.5) * cell_size;
                    for (int body : leaf_particles[static_cast<size_t>(key)]) {
                        const auto& pos = positions[static_cast<size_t>(body)];
                        double dx = pos.x - cx;
                        double dy = pos.y - cy;
                        double dz = pos.z - cz;
                        std::vector<double> pow_x(p + 1, 1.0), pow_y(p + 1, 1.0), pow_z(p + 1, 1.0);
                        for (int k = 1; k <= p; ++k) {
                            pow_x[k] = pow_x[k - 1] * dx;
                            pow_y[k] = pow_y[k - 1] * dy;
                            pow_z[k] = pow_z[k - 1] * dz;
                        }
                        double mass = masses[static_cast<size_t>(body)];
                        auto multi = buildMultiIndices(p);
                        for (int mi_idx = 0; mi_idx < ncoeff; ++mi_idx) {
                            const auto& mi = multi[static_cast<size_t>(mi_idx)];
                            double denom = factorial(mi.x) * factorial(mi.y) * factorial(mi.z);
                            M[static_cast<size_t>(mi_idx)] += mass * pow_x[mi.x] * pow_y[mi.y] * pow_z[mi.z] / denom;
                        }
                    }
                }
            }
        }

        // Local expansions per leaf (leaf-only M2L).
        std::vector<std::vector<double>> locals(static_cast<size_t>(dim * dim * dim),
                                                std::vector<double>(static_cast<size_t>(ncoeff), 0.0));
        auto multi = buildMultiIndices(p);
        auto multi2 = buildMultiIndices(2 * p);
        for (int tx = 0; tx < dim; ++tx) {
            for (int ty = 0; ty < dim; ++ty) {
                for (int tz = 0; tz < dim; ++tz) {
                    int tkey = (tx * dim + ty) * dim + tz;
                    auto& L = locals[static_cast<size_t>(tkey)];
                    for (int sx = 0; sx < dim; ++sx) {
                        for (int sy = 0; sy < dim; ++sy) {
                            for (int sz = 0; sz < dim; ++sz) {
                                int dx = tx - sx;
                                int dy = ty - sy;
                                int dz = tz - sz;
                                if (std::abs(dx) <= 1 && std::abs(dy) <= 1 && std::abs(dz) <= 1) {
                                    continue;
                                }
                                if (std::abs(dx) > 3 || std::abs(dy) > 3 || std::abs(dz) > 3) {
                                    continue;
                                }
                                int skey = (sx * dim + sy) * dim + sz;
                                const auto& M = multipoles[static_cast<size_t>(skey)];
                                if (M[0] == 0.0) {
                                    continue;
                                }
                                auto series = computeKernelSeriesPublic(dx * cell_size, dy * cell_size, dz * cell_size,
                                                                        softening, p);
                                for (int beta_idx = 0; beta_idx < ncoeff; ++beta_idx) {
                                    double sum = 0.0;
                                    const auto& beta = multi[static_cast<size_t>(beta_idx)];
                                    double beta_fact = factorial(beta.x) * factorial(beta.y) * factorial(beta.z);
                                    for (int alpha_idx = 0; alpha_idx < ncoeff; ++alpha_idx) {
                                        const auto& alpha = multi[static_cast<size_t>(alpha_idx)];
                                        int gx = alpha.x + beta.x;
                                        int gy = alpha.y + beta.y;
                                        int gz = alpha.z + beta.z;
                                        int gamma_idx = -1;
                                        // map to index in multi2
                                        for (int i = 0; i < ncoeff2; ++i) {
                                            const auto& gi = multi2[static_cast<size_t>(i)];
                                            if (gi.x == gx && gi.y == gy && gi.z == gz) {
                                                gamma_idx = i;
                                                break;
                                            }
                                        }
                                        if (gamma_idx < 0) continue;
                                        double sign = (alpha.order % 2 == 0) ? 1.0 : -1.0;
                                        const auto& gamma = multi2[static_cast<size_t>(gamma_idx)];
                                        double gamma_fact = factorial(gamma.x) * factorial(gamma.y) * factorial(gamma.z);
                                        double coeff = (beta_fact > 0.0)
                                            ? (gamma_fact / beta_fact)
                                            : 0.0;
                                        sum += sign * M[static_cast<size_t>(alpha_idx)] *
                                               coeff * series[static_cast<size_t>(gamma_idx)];
                                    }
                                    L[static_cast<size_t>(beta_idx)] += sum;
                                }
                            }
                        }
                    }
                }
            }
        }

        // Evaluate acceleration for each target using leaf-only locals + near P2P.
        std::vector<Acceleration> acc_leaf(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) {
            const auto& pos = positions[static_cast<size_t>(i)];
            int ix = coordToIndex(pos.x, min_corner.x);
            int iy = coordToIndex(pos.y, min_corner.y);
            int iz = coordToIndex(pos.z, min_corner.z);
            int key = (ix * dim + iy) * dim + iz;

            double cx = min_corner.x + (ix + 0.5) * cell_size;
            double cy = min_corner.y + (iy + 0.5) * cell_size;
            double cz = min_corner.z + (iz + 0.5) * cell_size;
            double dx = pos.x - cx;
            double dy = pos.y - cy;
            double dz = pos.z - cz;

            std::vector<double> pow_x(p + 1, 1.0), pow_y(p + 1, 1.0), pow_z(p + 1, 1.0);
            for (int k = 1; k <= p; ++k) {
                pow_x[k] = pow_x[k - 1] * dx;
                pow_y[k] = pow_y[k - 1] * dy;
                pow_z[k] = pow_z[k - 1] * dz;
            }

            double gx = 0.0, gy = 0.0, gz = 0.0;
            const auto& L = locals[static_cast<size_t>(key)];
            for (int mi_idx = 0; mi_idx < ncoeff; ++mi_idx) {
                const auto& mi = multi[static_cast<size_t>(mi_idx)];
                double coeff = L[static_cast<size_t>(mi_idx)];
                if (mi.x > 0) {
                    gx += mi.x * coeff * pow_x[mi.x - 1] * pow_y[mi.y] * pow_z[mi.z];
                }
                if (mi.y > 0) {
                    gy += mi.y * coeff * pow_x[mi.x] * pow_y[mi.y - 1] * pow_z[mi.z];
                }
                if (mi.z > 0) {
                    gz += mi.z * coeff * pow_x[mi.x] * pow_y[mi.y] * pow_z[mi.z - 1];
                }
            }

            // near field
            for (int nx = ix - 1; nx <= ix + 1; ++nx) {
                if (nx < 0 || nx >= dim) continue;
                for (int ny = iy - 1; ny <= iy + 1; ++ny) {
                    if (ny < 0 || ny >= dim) continue;
                    for (int nz = iz - 1; nz <= iz + 1; ++nz) {
                        if (nz < 0 || nz >= dim) continue;
                        int nkey = (nx * dim + ny) * dim + nz;
                        for (int body : leaf_particles[static_cast<size_t>(nkey)]) {
                            if (body == i) continue;
                            const auto& src = positions[static_cast<size_t>(body)];
                            double rx = src.x - pos.x;
                            double ry = src.y - pos.y;
                            double rz = src.z - pos.z;
                            double dist2 = rx * rx + ry * ry + rz * rz + softening * softening;
                            if (dist2 <= 0.0) continue;
                            double inv = 1.0 / std::sqrt(dist2);
                            double inv3 = inv * inv * inv;
                            double m = masses[static_cast<size_t>(body)];
                            gx += -m * rx * inv3;
                            gy += -m * ry * inv3;
                            gz += -m * rz * inv3;
                        }
                    }
                }
            }
            acc_leaf[static_cast<size_t>(i)] = Acceleration{-G * gx, -G * gy, -G * gz};
        }

        // Compare to direct
        double rel_sum = 0.0;
        double rel_max = 0.0;
        for (int i = 0; i < n; ++i) {
            Acceleration ref = directAcceleration(masses, positions, i, G, softening);
            const auto& got = acc_leaf[static_cast<size_t>(i)];
            double dx = got.ax - ref.ax;
            double dy = got.ay - ref.ay;
            double dz = got.az - ref.az;
            double abs_err = std::sqrt(dx * dx + dy * dy + dz * dz);
            double ref_norm = safeNorm(ref);
            double rel_err = abs_err / (ref_norm + 1e-18);
            rel_sum += rel_err;
            rel_max = std::max(rel_max, rel_err);
        }
        std::cout << "LEAF-ONLY CHECK: mean_rel=" << std::scientific
                  << (rel_sum / static_cast<double>(n)) << " max_rel=" << rel_max
                  << std::defaultfloat << "\n";
        return 0;
    }

    if (leaf_local_check) {
        leafLocalCheck(n, p, leaf, depth, near_radius, box, softening, seed, sample, leaf_local_top);
        return 0;
    }

    if (local_sign_check) {
        localSignCheck(n, p, leaf, depth, near_radius, box, softening, seed, sample);
        return 0;
    }

    if (leaf_center_check) {
        leafCenterPotentialCheck(n, p, leaf, depth, near_radius, box, softening, seed, sample);
        return 0;
    }

    if (m2l_cell_check) {
        m2lSingleCellCheck(n, p, cell_size, offset_cells, softening, seed);
        return 0;
    }

    if (far_field_check) {
        farFieldCheck(n, p, leaf, depth, near_radius, box, softening, seed, sample, normalize_local);
        return 0;
    }

    if (sh_prototype) {
        shPrototype(n, p, sh_targets, box, sh_radius, softening, seed);
        return 0;
    }

    if (pair_check) {
        const double G = 1.0;
        std::vector<double> masses = {1.0, 1.0};
        std::vector<Position> positions = {
            Position{-0.4, -0.4, -0.4},
            Position{0.4, 0.4, 0.4}
        };
        std::vector<Acceleration> acc_fmm;
        FmmParameters params;
        params.order = p;
        params.max_leaf_bodies = leaf;
        params.max_depth = depth;
        params.softening = softening;

        FmmTree* tree = nullptr;
        computeAccelerationsFMM(masses, positions, masses, positions, acc_fmm, G, tree, params);
        std::vector<Acceleration> acc_local, acc_near;
        evaluateFmmTreeComponents(tree, positions, acc_local, acc_near, G);

        auto norm = [](const Acceleration& a) {
            return std::sqrt(a.ax * a.ax + a.ay * a.ay + a.az * a.az);
        };

        for (int i = 0; i < 2; ++i) {
            Acceleration ref = directAcceleration(masses, positions, i, G, softening);
            std::cout << "PAIR target " << i
                      << " |a_dir|=" << std::scientific << norm(ref)
                      << " |a_fmm|=" << norm(acc_fmm[static_cast<size_t>(i)])
                      << " |a_fmm_local|=" << norm(acc_local[static_cast<size_t>(i)])
                      << " |a_fmm_near|=" << norm(acc_near[static_cast<size_t>(i)])
                      << std::defaultfloat << "\n";
        }
        destroyFmmTree(tree);
        return 0;
    }

    if (kernel_check) {
        auto series = computeKernelSeriesPublic(kdx, kdy, kdz, softening, p);
        auto multi2 = buildMultiIndices(2 * p);
        std::cout << "KERNEL CHECK at (" << kdx << "," << kdy << "," << kdz << "), soft=" << softening
                  << ", p=" << p << ", h=" << kh << "\n";
        std::cout << "idx (gx,gy,gz) series_coeff numeric_coeff rel_err\n";
        for (size_t i = 0; i < multi2.size(); ++i) {
            const auto& mi = multi2[i];
            if (mi.order > 4) {
                continue; // keep it small
            }
            double deriv = numericDerivative(mi.x, mi.y, mi.z, kdx, kdy, kdz, softening, kh);
            double denom = factorial(mi.x) * factorial(mi.y) * factorial(mi.z);
            double coeff = deriv / denom;
            double series_coeff = series[i];
            double rel_err = std::abs(series_coeff - coeff) / (std::abs(coeff) + 1e-18);
            std::cout << i << " (" << mi.x << "," << mi.y << "," << mi.z << ") "
                      << std::scientific << series_coeff << " " << coeff << " " << rel_err
                      << std::defaultfloat << "\n";
        }
        return 0;
    }

    if (csv_runtime) {
        if (csv_file.empty()) {
            std::cerr << "error: --csv-runtime requires a file path via --csv\n";
            return 1;
        }

        std::vector<double> masses;
        std::vector<Position> positions;
        if (!readCSVMinimal(csv_file, masses, positions, n)) {
            std::cerr << "error: failed to read CSV for runtime mode: " << csv_file << "\n";
            return 1;
        }
        if (masses.empty()) {
            std::cerr << "error: no bodies loaded for runtime mode\n";
            return 1;
        }

        FmmParameters params;
        params.order = p;
        params.max_leaf_bodies = leaf;
        params.max_depth = depth;
        params.softening = softening;
        params.near_field_radius = near_radius;
        params.adaptive = g_adaptive;
        params.adaptive_theta = g_adaptive_theta;
        params.adaptive_task_depth = g_adaptive_task_depth;

        const double G = 1.0;
        long long runtime_ms = 0;
        if (bh_runtime) {
            std::vector<Acceleration> a_bh(positions.size());
            OctreeNode* root = nullptr;
            auto t0 = std::chrono::high_resolution_clock::now();
            computeAccelerations(masses, positions, masses, positions, a_bh, G, theta, softening, root, nullptr);
            auto t1 = std::chrono::high_resolution_clock::now();
            runtime_ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();
            delete root;
        } else {
            std::vector<Acceleration> a_fmm(positions.size());
            FmmTree* tree = nullptr;
            auto t0 = std::chrono::high_resolution_clock::now();
            computeAccelerationsFMM(masses, positions, masses, positions, a_fmm, G, tree, params);
            auto t1 = std::chrono::high_resolution_clock::now();
            runtime_ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();
            destroyFmmTree(tree);
        }

        std::cout << "CSV-RUNTIME=" << csv_file
                  << " N=" << masses.size()
                  << " method=" << (bh_runtime ? "bh" : (g_adaptive ? "fmm_adaptive" : "fmm_uniform"))
                  << " p=" << p
                  << " leaf=" << leaf
                  << " depth=" << depth
                  << " near_radius=" << near_radius
                  << " soft=" << std::scientific << softening << std::defaultfloat
                  << " adaptive=" << (g_adaptive ? 1 : 0)
                  << " adaptive_theta=" << g_adaptive_theta
                  << " adaptive_task_depth=" << g_adaptive_task_depth
                  << " | runtime " << runtime_ms << " ms\n";
        return 0;
    }

    if (csv_mode) {
        if (csv_file.empty()) {
            std::cerr << "error: --csv requires a file path\n";
            return 1;
        }

        MethodStats s = compareCsvVsDirect(csv_file, n, sample, p, leaf, depth, near_radius, theta, softening, seed);

        std::cout << "CSV=" << csv_file
                  << " N=" << n
                  << " sample=" << sample
                  << " theta=" << theta
                  << " p=" << p
                  << " leaf=" << leaf
                  << " depth=" << depth
                  << " near_radius=" << near_radius
                  << " soft=" << std::scientific << softening << std::defaultfloat
                  << " adaptive=" << (g_adaptive ? 1 : 0)
                  << " adaptive_theta=" << g_adaptive_theta
                  << " adaptive_task_depth=" << g_adaptive_task_depth
                  << "\n";
        std::cout << "  FMM: mean |a_fmm-a_dir| / |a_dir| = " << std::scientific << s.fmm.mean_rel_err
                  << ", max = " << s.fmm.max_rel_err
                  << ", mean abs = " << s.fmm.mean_abs_err
                  << " | runtime " << s.fmm_ms << " ms\n";
        std::cout << "  BH : mean |a_bh-a_dir| / |a_dir| = " << std::scientific << s.bh.mean_rel_err
                  << ", max = " << s.bh.max_rel_err
                  << ", mean abs = " << s.bh.mean_abs_err
                  << " | runtime " << s.bh_ms << " ms\n";
        std::cout << "  Direct sum (targets) runtime: " << s.direct_ms << " ms\n";

        if (dump > 0) {
            std::vector<double> masses;
            std::vector<Position> positions;
            std::vector<Velocity> velocities;
            std::vector<std::string> names;
            std::vector<int> orbit_classes;
            if (!readCSV(csv_file, masses, positions, velocities, names, orbit_classes, n)) {
                std::cerr << "error: failed to read CSV for dump: " << csv_file << "\n";
                return 1;
            }

            const int total_n = static_cast<int>(masses.size());
            if (total_n == 0) {
                std::cerr << "error: no bodies loaded for dump\n";
                return 1;
            }

            std::vector<int> targets;
            targets.reserve(static_cast<size_t>(total_n));
            for (int i = 0; i < total_n; ++i) {
                targets.push_back(i);
            }
            std::mt19937 rng(static_cast<uint32_t>(seed));
            std::shuffle(targets.begin(), targets.end(), rng);
            if (dump < total_n) {
                targets.resize(static_cast<size_t>(dump));
            }

            std::vector<Acceleration> a_fmm(static_cast<size_t>(total_n));
            std::vector<Acceleration> a_bh(static_cast<size_t>(total_n));
            std::vector<Acceleration> a_fmm_local;
            std::vector<Acceleration> a_fmm_near;
            FmmParameters params;
            params.order = p;
            params.max_leaf_bodies = leaf;
            params.max_depth = depth;
            params.softening = softening;
            params.near_field_radius = near_radius;
            params.adaptive = g_adaptive;
            params.adaptive_theta = g_adaptive_theta;
            params.adaptive_task_depth = g_adaptive_task_depth;

            FmmTree* tree = nullptr;
            computeAccelerationsFMM(masses, positions, masses, positions, a_fmm, 1.48812e-34, tree, params);
            OctreeNode* root = nullptr;
            computeAccelerations(masses, positions, masses, positions, a_bh, 1.48812e-34, theta, softening, root, nullptr);
            evaluateFmmTreeComponents(tree, positions, a_fmm_local, a_fmm_near, 1.48812e-34);

            int leaf_level = fmmLeafLevel(tree);
            double root_size = fmmRootSize(tree);
            Position min_corner = fmmMinCorner(tree);
            int dim = 1 << leaf_level;
            auto coordToIndex = [&](double coord, double min_coord) {
                double u = (coord - min_coord) / root_size;
                if (u < 0.0) u = 0.0;
                if (u >= 1.0) u = std::nextafter(1.0, 0.0);
                int idx = static_cast<int>(u * static_cast<double>(dim));
                if (idx < 0) idx = 0;
                if (idx >= dim) idx = dim - 1;
                return idx;
            };

            std::cout << "SAMPLES (target, |a_dir|, |a_fmm|, |a_bh|, rel_fmm, rel_bh, |a_fmm_local|, |a_fmm_near|, |a_dir_near|, |a_dir_far|)\n";
            if (dump_vectors) {
                std::cout << "SAMPLES_VEC (target ax_dir ay_dir az_dir ax_fmm ay_fmm az_fmm ax_bh ay_bh az_bh)\n";
            }
            for (int target : targets) {
                Acceleration ref = directAcceleration(masses, positions, target, 1.48812e-34, softening);
                const auto& fmm = a_fmm[static_cast<size_t>(target)];
                const auto& bh = a_bh[static_cast<size_t>(target)];
                const auto& fmm_local = a_fmm_local[static_cast<size_t>(target)];
                const auto& fmm_near = a_fmm_near[static_cast<size_t>(target)];
                auto norm = [](const Acceleration& a) {
                    return std::sqrt(a.ax * a.ax + a.ay * a.ay + a.az * a.az);
                };
                double ref_n = norm(ref);
                double fmm_n = norm(fmm);
                double bh_n = norm(bh);
                double fmm_local_n = norm(fmm_local);
                double fmm_near_n = norm(fmm_near);

                // Direct near/far split based on leaf adjacency (uniform grid).
                const auto& target_pos = positions[static_cast<size_t>(target)];
                int tx = coordToIndex(target_pos.x, min_corner.x);
                int ty = coordToIndex(target_pos.y, min_corner.y);
                int tz = coordToIndex(target_pos.z, min_corner.z);
                Acceleration near{0.0, 0.0, 0.0};
                Acceleration far{0.0, 0.0, 0.0};
                for (int j = 0; j < total_n; ++j) {
                    if (j == target) continue;
                    const auto& src_pos = positions[static_cast<size_t>(j)];
                    int sx = coordToIndex(src_pos.x, min_corner.x);
                    int sy = coordToIndex(src_pos.y, min_corner.y);
                    int sz = coordToIndex(src_pos.z, min_corner.z);
                    bool is_near = std::abs(sx - tx) <= 1 && std::abs(sy - ty) <= 1 && std::abs(sz - tz) <= 1;
                    double rx = src_pos.x - target_pos.x;
                    double ry = src_pos.y - target_pos.y;
                    double rz = src_pos.z - target_pos.z;
                    double dist2 = rx * rx + ry * ry + rz * rz + softening * softening;
                    if (dist2 <= 0.0) continue;
                    double inv = 1.0 / std::sqrt(dist2);
                    double inv3 = inv * inv * inv;
                    double m = masses[static_cast<size_t>(j)];
                    Acceleration contrib{1.48812e-34 * m * rx * inv3,
                                         1.48812e-34 * m * ry * inv3,
                                         1.48812e-34 * m * rz * inv3};
                    if (is_near) {
                        near.ax += contrib.ax;
                        near.ay += contrib.ay;
                        near.az += contrib.az;
                    } else {
                        far.ax += contrib.ax;
                        far.ay += contrib.ay;
                        far.az += contrib.az;
                    }
                }
                double near_n = norm(near);
                double far_n = norm(far);
                double fmm_rel = norm(Acceleration{fmm.ax - ref.ax, fmm.ay - ref.ay, fmm.az - ref.az}) / (ref_n + 1e-18);
                double bh_rel = norm(Acceleration{bh.ax - ref.ax, bh.ay - ref.ay, bh.az - ref.az}) / (ref_n + 1e-18);
                std::cout << target << " "
                          << std::scientific << ref_n << " "
                          << fmm_n << " "
                          << bh_n << " "
                          << fmm_rel << " "
                          << bh_rel << " "
                          << fmm_local_n << " "
                          << fmm_near_n << " "
                          << near_n << " "
                          << far_n << std::defaultfloat << "\n";
                if (dump_vectors) {
                    std::cout << target << " "
                              << std::scientific
                              << ref.ax << " " << ref.ay << " " << ref.az << " "
                              << fmm.ax << " " << fmm.ay << " " << fmm.az << " "
                              << bh.ax << " " << bh.ay << " " << bh.az
                              << std::defaultfloat << "\n";
                }
            }

            destroyFmmTree(tree);
            delete root;
        }
        return 0;
    }

    auto runOne = [&](int order) {
        Stats s = compareFmmVsDirect(n, order, leaf, depth, near_radius, box, softening, seed, theta);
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
