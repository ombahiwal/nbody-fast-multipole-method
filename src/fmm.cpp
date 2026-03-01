/**
 * @file fmm.cpp
 * @brief Uniform and adaptive FMM implementation.
 */
#include "fmm.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <deque>
#include <iostream>
#include <limits>
#include <mutex>
#include <new>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include <mpi.h>
#include <omp.h>
#include "logger.h"

namespace fmm_detail {
constexpr double kTiny = 1e-20;
constexpr int kOffsetRadius = 3;
constexpr int kOffsetDim = 2 * kOffsetRadius + 1;
constexpr int kOffsetCount = kOffsetDim * kOffsetDim * kOffsetDim;

int offsetIndex(int dx, int dy, int dz) {
    return (dx + kOffsetRadius) * kOffsetDim * kOffsetDim +
           (dy + kOffsetRadius) * kOffsetDim +
           (dz + kOffsetRadius);
}

struct MultiIndex {
    int x;
    int y;
    int z;
    int order;
};

struct TranslationTerm {
    int beta;
    int diff;
    double coeff;
};

struct M2LTerm {
    int alpha;
    int gamma;
    double coeff;
};

struct M2LCacheKey {
    int level;
    int dx;
    int dy;
    int dz;

    bool operator==(const M2LCacheKey& other) const {
        return level == other.level && dx == other.dx &&
               dy == other.dy && dz == other.dz;
    }
};

struct M2LCacheHash {
    size_t operator()(const M2LCacheKey& key) const {
        size_t h = std::hash<int>{}(key.level);
        h ^= std::hash<int>{}(key.dx + 0x9e3779b9 + (h << 6) + (h >> 2));
        h ^= std::hash<int>{}(key.dy + 0x9e3779b9 + (h << 6) + (h >> 2));
        h ^= std::hash<int>{}(key.dz + 0x9e3779b9 + (h << 6) + (h >> 2));
        return h;
    }
};

template <typename T, std::size_t Alignment>
struct AlignedAllocator {
    using value_type = T;

    AlignedAllocator() noexcept = default;

    template <typename U>
    AlignedAllocator(const AlignedAllocator<U, Alignment>&) noexcept {}

    T* allocate(std::size_t n) {
        if (n == 0) {
            return nullptr;
        }
        void* ptr = ::operator new(n * sizeof(T), std::align_val_t(Alignment));
        return static_cast<T*>(ptr);
    }

    void deallocate(T* p, std::size_t) noexcept {
        ::operator delete(p, std::align_val_t(Alignment));
    }

    template <typename U>
    struct rebind {
        using other = AlignedAllocator<U, Alignment>;
    };
};

template <typename T, std::size_t Alignment, typename U, std::size_t OtherAlignment>
bool operator==(const AlignedAllocator<T, Alignment>&,
                const AlignedAllocator<U, OtherAlignment>&) noexcept {
    return Alignment == OtherAlignment;
}

template <typename T, std::size_t Alignment, typename U, std::size_t OtherAlignment>
bool operator!=(const AlignedAllocator<T, Alignment>& a,
                const AlignedAllocator<U, OtherAlignment>& b) noexcept {
    return !(a == b);
}

template <typename T>
using AlignedVector64 = std::vector<T, AlignedAllocator<T, 64>>;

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

std::vector<std::vector<double>> buildBinom(int max_n) {
    std::vector<std::vector<double>> binom(max_n + 1, std::vector<double>(max_n + 1, 0.0));
    for (int n = 0; n <= max_n; ++n) {
        binom[n][0] = 1.0;
        binom[n][n] = 1.0;
        for (int k = 1; k < n; ++k) {
            binom[n][k] = binom[n - 1][k - 1] + binom[n - 1][k];
        }
    }
    return binom;
}

struct Kernel {
    int p;
    int p2;
    std::vector<MultiIndex> multi;
    std::vector<MultiIndex> multi2;
    std::vector<int> map;
    std::vector<int> map2;
    std::vector<std::vector<double>> binom;
    std::vector<double> alpha_factorial;
    std::vector<std::vector<TranslationTerm>> translate_terms;
    std::vector<std::vector<M2LTerm>> m2l_terms;
    std::vector<double> gamma_factorial;

    explicit Kernel(int order)
        : p(std::max(0, order)),
          p2(2 * std::max(0, order)),
          multi(buildMultiIndices(p)),
          multi2(buildMultiIndices(p2)),
          map(buildIndexMap(p, multi)),
          map2(buildIndexMap(p2, multi2)),
          binom(buildBinom(p2)) {
        buildAlphaFactorials();
        buildGammaFactorials();
        buildTranslateTerms();
        buildM2LTerms();
    }

    int index(int x, int y, int z) const {
        return indexOf(map, p, x, y, z);
    }

    int index2(int x, int y, int z) const {
        return indexOf(map2, p2, x, y, z);
    }

    void buildTranslateTerms() {
        int ncoeff = static_cast<int>(multi.size());
        translate_terms.assign(ncoeff, {});
        for (int alpha_idx = 0; alpha_idx < ncoeff; ++alpha_idx) {
            const auto& alpha = multi[alpha_idx];
            auto& terms = translate_terms[alpha_idx];
            for (int beta_idx = 0; beta_idx < ncoeff; ++beta_idx) {
                const auto& beta = multi[beta_idx];
                if (beta.x > alpha.x || beta.y > alpha.y || beta.z > alpha.z) {
                    continue;
                }
                int dx = alpha.x - beta.x;
                int dy = alpha.y - beta.y;
                int dz = alpha.z - beta.z;
                int diff_idx = index(dx, dy, dz);
                double coeff = binom[alpha.x][beta.x] * binom[alpha.y][beta.y] * binom[alpha.z][beta.z];
                terms.push_back({beta_idx, diff_idx, coeff});
            }
        }
    }

    void buildAlphaFactorials() {
        int ncoeff = static_cast<int>(multi.size());
        alpha_factorial.assign(ncoeff, 1.0);
        for (int idx = 0; idx < ncoeff; ++idx) {
            const auto& mi = multi[idx];
            double fx = 1.0;
            double fy = 1.0;
            double fz = 1.0;
            for (int i = 2; i <= mi.x; ++i) {
                fx *= static_cast<double>(i);
            }
            for (int i = 2; i <= mi.y; ++i) {
                fy *= static_cast<double>(i);
            }
            for (int i = 2; i <= mi.z; ++i) {
                fz *= static_cast<double>(i);
            }
            alpha_factorial[idx] = fx * fy * fz;
        }
    }

    void buildGammaFactorials() {
        int ncoeff = static_cast<int>(multi2.size());
        gamma_factorial.assign(ncoeff, 1.0);
        for (int idx = 0; idx < ncoeff; ++idx) {
            const auto& mi = multi2[idx];
            double fx = 1.0;
            double fy = 1.0;
            double fz = 1.0;
            for (int i = 2; i <= mi.x; ++i) {
                fx *= static_cast<double>(i);
            }
            for (int i = 2; i <= mi.y; ++i) {
                fy *= static_cast<double>(i);
            }
            for (int i = 2; i <= mi.z; ++i) {
                fz *= static_cast<double>(i);
            }
            gamma_factorial[idx] = fx * fy * fz;
        }
    }

    void buildM2LTerms() {
        int ncoeff = static_cast<int>(multi.size());
        m2l_terms.assign(ncoeff, {});
        for (int beta_idx = 0; beta_idx < ncoeff; ++beta_idx) {
            const auto& beta = multi[beta_idx];
            auto& terms = m2l_terms[beta_idx];
            for (int alpha_idx = 0; alpha_idx < ncoeff; ++alpha_idx) {
                const auto& alpha = multi[alpha_idx];
                int gx = alpha.x + beta.x;
                int gy = alpha.y + beta.y;
                int gz = alpha.z + beta.z;
                if (gx + gy + gz > p2) {
                    continue;
                }
                int gamma_idx = index2(gx, gy, gz);
                double beta_factorial = alpha_factorial[beta_idx];
                double coeff = gamma_factorial[gamma_idx] / beta_factorial;
                terms.push_back({alpha_idx, gamma_idx, coeff});
            }
        }
    }
};

std::vector<double> seriesConstant(size_t size, double value) {
    std::vector<double> out(size, 0.0);
    if (!out.empty()) {
        out[0] = value;
    }
    return out;
}

std::vector<double> seriesVariable(size_t size, int index) {
    std::vector<double> out(size, 0.0);
    if (index >= 0 && static_cast<size_t>(index) < size) {
        out[index] = 1.0;
    }
    return out;
}

void seriesAdd(const std::vector<double>& a, const std::vector<double>& b, std::vector<double>& out) {
    size_t n = a.size();
    out.resize(n);
    for (size_t i = 0; i < n; ++i) {
        out[i] = a[i] + b[i];
    }
}

void seriesScale(std::vector<double>& a, double scale) {
    for (double& v : a) {
        v *= scale;
    }
}

void seriesMul(const std::vector<double>& a,
               const std::vector<double>& b,
               std::vector<double>& out,
               const Kernel& kernel) {
    size_t n = a.size();
    out.assign(n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        if (a[i] == 0.0) {
            continue;
        }
        const auto& mi = kernel.multi2[i];
        for (size_t j = 0; j < n; ++j) {
            if (b[j] == 0.0) {
                continue;
            }
            const auto& mj = kernel.multi2[j];
            int nx = mi.x + mj.x;
            int ny = mi.y + mj.y;
            int nz = mi.z + mj.z;
            if (nx + ny + nz > kernel.p2) {
                continue;
            }
            int idx = kernel.index2(nx, ny, nz);
            out[idx] += a[i] * b[j];
        }
    }
}

std::vector<double> invSqrtSeries(const std::vector<double>& A, const Kernel& kernel) {
    size_t n = A.size();
    double a0 = A[0];
    if (a0 <= 0.0) {
        throw std::runtime_error("FMM kernel: non-positive squared distance in series.");
    }
    std::vector<double> u = A;
    u[0] = 0.0;
    double inv_a0 = 1.0 / a0;
    seriesScale(u, inv_a0);

    std::vector<double> result = seriesConstant(n, 1.0);
    std::vector<double> u_power = seriesConstant(n, 1.0);
    std::vector<double> tmp;

    double coeff = 1.0;
    for (int k = 1; k <= kernel.p2; ++k) {
        seriesMul(u_power, u, tmp, kernel);
        u_power.swap(tmp);
        coeff *= (-0.5 - (k - 1)) / static_cast<double>(k);
        for (size_t i = 0; i < n; ++i) {
            result[i] += coeff * u_power[i];
        }
    }

    seriesScale(result, 1.0 / std::sqrt(a0));
    return result;
}

std::vector<double> computeKernelSeries(double dx, double dy, double dz, double softening, const Kernel& kernel) {
    size_t n = kernel.multi2.size();
    if (kernel.p2 == 0) {
        double dist2 = dx * dx + dy * dy + dz * dz + softening * softening;
        double inv = (dist2 > 0.0) ? (1.0 / std::sqrt(dist2)) : 0.0;
        return seriesConstant(n, inv);
    }
    int ix = kernel.index2(1, 0, 0);
    int iy = kernel.index2(0, 1, 0);
    int iz = kernel.index2(0, 0, 1);
    std::vector<double> x = seriesVariable(n, ix);
    std::vector<double> y = seriesVariable(n, iy);
    std::vector<double> z = seriesVariable(n, iz);

    std::vector<double> dxs = seriesConstant(n, dx);
    std::vector<double> dys = seriesConstant(n, dy);
    std::vector<double> dzs = seriesConstant(n, dz);

    seriesAdd(dxs, x, dxs);
    seriesAdd(dys, y, dys);
    seriesAdd(dzs, z, dzs);

    std::vector<double> dx2;
    std::vector<double> dy2;
    std::vector<double> dz2;
    seriesMul(dxs, dxs, dx2, kernel);
    seriesMul(dys, dys, dy2, kernel);
    seriesMul(dzs, dzs, dz2, kernel);

    std::vector<double> sum;
    seriesAdd(dx2, dy2, sum);
    seriesAdd(sum, dz2, sum);
    sum[0] += softening * softening;

    return invSqrtSeries(sum, kernel);
}

void directSumAll(const std::vector<double>& masses,
                  const std::vector<Position>& positions,
                  const Position& target,
                  double softening,
                  bool need_pot,
                  bool need_acc,
                  double& phi,
                  double& gx,
                  double& gy,
                  double& gz) {
    for (size_t j = 0; j < masses.size(); ++j) {
        const auto& src_pos = positions[j];
        double rx = src_pos.x - target.x;
        double ry = src_pos.y - target.y;
        double rz = src_pos.z - target.z;
        double dist2 = rx * rx + ry * ry + rz * rz;
        if (dist2 <= 0.0) {
            continue;
        }
        dist2 += softening * softening;
        double inv = 1.0 / std::sqrt(dist2);
        double mass = masses[j];
        if (need_pot) {
            phi += mass * inv;
        }
        if (need_acc) {
            double inv3 = inv * inv * inv;
            gx += -mass * rx * inv3;
            gy += -mass * ry * inv3;
            gz += -mass * rz * inv3;
        }
    }
}

struct FmmNode {
    int level = 0;
    int ix = 0;
    int iy = 0;
    int iz = 0;
    int parent = -1;
    std::array<int, 8> children{};
    std::vector<int> particles;
    std::vector<int> neighbors;
    std::vector<int> interaction_list;
    std::vector<int> u_list;
    std::vector<int> v_list;
    std::vector<int> w_list;
    std::vector<int> x_list;
    std::vector<double> multipole;
    std::vector<double> remote_multipole;
    std::vector<double> local;
    int multipole_offset = -1;
    int remote_multipole_offset = -1;
    int local_offset = -1;
    double mass = 0.0;
    double remote_mass = 0.0;
    double rms_radius = 0.0;
    double remote_rms_radius = 0.0;
    Position center{};
    double size = 0.0;
};

}  // namespace fmm_detail

class FmmTree {
public:
    friend bool getFmmAdaptiveListStats(const FmmTree* tree, FmmAdaptiveListStats* out);
    FmmTree(const std::vector<double>& masses,
            const std::vector<Position>& positions,
            const FmmParameters& params,
            size_t local_count,
            bool defer_locals)
        : masses_(&masses),
          positions_(&positions),
          params_(params),
          kernel_(params.order),
          local_count_(local_count) {
                                ncoeff_ = static_cast<int>(kernel_.multi.size());
                coeff_stride_ = ((ncoeff_ + 7) / 8) * 8;
        if (local_count_ > positions.size()) {
            local_count_ = positions.size();
        }
        if (kernel_.p >= 2) {
            idx200_ = kernel_.index(2, 0, 0);
            idx020_ = kernel_.index(0, 2, 0);
            idx002_ = kernel_.index(0, 0, 2);
        }
        buildTree(defer_locals);
    }

    FmmTree(const std::vector<double>& masses,
            const std::vector<Position>& positions,
            const FmmParameters& params)
        : FmmTree(masses, positions, params, positions.size(), false) {}

    bool update(const std::vector<double>& masses,
                const std::vector<Position>& positions,
                const FmmParameters& params) {
        return updateWithLocalCount(masses, positions, positions.size(), params);
    }

    bool updateDistributed(const std::vector<double>& masses,
                           const std::vector<Position>& positions,
                           size_t local_count,
                           const FmmParameters& params) {
        return updateWithLocalCount(masses, positions, local_count, params);
    }

private:
    bool updateWithLocalCount(const std::vector<double>& masses,
                              const std::vector<Position>& positions,
                              size_t local_count,
                              const FmmParameters& params) {
        if (adaptive_) {
            return false;
        }
        if (!parametersMatch(params)) {
            return false;
        }
        if (!containsAll(positions)) {
            return false;
        }
        // Fixed-depth updates only; adaptive trees are rebuilt each step.
        masses_ = &masses;
        positions_ = &positions;
        local_count_ = std::min(local_count, positions.size());

        clearLeafParticles();
        leaf_nodes_dirty_ = false;
        assignParticles();
        leaf_nodes_.assign(level_nodes_[leaf_level_].begin(), level_nodes_[leaf_level_].end());
        if (!leaf_neighbors_ready_ || leaf_nodes_dirty_) {
            if (params_.uniform_mac_lists) {
                buildAdaptiveInteractionLists();
            } else {
                buildLeafNeighbors();
            }
        }
        computeMultipoles();
        if (m2l_coeffs_.empty()) {
            buildM2LCoeffs();
        }
        if (params_.uniform_mac_lists) {
            computeLocalsAdaptive();
        } else {
            computeLocals();
        }
        return true;
    }
public:
    void recomputeLocals() {
        if (adaptive_) {
            buildAdaptiveInteractionLists();
            computeLocalsAdaptive();
            return;
        }
        if (params_.uniform_mac_lists) {
            buildAdaptiveInteractionLists();
            computeLocalsAdaptive();
            return;
        }
        if (m2l_coeffs_.empty()) {
            buildM2LCoeffs();
        }
        computeLocals();
    }

    void evaluateAccelerations(const std::vector<Position>& targets,
                               std::vector<Acceleration>& acc,
                               double G) const {
        evaluateTargets(targets, &acc, nullptr, G);
    }

    void evaluatePotentials(const std::vector<Position>& targets,
                            std::vector<double>& pot) const {
        evaluateTargets(targets, nullptr, &pot, 0.0);
    }

    int leafLevel() const { return leaf_level_; }
    Position minCorner() const { return min_corner_; }
    double rootSize() const { return root_size_; }
    int locateLeafPublic(const Position& pos) const { return locateLeaf(pos); }

    void evaluateComponents(const std::vector<Position>& targets,
                            std::vector<Acceleration>& acc_local,
                            std::vector<Acceleration>& acc_near,
                            double G) const {
        size_t n = targets.size();
        acc_local.assign(n, Acceleration{0.0, 0.0, 0.0});
        acc_near.assign(n, Acceleration{0.0, 0.0, 0.0});
        if (adaptive_) {
            evaluateTargetsAdaptive(targets, &acc_near, nullptr, G);
            return;
        }

        const auto& positions = *positions_;
        const auto& masses = *masses_;
        int p = kernel_.p;
        int ncoeff = static_cast<int>(kernel_.multi.size());
        double soft = params_.softening;

        #pragma omp parallel
        {
            std::vector<double> pow_x(p + 1, 1.0);
            std::vector<double> pow_y(p + 1, 1.0);
            std::vector<double> pow_z(p + 1, 1.0);

            #pragma omp for schedule(static)
            for (size_t i = 0; i < n; ++i) {
                int leaf_idx = locateLeaf(targets[i]);
                if (leaf_idx < 0) {
                    // Out-of-domain: treat as near-field direct sum.
                    double gx = 0.0;
                    double gy = 0.0;
                    double gz = 0.0;
                    const auto& target = targets[i];
                    for (size_t j = 0; j < masses.size(); ++j) {
                        const auto& src_pos = positions[j];
                        double rx = src_pos.x - target.x;
                        double ry = src_pos.y - target.y;
                        double rz = src_pos.z - target.z;
                        double dist2 = rx * rx + ry * ry + rz * rz;
                        if (dist2 <= 0.0) {
                            continue;
                        }
                        dist2 += soft * soft;
                        double inv = 1.0 / std::sqrt(dist2);
                        double inv3 = inv * inv * inv;
                        double mass = masses[j];
                        gx += -mass * rx * inv3;
                        gy += -mass * ry * inv3;
                        gz += -mass * rz * inv3;
                    }
                    acc_near[i].ax = -G * gx;
                    acc_near[i].ay = -G * gy;
                    acc_near[i].az = -G * gz;
                    continue;
                }

                const auto& leaf = nodes_[leaf_idx];
                double dx = leaf.center.x - targets[i].x;
                double dy = leaf.center.y - targets[i].y;
                double dz = leaf.center.z - targets[i].z;

                pow_x[0] = 1.0;
                pow_y[0] = 1.0;
                pow_z[0] = 1.0;
                for (int k = 1; k <= p; ++k) {
                    pow_x[k] = pow_x[k - 1] * dx;
                    pow_y[k] = pow_y[k - 1] * dy;
                    pow_z[k] = pow_z[k - 1] * dz;
                }

                double gx_local = 0.0;
                double gy_local = 0.0;
                double gz_local = 0.0;
                for (int mi_idx = 0; mi_idx < ncoeff; ++mi_idx) {
                    const auto& mi = kernel_.multi[mi_idx];
                    double coeff = localPtr(leaf_idx)[mi_idx];
                    if (mi.x > 0) {
                        gx_local += mi.x * coeff * pow_x[mi.x - 1] * pow_y[mi.y] * pow_z[mi.z];
                    }
                    if (mi.y > 0) {
                        gy_local += mi.y * coeff * pow_x[mi.x] * pow_y[mi.y - 1] * pow_z[mi.z];
                    }
                    if (mi.z > 0) {
                        gz_local += mi.z * coeff * pow_x[mi.x] * pow_y[mi.y] * pow_z[mi.z - 1];
                    }
                }
                acc_local[i].ax = -G * gx_local;
                acc_local[i].ay = -G * gy_local;
                acc_local[i].az = -G * gz_local;

                double gx_near = 0.0;
                double gy_near = 0.0;
                double gz_near = 0.0;
                for (int neighbor_idx : leaf.neighbors) {
                    const auto& neighbor = nodes_[neighbor_idx];
                    for (int body : neighbor.particles) {
                        const auto& src_pos = positions[static_cast<size_t>(body)];
                        double rx = src_pos.x - targets[i].x;
                        double ry = src_pos.y - targets[i].y;
                        double rz = src_pos.z - targets[i].z;
                        double dist2 = rx * rx + ry * ry + rz * rz;
                        if (dist2 <= 0.0) {
                            continue;
                        }
                        dist2 += soft * soft;
                        double inv = 1.0 / std::sqrt(dist2);
                        double inv3 = inv * inv * inv;
                        double mass = masses[static_cast<size_t>(body)];
                        gx_near += -mass * rx * inv3;
                        gy_near += -mass * ry * inv3;
                        gz_near += -mass * rz * inv3;
                    }
                }
                acc_near[i].ax = -G * gx_near;
                acc_near[i].ay = -G * gy_near;
                acc_near[i].az = -G * gz_near;
            }
        }
    }

    double softening() const {
        return params_.softening;
    }

    void exportLeafData(FmmBroadcastData& out) const {
        int ncoeff = static_cast<int>(kernel_.multi.size());
        const auto& leaf_nodes = level_nodes_[leaf_level_];
        const int leaf_count = static_cast<int>(leaf_nodes.size());

        out.order = params_.order;
        out.leaf_level = leaf_level_;
        out.root_size = root_size_;
        out.min_corner = min_corner_;
        out.softening = params_.softening;
        out.leaf_ix.assign(leaf_count, 0);
        out.leaf_iy.assign(leaf_count, 0);
        out.leaf_iz.assign(leaf_count, 0);
        out.leaf_center.assign(static_cast<size_t>(leaf_count) * 3u, 0.0);
        out.leaf_local.assign(static_cast<size_t>(leaf_count) * static_cast<size_t>(ncoeff), 0.0);
        out.neighbor_offsets.assign(static_cast<size_t>(leaf_count) + 1u, 0);
        out.neighbors.clear();
        out.particle_offsets.assign(static_cast<size_t>(leaf_count) + 1u, 0);
        out.particles.clear();

        std::vector<int> node_to_leaf(nodes_.size(), -1);
        for (int i = 0; i < leaf_count; ++i) {
            node_to_leaf[leaf_nodes[static_cast<size_t>(i)]] = i;
        }

        size_t neighbor_cursor = 0;
        size_t particle_cursor = 0;
        for (int i = 0; i < leaf_count; ++i) {
            int node_idx = leaf_nodes[static_cast<size_t>(i)];
            const auto& node = nodes_[node_idx];
            out.leaf_ix[static_cast<size_t>(i)] = node.ix;
            out.leaf_iy[static_cast<size_t>(i)] = node.iy;
            out.leaf_iz[static_cast<size_t>(i)] = node.iz;
            out.leaf_center[static_cast<size_t>(i) * 3u] = node.center.x;
            out.leaf_center[static_cast<size_t>(i) * 3u + 1u] = node.center.y;
            out.leaf_center[static_cast<size_t>(i) * 3u + 2u] = node.center.z;
            const double* loc = localPtr(node_idx);
            for (int c = 0; c < ncoeff; ++c) {
                out.leaf_local[static_cast<size_t>(i) * static_cast<size_t>(ncoeff) + static_cast<size_t>(c)]
                    = loc[c];
            }

            out.neighbor_offsets[static_cast<size_t>(i)] = static_cast<int>(neighbor_cursor);
            for (int neigh_idx : node.neighbors) {
                int leaf_idx = (neigh_idx >= 0 && neigh_idx < static_cast<int>(node_to_leaf.size()))
                    ? node_to_leaf[static_cast<size_t>(neigh_idx)]
                    : -1;
                if (leaf_idx >= 0) {
                    out.neighbors.push_back(leaf_idx);
                    ++neighbor_cursor;
                }
            }

            out.particle_offsets[static_cast<size_t>(i)] = static_cast<int>(particle_cursor);
            forEachParticleInLeaf(node_idx, [&](int body) {
                out.particles.push_back(body);
                ++particle_cursor;
            });
        }
        out.neighbor_offsets[static_cast<size_t>(leaf_count)] = static_cast<int>(neighbor_cursor);
        out.particle_offsets[static_cast<size_t>(leaf_count)] = static_cast<int>(particle_cursor);
    }

    void exportMultipolesInBox(int level,
                               int ix_min, int ix_max,
                               int iy_min, int iy_max,
                               int iz_min, int iz_max,
                               std::vector<int>& keys,
                               std::vector<double>& coeffs) const {
        keys.clear();
        coeffs.clear();
        if (level < 0 || level > leaf_level_) {
            return;
        }
        const auto& nodes = level_nodes_[level];
        for (int node_idx : nodes) {
            const auto& node = nodes_[node_idx];
            if (node.mass == 0.0) {
                continue;
            }
            if (node.ix < ix_min || node.ix > ix_max ||
                node.iy < iy_min || node.iy > iy_max ||
                node.iz < iz_min || node.iz > iz_max) {
                continue;
            }
            int key = gridIndex(level, node.ix, node.iy, node.iz);
            keys.push_back(key);
            const double* mp = multipolePtr(node_idx);
            coeffs.insert(coeffs.end(), mp, mp + ncoeff_);
        }
    }

    void exportAdaptiveMultipolesForRegion(const Position& region_center,
                                           double region_radius,
                                           double theta,
                                           std::vector<int>& keys,
                                           std::vector<double>& coeffs) const {
        keys.clear();
        coeffs.clear();
        if (nodes_.empty()) {
            return;
        }
        double theta_use = (theta > 0.0) ? theta : params_.adaptive_theta;
        std::vector<int> stack;
        stack.reserve(nodes_.size());
        stack.push_back(0);
        const double region_size = (region_radius > 0.0)
            ? (2.0 * region_radius / std::sqrt(3.0))
            : 0.0;

        double near_radius = 0.0;
        if (params_.near_field_radius > 0 && leaf_level_ >= 0 &&
            static_cast<size_t>(leaf_level_) < level_size_.size()) {
            near_radius = static_cast<double>(params_.near_field_radius) *
                          level_size_[static_cast<size_t>(leaf_level_)];
        }

        while (!stack.empty()) {
            int node_idx = stack.back();
            stack.pop_back();
            const auto& node = nodes_[node_idx];
            if (node.mass == 0.0) {
                continue;
            }
            double dx = node.center.x - region_center.x;
            double dy = node.center.y - region_center.y;
            double dz = node.center.z - region_center.z;
            double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
            dist = std::max(0.0, dist - region_radius);
            double dist_safe = std::max(dist, 1e-12);
            bool accept = false;
            if (dist > 0.0) {
                double radius = 0.5 * std::sqrt(3.0) * (node.size + region_size);
                accept = (radius / dist_safe) < theta_use;
            }

            if (dist <= 0.0 && !isLeaf(node_idx)) {
                for (int child_idx : node.children) {
                    if (child_idx >= 0) {
                        stack.push_back(child_idx);
                    }
                }
                continue;
            }

            if (accept) {
                keys.push_back(node.level);
                keys.push_back(gridIndex(node.level, node.ix, node.iy, node.iz));
                const double* mp = multipolePtr(node_idx);
                coeffs.insert(coeffs.end(), mp, mp + ncoeff_);
                continue;
            }

            if (!isLeaf(node_idx)) {
                for (int child_idx : node.children) {
                    if (child_idx >= 0) {
                        stack.push_back(child_idx);
                    }
                }
            } else if (near_radius > 0.0 && dist > near_radius) {
                keys.push_back(node.level);
                keys.push_back(gridIndex(node.level, node.ix, node.iy, node.iz));
                const double* mp = multipolePtr(node_idx);
                coeffs.insert(coeffs.end(), mp, mp + ncoeff_);
            }
        }
    }

    void importAdaptiveMultipolesByKey(const std::vector<int>& keys,
                                       const std::vector<double>& coeffs) {
        if (keys.empty()) {
            return;
        }
        if (keys.size() % 2 != 0) {
            throw std::runtime_error("importAdaptiveMultipolesByKey: key size must be even");
        }
        const int ncoeff = static_cast<int>(kernel_.multi.size());
        const size_t node_count = keys.size() / 2;
        if (coeffs.size() != node_count * static_cast<size_t>(ncoeff)) {
            throw std::runtime_error("importAdaptiveMultipolesByKey: coefficient size mismatch");
        }
        for (size_t i = 0; i < node_count; ++i) {
            int level = keys[i * 2];
            int key = keys[i * 2 + 1];
            if (level < 0 || key < 0) {
                continue;
            }
            int dim = 1 << level;
            int ix = key / (dim * dim);
            int rem = key - ix * dim * dim;
            int iy = rem / dim;
            int iz = rem - iy * dim;
            int node_idx = ensureNodeExists(level, ix, iy, iz);
            if (level > leaf_level_) {
                leaf_level_ = level;
            }
            const double* src = coeffs.data() + i * static_cast<size_t>(ncoeff);
            double* rmp = remoteMultipolePtr(node_idx);
            for (int c = 0; c < ncoeff; ++c) {
                rmp[c] += src[c];
            }
            updateNodeMoments(node_idx);
        }
        leaf_nodes_dirty_ = true;
        leaf_neighbors_ready_ = false;
    }

    void importMultipolesByKey(int level,
                               const std::vector<int>& keys,
                               const std::vector<double>& coeffs) {
        if (level < 0 || level > leaf_level_) {
            return;
        }
        int ncoeff = static_cast<int>(kernel_.multi.size());
        if (keys.empty()) {
            return;
        }
        if (coeffs.size() != keys.size() * static_cast<size_t>(ncoeff)) {
            throw std::runtime_error("importMultipolesByKey: coefficient size mismatch");
        }
        int dim = 1 << level;
        for (size_t i = 0; i < keys.size(); ++i) {
            int key = keys[i];
            if (key < 0) {
                continue;
            }
            int ix = key / (dim * dim);
            int rem = key - ix * dim * dim;
            int iy = rem / dim;
            int iz = rem - iy * dim;
            int node_idx = ensureNodeExists(level, ix, iy, iz);
            const double* src = coeffs.data() + i * static_cast<size_t>(ncoeff);
            double* mp = multipolePtr(node_idx);
            for (int c = 0; c < ncoeff; ++c) {
                mp[c] += src[c];
            }
            updateNodeMoments(node_idx);
        }
    }

    void exportDenseMultipoles(int max_level, std::vector<double>& coeffs) const {
        int level_cap = std::min(max_level, leaf_level_);
        int ncoeff = static_cast<int>(kernel_.multi.size());
        coeffs.clear();
        for (int level = 0; level <= level_cap; ++level) {
            int dim = 1 << level;
            size_t level_count = static_cast<size_t>(dim) * dim * dim;
            coeffs.resize(coeffs.size() + level_count * static_cast<size_t>(ncoeff), 0.0);
            size_t base = coeffs.size() - level_count * static_cast<size_t>(ncoeff);
            for (int ix = 0; ix < dim; ++ix) {
                for (int iy = 0; iy < dim; ++iy) {
                    for (int iz = 0; iz < dim; ++iz) {
                        int node_idx = lookupIndex(level, ix, iy, iz);
                        if (node_idx < 0) {
                            continue;
                        }
                        size_t offset = base + static_cast<size_t>(gridIndex(level, ix, iy, iz)) *
                                                  static_cast<size_t>(ncoeff);
                        for (int c = 0; c < ncoeff; ++c) {
                            coeffs[offset + static_cast<size_t>(c)] = multipolePtr(node_idx)[c];
                        }
                    }
                }
            }
        }
    }

    void importDenseMultipoles(int max_level, const std::vector<double>& coeffs) {
        int level_cap = std::min(max_level, leaf_level_);
        int ncoeff = static_cast<int>(kernel_.multi.size());
        size_t expected = 0;
        for (int level = 0; level <= level_cap; ++level) {
            int dim = 1 << level;
            expected += static_cast<size_t>(dim) * dim * dim * static_cast<size_t>(ncoeff);
        }
        if (coeffs.size() != expected) {
            throw std::runtime_error("importDenseMultipoles: coefficient size mismatch");
        }
        size_t cursor = 0;
        for (int level = 0; level <= level_cap; ++level) {
            int dim = 1 << level;
            int level_cells = dim * dim * dim;
            for (int idx = 0; idx < level_cells; ++idx) {
                int ix = idx / (dim * dim);
                int rem = idx - ix * dim * dim;
                int iy = rem / dim;
                int iz = rem - iy * dim;
                int node_idx = ensureNodeExists(level, ix, iy, iz);
                auto& node = nodes_[node_idx];
                std::copy(coeffs.data() + cursor,
                          coeffs.data() + cursor + static_cast<size_t>(ncoeff),
                          multipolePtr(node_idx));
                node.mass = multipolePtr(node_idx)[0];
                cursor += static_cast<size_t>(ncoeff);
            }
        }
    }

private:
    struct TargetM2LList {
        int target_id = -1;
        std::vector<int> offset_ids;
        std::array<int, fmm_detail::kOffsetCount> offset_start{};
        std::array<int, fmm_detail::kOffsetCount> offset_end{};
        std::vector<int> source_ids;
    };

    const std::vector<double>* masses_;
    const std::vector<Position>* positions_;
    FmmParameters params_;
    fmm_detail::Kernel kernel_;
    static constexpr int kMaxHardDepth = 20;
    static constexpr int kMaxAutoDepth = kMaxHardDepth;
    static constexpr size_t kMaxDenseLeafCells = 20000000;
    int leaf_level_ = 0;
    double root_size_ = 1.0;
    Position root_center_{};
    Position min_corner_{};
    std::vector<fmm_detail::FmmNode> nodes_;
    std::vector<int> free_list_;
    std::vector<double> node_center_x_;
    std::vector<double> node_center_y_;
    std::vector<double> node_center_z_;
    std::vector<double> node_size_;
    std::vector<std::vector<int>> level_nodes_;
    // Sparse grid index per level: keeps uniform-grid semantics without dense O(8^L) storage.
    std::vector<std::unordered_map<int, int>> level_index_;
    std::vector<int> leaf_dense_index_;
    int leaf_dense_dim_ = 0;
    bool use_dense_leaf_index_ = false;
    std::vector<double> level_size_;
    std::vector<std::vector<std::vector<double>>> m2l_coeffs_;
    std::vector<std::array<std::vector<double>, 8>> child_shift_powers_m2m_;
    std::vector<std::array<std::vector<double>, 8>> child_shift_powers_l2l_;
    bool leaf_nodes_dirty_ = false;
    bool leaf_neighbors_ready_ = false;
    size_t local_count_ = 0;
    bool adaptive_ = false;
    int max_depth_limit_ = kMaxHardDepth;
    std::vector<int> leaf_nodes_;
    std::vector<int> subtree_max_level_;
    int idx200_ = -1;
    int idx020_ = -1;
    int idx002_ = -1;
    int ncoeff_ = 0;
    int coeff_stride_ = 0;
    fmm_detail::AlignedVector64<double> multipole_soa_;
    fmm_detail::AlignedVector64<double> remote_multipole_soa_;
    fmm_detail::AlignedVector64<double> local_soa_;
    std::vector<int> leaf_particle_offsets_;
    std::vector<int> leaf_particle_counts_;
    std::vector<int> leaf_particles_;
    std::vector<std::vector<TargetM2LList>> m2l_lists_;
    std::vector<std::vector<fmm_detail::AlignedVector64<double>>> m2l_tables_;
    bool m2l_lists_dirty_ = true;
    int m2l_table_leaf_level_ = -1;
    int m2l_table_order_ = -1;
    double m2l_table_root_size_ = -1.0;
    double m2l_table_softening_ = 0.0;
#ifndef NDEBUG
    size_t m2l_total_pairs_ = 0;
    size_t m2l_min_pairs_ = 0;
    size_t m2l_max_pairs_ = 0;
    double m2l_avg_pairs_ = 0.0;
    size_t m2l_exec_hash_lookups_ = 0;
#endif

    bool parametersMatch(const FmmParameters& params) const {
        return params_.order == params.order &&
               params_.max_leaf_bodies == params.max_leaf_bodies &&
               params_.max_depth == params.max_depth &&
               params_.adaptive == params.adaptive &&
               params_.adaptive_theta == params.adaptive_theta &&
               params_.adaptive_task_depth == params.adaptive_task_depth &&
               params_.adaptive_shared_cache == params.adaptive_shared_cache &&
               params_.adaptive_max_depth == params.adaptive_max_depth &&
               params_.theta == params.theta &&
               params_.softening == params.softening &&
               params_.near_field_radius == params.near_field_radius &&
               params_.uniform_depth_bias == params.uniform_depth_bias &&
               params_.uniform_mac_lists == params.uniform_mac_lists &&
               params_.use_fixed_root == params.use_fixed_root &&
               params_.root_size == params.root_size &&
               params_.root_min.x == params.root_min.x &&
               params_.root_min.y == params.root_min.y &&
               params_.root_min.z == params.root_min.z &&
               params_.dense_level == params.dense_level;
    }

    int chooseAdaptiveTaskDepth() const {
        if (params_.adaptive_task_depth >= 0) {
            return params_.adaptive_task_depth;
        }
        int threads = omp_get_max_threads();
        if (threads <= 1) {
            return 0;
        }
        if (leaf_level_ <= 1) {
            return leaf_level_;
        }
        size_t nodes = nodes_.size();
        if (nodes < static_cast<size_t>(threads) * 2) {
            return 1;
        }
        double per_thread = static_cast<double>(nodes) / static_cast<double>(threads);
        int depth = static_cast<int>(std::floor(std::log(per_thread) / std::log(8.0)));
        depth = std::max(1, depth);
        int max_depth = std::min(6, leaf_level_);
        return std::min(depth, max_depth);
    }

    void updateNodeMoments(int node_idx) {
        auto& node = nodes_[node_idx];
        if (ncoeff_ > 0) {
            node.mass = multipolePtr(node_idx)[0];
            node.remote_mass = remoteMultipolePtr(node_idx)[0];
        } else {
            node.mass = 0.0;
            node.remote_mass = 0.0;
        }
        node.rms_radius = 0.0;
        node.remote_rms_radius = 0.0;
        if (idx200_ >= 0 && node.mass != 0.0 &&
            idx200_ < ncoeff_ && idx020_ < ncoeff_ && idx002_ < ncoeff_) {
            double q = 2.0 * (multipolePtr(node_idx)[idx200_] +
                              multipolePtr(node_idx)[idx020_] +
                              multipolePtr(node_idx)[idx002_]);
            if (q > 0.0) {
                node.rms_radius = std::sqrt(q / std::abs(node.mass));
            }
        }
        if (idx200_ >= 0 && node.remote_mass != 0.0 &&
            idx200_ < ncoeff_ && idx020_ < ncoeff_ && idx002_ < ncoeff_) {
            double q = 2.0 * (remoteMultipolePtr(node_idx)[idx200_] +
                              remoteMultipolePtr(node_idx)[idx020_] +
                              remoteMultipolePtr(node_idx)[idx002_]);
            if (q > 0.0) {
                node.remote_rms_radius = std::sqrt(q / std::abs(node.remote_mass));
            }
        }
    }

    double* multipolePtr(int node_idx) {
        return multipole_soa_.data() + nodes_[node_idx].multipole_offset;
    }

    const double* multipolePtr(int node_idx) const {
        return multipole_soa_.data() + nodes_[node_idx].multipole_offset;
    }

    double* remoteMultipolePtr(int node_idx) {
        return remote_multipole_soa_.data() + nodes_[node_idx].remote_multipole_offset;
    }

    const double* remoteMultipolePtr(int node_idx) const {
        return remote_multipole_soa_.data() + nodes_[node_idx].remote_multipole_offset;
    }

    double* localPtr(int node_idx) {
        return local_soa_.data() + nodes_[node_idx].local_offset;
    }

    const double* localPtr(int node_idx) const {
        return local_soa_.data() + nodes_[node_idx].local_offset;
    }

    template <typename F>
    void forEachParticleInLeaf(int node_idx, F&& fn) const {
        if (!leaf_particle_offsets_.empty()) {
            int start = leaf_particle_offsets_[static_cast<size_t>(node_idx)];
            int count = leaf_particle_counts_[static_cast<size_t>(node_idx)];
            for (int i = 0; i < count; ++i) {
                fn(leaf_particles_[static_cast<size_t>(start + i)]);
            }
            return;
        }
        for (int body : nodes_[node_idx].particles) {
            fn(body);
        }
    }

    void packLeafParticles() {
        leaf_particles_.clear();
        leaf_particle_offsets_.assign(nodes_.size(), 0);
        leaf_particle_counts_.assign(nodes_.size(), 0);
        size_t total = 0;
        for (int leaf_idx : leaf_nodes_) {
            total += nodes_[leaf_idx].particles.size();
        }
        leaf_particles_.reserve(total);
        int cursor = 0;
        for (int leaf_idx : leaf_nodes_) {
            leaf_particle_offsets_[static_cast<size_t>(leaf_idx)] = cursor;
            int count = static_cast<int>(nodes_[leaf_idx].particles.size());
            leaf_particle_counts_[static_cast<size_t>(leaf_idx)] = count;
            for (int body : nodes_[leaf_idx].particles) {
                leaf_particles_.push_back(body);
                ++cursor;
            }
            nodes_[leaf_idx].particles.clear();
        }
    }

    bool containsAll(const std::vector<Position>& positions) const {
        double max_x = min_corner_.x + root_size_;
        double max_y = min_corner_.y + root_size_;
        double max_z = min_corner_.z + root_size_;
        for (const auto& pos : positions) {
            if (pos.x < min_corner_.x || pos.x > max_x ||
                pos.y < min_corner_.y || pos.y > max_y ||
                pos.z < min_corner_.z || pos.z > max_z) {
                return false;
            }
        }
        return true;
    }

    void clearLeafParticles() {
        for (int node_idx : level_nodes_[leaf_level_]) {
            nodes_[node_idx].particles.clear();
        }
    }

    void buildTree(bool defer_locals) {
        adaptive_ = params_.adaptive;
        if (params_.near_field_radius > fmm_detail::kOffsetRadius) {
            std::cerr << "Warning: near_field_radius capped at " << fmm_detail::kOffsetRadius
                      << " (requested " << params_.near_field_radius << ")." << std::endl;
        }
        computeBounds(adaptive_);
        if (adaptive_) {
            buildAdaptiveTree();
        } else {
            buildLevels();
            if (params_.dense_level >= 0) {
                // Optional densification (distributed coarse levels or debugging).
                createDenseUpToLevel(params_.dense_level);
            }
            assignParticles();
            leaf_nodes_.assign(level_nodes_[leaf_level_].begin(), level_nodes_[leaf_level_].end());
        }
        computeMultipoles();
        if (adaptive_ || params_.uniform_mac_lists) {
            buildAdaptiveInteractionLists();
        } else {
            buildLeafNeighbors();
        }
        buildM2LCoeffs();
        if (!defer_locals) {
            computeLocals();
        }
    }

    int maxOccupancyAtLevel(int level) const {
        const auto& positions = *positions_;
        int dim = 1 << level;
        std::unordered_map<int, int> counts;
        counts.reserve(positions.size());
        int max_count = 0;

        for (const auto& pos : positions) {
            int ix = coordToIndex(pos.x, min_corner_.x, dim);
            int iy = coordToIndex(pos.y, min_corner_.y, dim);
            int iz = coordToIndex(pos.z, min_corner_.z, dim);
            int idx = gridIndex(level, ix, iy, iz);
            int count = ++counts[idx];
            if (count > max_count) {
                max_count = count;
            }
        }
        return max_count;
    }

    void computeBounds(bool adaptive) {
        const auto& positions = *positions_;
        if (params_.use_fixed_root) {
            root_size_ = params_.root_size > 0.0 ? params_.root_size : 1.0;
            min_corner_ = params_.root_min;
            root_center_.x = min_corner_.x + root_size_ * 0.5;
            root_center_.y = min_corner_.y + root_size_ * 0.5;
            root_center_.z = min_corner_.z + root_size_ * 0.5;
        } else {
            double xMin = std::numeric_limits<double>::max();
            double yMin = std::numeric_limits<double>::max();
            double zMin = std::numeric_limits<double>::max();
            double xMax = std::numeric_limits<double>::lowest();
            double yMax = std::numeric_limits<double>::lowest();
            double zMax = std::numeric_limits<double>::lowest();

            for (const auto& pos : positions) {
                xMin = std::min(xMin, pos.x);
                yMin = std::min(yMin, pos.y);
                zMin = std::min(zMin, pos.z);
                xMax = std::max(xMax, pos.x);
                yMax = std::max(yMax, pos.y);
                zMax = std::max(zMax, pos.z);
            }

            double size = std::max({xMax - xMin, yMax - yMin, zMax - zMin});
            if (size <= 0.0) {
                size = 1e-6;
            }
            size *= 1.0001;

            root_size_ = size;
            root_center_.x = (xMin + xMax) * 0.5;
            root_center_.y = (yMin + yMax) * 0.5;
            root_center_.z = (zMin + zMax) * 0.5;

            min_corner_.x = root_center_.x - root_size_ * 0.5;
            min_corner_.y = root_center_.y - root_size_ * 0.5;
            min_corner_.z = root_center_.z - root_size_ * 0.5;
        }

        if (!adaptive) {
            int max_leaf = std::max(1, params_.max_leaf_bodies);
            if (params_.max_depth >= 0) {
                leaf_level_ = params_.max_depth;
            } else {
                size_t n = positions.size();
                if (n <= static_cast<size_t>(max_leaf)) {
                    leaf_level_ = 0;
                } else {
                    double ratio = static_cast<double>(n) / static_cast<double>(max_leaf);
                    leaf_level_ = static_cast<int>(std::ceil(std::log(ratio) / std::log(8.0)));
                    leaf_level_ = std::max(0, leaf_level_);
                }
                leaf_level_ = std::min(leaf_level_, kMaxAutoDepth);

                int max_count = maxOccupancyAtLevel(leaf_level_);
                while (max_count > max_leaf && leaf_level_ < kMaxHardDepth) {
                    ++leaf_level_;
                    max_count = maxOccupancyAtLevel(leaf_level_);
                }
                if (max_count > max_leaf) {
                    std::cerr << "Warning: auto-depth cap reached (level "
                              << leaf_level_ << "), max leaf occupancy "
                              << max_count << " > " << max_leaf
                              << ". O(N) bound may be violated." << std::endl;
                }
                if (params_.uniform_depth_bias > 0) {
                    int target_level = leaf_level_ + params_.uniform_depth_bias;
                    leaf_level_ = std::min(target_level, kMaxHardDepth);
                }
            }
        } else {
            leaf_level_ = 0;
        }
    }

    void createDenseUpToLevel(int dense_level) {
        int level_cap = std::min(dense_level, leaf_level_);
        for (int level = 1; level <= level_cap; ++level) {
            int dim = 1 << level;
            for (int ix = 0; ix < dim; ++ix) {
                for (int iy = 0; iy < dim; ++iy) {
                    for (int iz = 0; iz < dim; ++iz) {
                        if (lookupIndex(level, ix, iy, iz) >= 0) {
                            continue;
                        }
                        int p_ix = ix >> 1;
                        int p_iy = iy >> 1;
                        int p_iz = iz >> 1;
                        int p_idx = lookupIndex(level - 1, p_ix, p_iy, p_iz);
                        if (p_idx < 0) {
                            p_idx = ensureNodeExists(level - 1, p_ix, p_iy, p_iz);
                        }
                        createNode(level, ix, iy, iz, p_idx);
                    }
                }
            }
        }
    }

    void ensureLevelStorage(int level) {
        if (level < 0) {
            return;
        }
        if (level < static_cast<int>(level_nodes_.size())) {
            return;
        }
        int start = static_cast<int>(level_nodes_.size());
        level_nodes_.resize(static_cast<size_t>(level + 1));
        level_index_.resize(static_cast<size_t>(level + 1));
        level_size_.resize(static_cast<size_t>(level + 1));
        for (int l = start; l <= level; ++l) {
            level_size_[static_cast<size_t>(l)] = root_size_ / static_cast<double>(1 << l);
        }
    }

    bool isLeaf(int node_idx) const {
        const auto& node = nodes_[node_idx];
        for (int child_idx : node.children) {
            if (child_idx >= 0) {
                return false;
            }
        }
        return true;
    }

    void buildAdaptiveTreeIterative() {
        leaf_nodes_dirty_ = true;
        leaf_neighbors_ready_ = false;
        leaf_nodes_.clear();
        subtree_max_level_.clear();
        nodes_.clear();
        free_list_.clear();
        node_center_x_.clear();
        node_center_y_.clear();
        node_center_z_.clear();
        node_size_.clear();
        multipole_soa_.clear();
        remote_multipole_soa_.clear();
        local_soa_.clear();
        leaf_particle_offsets_.clear();
        leaf_particle_counts_.clear();
        leaf_particles_.clear();
        level_nodes_.clear();
        level_index_.clear();
        level_size_.clear();
        use_dense_leaf_index_ = false;
        leaf_dense_index_.clear();
        leaf_dense_dim_ = 0;

        if (positions_ != nullptr) {
            size_t reserve_hint = positions_->size() * 2u + 1u;
            nodes_.reserve(reserve_hint);
        }

        if (params_.adaptive_max_depth >= 0) {
            max_depth_limit_ = std::min(params_.adaptive_max_depth, kMaxHardDepth);
        } else if (params_.max_depth >= 0) {
            max_depth_limit_ = std::min(params_.max_depth, kMaxHardDepth);
        } else {
            max_depth_limit_ = kMaxHardDepth;
        }

        ensureLevelStorage(0);
        std::vector<int> root_particles;
        root_particles.reserve(positions_->size());
        for (size_t i = 0; i < positions_->size(); ++i) {
            root_particles.push_back(static_cast<int>(i));
        }
        int root_idx = allocateNode(0, 0, 0, 0, -1);
        nodes_[root_idx].particles = std::move(root_particles);

        leaf_level_ = 0;
        std::vector<int> stack;
        stack.reserve(nodes_.size());
        stack.push_back(root_idx);
        const auto& positions = *positions_;
        while (!stack.empty()) {
            int node_idx = stack.back();
            stack.pop_back();
            int level = nodes_[node_idx].level;
            if (level >= max_depth_limit_) {
                leaf_level_ = std::max(leaf_level_, level);
                continue;
            }
            if (static_cast<int>(nodes_[node_idx].particles.size()) <= params_.max_leaf_bodies) {
                leaf_level_ = std::max(leaf_level_, level);
                continue;
            }

            int child_level = level + 1;
            ensureLevelStorage(child_level);
            int base_ix = nodes_[node_idx].ix * 2;
            int base_iy = nodes_[node_idx].iy * 2;
            int base_iz = nodes_[node_idx].iz * 2;
            Position center = nodes_[node_idx].center;
            std::array<int, 8> child_nodes{};
            child_nodes.fill(-1);
            for (int child_idx = 0; child_idx < 8; ++child_idx) {
                int ix = base_ix + ((child_idx & 1) ? 1 : 0);
                int iy = base_iy + ((child_idx & 2) ? 1 : 0);
                int iz = base_iz + ((child_idx & 4) ? 1 : 0);
                child_nodes[child_idx] = allocateNode(child_level, ix, iy, iz, node_idx);
            }

            auto particles = std::move(nodes_[node_idx].particles);
            nodes_[node_idx].particles.clear();
            for (int body : particles) {
                const auto& pos = positions[static_cast<size_t>(body)];
                int child_offset = 0;
                if (pos.x >= center.x) {
                    child_offset |= 1;
                }
                if (pos.y >= center.y) {
                    child_offset |= 2;
                }
                if (pos.z >= center.z) {
                    child_offset |= 4;
                }
                int child_idx = child_nodes[child_offset];
                if (child_idx >= 0 && child_idx < static_cast<int>(nodes_.size())) {
                    nodes_[child_idx].particles.push_back(body);
                }
            }

            for (int child_idx : child_nodes) {
                if (child_idx >= 0) {
                    stack.push_back(child_idx);
                }
            }
        }
        collectLeafNodes();
        balanceAdaptiveTree();
        buildShiftPowers();
        packLeafParticles();

        if (params_.max_leaf_bodies > 0) {
            int max_count = 0;
            for (int leaf_idx : leaf_nodes_) {
                int count = 0;
                if (!leaf_particle_counts_.empty()) {
                    count = leaf_particle_counts_[static_cast<size_t>(leaf_idx)];
                } else {
                    count = static_cast<int>(nodes_[leaf_idx].particles.size());
                }
                if (count > max_count) {
                    max_count = count;
                }
            }
            if (max_count > params_.max_leaf_bodies) {
                std::cerr << "Warning: adaptive depth cap reached (level "
                          << leaf_level_ << "), max leaf occupancy "
                          << max_count << " > " << params_.max_leaf_bodies
                          << ". O(N) bound may be violated." << std::endl;
            }
        }
    }

    void buildAdaptiveTree() {
        buildAdaptiveTreeIterative();
    }

    void splitNode(int node_idx) {
        int level = nodes_[node_idx].level;
        if (level >= max_depth_limit_) {
            leaf_level_ = std::max(leaf_level_, level);
            return;
        }
        if (static_cast<int>(nodes_[node_idx].particles.size()) <= params_.max_leaf_bodies) {
            leaf_level_ = std::max(leaf_level_, level);
            return;
        }

        int child_level = level + 1;
        ensureLevelStorage(child_level);
        int base_ix = nodes_[node_idx].ix * 2;
        int base_iy = nodes_[node_idx].iy * 2;
        int base_iz = nodes_[node_idx].iz * 2;
        Position center = nodes_[node_idx].center;
        std::array<int, 8> child_nodes{};
        child_nodes.fill(-1);
        for (int child_idx = 0; child_idx < 8; ++child_idx) {
            int ix = base_ix + ((child_idx & 1) ? 1 : 0);
            int iy = base_iy + ((child_idx & 2) ? 1 : 0);
            int iz = base_iz + ((child_idx & 4) ? 1 : 0);
            child_nodes[child_idx] = allocateNode(child_level, ix, iy, iz, node_idx);
        }

        const auto& positions = *positions_;
        auto particles = std::move(nodes_[node_idx].particles);
        nodes_[node_idx].particles.clear();
        for (int body : particles) {
            const auto& pos = positions[static_cast<size_t>(body)];
            int child_offset = 0;
            if (pos.x >= center.x) {
                child_offset |= 1;
            }
            if (pos.y >= center.y) {
                child_offset |= 2;
            }
            if (pos.z >= center.z) {
                child_offset |= 4;
            }
            int child_idx = child_nodes[child_offset];
            if (child_idx >= 0 && child_idx < static_cast<int>(nodes_.size())) {
                nodes_[child_idx].particles.push_back(body);
            }
        }

        for (int child_idx : child_nodes) {
            if (child_idx >= 0) {
                splitNode(child_idx);
            }
        }
    }

    void collectLeafNodes() {
        leaf_nodes_.clear();
        for (size_t i = 0; i < nodes_.size(); ++i) {
            if (isLeaf(static_cast<int>(i))) {
                leaf_nodes_.push_back(static_cast<int>(i));
            }
        }
        leaf_level_ = 0;
        for (int leaf_idx : leaf_nodes_) {
            leaf_level_ = std::max(leaf_level_, nodes_[leaf_idx].level);
        }
    }

    void computeSubtreeMaxLevels() {
        subtree_max_level_.assign(nodes_.size(), 0);
        for (int level = leaf_level_; level >= 0; --level) {
            for (int node_idx : level_nodes_[level]) {
                if (isLeaf(node_idx)) {
                    subtree_max_level_[static_cast<size_t>(node_idx)] = level;
                    continue;
                }
                int max_level = level;
                for (int child_idx : nodes_[node_idx].children) {
                    if (child_idx < 0) {
                        continue;
                    }
                    max_level = std::max(max_level,
                                         subtree_max_level_[static_cast<size_t>(child_idx)]);
                }
                subtree_max_level_[static_cast<size_t>(node_idx)] = max_level;
            }
        }
    }

    void splitLeafOnce(int node_idx) {
        if (!isLeaf(node_idx)) {
            return;
        }
        int level = nodes_[node_idx].level;
        if (level >= max_depth_limit_) {
            return;
        }
        int child_level = level + 1;
        ensureLevelStorage(child_level);
        int base_ix = nodes_[node_idx].ix * 2;
        int base_iy = nodes_[node_idx].iy * 2;
        int base_iz = nodes_[node_idx].iz * 2;
        Position center = nodes_[node_idx].center;
        std::array<int, 8> child_nodes{};
        child_nodes.fill(-1);
        for (int child = 0; child < 8; ++child) {
            int ix = base_ix + ((child & 1) ? 1 : 0);
            int iy = base_iy + ((child & 2) ? 1 : 0);
            int iz = base_iz + ((child & 4) ? 1 : 0);
            child_nodes[child] = allocateNode(child_level, ix, iy, iz, node_idx);
        }

        const auto& positions = *positions_;
        auto particles = std::move(nodes_[node_idx].particles);
        nodes_[node_idx].particles.clear();
        for (int body : particles) {
            const auto& pos = positions[static_cast<size_t>(body)];
            int child_offset = 0;
            if (pos.x >= center.x) {
                child_offset |= 1;
            }
            if (pos.y >= center.y) {
                child_offset |= 2;
            }
            if (pos.z >= center.z) {
                child_offset |= 4;
            }
            int child_idx = child_nodes[child_offset];
            if (child_idx >= 0 && child_idx < static_cast<int>(nodes_.size())) {
                nodes_[child_idx].particles.push_back(body);
            }
        }
    }

    void balanceAdaptiveTree() {
        if (leaf_nodes_.empty()) {
            return;
        }
        int iter_guard = 0;
        while (iter_guard < (kMaxHardDepth + 2)) {
            computeSubtreeMaxLevels();
            std::vector<int> to_split;
            for (int leaf_idx : leaf_nodes_) {
                const auto& leaf = nodes_[leaf_idx];
                int level = leaf.level;
                if (level >= max_depth_limit_) {
                    continue;
                }
                int dim = 1 << level;
                bool needs_split = false;
                for (int dx = -1; dx <= 1 && !needs_split; ++dx) {
                    int nx = leaf.ix + dx;
                    if (nx < 0 || nx >= dim) {
                        continue;
                    }
                    for (int dy = -1; dy <= 1 && !needs_split; ++dy) {
                        int ny = leaf.iy + dy;
                        if (ny < 0 || ny >= dim) {
                            continue;
                        }
                        for (int dz = -1; dz <= 1; ++dz) {
                            int nz = leaf.iz + dz;
                            if (nz < 0 || nz >= dim) {
                                continue;
                            }
                            int neighbor_idx = lookupIndex(level, nx, ny, nz);
                            if (neighbor_idx < 0) {
                                continue;
                            }
                            int max_level = subtree_max_level_[static_cast<size_t>(neighbor_idx)];
                            if (max_level > level + 1) {
                                needs_split = true;
                                break;
                            }
                        }
                    }
                }
                if (needs_split) {
                    to_split.push_back(leaf_idx);
                }
            }

            if (to_split.empty()) {
                break;
            }
            for (int leaf_idx : to_split) {
                splitLeafOnce(leaf_idx);
            }
            collectLeafNodes();
            ++iter_guard;
        }
    }

    void buildLevels() {
        int levels = leaf_level_ + 1;
        level_nodes_.assign(levels, {});
        level_index_.assign(levels, {});
        level_size_.assign(levels, 0.0);
        leaf_nodes_dirty_ = false;
        leaf_neighbors_ready_ = false;
        m2l_lists_dirty_ = true;

        for (int l = 0; l <= leaf_level_; ++l) {
            int dim = 1 << l;
            level_size_[l] = root_size_ / static_cast<double>(dim);
        }

        int dim_leaf = 1 << leaf_level_;
        size_t leaf_cells = static_cast<size_t>(dim_leaf) * dim_leaf * dim_leaf;
        use_dense_leaf_index_ = leaf_cells <= kMaxDenseLeafCells;
        leaf_dense_dim_ = use_dense_leaf_index_ ? dim_leaf : 0;
        if (use_dense_leaf_index_) {
            leaf_dense_index_.assign(leaf_cells, -1);
        } else {
            leaf_dense_index_.clear();
        }

        nodes_.clear();
        free_list_.clear();
        node_center_x_.clear();
        node_center_y_.clear();
        node_center_z_.clear();
        node_size_.clear();
        multipole_soa_.clear();
        remote_multipole_soa_.clear();
        local_soa_.clear();
        leaf_particle_offsets_.clear();
        leaf_particle_counts_.clear();
        leaf_particles_.clear();
        createNode(0, 0, 0, 0, -1);

        buildShiftPowers();
    }

    int gridIndex(int level, int ix, int iy, int iz) const {
        int dim = 1 << level;
        return (ix * dim + iy) * dim + iz;
    }

    int createNode(int level, int ix, int iy, int iz, int parent) {
        ensureLevelStorage(level);
        int idx = allocateSlot();
        nodes_[idx] = fmm_detail::FmmNode{};
        auto& node = nodes_[idx];
        node.level = level;
        node.ix = ix;
        node.iy = iy;
        node.iz = iz;
        node.parent = parent;
        node.children.fill(-1);
        node.mass = 0.0;
        node.remote_mass = 0.0;
        node.rms_radius = 0.0;
        node.remote_rms_radius = 0.0;
        node.multipole.clear();
        node.remote_multipole.clear();
        node.local.clear();
        node.size = level_size_[level];
        node.center.x = min_corner_.x + (static_cast<double>(ix) + 0.5) * node.size;
        node.center.y = min_corner_.y + (static_cast<double>(iy) + 0.5) * node.size;
        node.center.z = min_corner_.z + (static_cast<double>(iz) + 0.5) * node.size;

        if (ncoeff_ > 0) {
            int offset = static_cast<int>(multipole_soa_.size());
            node.multipole_offset = offset;
            node.remote_multipole_offset = offset;
            node.local_offset = offset;
            multipole_soa_.resize(static_cast<size_t>(offset + coeff_stride_), 0.0);
            remote_multipole_soa_.resize(static_cast<size_t>(offset + coeff_stride_), 0.0);
            local_soa_.resize(static_cast<size_t>(offset + coeff_stride_), 0.0);
        }

        if (static_cast<size_t>(idx) >= node_center_x_.size()) {
            node_center_x_.resize(static_cast<size_t>(idx) + 1u, 0.0);
            node_center_y_.resize(static_cast<size_t>(idx) + 1u, 0.0);
            node_center_z_.resize(static_cast<size_t>(idx) + 1u, 0.0);
            node_size_.resize(static_cast<size_t>(idx) + 1u, 0.0);
        }
        node_center_x_[static_cast<size_t>(idx)] = node.center.x;
        node_center_y_[static_cast<size_t>(idx)] = node.center.y;
        node_center_z_[static_cast<size_t>(idx)] = node.center.z;
        node_size_[static_cast<size_t>(idx)] = node.size;
        level_nodes_[level].push_back(idx);
        level_index_[level][gridIndex(level, ix, iy, iz)] = idx;
        if (!adaptive_ && level == leaf_level_) {
            leaf_nodes_dirty_ = true;
            if (use_dense_leaf_index_) {
                leaf_dense_index_[gridIndex(level, ix, iy, iz)] = idx;
            }
        }
        if (!adaptive_) {
            m2l_lists_dirty_ = true;
        }

        if (parent >= 0) {
            int child_index = (ix & 1) | ((iy & 1) << 1) | ((iz & 1) << 2);
            nodes_[parent].children[child_index] = idx;
        }
        return idx;
    }

    int allocateNode(int level, int ix, int iy, int iz, int parent) {
        return createNode(level, ix, iy, iz, parent);
    }

    int allocateSlot() {
        if (!free_list_.empty()) {
            int idx = free_list_.back();
            free_list_.pop_back();
            return idx;
        }
        nodes_.emplace_back();
        return static_cast<int>(nodes_.size() - 1);
    }

    int ensureNodeExists(int level, int ix, int iy, int iz) {
        int existing = lookupIndex(level, ix, iy, iz);
        if (existing >= 0) {
            return existing;
        }
        if (level == 0) {
            return createNode(0, 0, 0, 0, -1);
        }
        int p_ix = ix >> 1;
        int p_iy = iy >> 1;
        int p_iz = iz >> 1;
        int parent_idx = ensureNodeExists(level - 1, p_ix, p_iy, p_iz);
        return createNode(level, ix, iy, iz, parent_idx);
    }

    int lookupIndex(int level, int ix, int iy, int iz) const {
        if (level == leaf_level_ && use_dense_leaf_index_) {
            int key = gridIndex(level, ix, iy, iz);
            return leaf_dense_index_[key];
        }
        int key = gridIndex(level, ix, iy, iz);
        auto it = level_index_[level].find(key);
        return (it == level_index_[level].end()) ? -1 : it->second;
    }

    int coordToIndex(double coord, double min_coord, int dim) const {
        double u = (coord - min_coord) / root_size_;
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

    void assignParticles() {
        const auto& positions = *positions_;
        int dim_leaf = 1 << leaf_level_;

        if (!adaptive_) {
            m2l_lists_dirty_ = true;
        }

        for (size_t i = 0; i < positions.size(); ++i) {
            const auto& pos = positions[i];
            int ix_leaf = coordToIndex(pos.x, min_corner_.x, dim_leaf);
            int iy_leaf = coordToIndex(pos.y, min_corner_.y, dim_leaf);
            int iz_leaf = coordToIndex(pos.z, min_corner_.z, dim_leaf);

            int parent_idx = 0;
            for (int level = 1; level <= leaf_level_; ++level) {
                int shift = leaf_level_ - level;
                int ix = ix_leaf >> shift;
                int iy = iy_leaf >> shift;
                int iz = iz_leaf >> shift;
                int idx = lookupIndex(level, ix, iy, iz);
                if (idx < 0) {
                    int p_ix = ix >> 1;
                    int p_iy = iy >> 1;
                    int p_iz = iz >> 1;
                    int p_idx = lookupIndex(level - 1, p_ix, p_iy, p_iz);
                    idx = createNode(level, ix, iy, iz, p_idx);
                }
                parent_idx = idx;
            }
            nodes_[parent_idx].particles.push_back(static_cast<int>(i));
        }
    }

    bool boxesAdjacent(const fmm_detail::FmmNode& a, const fmm_detail::FmmNode& b) const {
        double dx = std::abs(a.center.x - b.center.x);
        double dy = std::abs(a.center.y - b.center.y);
        double dz = std::abs(a.center.z - b.center.z);
        double hx = 0.5 * (a.size + b.size);
        return dx <= hx && dy <= hx && dz <= hx;
    }

    int effectiveNearRadius() const {
        int near_radius = std::max(1, std::min(params_.near_field_radius, fmm_detail::kOffsetRadius));
        return near_radius;
    }

    void buildLeafNeighborsAdaptive() {
        bool have_u_lists = false;
        for (int leaf_idx : leaf_nodes_) {
            if (!nodes_[leaf_idx].u_list.empty()) {
                have_u_lists = true;
                break;
            }
        }
        if (have_u_lists) {
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < leaf_nodes_.size(); ++i) {
                int leaf_idx = leaf_nodes_[i];
                nodes_[leaf_idx].neighbors = nodes_[leaf_idx].u_list;
            }
            leaf_neighbors_ready_ = true;
            leaf_nodes_dirty_ = false;
            return;
        }

        #pragma omp parallel for schedule(static)
        for (size_t idx = 0; idx < leaf_nodes_.size(); ++idx) {
            int leaf_idx = leaf_nodes_[idx];
            nodes_[leaf_idx].neighbors.clear();
            std::vector<int> stack;
            stack.reserve(nodes_.size());
            stack.push_back(0);
            while (!stack.empty()) {
                int src_idx = stack.back();
                stack.pop_back();
                const auto& src = nodes_[src_idx];
                if (!boxesAdjacent(nodes_[leaf_idx], src)) {
                    continue;
                }
                if (isLeaf(src_idx)) {
                    nodes_[leaf_idx].neighbors.push_back(src_idx);
                    continue;
                }
                for (int child_idx : src.children) {
                    if (child_idx >= 0) {
                        stack.push_back(child_idx);
                    }
                }
            }
        }

        leaf_neighbors_ready_ = true;
        leaf_nodes_dirty_ = false;
    }

    void addAdaptiveNearPair(int a, int b) {
        if (a < 0 || b < 0) {
            return;
        }
        nodes_[a].u_list.push_back(b);
        if (a != b) {
            nodes_[b].u_list.push_back(a);
        }
    }

    void addAdaptiveFarPair(int a, int b) {
        if (a < 0 || b < 0) {
            return;
        }
        int level_a = nodes_[a].level;
        int level_b = nodes_[b].level;
        if (level_a == level_b) {
            nodes_[a].v_list.push_back(b);
            nodes_[b].v_list.push_back(a);
            return;
        }
        if (level_a > level_b) {
            nodes_[a].x_list.push_back(b);
            nodes_[b].w_list.push_back(a);
        } else {
            nodes_[a].w_list.push_back(b);
            nodes_[b].x_list.push_back(a);
        }
    }

    bool adaptiveWellSeparatedSameLevel(const fmm_detail::FmmNode& node_a,
                                        const fmm_detail::FmmNode& node_b) const {
        if (boxesAdjacent(node_a, node_b)) {
            return false;
        }
        if (params_.adaptive_theta <= 0.0) {
            return false;
        }
        double dx = node_a.center.x - node_b.center.x;
        double dy = node_a.center.y - node_b.center.y;
        double dz = node_a.center.z - node_b.center.z;
        double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (dist <= fmm_detail::kTiny) {
            return false;
        }
        double radius = 0.5 * std::sqrt(3.0) * (node_a.size + node_b.size);
        return (radius / dist) < params_.adaptive_theta;
    }

    bool adaptiveWellSeparated(int a, int b) const {
        if (a < 0 || b < 0) {
            return false;
        }
        const auto& node_a = nodes_[a];
        const auto& node_b = nodes_[b];
        if (boxesAdjacent(node_a, node_b)) {
            return false;
        }
        if (params_.adaptive_theta <= 0.0) {
            return false;
        }
        double dx = node_center_x_[static_cast<size_t>(a)] - node_center_x_[static_cast<size_t>(b)];
        double dy = node_center_y_[static_cast<size_t>(a)] - node_center_y_[static_cast<size_t>(b)];
        double dz = node_center_z_[static_cast<size_t>(a)] - node_center_z_[static_cast<size_t>(b)];
        double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (dist <= fmm_detail::kTiny) {
            return false;
        }
        double radius = 0.5 * std::sqrt(3.0) * (node_size_[static_cast<size_t>(a)] +
                                                node_size_[static_cast<size_t>(b)]);
        double err_est = 0.0;
        double rms = std::max(node_a.rms_radius, node_b.rms_radius);
        if (rms > 0.0) {
            double ratio = rms / dist;
            err_est = std::pow(ratio, kernel_.p + 1);
        }
        double rhs = params_.adaptive_theta / (1.0 + err_est);
        return (radius / dist) < rhs;
    }

    void adaptiveInteract(int a, int b) {
        if (a < 0 || b < 0) {
            return;
        }
        if (a == b) {
            if (isLeaf(a)) {
                addAdaptiveNearPair(a, a);
                return;
            }
            std::vector<int> children;
            children.reserve(8);
            for (int child : nodes_[a].children) {
                if (child >= 0) {
                    children.push_back(child);
                }
            }
            for (size_t i = 0; i < children.size(); ++i) {
                for (size_t j = i; j < children.size(); ++j) {
                    adaptiveInteract(children[i], children[j]);
                }
            }
            return;
        }

        const auto& node_a = nodes_[a];
        const auto& node_b = nodes_[b];
        if (adaptiveWellSeparated(a, b)) {
            addAdaptiveFarPair(a, b);
            return;
        }

        bool a_leaf = isLeaf(a);
        bool b_leaf = isLeaf(b);
        if (a_leaf && b_leaf) {
            addAdaptiveNearPair(a, b);
            return;
        }

        if (a_leaf) {
            for (int child : node_b.children) {
                if (child >= 0) {
                    adaptiveInteract(a, child);
                }
            }
            return;
        }
        if (b_leaf) {
            for (int child : node_a.children) {
                if (child >= 0) {
                    adaptiveInteract(child, b);
                }
            }
            return;
        }

        if (node_a.size >= node_b.size) {
            for (int child : node_a.children) {
                if (child >= 0) {
                    adaptiveInteract(child, b);
                }
            }
        } else {
            for (int child : node_b.children) {
                if (child >= 0) {
                    adaptiveInteract(a, child);
                }
            }
        }
    }

    void buildAdaptiveInteractionListsDTT() {
        double t0 = logging_enabled ? MPI_Wtime() : 0.0;
        if (leaf_nodes_dirty_) {
            collectLeafNodes();
        }
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < nodes_.size(); ++i) {
            auto& node = nodes_[i];
            node.neighbors.clear();
            node.u_list.clear();
            node.v_list.clear();
            node.w_list.clear();
            node.x_list.clear();
        }

        struct LocalLists {
            std::unordered_map<int, std::vector<int>> u;
            std::unordered_map<int, std::vector<int>> v;
            std::unordered_map<int, std::vector<int>> w;
            std::unordered_map<int, std::vector<int>> x;
        };

        int task_depth = chooseAdaptiveTaskDepth();
        if (logging_enabled) {
            std::cout << "FMM_ADAPTIVE_TASK_DEPTH=" << task_depth
                      << (params_.adaptive_task_depth >= 0 ? " (manual)" : " (auto)") << std::endl;
        }

        int max_threads = std::max(1, omp_get_max_threads());
        std::vector<LocalLists> buffers(static_cast<size_t>(max_threads));

        auto should_spawn = [&](int depth, int a, int b) {
            if (depth >= task_depth) {
                return false;
            }
            int level_a = nodes_[a].level;
            int level_b = nodes_[b].level;
            int threshold = std::max(0, leaf_level_ - 2);
            return level_a < threshold || level_b < threshold;
        };

        auto add_near_local = [&](int a, int b) {
            if (a < 0 || b < 0) {
                return;
            }
            int tid = omp_get_thread_num();
            auto& buf = buffers[static_cast<size_t>(tid)];
            buf.u[a].push_back(b);
            if (a != b) {
                buf.u[b].push_back(a);
            }
        };

        auto add_far_local = [&](int a, int b) {
            if (a < 0 || b < 0) {
                return;
            }
            int level_a = nodes_[a].level;
            int level_b = nodes_[b].level;
            int tid = omp_get_thread_num();
            auto& buf = buffers[static_cast<size_t>(tid)];
            if (level_a == level_b) {
                buf.v[a].push_back(b);
                buf.v[b].push_back(a);
            } else if (level_a > level_b) {
                buf.x[a].push_back(b);
                buf.w[b].push_back(a);
            } else {
                buf.w[a].push_back(b);
                buf.x[b].push_back(a);
            }
        };

        struct PairTask { int a; int b; int depth; };
        std::vector<PairTask> global_tasks;
        global_tasks.reserve(nodes_.size());
        global_tasks.push_back(PairTask{0, 0, 0});

        #pragma omp parallel
        {
            std::vector<PairTask> local_stack;
            local_stack.reserve(256);

            while (true) {
                PairTask task{ -1, -1, 0 };
                if (!local_stack.empty()) {
                    task = local_stack.back();
                    local_stack.pop_back();
                } else {
                    #pragma omp critical
                    {
                        if (!global_tasks.empty()) {
                            task = global_tasks.back();
                            global_tasks.pop_back();
                        }
                    }
                    if (task.a < 0 || task.b < 0) {
                        break;
                    }
                }

                int a = task.a;
                int b = task.b;
                int depth = task.depth;
                if (a < 0 || b < 0) {
                    continue;
                }

                if (a == b) {
                    if (isLeaf(a)) {
                        add_near_local(a, a);
                        continue;
                    }
                    std::array<int, 8> children = nodes_[a].children;
                    for (size_t i = 0; i < children.size(); ++i) {
                        for (size_t j = i; j < children.size(); ++j) {
                            int child_i = children[i];
                            int child_j = children[j];
                            if (child_i < 0 || child_j < 0) {
                                continue;
                            }
                            PairTask next{child_i, child_j, depth + 1};
                            if (should_spawn(depth, child_i, child_j)) {
                                #pragma omp critical
                                global_tasks.push_back(next);
                            } else {
                                local_stack.push_back(next);
                            }
                        }
                    }
                    continue;
                }

                const auto& node_a = nodes_[a];
                const auto& node_b = nodes_[b];
                if (adaptiveWellSeparated(a, b)) {
                    add_far_local(a, b);
                    continue;
                }

                bool a_leaf = isLeaf(a);
                bool b_leaf = isLeaf(b);
                if (a_leaf && b_leaf) {
                    add_near_local(a, b);
                    continue;
                }

                auto push_child = [&](int na, int nb) {
                    PairTask next{na, nb, depth + 1};
                    if (should_spawn(depth, na, nb)) {
                        #pragma omp critical
                        global_tasks.push_back(next);
                    } else {
                        local_stack.push_back(next);
                    }
                };

                if (a_leaf) {
                    std::array<int, 8> children = node_b.children;
                    for (int child : children) {
                        if (child >= 0) {
                            push_child(a, child);
                        }
                    }
                    continue;
                }
                if (b_leaf) {
                    std::array<int, 8> children = node_a.children;
                    for (int child : children) {
                        if (child >= 0) {
                            push_child(child, b);
                        }
                    }
                    continue;
                }

                if (node_a.size >= node_b.size) {
                    std::array<int, 8> children = node_a.children;
                    for (int child : children) {
                        if (child >= 0) {
                            push_child(child, b);
                        }
                    }
                } else {
                    std::array<int, 8> children = node_b.children;
                    for (int child : children) {
                        if (child >= 0) {
                            push_child(a, child);
                        }
                    }
                }
            }
        }

        auto mergeLists = [&](const std::unordered_map<int, std::vector<int>>& src,
                              auto&& target_accessor) {
            for (const auto& kv : src) {
                auto& out = target_accessor(kv.first);
                out.insert(out.end(), kv.second.begin(), kv.second.end());
            }
        };

        for (const auto& buf : buffers) {
            mergeLists(buf.u, [&](int idx) -> std::vector<int>& { return nodes_[idx].u_list; });
            mergeLists(buf.v, [&](int idx) -> std::vector<int>& { return nodes_[idx].v_list; });
            mergeLists(buf.w, [&](int idx) -> std::vector<int>& { return nodes_[idx].w_list; });
            mergeLists(buf.x, [&](int idx) -> std::vector<int>& { return nodes_[idx].x_list; });
        }

        auto dedupe_list = [](std::vector<int>& list) {
            if (list.size() <= 1) {
                return;
            }
            if (list.size() <= 64) {
                std::vector<int> out;
                out.reserve(list.size());
                for (int v : list) {
                    bool found = false;
                    for (int u : out) {
                        if (u == v) {
                            found = true;
                            break;
                        }
                    }
                    if (!found) {
                        out.push_back(v);
                    }
                }
                list.swap(out);
                return;
            }
            std::sort(list.begin(), list.end());
            list.erase(std::unique(list.begin(), list.end()), list.end());
        };

        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < nodes_.size(); ++i) {
            auto& node = nodes_[i];
            dedupe_list(node.u_list);
            dedupe_list(node.v_list);
            dedupe_list(node.w_list);
            dedupe_list(node.x_list);
        }

        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < leaf_nodes_.size(); ++i) {
            int leaf_idx = leaf_nodes_[i];
            nodes_[leaf_idx].neighbors = nodes_[leaf_idx].u_list;
        }

        if (logging_enabled) {
            long long u_count = 0;
            long long v_count = 0;
            long long w_count = 0;
            long long x_count = 0;
            long long leaf_count = 0;
            for (size_t i = 0; i < nodes_.size(); ++i) {
                const auto& node = nodes_[i];
                v_count += static_cast<long long>(node.v_list.size());
                w_count += static_cast<long long>(node.w_list.size());
                x_count += static_cast<long long>(node.x_list.size());
                if (isLeaf(static_cast<int>(i))) {
                    u_count += static_cast<long long>(node.u_list.size());
                    leaf_count += 1;
                }
            }
            std::cout << "FMM_ADAPTIVE_LISTS: leaves=" << leaf_count
                      << " u=" << u_count
                      << " v=" << v_count
                      << " w=" << w_count
                      << " x=" << x_count << std::endl;
            std::cout << "FMM_ADAPTIVE_LIST_BUILD_TIME: " << (MPI_Wtime() - t0) << std::endl;
        }

        leaf_neighbors_ready_ = true;
        leaf_nodes_dirty_ = false;
    }

    void buildAdaptiveInteractionLists() {
        buildAdaptiveInteractionListsDTT();
    }

    void buildLeafNeighbors() {
        if (adaptive_) {
            buildLeafNeighborsAdaptive();
            return;
        }
        int dim = 1 << leaf_level_;
        int radius = effectiveNearRadius();
        for (int node_idx : level_nodes_[leaf_level_]) {
            auto& node = nodes_[node_idx];
            node.neighbors.clear();
            for (int dx = -radius; dx <= radius; ++dx) {
                int nx = node.ix + dx;
                if (nx < 0 || nx >= dim) {
                    continue;
                }
                for (int dy = -radius; dy <= radius; ++dy) {
                    int ny = node.iy + dy;
                    if (ny < 0 || ny >= dim) {
                        continue;
                    }
                    for (int dz = -radius; dz <= radius; ++dz) {
                        int nz = node.iz + dz;
                        if (nz < 0 || nz >= dim) {
                            continue;
                        }
                        int nidx = lookupIndex(leaf_level_, nx, ny, nz);
                        if (nidx >= 0) {
                            node.neighbors.push_back(nidx);
                        }
                    }
                }
            }
        }
        leaf_neighbors_ready_ = true;
        leaf_nodes_dirty_ = false;
    }


    void buildShiftPowers() {
        int ncoeff = static_cast<int>(kernel_.multi.size());
        child_shift_powers_m2m_.assign(std::max(0, leaf_level_), {});
        child_shift_powers_l2l_.assign(std::max(0, leaf_level_), {});
        for (int level = 0; level < leaf_level_; ++level) {
            double offset = 0.25 * level_size_[level];
            for (int child_idx = 0; child_idx < 8; ++child_idx) {
                double dx_l2l = (child_idx & 1) ? -offset : offset;
                double dy_l2l = (child_idx & 2) ? -offset : offset;
                double dz_l2l = (child_idx & 4) ? -offset : offset;
                double dx_m2m = -dx_l2l;
                double dy_m2m = -dy_l2l;
                double dz_m2m = -dz_l2l;
                auto& out_m2m = child_shift_powers_m2m_[level][child_idx];
                auto& out_l2l = child_shift_powers_l2l_[level][child_idx];
                out_m2m.resize(ncoeff);
                out_l2l.resize(ncoeff);
                fillShiftPowers(dx_m2m, dy_m2m, dz_m2m, out_m2m);
                fillShiftPowers(dx_l2l, dy_l2l, dz_l2l, out_l2l);
            }
        }
    }

    void fillShiftPowers(double dx, double dy, double dz, std::vector<double>& out) const {
        int p = kernel_.p;
        int ncoeff = static_cast<int>(kernel_.multi.size());
        if (static_cast<int>(out.size()) != ncoeff) {
            out.resize(ncoeff);
        }
        std::fill(out.begin(), out.end(), 0.0);

        std::vector<double> pow_x(p + 1, 1.0);
        std::vector<double> pow_y(p + 1, 1.0);
        std::vector<double> pow_z(p + 1, 1.0);
        for (int i = 1; i <= p; ++i) {
            pow_x[i] = pow_x[i - 1] * dx;
            pow_y[i] = pow_y[i - 1] * dy;
            pow_z[i] = pow_z[i - 1] * dz;
        }

        for (int idx = 0; idx < ncoeff; ++idx) {
            const auto& mi = kernel_.multi[idx];
            out[idx] = pow_x[mi.x] * pow_y[mi.y] * pow_z[mi.z];
        }
    }

    void computeMultipoles() {
        const auto& positions = *positions_;
        const auto& masses = *masses_;
        int ncoeff = static_cast<int>(kernel_.multi.size());
        int p = kernel_.p;

        #pragma omp parallel
        {
            std::vector<double> pow_x(p + 1, 1.0);
            std::vector<double> pow_y(p + 1, 1.0);
            std::vector<double> pow_z(p + 1, 1.0);

            #pragma omp for schedule(static)
            for (size_t idx = 0; idx < leaf_nodes_.size(); ++idx) {
                int node_idx = leaf_nodes_[idx];
                auto& node = nodes_[node_idx];
                std::fill(multipolePtr(node_idx), multipolePtr(node_idx) + ncoeff, 0.0);

                forEachParticleInLeaf(node_idx, [&](int body) {
                    if (static_cast<size_t>(body) >= local_count_) {
                        return;
                    }
                    const auto& pos = positions[static_cast<size_t>(body)];
                    double dx = pos.x - node.center.x;
                    double dy = pos.y - node.center.y;
                    double dz = pos.z - node.center.z;

                    pow_x[0] = 1.0;
                    pow_y[0] = 1.0;
                    pow_z[0] = 1.0;
                    for (int i = 1; i <= p; ++i) {
                        pow_x[i] = pow_x[i - 1] * dx;
                        pow_y[i] = pow_y[i - 1] * dy;
                        pow_z[i] = pow_z[i - 1] * dz;
                    }

                    double mass = masses[static_cast<size_t>(body)];
                    for (int mi_idx = 0; mi_idx < ncoeff; ++mi_idx) {
                        const auto& mi = kernel_.multi[mi_idx];
                        double denom = kernel_.alpha_factorial[mi_idx];
                        multipolePtr(node_idx)[mi_idx] += mass * pow_x[mi.x] * pow_y[mi.y] * pow_z[mi.z] / denom;
                    }
                });
                updateNodeMoments(node_idx);
            }
        }

        for (int level = leaf_level_ - 1; level >= 0; --level) {
            #pragma omp parallel for schedule(static)
            for (size_t idx = 0; idx < level_nodes_[level].size(); ++idx) {
                int node_idx = level_nodes_[level][idx];
                auto& node = nodes_[node_idx];
                if (isLeaf(node_idx)) {
                    continue;
                }
                std::fill(multipolePtr(node_idx), multipolePtr(node_idx) + ncoeff, 0.0);

                for (int child_idx : node.children) {
                    if (child_idx < 0) {
                        continue;
                    }
                    const auto& child = nodes_[child_idx];
                    int child_offset = (child.ix & 1) | ((child.iy & 1) << 1) | ((child.iz & 1) << 2);
                    const auto& shift_powers = child_shift_powers_m2m_[level][child_offset];

                    for (int alpha_idx = 0; alpha_idx < ncoeff; ++alpha_idx) {
                        double sum = 0.0;
                        for (const auto& term : kernel_.translate_terms[alpha_idx]) {
                            sum += term.coeff * shift_powers[term.diff] * multipolePtr(child_idx)[term.beta];
                        }
                        multipolePtr(node_idx)[alpha_idx] += sum;
                    }
                }
                updateNodeMoments(node_idx);
            }
        }
    }

    void buildM2LCoeffs() {
        int nlevels = leaf_level_ + 1;
        m2l_coeffs_.assign(nlevels, {});

        for (int level = 1; level <= leaf_level_; ++level) {
            m2l_coeffs_[level].assign(fmm_detail::kOffsetCount, std::vector<double>(kernel_.multi2.size(), 0.0));
            double cell_size = level_size_[level];
            for (int dx = -fmm_detail::kOffsetRadius; dx <= fmm_detail::kOffsetRadius; ++dx) {
                for (int dy = -fmm_detail::kOffsetRadius; dy <= fmm_detail::kOffsetRadius; ++dy) {
                    for (int dz = -fmm_detail::kOffsetRadius; dz <= fmm_detail::kOffsetRadius; ++dz) {
                        if (std::abs(dx) <= 1 && std::abs(dy) <= 1 && std::abs(dz) <= 1) {
                            continue;
                        }
                        std::vector<double> series = fmm_detail::computeKernelSeries(
                            dx * cell_size, dy * cell_size, dz * cell_size, params_.softening, kernel_);
                        m2l_coeffs_[level][fmm_detail::offsetIndex(dx, dy, dz)] = std::move(series);
                    }
                }
            }
        }
    }

    void buildM2LTables() {
        if (m2l_table_order_ == kernel_.p &&
            m2l_table_leaf_level_ == leaf_level_ &&
            m2l_table_root_size_ == root_size_ &&
            m2l_table_softening_ == params_.softening &&
            !m2l_tables_.empty()) {
            return;
        }

        int nlevels = leaf_level_ + 1;
        m2l_tables_.assign(nlevels, {});
        int ncoeff = static_cast<int>(kernel_.multi.size());

        for (int level = 1; level <= leaf_level_; ++level) {
            m2l_tables_[level].assign(fmm_detail::kOffsetCount, {});
            for (int offset_id = 0; offset_id < fmm_detail::kOffsetCount; ++offset_id) {
                auto& table = m2l_tables_[level][offset_id];
                table.assign(static_cast<size_t>(ncoeff) * static_cast<size_t>(ncoeff), 0.0);
                const auto& coeffs = m2l_coeffs_[level][offset_id];
                if (coeffs.empty()) {
                    continue;
                }
                for (int beta_idx = 0; beta_idx < ncoeff; ++beta_idx) {
                    const auto& terms = kernel_.m2l_terms[beta_idx];
                    double* row = table.data() + static_cast<size_t>(beta_idx) * ncoeff;
                    for (const auto& term : terms) {
                        row[term.alpha] = term.coeff * coeffs[term.gamma];
                    }
                }
            }
        }

        m2l_table_order_ = kernel_.p;
        m2l_table_leaf_level_ = leaf_level_;
        m2l_table_root_size_ = root_size_;
        m2l_table_softening_ = params_.softening;
    }

    void buildUniformM2LLists() {
        if (adaptive_) {
            return;
        }

        int near_radius = effectiveNearRadius();
        m2l_lists_.assign(static_cast<size_t>(leaf_level_ + 1), {});

#ifndef NDEBUG
        size_t total_pairs = 0;
        size_t min_pairs = std::numeric_limits<size_t>::max();
        size_t max_pairs = 0;
        size_t target_count = 0;
#endif

        for (int level = 1; level <= leaf_level_; ++level) {
            int dim_parent = 1 << (level - 1);
            auto& lists = m2l_lists_[static_cast<size_t>(level)];
            lists.clear();
            lists.reserve(level_nodes_[level].size());

            for (size_t idx = 0; idx < level_nodes_[level].size(); ++idx) {
                int node_idx = level_nodes_[level][idx];
                const auto& target = nodes_[node_idx];
                TargetM2LList list;
                list.target_id = node_idx;
                list.offset_ids.clear();
                list.offset_start.fill(-1);
                list.offset_end.fill(-1);

                std::array<int, fmm_detail::kOffsetCount> counts{};
                counts.fill(0);

                int px = target.ix >> 1;
                int py = target.iy >> 1;
                int pz = target.iz >> 1;
                // Classical GR list: parent neighbors -> children, excluding near-field.
                for (int ox = -1; ox <= 1; ++ox) {
                    int nx = px + ox;
                    if (nx < 0 || nx >= dim_parent) {
                        continue;
                    }
                    for (int oy = -1; oy <= 1; ++oy) {
                        int ny = py + oy;
                        if (ny < 0 || ny >= dim_parent) {
                            continue;
                        }
                        for (int oz = -1; oz <= 1; ++oz) {
                            int nz = pz + oz;
                            if (nz < 0 || nz >= dim_parent) {
                                continue;
                            }
                            int parent_idx = lookupIndex(level - 1, nx, ny, nz);
                            if (parent_idx < 0) {
                                continue;
                            }
                            const auto& parent = nodes_[parent_idx];
                            for (int child_idx : parent.children) {
                                if (child_idx < 0) {
                                    continue;
                                }
                                const auto& source = nodes_[child_idx];
                                if (source.mass == 0.0) {
                                    continue;
                                }
                                int dx = source.ix - target.ix;
                                int dy = source.iy - target.iy;
                                int dz = source.iz - target.iz;
                                if (level == leaf_level_) {
                                    if (std::abs(dx) <= near_radius &&
                                        std::abs(dy) <= near_radius &&
                                        std::abs(dz) <= near_radius) {
                                        continue;
                                    }
                                } else {
                                    if (std::abs(dx) <= 1 && std::abs(dy) <= 1 && std::abs(dz) <= 1) {
                                        continue;
                                    }
                                }
                                if (std::abs(dx) > fmm_detail::kOffsetRadius ||
                                    std::abs(dy) > fmm_detail::kOffsetRadius ||
                                    std::abs(dz) > fmm_detail::kOffsetRadius) {
                                    continue;
                                }
                                int offset_id = fmm_detail::offsetIndex(dx, dy, dz);
                                ++counts[static_cast<size_t>(offset_id)];
                            }
                        }
                    }
                }

                int total = 0;
                for (int offset_id = 0; offset_id < fmm_detail::kOffsetCount; ++offset_id) {
                    int count = counts[static_cast<size_t>(offset_id)];
                    if (count <= 0) {
                        continue;
                    }
                    list.offset_start[static_cast<size_t>(offset_id)] = total;
                    total += count;
                    list.offset_end[static_cast<size_t>(offset_id)] = total;
                    list.offset_ids.push_back(offset_id);
                }

                list.source_ids.assign(static_cast<size_t>(total), -1);
                std::array<int, fmm_detail::kOffsetCount> cursor{};
                cursor.fill(0);
                for (int offset_id = 0; offset_id < fmm_detail::kOffsetCount; ++offset_id) {
                    int start = list.offset_start[static_cast<size_t>(offset_id)];
                    if (start >= 0) {
                        cursor[static_cast<size_t>(offset_id)] = start;
                    }
                }

                for (int ox = -1; ox <= 1; ++ox) {
                    int nx = px + ox;
                    if (nx < 0 || nx >= dim_parent) {
                        continue;
                    }
                    for (int oy = -1; oy <= 1; ++oy) {
                        int ny = py + oy;
                        if (ny < 0 || ny >= dim_parent) {
                            continue;
                        }
                        for (int oz = -1; oz <= 1; ++oz) {
                            int nz = pz + oz;
                            if (nz < 0 || nz >= dim_parent) {
                                continue;
                            }
                            int parent_idx = lookupIndex(level - 1, nx, ny, nz);
                            if (parent_idx < 0) {
                                continue;
                            }
                            const auto& parent = nodes_[parent_idx];
                            for (int child_idx : parent.children) {
                                if (child_idx < 0) {
                                    continue;
                                }
                                const auto& source = nodes_[child_idx];
                                if (source.mass == 0.0) {
                                    continue;
                                }
                                int dx = source.ix - target.ix;
                                int dy = source.iy - target.iy;
                                int dz = source.iz - target.iz;
                                if (level == leaf_level_) {
                                    if (std::abs(dx) <= near_radius &&
                                        std::abs(dy) <= near_radius &&
                                        std::abs(dz) <= near_radius) {
                                        continue;
                                    }
                                } else {
                                    if (std::abs(dx) <= 1 && std::abs(dy) <= 1 && std::abs(dz) <= 1) {
                                        continue;
                                    }
                                }
                                if (std::abs(dx) > fmm_detail::kOffsetRadius ||
                                    std::abs(dy) > fmm_detail::kOffsetRadius ||
                                    std::abs(dz) > fmm_detail::kOffsetRadius) {
                                    continue;
                                }
                                int offset_id = fmm_detail::offsetIndex(dx, dy, dz);
                                int pos = cursor[static_cast<size_t>(offset_id)]++;
                                list.source_ids[static_cast<size_t>(pos)] = child_idx;
                            }
                        }
                    }
                }

#ifndef NDEBUG
                ++target_count;
                total_pairs += static_cast<size_t>(total);
                min_pairs = std::min(min_pairs, static_cast<size_t>(total));
                max_pairs = std::max(max_pairs, static_cast<size_t>(total));
                assert(total <= 216 && "M2L pairs per target exceeded classical bound");
#endif

                lists.push_back(std::move(list));
            }
        }

#ifndef NDEBUG
        m2l_total_pairs_ = total_pairs;
        m2l_min_pairs_ = (target_count == 0) ? 0 : min_pairs;
        m2l_max_pairs_ = (target_count == 0) ? 0 : max_pairs;
        m2l_avg_pairs_ = (target_count == 0) ? 0.0
                                              : static_cast<double>(total_pairs) / static_cast<double>(target_count);
#endif
        m2l_lists_dirty_ = false;
    }

    template <int Coeffs>
    void runUniformM2LKernelFixed() {
        double t0 = logging_enabled ? MPI_Wtime() : 0.0;
        for (int level = 1; level <= leaf_level_; ++level) {
            const auto& lists = m2l_lists_[static_cast<size_t>(level)];
            const auto& tables = m2l_tables_[static_cast<size_t>(level)];
            #pragma omp parallel for schedule(static)
            for (size_t idx = 0; idx < lists.size(); ++idx) {
                const auto& list = lists[idx];
                double* __restrict__ L = localPtr(list.target_id);
                for (int offset_id : list.offset_ids) {
                    const double* __restrict__ T = tables[static_cast<size_t>(offset_id)].data();
                    int start = list.offset_start[static_cast<size_t>(offset_id)];
                    int end = list.offset_end[static_cast<size_t>(offset_id)];
                    for (int p = start; p < end; ++p) {
                        int src_idx = list.source_ids[static_cast<size_t>(p)];
                        const double* __restrict__ M = multipolePtr(src_idx);
                        // Classical GR M2L: fixed-size Cartesian/Taylor translation, no list logic here.
                        for (int beta_idx = 0; beta_idx < Coeffs; ++beta_idx) {
                            const double* __restrict__ row = T + static_cast<size_t>(beta_idx) * Coeffs;
                            long double acc = static_cast<long double>(L[beta_idx]);
                            for (int alpha_idx = 0; alpha_idx < Coeffs; ++alpha_idx) {
                                acc += static_cast<long double>(row[alpha_idx]) *
                                       static_cast<long double>(M[alpha_idx]);
                            }
                            L[beta_idx] = static_cast<double>(acc);
                        }
                    }
                }
            }
        }
        if (logging_enabled) {
            std::cout << "FMM_UNIFORM_M2L_TIME: " << (MPI_Wtime() - t0) << std::endl;
        }
    }

    void runUniformM2LKernelGeneric(int coeffs) {
        double t0 = logging_enabled ? MPI_Wtime() : 0.0;
        for (int level = 1; level <= leaf_level_; ++level) {
            const auto& lists = m2l_lists_[static_cast<size_t>(level)];
            const auto& tables = m2l_tables_[static_cast<size_t>(level)];
            #pragma omp parallel for schedule(static)
            for (size_t idx = 0; idx < lists.size(); ++idx) {
                const auto& list = lists[idx];
                double* __restrict__ L = localPtr(list.target_id);
                for (int offset_id : list.offset_ids) {
                    const double* __restrict__ T = tables[static_cast<size_t>(offset_id)].data();
                    int start = list.offset_start[static_cast<size_t>(offset_id)];
                    int end = list.offset_end[static_cast<size_t>(offset_id)];
                    for (int p = start; p < end; ++p) {
                        int src_idx = list.source_ids[static_cast<size_t>(p)];
                        const double* __restrict__ M = multipolePtr(src_idx);
                        // Classical GR M2L: fixed-size Cartesian/Taylor translation, no list logic here.
                        for (int beta_idx = 0; beta_idx < coeffs; ++beta_idx) {
                            const double* __restrict__ row = T + static_cast<size_t>(beta_idx) * coeffs;
                            long double acc = static_cast<long double>(L[beta_idx]);
                            for (int alpha_idx = 0; alpha_idx < coeffs; ++alpha_idx) {
                                acc += static_cast<long double>(row[alpha_idx]) *
                                       static_cast<long double>(M[alpha_idx]);
                            }
                            L[beta_idx] = static_cast<double>(acc);
                        }
                    }
                }
            }
        }
        if (logging_enabled) {
            std::cout << "FMM_UNIFORM_M2L_TIME: " << (MPI_Wtime() - t0) << std::endl;
        }
    }

    void computeLocals() {
        if (adaptive_ || params_.uniform_mac_lists) {
            computeLocalsAdaptive();
            return;
        }
        int ncoeff = static_cast<int>(kernel_.multi.size());
        #pragma omp parallel for schedule(static)
        for (size_t idx = 0; idx < nodes_.size(); ++idx) {
            std::fill(localPtr(static_cast<int>(idx)), localPtr(static_cast<int>(idx)) + ncoeff, 0.0);
        }

        if (m2l_coeffs_.empty()) {
            buildM2LCoeffs();
        }
        buildM2LTables();
        if (m2l_lists_dirty_ || m2l_lists_.empty()) {
            buildUniformM2LLists();
        }

#ifndef NDEBUG
        m2l_exec_hash_lookups_ = 0;
#endif
        if (logging_enabled) {
            static bool warned_uniform_p = false;
            if (!warned_uniform_p && !(kernel_.p == 3 || kernel_.p == 4 || kernel_.p == 5 || kernel_.p == 6)) {
                std::cout << "Warning: uniform M2L using generic kernel for p=" << kernel_.p
                          << " (ncoeff=" << ncoeff << ")" << std::endl;
                warned_uniform_p = true;
            }
        }
        switch (kernel_.p) {
            case 3:
                runUniformM2LKernelFixed<20>();
                break;
            case 4:
                runUniformM2LKernelFixed<35>();
                break;
            case 5:
                runUniformM2LKernelFixed<56>();
                break;
            case 6:
                runUniformM2LKernelFixed<84>();
                break;
            default:
                runUniformM2LKernelGeneric(ncoeff);
                break;
        }

#ifndef NDEBUG
        assert(m2l_exec_hash_lookups_ == 0 && "M2L execution must not use hash lookups");
#endif
#ifndef NDEBUG
        if (logging_enabled) {
            std::cout << "FMM_UNIFORM_M2L_PAIRS: total=" << m2l_total_pairs_
                      << " min=" << m2l_min_pairs_
                      << " avg=" << m2l_avg_pairs_
                      << " max=" << m2l_max_pairs_ << std::endl;
        }
#endif

        for (int level = 0; level < leaf_level_; ++level) {
            #pragma omp parallel for schedule(static)
            for (size_t idx = 0; idx < level_nodes_[level].size(); ++idx) {
                int node_idx = level_nodes_[level][idx];
                const auto& parent = nodes_[node_idx];
                for (int child_idx : parent.children) {
                    if (child_idx < 0) {
                        continue;
                    }
                    auto& child = nodes_[child_idx];
                    int child_offset = (child.ix & 1) | ((child.iy & 1) << 1) | ((child.iz & 1) << 2);
                    const auto& shift_powers = child_shift_powers_l2l_[level][child_offset];

                    for (int alpha_idx = 0; alpha_idx < ncoeff; ++alpha_idx) {
                        long double src = static_cast<long double>(localPtr(node_idx)[alpha_idx]);
                        if (src == 0.0) {
                            continue;
                        }
                        for (const auto& term : kernel_.translate_terms[alpha_idx]) {
                            long double acc = static_cast<long double>(localPtr(child_idx)[term.beta]);
                            acc += static_cast<long double>(term.coeff) *
                                   static_cast<long double>(shift_powers[term.diff]) * src;
                            localPtr(child_idx)[term.beta] = static_cast<double>(acc);
                        }
                    }
                }
            }
        }

    }

    void computeLocalsAdaptive() {
        double t0 = logging_enabled ? MPI_Wtime() : 0.0;
        int ncoeff = static_cast<int>(kernel_.multi.size());
        #pragma omp parallel for schedule(static)
        for (size_t idx = 0; idx < nodes_.size(); ++idx) {
            std::fill(localPtr(static_cast<int>(idx)), localPtr(static_cast<int>(idx)) + ncoeff, 0.0);
        }

        const bool use_shared_cache = params_.adaptive_shared_cache;
        constexpr int cache_shards = 64;
        using CacheKey = fmm_detail::M2LCacheKey;
        using CacheHash = fmm_detail::M2LCacheHash;
        std::array<std::unordered_map<CacheKey, std::vector<double>, CacheHash>, cache_shards> shared_cache{};
        std::array<std::mutex, cache_shards> shared_locks{};

        #pragma omp parallel
        {
            std::unordered_map<CacheKey, std::vector<double>, CacheHash> m2l_cache;
            struct CrossKey {
                int level = 0;
                int dx = 0;
                int dy = 0;
                int dz = 0;
                bool operator==(const CrossKey& other) const {
                    return level == other.level && dx == other.dx && dy == other.dy && dz == other.dz;
                }
            };
            struct CrossHash {
                size_t operator()(const CrossKey& key) const {
                    size_t h = static_cast<size_t>(key.level);
                    h = h * 1315423911u + static_cast<size_t>(key.dx);
                    h = h * 2654435761u + static_cast<size_t>(key.dy);
                    h = h * 97531u + static_cast<size_t>(key.dz);
                    return h;
                }
            };
            std::unordered_map<CrossKey, std::vector<double>, CrossHash> cross_cache;

            auto fetch_shared = [&](const CacheKey& key, std::vector<double>& out) -> bool {
                if (!use_shared_cache) {
                    return false;
                }
                size_t shard = CacheHash{}(key) % static_cast<size_t>(cache_shards);
                std::lock_guard<std::mutex> guard(shared_locks[shard]);
                auto it = shared_cache[shard].find(key);
                if (it == shared_cache[shard].end()) {
                    return false;
                }
                out = it->second;
                return true;
            };

            auto store_shared = [&](const CacheKey& key, const std::vector<double>& value) {
                if (!use_shared_cache) {
                    return;
                }
                size_t shard = CacheHash{}(key) % static_cast<size_t>(cache_shards);
                std::lock_guard<std::mutex> guard(shared_locks[shard]);
                auto it = shared_cache[shard].find(key);
                if (it == shared_cache[shard].end()) {
                    shared_cache[shard].emplace(key, value);
                }
            };

            #pragma omp for schedule(static)
            for (size_t idx = 0; idx < nodes_.size(); ++idx) {
                auto& target = nodes_[idx];
                if (target.v_list.empty() && target.w_list.empty() && target.x_list.empty()) {
                    continue;
                }
                auto apply_m2l = [&](int src_idx) {
                    const auto& source = nodes_[src_idx];
                    if (source.mass == 0.0 && source.remote_mass == 0.0) {
                        return;
                    }

                    const std::vector<double>* coeffs_ptr = nullptr;
                    std::vector<double> coeffs_tmp;
                    if (source.level == target.level) {
                        int dx_i = source.ix - target.ix;
                        int dy_i = source.iy - target.iy;
                        int dz_i = source.iz - target.iz;
                        if (std::abs(dx_i) <= fmm_detail::kOffsetRadius &&
                            std::abs(dy_i) <= fmm_detail::kOffsetRadius &&
                            std::abs(dz_i) <= fmm_detail::kOffsetRadius &&
                            static_cast<size_t>(source.level) < m2l_coeffs_.size()) {
                            coeffs_ptr = &m2l_coeffs_[static_cast<size_t>(source.level)]
                                [fmm_detail::offsetIndex(dx_i, dy_i, dz_i)];
                        } else {
                            CacheKey key{source.level, dx_i, dy_i, dz_i};
                            auto it = m2l_cache.find(key);
                            if (it == m2l_cache.end()) {
                                bool got_shared = fetch_shared(key, coeffs_tmp);
                                if (!got_shared) {
                                    double cell = level_size_[static_cast<size_t>(source.level)];
                                    coeffs_tmp = fmm_detail::computeKernelSeries(
                                        dx_i * cell, dy_i * cell, dz_i * cell, params_.softening, kernel_);
                                    store_shared(key, coeffs_tmp);
                                }
                                auto inserted = m2l_cache.emplace(key, std::move(coeffs_tmp));
                                coeffs_ptr = &inserted.first->second;
                            } else {
                                coeffs_ptr = &it->second;
                            }
                        }
                    } else {
                        int max_level = std::max(source.level, target.level);
                        int shift_a = max_level - source.level;
                        int shift_b = max_level - target.level;
                        int dx_i = ((source.ix * 2 + 1) << shift_a) - ((target.ix * 2 + 1) << shift_b);
                        int dy_i = ((source.iy * 2 + 1) << shift_a) - ((target.iy * 2 + 1) << shift_b);
                        int dz_i = ((source.iz * 2 + 1) << shift_a) - ((target.iz * 2 + 1) << shift_b);
                        CrossKey key{max_level, dx_i, dy_i, dz_i};
                        auto it = cross_cache.find(key);
                        if (it == cross_cache.end()) {
                            double scale = root_size_ / static_cast<double>(1 << (max_level + 1));
                            double dx = static_cast<double>(dx_i) * scale;
                            double dy = static_cast<double>(dy_i) * scale;
                            double dz = static_cast<double>(dz_i) * scale;
                            coeffs_tmp = fmm_detail::computeKernelSeries(
                                dx, dy, dz, params_.softening, kernel_);
                            auto inserted = cross_cache.emplace(key, std::move(coeffs_tmp));
                            coeffs_ptr = &inserted.first->second;
                        } else {
                            coeffs_ptr = &it->second;
                        }
                    }

                    const auto& coeffs = *coeffs_ptr;
                    for (int beta_idx = 0; beta_idx < ncoeff; ++beta_idx) {
                        long double sum = 0.0L;
                        for (const auto& term : kernel_.m2l_terms[beta_idx]) {
                            long double moment = static_cast<long double>(multipolePtr(src_idx)[term.alpha]) +
                                                 static_cast<long double>(remoteMultipolePtr(src_idx)[term.alpha]);
                            sum += static_cast<long double>(term.coeff) * moment *
                                   static_cast<long double>(coeffs[term.gamma]);
                        }
                        localPtr(static_cast<int>(idx))[beta_idx] += static_cast<double>(sum);
                    }
                };

                for (int src_idx : target.v_list) {
                    apply_m2l(src_idx);
                }
                for (int src_idx : target.w_list) {
                    apply_m2l(src_idx);
                }
                for (int src_idx : target.x_list) {
                    apply_m2l(src_idx);
                }
            }
        }

        for (int level = 0; level < leaf_level_; ++level) {
            #pragma omp parallel for schedule(static)
            for (size_t idx = 0; idx < level_nodes_[level].size(); ++idx) {
                int node_idx = level_nodes_[level][idx];
                const auto& parent = nodes_[node_idx];
                for (int child_idx : parent.children) {
                    if (child_idx < 0) {
                        continue;
                    }
                    auto& child = nodes_[child_idx];
                    int child_offset = (child.ix & 1) | ((child.iy & 1) << 1) | ((child.iz & 1) << 2);
                    const auto& shift_powers = child_shift_powers_l2l_[level][child_offset];

                    for (int alpha_idx = 0; alpha_idx < ncoeff; ++alpha_idx) {
                        long double src = static_cast<long double>(localPtr(node_idx)[alpha_idx]);
                        if (src == 0.0) {
                            continue;
                        }
                        for (const auto& term : kernel_.translate_terms[alpha_idx]) {
                            long double acc = static_cast<long double>(localPtr(child_idx)[term.beta]);
                            acc += static_cast<long double>(term.coeff) *
                                   static_cast<long double>(shift_powers[term.diff]) * src;
                            localPtr(child_idx)[term.beta] = static_cast<double>(acc);
                        }
                    }
                }
            }
        }

        if (logging_enabled) {
            std::cout << "FMM_ADAPTIVE_LOCALS_TIME: " << (MPI_Wtime() - t0) << std::endl;
        }
    }

    int locateLeaf(const Position& pos) const {
        double max_x = min_corner_.x + root_size_;
        double max_y = min_corner_.y + root_size_;
        double max_z = min_corner_.z + root_size_;
        if (pos.x < min_corner_.x || pos.x > max_x ||
            pos.y < min_corner_.y || pos.y > max_y ||
            pos.z < min_corner_.z || pos.z > max_z) {
            return -1;
        }
        if (!adaptive_) {
            int dim = 1 << leaf_level_;
            int ix = coordToIndex(pos.x, min_corner_.x, dim);
            int iy = coordToIndex(pos.y, min_corner_.y, dim);
            int iz = coordToIndex(pos.z, min_corner_.z, dim);
            return lookupIndex(leaf_level_, ix, iy, iz);
        }
        int node_idx = 0;
        while (true) {
            const auto& node = nodes_[node_idx];
            if (isLeaf(node_idx)) {
                return node_idx;
            }
            int child_offset = 0;
            if (pos.x >= node.center.x) {
                child_offset |= 1;
            }
            if (pos.y >= node.center.y) {
                child_offset |= 2;
            }
            if (pos.z >= node.center.z) {
                child_offset |= 4;
            }
            int child_idx = node.children[child_offset];
            if (child_idx < 0) {
                return node_idx;
            }
            node_idx = child_idx;
        }
    }

    bool adaptiveContainsTarget(const fmm_detail::FmmNode& node, const Position& target) const {
        double half = 0.5 * node.size;
        double eps = 1e-12 * node.size;
        return std::abs(target.x - node.center.x) <= (half + eps) &&
               std::abs(target.y - node.center.y) <= (half + eps) &&
               std::abs(target.z - node.center.z) <= (half + eps);
    }

    // Legacy helper: not used by current traversal (kept for future MAC variants).
    bool adaptiveMacAccept(const fmm_detail::FmmNode& node, double dist) const {
        if (params_.adaptive_theta <= 0.0) {
            return false;
        }
        if (dist <= fmm_detail::kTiny) {
            return false;
        }
        double err_est = 0.0;
        if (node.rms_radius > 0.0) {
            double ratio = node.rms_radius / dist;
            err_est = std::pow(ratio, kernel_.p + 1);
        }
        double lhs = node.size / dist;
        double rhs = params_.adaptive_theta / (1.0 + err_est);
        return lhs < rhs;
    }

    // Legacy helper: not used by current traversal (kept for future MAC variants).
    void accumulateMultipoleAtTarget(const fmm_detail::FmmNode& node,
                                     const std::vector<double>& multipole,
                                     double multipole_mass,
                                     const Position& target,
                                     double& phi,
                                     double& gx,
                                     double& gy,
                                     double& gz,
                                     bool need_pot,
                                     bool need_acc) const {
        if (multipole_mass == 0.0) {
            return;
        }
        double dx = node.center.x - target.x;
        double dy = node.center.y - target.y;
        double dz = node.center.z - target.z;
        double soft = params_.softening;

        if (kernel_.p == 0) {
            double dist2 = dx * dx + dy * dy + dz * dz;
            if (dist2 <= 0.0) {
                return;
            }
            dist2 += soft * soft;
            double inv = 1.0 / std::sqrt(dist2);
            if (need_pot) {
                phi += multipole_mass * inv;
            }
            if (need_acc) {
                double inv3 = inv * inv * inv;
                gx += -multipole_mass * dx * inv3;
                gy += -multipole_mass * dy * inv3;
                gz += -multipole_mass * dz * inv3;
            }
            return;
        }

        std::vector<double> series = fmm_detail::computeKernelSeries(dx, dy, dz, soft, kernel_);
        int ncoeff = static_cast<int>(kernel_.multi.size());
        for (int mi_idx = 0; mi_idx < ncoeff; ++mi_idx) {
            const auto& mi = kernel_.multi[mi_idx];
            double coeff = multipole[mi_idx] * kernel_.alpha_factorial[mi_idx];
            int gamma_idx = kernel_.index2(mi.x, mi.y, mi.z);
            if (need_pot) {
                phi += coeff * series[static_cast<size_t>(gamma_idx)];
            }
            if (need_acc) {
                int idx_x = kernel_.index2(mi.x + 1, mi.y, mi.z);
                int idx_y = kernel_.index2(mi.x, mi.y + 1, mi.z);
                int idx_z = kernel_.index2(mi.x, mi.y, mi.z + 1);
                gx += coeff * (mi.x + 1) * series[static_cast<size_t>(idx_x)];
                gy += coeff * (mi.y + 1) * series[static_cast<size_t>(idx_y)];
                gz += coeff * (mi.z + 1) * series[static_cast<size_t>(idx_z)];
            }
        }
    }

    void evaluateTargetsAdaptive(const std::vector<Position>& targets,
                                 std::vector<Acceleration>* acc,
                                 std::vector<double>* pot,
                                 double G) const {
        bool need_acc = (acc != nullptr);
        bool need_pot = (pot != nullptr);
        size_t n = targets.size();
        if (need_acc) {
            acc->assign(n, Acceleration{0.0, 0.0, 0.0});
        }
        if (need_pot) {
            pot->assign(n, 0.0);
        }

        const auto& positions = *positions_;
        const auto& masses = *masses_;
        int p = kernel_.p;
        int ncoeff = static_cast<int>(kernel_.multi.size());
        double soft = params_.softening;

        long long fallback_count = 0;
        #pragma omp parallel reduction(+:fallback_count)
        {
            std::vector<double> pow_x(p + 1, 1.0);
            std::vector<double> pow_y(p + 1, 1.0);
            std::vector<double> pow_z(p + 1, 1.0);

            #pragma omp for schedule(static)
            for (size_t i = 0; i < n; ++i) {
                int leaf_idx = locateLeaf(targets[i]);
                if (leaf_idx < 0) {
                    fallback_count += 1;
                    double phi = 0.0;
                    double gx = 0.0;
                    double gy = 0.0;
                    double gz = 0.0;
                    fmm_detail::directSumAll(masses, positions, targets[i], soft,
                                             need_pot, need_acc, phi, gx, gy, gz);
                    if (need_acc) {
                        (*acc)[i].ax = -G * gx;
                        (*acc)[i].ay = -G * gy;
                        (*acc)[i].az = -G * gz;
                    }
                    if (need_pot) {
                        (*pot)[i] = phi;
                    }
                    continue;
                }

                const auto& leaf = nodes_[leaf_idx];
                double dx = leaf.center.x - targets[i].x;
                double dy = leaf.center.y - targets[i].y;
                double dz = leaf.center.z - targets[i].z;

                pow_x[0] = 1.0;
                pow_y[0] = 1.0;
                pow_z[0] = 1.0;
                for (int k = 1; k <= p; ++k) {
                    pow_x[k] = pow_x[k - 1] * dx;
                    pow_y[k] = pow_y[k - 1] * dy;
                    pow_z[k] = pow_z[k - 1] * dz;
                }

                double phi = 0.0;
                double gx = 0.0;
                double gy = 0.0;
                double gz = 0.0;

                for (int mi_idx = 0; mi_idx < ncoeff; ++mi_idx) {
                    const auto& mi = kernel_.multi[mi_idx];
                    double basis = pow_x[mi.x] * pow_y[mi.y] * pow_z[mi.z];
                    double coeff = localPtr(leaf_idx)[mi_idx];
                    if (need_pot) {
                        phi += coeff * basis;
                    }
                    if (need_acc) {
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
                }

                for (int neighbor_idx : leaf.neighbors) {
                    forEachParticleInLeaf(neighbor_idx, [&](int body) {
                        const auto& src_pos = positions[static_cast<size_t>(body)];
                        double rx = src_pos.x - targets[i].x;
                        double ry = src_pos.y - targets[i].y;
                        double rz = src_pos.z - targets[i].z;
                        double dist2 = rx * rx + ry * ry + rz * rz;
                        if (dist2 <= 0.0) {
                            return;
                        }
                        dist2 += soft * soft;
                        double inv = 1.0 / std::sqrt(dist2);
                        double mass = masses[static_cast<size_t>(body)];
                        if (need_pot) {
                            phi += mass * inv;
                        }
                        if (need_acc) {
                            double inv3 = inv * inv * inv;
                            gx += -mass * rx * inv3;
                            gy += -mass * ry * inv3;
                            gz += -mass * rz * inv3;
                        }
                    });
                }

                if (need_acc) {
                    (*acc)[i].ax = -G * gx;
                    (*acc)[i].ay = -G * gy;
                    (*acc)[i].az = -G * gz;
                }
                if (need_pot) {
                    (*pot)[i] = phi;
                }
            }
        }
    }

    void evaluateTargets(const std::vector<Position>& targets,
                         std::vector<Acceleration>* acc,
                         std::vector<double>* pot,
                         double G) const {
        if (adaptive_) {
            evaluateTargetsAdaptive(targets, acc, pot, G);
            return;
        }
        bool need_acc = (acc != nullptr);
        bool need_pot = (pot != nullptr);
        size_t n = targets.size();
        if (need_acc) {
            acc->assign(n, Acceleration{0.0, 0.0, 0.0});
        }
        if (need_pot) {
            pot->assign(n, 0.0);
        }

        const auto& positions = *positions_;
        const auto& masses = *masses_;
        int p = kernel_.p;
        int ncoeff = static_cast<int>(kernel_.multi.size());
        double soft = params_.softening;

        long long fallback_count = 0;
        #pragma omp parallel reduction(+:fallback_count)
        {
            std::vector<double> pow_x(p + 1, 1.0);
            std::vector<double> pow_y(p + 1, 1.0);
            std::vector<double> pow_z(p + 1, 1.0);

            #pragma omp for schedule(static)
            for (size_t i = 0; i < n; ++i) {
                int leaf_idx = locateLeaf(targets[i]);
                if (leaf_idx < 0) {
                    fallback_count += 1;
                    double phi = 0.0;
                    double gx = 0.0;
                    double gy = 0.0;
                    double gz = 0.0;
                    fmm_detail::directSumAll(masses, positions, targets[i], soft,
                                             need_pot, need_acc, phi, gx, gy, gz);
                    if (need_acc) {
                        (*acc)[i].ax = -G * gx;
                        (*acc)[i].ay = -G * gy;
                        (*acc)[i].az = -G * gz;
                    }
                    if (need_pot) {
                        (*pot)[i] = phi;
                    }
                    continue;
                }
                const auto& leaf = nodes_[leaf_idx];
                double dx = leaf.center.x - targets[i].x;
                double dy = leaf.center.y - targets[i].y;
                double dz = leaf.center.z - targets[i].z;

                pow_x[0] = 1.0;
                pow_y[0] = 1.0;
                pow_z[0] = 1.0;
                for (int k = 1; k <= p; ++k) {
                    pow_x[k] = pow_x[k - 1] * dx;
                    pow_y[k] = pow_y[k - 1] * dy;
                    pow_z[k] = pow_z[k - 1] * dz;
                }

                double phi = 0.0;
                double gx = 0.0;
                double gy = 0.0;
                double gz = 0.0;

                for (int mi_idx = 0; mi_idx < ncoeff; ++mi_idx) {
                    const auto& mi = kernel_.multi[mi_idx];
                    double basis = pow_x[mi.x] * pow_y[mi.y] * pow_z[mi.z];
                    double coeff = localPtr(leaf_idx)[mi_idx];
                    if (need_pot) {
                        phi += coeff * basis;
                    }
                    if (need_acc) {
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
                }

                for (int neighbor_idx : leaf.neighbors) {
                    const auto& neighbor = nodes_[neighbor_idx];
                    for (int body : neighbor.particles) {
                        const auto& src_pos = positions[static_cast<size_t>(body)];
                        double rx = src_pos.x - targets[i].x;
                        double ry = src_pos.y - targets[i].y;
                        double rz = src_pos.z - targets[i].z;
                        double dist2 = rx * rx + ry * ry + rz * rz;
                        if (dist2 <= 0.0) {
                            continue;
                        }
                        dist2 += soft * soft;
                        double inv = 1.0 / std::sqrt(dist2);
                        double mass = masses[static_cast<size_t>(body)];
                        if (need_pot) {
                            phi += mass * inv;
                        }
                        if (need_acc) {
                            double inv3 = inv * inv * inv;
                            gx += -mass * rx * inv3;
                            gy += -mass * ry * inv3;
                            gz += -mass * rz * inv3;
                        }
                    }
                }
                if (need_acc) {
                    (*acc)[i].ax = -G * gx;
                    (*acc)[i].ay = -G * gy;
                    (*acc)[i].az = -G * gz;
                }
                if (need_pot) {
                    (*pot)[i] = phi;
                }
            }
        }

        if (logging_enabled && fallback_count > 0) {
            std::cout << "FMM_EMPTY_LEAF_FALLBACK: " << fallback_count << std::endl;
        }
    }
};
void computeAccelerationsFMM(const std::vector<double>& masses,
                             const std::vector<Position>& positions,
                             const std::vector<double>& local_masses,
                             const std::vector<Position>& local_positions,
                             std::vector<Acceleration>& local_accelerations,
                             double G,
                             FmmTree*& tree,
                             const FmmParameters& params) {
    (void)local_masses;
    double build_start = logging_enabled ? MPI_Wtime() : 0.0;
    bool reused_tree = false;
    if (tree != nullptr) {
        reused_tree = tree->update(masses, positions, params);
    }
    if (!reused_tree) {
        delete tree;
        tree = new FmmTree(masses, positions, params);
    }
    if (logging_enabled) {
        std::cout << "FMM_BUILD_TIME: " << (MPI_Wtime() - build_start) << std::endl;
        std::cout << "FMM_TREE_REUSED: " << (reused_tree ? 1 : 0) << std::endl;
    }
    double eval_start = logging_enabled ? MPI_Wtime() : 0.0;
    tree->evaluateAccelerations(local_positions, local_accelerations, G);
    if (logging_enabled) {
        std::cout << "FMM_EVAL_TIME: " << (MPI_Wtime() - eval_start) << std::endl;
    }
}

namespace {
int fmmCoeffCount(int order) {
    int p = std::max(0, order);
    return (p + 1) * (p + 2) * (p + 3) / 6;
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
}  // namespace

bool buildFmmBroadcastData(const std::vector<double>& masses,
                           const std::vector<Position>& positions,
                           const FmmParameters& params,
                           FmmBroadcastData& out) {
    if (positions.empty()) {
        out = FmmBroadcastData{};
        return false;
    }
    if (params.adaptive) {
        std::cerr << "Warning: broadcast FMM does not support adaptive trees. "
                     "Use distributed FMM instead." << std::endl;
        out = FmmBroadcastData{};
        return false;
    }
    auto start = MPI_Wtime();
    FmmTree tree(masses, positions, params);
    tree.exportLeafData(out);
    if (logging_enabled) {
        std::cout << "FMM_BUILD_TIME: " << (MPI_Wtime() - start) << std::endl;
    }
    return true;
}

void evaluateFmmBroadcastAccelerations(const FmmBroadcastData& data,
                                       const std::vector<double>& masses,
                                       const std::vector<Position>& positions,
                                       const std::vector<Position>& targets,
                                       std::vector<Acceleration>& acc,
                                       double G) {
    double eval_start = logging_enabled ? MPI_Wtime() : 0.0;
    size_t n = targets.size();
    acc.assign(n, Acceleration{0.0, 0.0, 0.0});

    int p = data.order;
    int ncoeff = fmmCoeffCount(p);
    int leaf_level = data.leaf_level;
    int dim = 1 << leaf_level;
    double root_size = data.root_size;
    double soft = data.softening;
    const Position& min_corner = data.min_corner;

    std::unordered_map<int, int> leaf_map;
    leaf_map.reserve(data.leaf_ix.size());
    for (size_t i = 0; i < data.leaf_ix.size(); ++i) {
        int key = gridIndex(leaf_level, data.leaf_ix[i], data.leaf_iy[i], data.leaf_iz[i]);
        leaf_map[key] = static_cast<int>(i);
    }

    long long fallback_count = 0;
    #pragma omp parallel reduction(+:fallback_count)
    {
        std::vector<double> pow_x(p + 1, 1.0);
        std::vector<double> pow_y(p + 1, 1.0);
        std::vector<double> pow_z(p + 1, 1.0);

        #pragma omp for schedule(static)
        for (size_t i = 0; i < n; ++i) {
            const auto& target = targets[i];

            double max_x = min_corner.x + root_size;
            double max_y = min_corner.y + root_size;
            double max_z = min_corner.z + root_size;
            if (target.x < min_corner.x || target.x > max_x ||
                target.y < min_corner.y || target.y > max_y ||
                target.z < min_corner.z || target.z > max_z) {
                fallback_count += 1;
                double phi = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
                fmm_detail::directSumAll(masses, positions, target, soft,
                                         false, true, phi, gx, gy, gz);
                acc[i].ax = -G * gx;
                acc[i].ay = -G * gy;
                acc[i].az = -G * gz;
                continue;
            }

            int ix = coordToIndex(target.x, min_corner.x, root_size, dim);
            int iy = coordToIndex(target.y, min_corner.y, root_size, dim);
            int iz = coordToIndex(target.z, min_corner.z, root_size, dim);
            int key = gridIndex(leaf_level, ix, iy, iz);
            auto it = leaf_map.find(key);
            if (it == leaf_map.end()) {
                fallback_count += 1;
                double phi = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
                fmm_detail::directSumAll(masses, positions, target, soft,
                                         false, true, phi, gx, gy, gz);
                acc[i].ax = -G * gx;
                acc[i].ay = -G * gy;
                acc[i].az = -G * gz;
                continue;
            }
            int leaf_idx = it->second;

            double cx = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u];
            double cy = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u + 1u];
            double cz = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u + 2u];
            double dx = cx - target.x;
            double dy = cy - target.y;
            double dz = cz - target.z;

            pow_x[0] = 1.0;
            pow_y[0] = 1.0;
            pow_z[0] = 1.0;
            for (int k = 1; k <= p; ++k) {
                pow_x[k] = pow_x[k - 1] * dx;
                pow_y[k] = pow_y[k - 1] * dy;
                pow_z[k] = pow_z[k - 1] * dz;
            }

            double gx = 0.0, gy = 0.0, gz = 0.0;
            const double* local = data.leaf_local.data() +
                                  static_cast<size_t>(leaf_idx) * static_cast<size_t>(ncoeff);
            int coeff_idx = 0;
            for (int nsum = 0; nsum <= p; ++nsum) {
                for (int x = 0; x <= nsum; ++x) {
                    for (int y = 0; y <= (nsum - x); ++y) {
                        int z = nsum - x - y;
                        double coeff = local[coeff_idx];
                        if (x > 0) {
                            gx += x * coeff * pow_x[x - 1] * pow_y[y] * pow_z[z];
                        }
                        if (y > 0) {
                            gy += y * coeff * pow_x[x] * pow_y[y - 1] * pow_z[z];
                        }
                        if (z > 0) {
                            gz += z * coeff * pow_x[x] * pow_y[y] * pow_z[z - 1];
                        }
                        ++coeff_idx;
                    }
                }
            }

            int neigh_start = data.neighbor_offsets[static_cast<size_t>(leaf_idx)];
            int neigh_end = data.neighbor_offsets[static_cast<size_t>(leaf_idx) + 1u];
            for (int ni = neigh_start; ni < neigh_end; ++ni) {
                int nleaf = data.neighbors[static_cast<size_t>(ni)];
                int part_start = data.particle_offsets[static_cast<size_t>(nleaf)];
                int part_end = data.particle_offsets[static_cast<size_t>(nleaf) + 1u];
                for (int pi = part_start; pi < part_end; ++pi) {
                    int body = data.particles[static_cast<size_t>(pi)];
                    const auto& src_pos = positions[static_cast<size_t>(body)];
                    double rx = src_pos.x - target.x;
                    double ry = src_pos.y - target.y;
                    double rz = src_pos.z - target.z;
                    double dist2 = rx * rx + ry * ry + rz * rz;
                    if (dist2 <= 0.0) {
                        continue;
                    }
                    dist2 += soft * soft;
                    double inv = 1.0 / std::sqrt(dist2);
                    double inv3 = inv * inv * inv;
                    double mass = masses[static_cast<size_t>(body)];
                    gx += -mass * rx * inv3;
                    gy += -mass * ry * inv3;
                    gz += -mass * rz * inv3;
                }
            }

            acc[i].ax = -G * gx;
            acc[i].ay = -G * gy;
            acc[i].az = -G * gz;
        }
    }

    if (logging_enabled) {
        if (fallback_count > 0) {
            std::cout << "FMM_EMPTY_LEAF_FALLBACK: " << fallback_count << std::endl;
        }
        std::cout << "FMM_EVAL_TIME: " << (MPI_Wtime() - eval_start) << std::endl;
    }
}

void evaluateFmmBroadcastPotentials(const FmmBroadcastData& data,
                                    const std::vector<double>& masses,
                                    const std::vector<Position>& positions,
                                    const std::vector<Position>& targets,
                                    std::vector<double>& pot) {
    size_t n = targets.size();
    pot.assign(n, 0.0);

    int p = data.order;
    int ncoeff = fmmCoeffCount(p);
    int leaf_level = data.leaf_level;
    int dim = 1 << leaf_level;
    double root_size = data.root_size;
    double soft = data.softening;
    const Position& min_corner = data.min_corner;

    std::unordered_map<int, int> leaf_map;
    leaf_map.reserve(data.leaf_ix.size());
    for (size_t i = 0; i < data.leaf_ix.size(); ++i) {
        int key = gridIndex(leaf_level, data.leaf_ix[i], data.leaf_iy[i], data.leaf_iz[i]);
        leaf_map[key] = static_cast<int>(i);
    }

    long long fallback_count = 0;
    #pragma omp parallel reduction(+:fallback_count)
    {
        std::vector<double> pow_x(p + 1, 1.0);
        std::vector<double> pow_y(p + 1, 1.0);
        std::vector<double> pow_z(p + 1, 1.0);

        #pragma omp for schedule(static)
        for (size_t i = 0; i < n; ++i) {
            const auto& target = targets[i];

            double max_x = min_corner.x + root_size;
            double max_y = min_corner.y + root_size;
            double max_z = min_corner.z + root_size;
            if (target.x < min_corner.x || target.x > max_x ||
                target.y < min_corner.y || target.y > max_y ||
                target.z < min_corner.z || target.z > max_z) {
                fallback_count += 1;
                double phi = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
                fmm_detail::directSumAll(masses, positions, target, soft,
                                         true, false, phi, gx, gy, gz);
                pot[i] = phi;
                continue;
            }

            int ix = coordToIndex(target.x, min_corner.x, root_size, dim);
            int iy = coordToIndex(target.y, min_corner.y, root_size, dim);
            int iz = coordToIndex(target.z, min_corner.z, root_size, dim);
            int key = gridIndex(leaf_level, ix, iy, iz);
            auto it = leaf_map.find(key);
            if (it == leaf_map.end()) {
                fallback_count += 1;
                double phi = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
                fmm_detail::directSumAll(masses, positions, target, soft,
                                         true, false, phi, gx, gy, gz);
                pot[i] = phi;
                continue;
            }
            int leaf_idx = it->second;

            double cx = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u];
            double cy = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u + 1u];
            double cz = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u + 2u];
            double dx = cx - target.x;
            double dy = cy - target.y;
            double dz = cz - target.z;

            pow_x[0] = 1.0;
            pow_y[0] = 1.0;
            pow_z[0] = 1.0;
            for (int k = 1; k <= p; ++k) {
                pow_x[k] = pow_x[k - 1] * dx;
                pow_y[k] = pow_y[k - 1] * dy;
                pow_z[k] = pow_z[k - 1] * dz;
            }

            double phi = 0.0;
            const double* local = data.leaf_local.data() +
                                  static_cast<size_t>(leaf_idx) * static_cast<size_t>(ncoeff);
            int coeff_idx = 0;
            for (int nsum = 0; nsum <= p; ++nsum) {
                for (int x = 0; x <= nsum; ++x) {
                    for (int y = 0; y <= (nsum - x); ++y) {
                        int z = nsum - x - y;
                        phi += local[coeff_idx] * pow_x[x] * pow_y[y] * pow_z[z];
                        ++coeff_idx;
                    }
                }
            }

            int neigh_start = data.neighbor_offsets[static_cast<size_t>(leaf_idx)];
            int neigh_end = data.neighbor_offsets[static_cast<size_t>(leaf_idx) + 1u];
            for (int ni = neigh_start; ni < neigh_end; ++ni) {
                int nleaf = data.neighbors[static_cast<size_t>(ni)];
                int part_start = data.particle_offsets[static_cast<size_t>(nleaf)];
                int part_end = data.particle_offsets[static_cast<size_t>(nleaf) + 1u];
                for (int pi = part_start; pi < part_end; ++pi) {
                    int body = data.particles[static_cast<size_t>(pi)];
                    const auto& src_pos = positions[static_cast<size_t>(body)];
                    double rx = src_pos.x - target.x;
                    double ry = src_pos.y - target.y;
                    double rz = src_pos.z - target.z;
                    double dist2 = rx * rx + ry * ry + rz * rz;
                    if (dist2 <= 0.0) {
                        continue;
                    }
                    dist2 += soft * soft;
                    double inv = 1.0 / std::sqrt(dist2);
                    phi += masses[static_cast<size_t>(body)] * inv;
                }
            }

            pot[i] = phi;
        }
    }

    if (logging_enabled && fallback_count > 0) {
        std::cout << "FMM_EMPTY_LEAF_FALLBACK: " << fallback_count << std::endl;
    }
}

void computeGlobalEnergiesParallelFMMBroadcast(const FmmBroadcastData& data,
                                               const std::vector<double>& masses,
                                               const std::vector<Position>& positions,
                                               const std::vector<Position>& local_positions,
                                               const std::vector<Velocity>& local_velocities,
                                               double G,
                                               int rank, int size,
                                               const std::vector<int>& displs,
                                               const std::vector<int>& sendcounts,
                                               int local_n,
                                               double& kinetic_energy,
                                               double& potential_energy,
                                               double& total_energy,
                                               double& virial_equilibrium) {
    (void)size;
    (void)sendcounts;

    int start_i = displs[rank];
    double local_kinetic = 0.0;
    double local_potential = 0.0;

    #pragma omp parallel for reduction(+:local_kinetic) schedule(static)
    for (int i = 0; i < local_n; i++) {
        double v2 = local_velocities[i].vx * local_velocities[i].vx +
                    local_velocities[i].vy * local_velocities[i].vy +
                    local_velocities[i].vz * local_velocities[i].vz;
        local_kinetic += 0.5 * masses[start_i + i] * v2;
    }

    std::vector<double> local_potentials;
    evaluateFmmBroadcastPotentials(data, masses, positions, local_positions, local_potentials);
    #pragma omp parallel for reduction(+:local_potential) schedule(static)
    for (int i = 0; i < local_n; i++) {
        double phi = local_potentials[static_cast<size_t>(i)];
        local_potential += -G * masses[start_i + i] * phi;
    }

    double global_kinetic = 0.0;
    double global_potential = 0.0;
    MPI_Allreduce(&local_kinetic, &global_kinetic, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&local_potential, &global_potential, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    kinetic_energy = global_kinetic;
    potential_energy = global_potential * 0.5;
    total_energy = kinetic_energy + potential_energy;
    virial_equilibrium = (potential_energy != 0.0)
        ? -2.0 * (kinetic_energy / potential_energy)
        : 0.0;
}

void computePotentialsFMM(const std::vector<Position>& local_positions,
                          std::vector<double>& local_potentials,
                          const FmmTree* tree) {
    if (tree == nullptr) {
        local_potentials.assign(local_positions.size(), 0.0);
        return;
    }
    tree->evaluatePotentials(local_positions, local_potentials);
}

void computeGlobalEnergiesParallelFMM(const std::vector<double>& masses,
                                      const std::vector<Position>& positions,
                                      const std::vector<Position>& local_positions,
                                      const std::vector<Velocity>& local_velocities,
                                      double G,
                                      int rank, int size,
                                      const std::vector<int>& displs,
                                      const std::vector<int>& sendcounts,
                                      int local_n,
                                      double& kinetic_energy,
                                      double& potential_energy,
                                      double& total_energy,
                                      double& virial_equilibrium,
                                      const FmmTree* tree,
                                      double softening) {
    (void)size;
    (void)sendcounts;

    int start_i = displs[rank];
    double local_kinetic = 0.0;
    double local_potential = 0.0;

    #pragma omp parallel for reduction(+:local_kinetic) schedule(static)
    for (int i = 0; i < local_n; i++) {
        double v2 = local_velocities[i].vx * local_velocities[i].vx +
                    local_velocities[i].vy * local_velocities[i].vy +
                    local_velocities[i].vz * local_velocities[i].vz;
        local_kinetic += 0.5 * masses[start_i + i] * v2;
    }

    if (tree != nullptr) {
        std::vector<double> local_potentials;
        tree->evaluatePotentials(local_positions, local_potentials);
        #pragma omp parallel for reduction(+:local_potential) schedule(static)
        for (int i = 0; i < local_n; i++) {
            double phi = local_potentials[i];
            local_potential += -G * masses[start_i + i] * phi;
        }
    } else {
        size_t N = masses.size();
        int end_i = start_i + local_n;
        #pragma omp parallel for reduction(+:local_potential) schedule(dynamic)
        for (int i = start_i; i < end_i; i++) {
            for (int j = i + 1; j < static_cast<int>(N); j++) {
                double dx = positions[j].x - positions[i].x;
                double dy = positions[j].y - positions[i].y;
                double dz = positions[j].z - positions[i].z;
                double distSqr = dx * dx + dy * dy + dz * dz;
                if (distSqr <= 0.0) {
                    continue;
                }
                distSqr += softening * softening;
                double dist = std::sqrt(distSqr);
                local_potential += -G * masses[i] * masses[j] / dist;
            }
        }
    }

    double global_kinetic = 0.0;
    double global_potential = 0.0;
    MPI_Allreduce(&local_kinetic, &global_kinetic, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&local_potential, &global_potential, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    kinetic_energy = global_kinetic;
    potential_energy = global_potential * 0.5;
    total_energy = kinetic_energy + potential_energy;
    virial_equilibrium = (potential_energy != 0.0)
        ? -2.0 * (kinetic_energy / potential_energy)
        : 0.0;
}

void destroyFmmTree(FmmTree*& tree) {
    delete tree;
    tree = nullptr;
}

FmmTree* buildFmmTreeDistributed(const std::vector<double>& masses,
                                 const std::vector<Position>& positions,
                                 size_t local_count,
                                 const FmmParameters& params) {
    return new FmmTree(masses, positions, params, local_count, true);
}

bool updateFmmTreeDistributed(FmmTree*& tree,
                              const std::vector<double>& masses,
                              const std::vector<Position>& positions,
                              size_t local_count,
                              const FmmParameters& params) {
    bool reused = false;
    if (tree != nullptr) {
        reused = tree->updateDistributed(masses, positions, local_count, params);
    }
    if (!reused) {
        delete tree;
        tree = new FmmTree(masses, positions, params, local_count, true);
    }
    return reused;
}

void recomputeFmmLocals(FmmTree* tree) {
    if (tree == nullptr) {
        return;
    }
    tree->recomputeLocals();
}

void evaluateFmmTreeAccelerations(const FmmTree* tree,
                                  const std::vector<Position>& targets,
                                  std::vector<Acceleration>& acc,
                                  double G) {
    if (tree == nullptr) {
        acc.assign(targets.size(), Acceleration{0.0, 0.0, 0.0});
        return;
    }
    tree->evaluateAccelerations(targets, acc, G);
}

void evaluateFmmTreePotentials(const FmmTree* tree,
                               const std::vector<Position>& targets,
                               std::vector<double>& pot) {
    if (tree == nullptr) {
        pot.assign(targets.size(), 0.0);
        return;
    }
    tree->evaluatePotentials(targets, pot);
}

void evaluateFmmTreeComponents(const FmmTree* tree,
                               const std::vector<Position>& targets,
                               std::vector<Acceleration>& acc_local,
                               std::vector<Acceleration>& acc_near,
                               double G) {
    if (tree == nullptr) {
        acc_local.assign(targets.size(), Acceleration{0.0, 0.0, 0.0});
        acc_near.assign(targets.size(), Acceleration{0.0, 0.0, 0.0});
        return;
    }
    tree->evaluateComponents(targets, acc_local, acc_near, G);
}

int fmmLeafLevel(const FmmTree* tree) {
    return tree ? tree->leafLevel() : 0;
}

Position fmmMinCorner(const FmmTree* tree) {
    return tree ? tree->minCorner() : Position{0.0, 0.0, 0.0};
}

double fmmRootSize(const FmmTree* tree) {
    return tree ? tree->rootSize() : 0.0;
}

int fmmLocateLeaf(const FmmTree* tree, const Position& pos) {
    return tree ? tree->locateLeafPublic(pos) : -1;
}

bool getFmmAdaptiveListStats(const FmmTree* tree, FmmAdaptiveListStats* out) {
    if (out == nullptr) {
        return false;
    }
    *out = FmmAdaptiveListStats{};
    if (tree == nullptr || !tree->adaptive_) {
        return false;
    }
    out->node_count = static_cast<int>(tree->nodes_.size());
    out->leaf_count = static_cast<int>(tree->leaf_nodes_.size());
    out->leaf_level = tree->leaf_level_;
    out->max_depth_limit = tree->max_depth_limit_;
    int max_leaf = 0;
    for (int leaf_idx : tree->leaf_nodes_) {
        int count = 0;
        if (!tree->leaf_particle_counts_.empty()) {
            count = tree->leaf_particle_counts_[static_cast<size_t>(leaf_idx)];
        } else {
            count = static_cast<int>(tree->nodes_[leaf_idx].particles.size());
        }
        if (count > max_leaf) {
            max_leaf = count;
        }
    }
    out->max_leaf_occupancy = max_leaf;
    long long u_count = 0;
    long long v_count = 0;
    long long w_count = 0;
    long long x_count = 0;
    for (const auto& node : tree->nodes_) {
        u_count += static_cast<long long>(node.u_list.size());
        v_count += static_cast<long long>(node.v_list.size());
        w_count += static_cast<long long>(node.w_list.size());
        x_count += static_cast<long long>(node.x_list.size());
    }
    out->u_count = u_count;
    out->v_count = v_count;
    out->w_count = w_count;
    out->x_count = x_count;
    return true;
}

std::vector<double> computeKernelSeriesPublic(double dx, double dy, double dz, double softening, int order) {
    fmm_detail::Kernel kernel(order);
    return fmm_detail::computeKernelSeries(dx, dy, dz, softening, kernel);
}

void exportFmmMultipolesInBox(const FmmTree* tree,
                              int level,
                              int ix_min, int ix_max,
                              int iy_min, int iy_max,
                              int iz_min, int iz_max,
                              std::vector<int>& keys,
                              std::vector<double>& coeffs) {
    if (tree == nullptr) {
        keys.clear();
        coeffs.clear();
        return;
    }
    tree->exportMultipolesInBox(level, ix_min, ix_max, iy_min, iy_max, iz_min, iz_max, keys, coeffs);
}

void importFmmMultipolesByKey(FmmTree* tree,
                              int level,
                              const std::vector<int>& keys,
                              const std::vector<double>& coeffs) {
    if (tree == nullptr) {
        return;
    }
    tree->importMultipolesByKey(level, keys, coeffs);
}

void exportFmmDenseMultipoles(const FmmTree* tree,
                              int max_level,
                              std::vector<double>& coeffs) {
    if (tree == nullptr) {
        coeffs.clear();
        return;
    }
    tree->exportDenseMultipoles(max_level, coeffs);
}

void importFmmDenseMultipoles(FmmTree* tree,
                              int max_level,
                              const std::vector<double>& coeffs) {
    if (tree == nullptr) {
        return;
    }
    tree->importDenseMultipoles(max_level, coeffs);
}

void exportFmmAdaptiveMultipolesForRegion(const FmmTree* tree,
                                          const Position& region_center,
                                          double region_radius,
                                          double theta,
                                          std::vector<int>& keys,
                                          std::vector<double>& coeffs) {
    if (tree == nullptr) {
        keys.clear();
        coeffs.clear();
        return;
    }
    tree->exportAdaptiveMultipolesForRegion(region_center, region_radius, theta, keys, coeffs);
}

void importFmmAdaptiveMultipolesByKey(FmmTree* tree,
                                      const std::vector<int>& keys,
                                      const std::vector<double>& coeffs) {
    if (tree == nullptr) {
        return;
    }
    tree->importAdaptiveMultipolesByKey(keys, coeffs);
}

void computeGlobalEnergiesDistributedFMM(const std::vector<double>& local_masses,
                                         const std::vector<Position>& local_positions,
                                         const std::vector<Velocity>& local_velocities,
                                         double G,
                                         double softening,
                                         double& kinetic_energy,
                                         double& potential_energy,
                                         double& total_energy,
                                         double& virial_equilibrium,
                                         const FmmTree* tree) {
    double local_kinetic = 0.0;
    double local_potential = 0.0;

    const int local_n = static_cast<int>(local_masses.size());
    #pragma omp parallel for reduction(+:local_kinetic) schedule(static)
    for (int i = 0; i < local_n; ++i) {
        double v2 = local_velocities[i].vx * local_velocities[i].vx +
                    local_velocities[i].vy * local_velocities[i].vy +
                    local_velocities[i].vz * local_velocities[i].vz;
        local_kinetic += 0.5 * local_masses[i] * v2;
    }

    if (tree != nullptr) {
        std::vector<double> local_potentials;
        tree->evaluatePotentials(local_positions, local_potentials);
        #pragma omp parallel for reduction(+:local_potential) schedule(static)
        for (int i = 0; i < local_n; ++i) {
            local_potential += -G * local_masses[i] * local_potentials[i];
        }
    } else {
        int rank = 0;
        int size = 1;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        MPI_Comm_size(MPI_COMM_WORLD, &size);
        if (logging_enabled) {
            LOG(rank, "FMM_ENERGY_FALLBACK_DIRECT_SUM: distributed tree missing");
        }

        std::vector<int> recvcounts(size, 0);
        int local_count = local_n;
        MPI_Allgather(&local_count, 1, MPI_INT, recvcounts.data(), 1, MPI_INT, MPI_COMM_WORLD);

        std::vector<int> displs(size, 0);
        int total_n = 0;
        for (int r = 0; r < size; ++r) {
            displs[r] = total_n;
            total_n += recvcounts[r];
        }

        std::vector<double> all_masses(static_cast<size_t>(total_n), 0.0);
        std::vector<Position> all_positions(static_cast<size_t>(total_n));

        MPI_Allgatherv(local_masses.data(), local_n, MPI_DOUBLE,
                       all_masses.data(), recvcounts.data(), displs.data(), MPI_DOUBLE,
                       MPI_COMM_WORLD);

        std::vector<int> recvcounts_bytes(size, 0);
        std::vector<int> displs_bytes(size, 0);
        for (int r = 0; r < size; ++r) {
            recvcounts_bytes[r] = recvcounts[r] * static_cast<int>(sizeof(Position));
            displs_bytes[r] = displs[r] * static_cast<int>(sizeof(Position));
        }
        MPI_Allgatherv(local_positions.data(), local_n * static_cast<int>(sizeof(Position)), MPI_BYTE,
                       all_positions.data(), recvcounts_bytes.data(), displs_bytes.data(), MPI_BYTE,
                       MPI_COMM_WORLD);

        const int global_offset = displs[rank];
        #pragma omp parallel for reduction(+:local_potential) schedule(static)
        for (int i = 0; i < local_n; ++i) {
            int global_i = global_offset + i;
            double mi = local_masses[i];
            const auto& pos_i = local_positions[i];
            double sum = 0.0;
            for (int j = 0; j < total_n; ++j) {
                if (j == global_i) {
                    continue;
                }
                const auto& pos_j = all_positions[static_cast<size_t>(j)];
                double dx = pos_j.x - pos_i.x;
                double dy = pos_j.y - pos_i.y;
                double dz = pos_j.z - pos_i.z;
                double dist2 = dx * dx + dy * dy + dz * dz;
                if (dist2 <= 0.0) {
                    continue;
                }
                dist2 += softening * softening;
                double inv = 1.0 / std::sqrt(dist2);
                sum += -G * mi * all_masses[static_cast<size_t>(j)] * inv;
            }
            local_potential += sum;
        }
    }

    double global_kinetic = 0.0;
    double global_potential = 0.0;
    MPI_Allreduce(&local_kinetic, &global_kinetic, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&local_potential, &global_potential, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    kinetic_energy = global_kinetic;
    potential_energy = global_potential * 0.5;
    total_energy = kinetic_energy + potential_energy;
    virial_equilibrium = (potential_energy != 0.0)
        ? -2.0 * (kinetic_energy / potential_energy)
        : 0.0;
}
