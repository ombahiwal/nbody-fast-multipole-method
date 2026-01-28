#include "fmm.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <unordered_map>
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
    std::vector<std::vector<TranslationTerm>> translate_terms;
    std::vector<std::vector<M2LTerm>> m2l_terms;

    explicit Kernel(int order)
        : p(std::max(0, order)),
          p2(2 * std::max(0, order)),
          multi(buildMultiIndices(p)),
          multi2(buildMultiIndices(p2)),
          map(buildIndexMap(p, multi)),
          map2(buildIndexMap(p2, multi2)),
          binom(buildBinom(p2)) {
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
                double coeff = (alpha.order % 2 == 0) ? 1.0 : -1.0;
                coeff *= binom[gx][alpha.x] * binom[gy][alpha.y] * binom[gz][alpha.z];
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

struct FmmNode {
    int level = 0;
    int ix = 0;
    int iy = 0;
    int iz = 0;
    int parent = -1;
    std::array<int, 8> children{};
    std::vector<int> particles;
    std::vector<int> neighbors;
    std::vector<double> multipole;
    std::vector<double> local;
    double mass = 0.0;
    Position center{};
    double size = 0.0;
};

}  // namespace fmm_detail

class FmmTree {
public:
    FmmTree(const std::vector<double>& masses,
            const std::vector<Position>& positions,
            const FmmParameters& params)
        : masses_(&masses),
          positions_(&positions),
          params_(params),
          kernel_(params.order) {
        buildTree();
    }

    bool update(const std::vector<double>& masses,
                const std::vector<Position>& positions,
                const FmmParameters& params) {
        if (!parametersMatch(params)) {
            return false;
        }
        if (!containsAll(positions)) {
            return false;
        }
        if (params_.max_depth < 0) {
            int max_count = maxOccupancyAtLevel(leaf_level_);
            if (max_count > params_.max_leaf_bodies && leaf_level_ < kMaxAutoDepth) {
                return false;
            }
        }
        masses_ = &masses;
        positions_ = &positions;

        clearLeafParticles();
        leaf_nodes_dirty_ = false;
        assignParticles();
        if (!leaf_neighbors_ready_ || leaf_nodes_dirty_) {
            buildLeafNeighbors();
        }
        computeMultipoles();
        if (m2l_coeffs_.empty()) {
            buildM2LCoeffs();
        }
        computeLocals();
        return true;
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
            for (int c = 0; c < ncoeff; ++c) {
                out.leaf_local[static_cast<size_t>(i) * static_cast<size_t>(ncoeff) + static_cast<size_t>(c)]
                    = node.local[static_cast<size_t>(c)];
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
            for (int body : node.particles) {
                out.particles.push_back(body);
                ++particle_cursor;
            }
        }
        out.neighbor_offsets[static_cast<size_t>(leaf_count)] = static_cast<int>(neighbor_cursor);
        out.particle_offsets[static_cast<size_t>(leaf_count)] = static_cast<int>(particle_cursor);
    }

private:
    const std::vector<double>* masses_;
    const std::vector<Position>* positions_;
    FmmParameters params_;
    fmm_detail::Kernel kernel_;
    static constexpr int kMaxAutoDepth = 10;
    static constexpr int kMaxHardDepth = 20;
    static constexpr size_t kMaxDenseLeafCells = 20000000;
    int leaf_level_ = 0;
    double root_size_ = 1.0;
    Position root_center_{};
    Position min_corner_{};
    std::vector<fmm_detail::FmmNode> nodes_;
    std::vector<std::vector<int>> level_nodes_;
    // Sparse grid index per level: keeps uniform-grid semantics without dense O(8^L) storage.
    std::vector<std::unordered_map<int, int>> level_index_;
    std::vector<int> leaf_dense_index_;
    int leaf_dense_dim_ = 0;
    bool use_dense_leaf_index_ = false;
    std::vector<double> level_size_;
    std::vector<std::vector<std::vector<double>>> m2l_coeffs_;
    std::vector<std::array<std::vector<double>, 8>> child_shift_powers_;
    bool leaf_nodes_dirty_ = false;
    bool leaf_neighbors_ready_ = false;

    bool parametersMatch(const FmmParameters& params) const {
        return params_.order == params.order &&
               params_.max_leaf_bodies == params.max_leaf_bodies &&
               params_.max_depth == params.max_depth &&
               params_.softening == params.softening;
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

    void buildTree() {
        computeBounds();
        buildLevels();
        assignParticles();
        buildLeafNeighbors();
        computeMultipoles();
        buildM2LCoeffs();
        computeLocals();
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

    void computeBounds() {
        const auto& positions = *positions_;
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
        }
    }

    void buildLevels() {
        int levels = leaf_level_ + 1;
        level_nodes_.assign(levels, {});
        level_index_.assign(levels, {});
        level_size_.assign(levels, 0.0);
        leaf_nodes_dirty_ = false;
        leaf_neighbors_ready_ = false;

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
        size_t estimated_nodes = std::max<size_t>(
            1, positions_->size() * static_cast<size_t>(leaf_level_ + 1));
        nodes_.reserve(estimated_nodes);
        createNode(0, 0, 0, 0, -1);

        buildShiftPowers();
    }

    int gridIndex(int level, int ix, int iy, int iz) const {
        int dim = 1 << level;
        return (ix * dim + iy) * dim + iz;
    }

    int createNode(int level, int ix, int iy, int iz, int parent) {
        fmm_detail::FmmNode node;
        node.level = level;
        node.ix = ix;
        node.iy = iy;
        node.iz = iz;
        node.parent = parent;
        node.children.fill(-1);
        node.mass = 0.0;
        node.multipole.assign(kernel_.multi.size(), 0.0);
        node.local.assign(kernel_.multi.size(), 0.0);
        node.size = level_size_[level];
        node.center.x = min_corner_.x + (static_cast<double>(ix) + 0.5) * node.size;
        node.center.y = min_corner_.y + (static_cast<double>(iy) + 0.5) * node.size;
        node.center.z = min_corner_.z + (static_cast<double>(iz) + 0.5) * node.size;

        nodes_.push_back(std::move(node));
        int idx = static_cast<int>(nodes_.size() - 1);
        level_nodes_[level].push_back(idx);
        level_index_[level][gridIndex(level, ix, iy, iz)] = idx;
        if (level == leaf_level_) {
            leaf_nodes_dirty_ = true;
            if (use_dense_leaf_index_) {
                leaf_dense_index_[gridIndex(level, ix, iy, iz)] = idx;
            }
        }

        if (parent >= 0) {
            int child_index = (ix & 1) | ((iy & 1) << 1) | ((iz & 1) << 2);
            nodes_[parent].children[child_index] = idx;
        }
        return idx;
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

    void buildLeafNeighbors() {
        int dim = 1 << leaf_level_;
        for (int node_idx : level_nodes_[leaf_level_]) {
            auto& node = nodes_[node_idx];
            node.neighbors.clear();
            for (int dx = -1; dx <= 1; ++dx) {
                int nx = node.ix + dx;
                if (nx < 0 || nx >= dim) {
                    continue;
                }
                for (int dy = -1; dy <= 1; ++dy) {
                    int ny = node.iy + dy;
                    if (ny < 0 || ny >= dim) {
                        continue;
                    }
                    for (int dz = -1; dz <= 1; ++dz) {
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
        child_shift_powers_.assign(std::max(0, leaf_level_), {});
        for (int level = 0; level < leaf_level_; ++level) {
            double offset = 0.25 * level_size_[level];
            for (int child_idx = 0; child_idx < 8; ++child_idx) {
                double dx = (child_idx & 1) ? offset : -offset;
                double dy = (child_idx & 2) ? offset : -offset;
                double dz = (child_idx & 4) ? offset : -offset;
                auto& out = child_shift_powers_[level][child_idx];
                out.resize(ncoeff);
                fillShiftPowers(dx, dy, dz, out);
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
            for (size_t idx = 0; idx < level_nodes_[leaf_level_].size(); ++idx) {
                int node_idx = level_nodes_[leaf_level_][idx];
                auto& node = nodes_[node_idx];
                std::fill(node.multipole.begin(), node.multipole.end(), 0.0);

                for (int body : node.particles) {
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
                        node.multipole[mi_idx] += mass * pow_x[mi.x] * pow_y[mi.y] * pow_z[mi.z];
                    }
                }
                node.mass = node.multipole[0];
            }
        }

        for (int level = leaf_level_ - 1; level >= 0; --level) {
            #pragma omp parallel for schedule(static)
            for (size_t idx = 0; idx < level_nodes_[level].size(); ++idx) {
                int node_idx = level_nodes_[level][idx];
                auto& node = nodes_[node_idx];
                std::fill(node.multipole.begin(), node.multipole.end(), 0.0);

                for (int child_idx : node.children) {
                    if (child_idx < 0) {
                        continue;
                    }
                    const auto& child = nodes_[child_idx];
                    int child_offset = (child.ix & 1) | ((child.iy & 1) << 1) | ((child.iz & 1) << 2);
                    const auto& shift_powers = child_shift_powers_[level][child_offset];

                    for (int alpha_idx = 0; alpha_idx < ncoeff; ++alpha_idx) {
                        double sum = 0.0;
                        for (const auto& term : kernel_.translate_terms[alpha_idx]) {
                            sum += term.coeff * shift_powers[term.diff] * child.multipole[term.beta];
                        }
                        node.multipole[alpha_idx] += sum;
                    }
                }
                node.mass = node.multipole[0];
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

    void computeLocals() {
        int ncoeff = static_cast<int>(kernel_.multi.size());
        for (auto& node : nodes_) {
            std::fill(node.local.begin(), node.local.end(), 0.0);
        }

        for (int level = 1; level <= leaf_level_; ++level) {
            int dim_parent = 1 << (level - 1);
            #pragma omp parallel for schedule(static)
            for (size_t idx = 0; idx < level_nodes_[level].size(); ++idx) {
                int node_idx = level_nodes_[level][idx];
                auto& target = nodes_[node_idx];
                int px = target.ix >> 1;
                int py = target.iy >> 1;
                int pz = target.iz >> 1;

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
                                int dx = target.ix - source.ix;
                                int dy = target.iy - source.iy;
                                int dz = target.iz - source.iz;
                                if (std::abs(dx) <= 1 && std::abs(dy) <= 1 && std::abs(dz) <= 1) {
                                    continue;
                                }
                                if (std::abs(dx) > fmm_detail::kOffsetRadius ||
                                    std::abs(dy) > fmm_detail::kOffsetRadius ||
                                    std::abs(dz) > fmm_detail::kOffsetRadius) {
                                    continue;
                                }
                                const auto& coeffs = m2l_coeffs_[level][fmm_detail::offsetIndex(dx, dy, dz)];

                                for (int beta_idx = 0; beta_idx < ncoeff; ++beta_idx) {
                                    double sum = 0.0;
                                    for (const auto& term : kernel_.m2l_terms[beta_idx]) {
                                        sum += term.coeff * source.multipole[term.alpha] * coeffs[term.gamma];
                                    }
                                    target.local[beta_idx] += sum;
                                }
                            }
                        }
                    }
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
                    const auto& shift_powers = child_shift_powers_[level][child_offset];

                    for (int alpha_idx = 0; alpha_idx < ncoeff; ++alpha_idx) {
                        double src = parent.local[alpha_idx];
                        if (src == 0.0) {
                            continue;
                        }
                        for (const auto& term : kernel_.translate_terms[alpha_idx]) {
                            child.local[term.beta] += term.coeff * shift_powers[term.diff] * src;
                        }
                    }
                }
            }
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
        int dim = 1 << leaf_level_;
        int ix = coordToIndex(pos.x, min_corner_.x, dim);
        int iy = coordToIndex(pos.y, min_corner_.y, dim);
        int iz = coordToIndex(pos.z, min_corner_.z, dim);
        return lookupIndex(leaf_level_, ix, iy, iz);
    }

    void evaluateTargets(const std::vector<Position>& targets,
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

        #pragma omp parallel
        {
            std::vector<double> pow_x(p + 1, 1.0);
            std::vector<double> pow_y(p + 1, 1.0);
            std::vector<double> pow_z(p + 1, 1.0);

            #pragma omp for schedule(static)
            for (size_t i = 0; i < n; ++i) {
                int leaf_idx = locateLeaf(targets[i]);
                if (leaf_idx < 0) {
                    double phi = 0.0;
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
                        if (dist2 < fmm_detail::kTiny) {
                            continue;
                        }
                        dist2 += soft * soft;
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
                double dx = targets[i].x - leaf.center.x;
                double dy = targets[i].y - leaf.center.y;
                double dz = targets[i].z - leaf.center.z;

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
                    double coeff = leaf.local[mi_idx];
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
                        if (dist2 < fmm_detail::kTiny) {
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
    // Classical FMM rebuild: recompute tree every timestep for correctness.
    delete tree;
    tree = new FmmTree(masses, positions, params);
    if (logging_enabled) {
        std::cout << "FMM_BUILD_TIME: " << (MPI_Wtime() - build_start) << std::endl;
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

    #pragma omp parallel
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
                double gx = 0.0, gy = 0.0, gz = 0.0;
                for (size_t j = 0; j < masses.size(); ++j) {
                    const auto& src_pos = positions[j];
                    double rx = src_pos.x - target.x;
                    double ry = src_pos.y - target.y;
                    double rz = src_pos.z - target.z;
                    double dist2 = rx * rx + ry * ry + rz * rz;
                    if (dist2 < fmm_detail::kTiny) {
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
                double gx = 0.0, gy = 0.0, gz = 0.0;
                for (size_t j = 0; j < masses.size(); ++j) {
                    const auto& src_pos = positions[j];
                    double rx = src_pos.x - target.x;
                    double ry = src_pos.y - target.y;
                    double rz = src_pos.z - target.z;
                    double dist2 = rx * rx + ry * ry + rz * rz;
                    if (dist2 < fmm_detail::kTiny) {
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
                acc[i].ax = -G * gx;
                acc[i].ay = -G * gy;
                acc[i].az = -G * gz;
                continue;
            }
            int leaf_idx = it->second;

            double cx = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u];
            double cy = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u + 1u];
            double cz = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u + 2u];
            double dx = target.x - cx;
            double dy = target.y - cy;
            double dz = target.z - cz;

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
                    if (dist2 < fmm_detail::kTiny) {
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

    #pragma omp parallel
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
                double phi = 0.0;
                for (size_t j = 0; j < masses.size(); ++j) {
                    const auto& src_pos = positions[j];
                    double rx = src_pos.x - target.x;
                    double ry = src_pos.y - target.y;
                    double rz = src_pos.z - target.z;
                    double dist2 = rx * rx + ry * ry + rz * rz;
                    if (dist2 < fmm_detail::kTiny) {
                        continue;
                    }
                    dist2 += soft * soft;
                    double inv = 1.0 / std::sqrt(dist2);
                    phi += masses[j] * inv;
                }
                pot[i] = phi;
                continue;
            }

            int ix = coordToIndex(target.x, min_corner.x, root_size, dim);
            int iy = coordToIndex(target.y, min_corner.y, root_size, dim);
            int iz = coordToIndex(target.z, min_corner.z, root_size, dim);
            int key = gridIndex(leaf_level, ix, iy, iz);
            auto it = leaf_map.find(key);
            if (it == leaf_map.end()) {
                double phi = 0.0;
                for (size_t j = 0; j < masses.size(); ++j) {
                    const auto& src_pos = positions[j];
                    double rx = src_pos.x - target.x;
                    double ry = src_pos.y - target.y;
                    double rz = src_pos.z - target.z;
                    double dist2 = rx * rx + ry * ry + rz * rz;
                    if (dist2 < fmm_detail::kTiny) {
                        continue;
                    }
                    dist2 += soft * soft;
                    double inv = 1.0 / std::sqrt(dist2);
                    phi += masses[j] * inv;
                }
                pot[i] = phi;
                continue;
            }
            int leaf_idx = it->second;

            double cx = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u];
            double cy = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u + 1u];
            double cz = data.leaf_center[static_cast<size_t>(leaf_idx) * 3u + 2u];
            double dx = target.x - cx;
            double dy = target.y - cy;
            double dz = target.z - cz;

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
                    if (dist2 < fmm_detail::kTiny) {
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
        local_potential *= 2.0;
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
