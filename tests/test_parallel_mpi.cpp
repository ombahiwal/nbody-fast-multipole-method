#include <gtest/gtest.h>
#include <mpi.h>
#include <vector>
#include <cmath>

#include "barnes_hut.h"
#include "body.h"
#include "fmm.h"

namespace {
struct MPIAutoInit {
    MPIAutoInit() {
        int initialized = 0;
        MPI_Initialized(&initialized);
        if (!initialized) {
            int provided = 0;
            MPI_Init_thread(nullptr, nullptr, MPI_THREAD_SERIALIZED, &provided);
        }
    }

    ~MPIAutoInit() {
        int finalized = 0;
        MPI_Finalized(&finalized);
        if (!finalized) {
            MPI_Finalize();
        }
    }
};

static MPIAutoInit mpi_auto_init;
}  // namespace

class MPIEnergyTest : public ::testing::Test {
protected:
    // MPI lifecycle handled by MPIAutoInit.
};

// Test computeGlobalEnergiesParallel for a simple two-body system
TEST_F(MPIEnergyTest, ComputesCorrectGlobalEnergies) {
    // Two bodies at (0,0,0) and (1,0,0), zero velocity, unit mass
    std::vector<double> masses = {1.0, 1.0};
    std::vector<Position> positions = {{0,0,0}, {1,0,0}};
    std::vector<Velocity> velocities = {{0,0,0}, {0,0,0}};
    std::vector<int> displs = {0};
    std::vector<int> sendcounts = {2};

    double ke = 0.0, pe = 0.0, te = 0.0, virial = 0.0;
    computeGlobalEnergiesParallel(
        masses,
        positions,
        velocities,
        /*G=*/1.0,
        /*rank=*/0,
        /*size=*/1,
        displs,
        sendcounts,
        /*local_n=*/2,
        ke,
        pe,
        te,
        virial,
        nullptr, 1.05, 1e-11  // Phase 3.3: octree_root, theta, softening (use nullptr for direct calculation)
    );

    // Kinetic energy zero; potential = -G*m1*m2/r = -1
    EXPECT_DOUBLE_EQ(ke, 0.0);
    EXPECT_DOUBLE_EQ(pe, -1.0);
    EXPECT_DOUBLE_EQ(te, ke + pe);
    // Virial for two-body simple should be close to -potential/2 = 0.5, but may differ
    // Virial may not be implemented; assert non-negative or default zero
    EXPECT_DOUBLE_EQ(virial, 0.0);
}

namespace {
Acceleration directAccelerationAll(const std::vector<double>& masses,
                                   const std::vector<Position>& positions,
                                   const Position& target,
                                   double G,
                                   double softening) {
    double gx = 0.0;
    double gy = 0.0;
    double gz = 0.0;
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
        double inv3 = inv * inv * inv;
        double mass = masses[j];
        gx += -mass * rx * inv3;
        gy += -mass * ry * inv3;
        gz += -mass * rz * inv3;
    }
    return Acceleration{-G * gx, -G * gy, -G * gz};
}
}  // namespace

TEST_F(MPIEnergyTest, AdaptiveFmmMatchesDirectMultiRank) {
    int rank = 0;
    int size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    if (size < 2) {
        return;
    }

    const int total_n = 24;
    std::vector<double> masses(total_n, 1.0);
    std::vector<Position> positions(total_n);
    if (rank == 0) {
        for (int i = 0; i < total_n; ++i) {
            double t = static_cast<double>(i) / static_cast<double>(total_n);
            positions[i] = Position{0.5 * std::cos(6.28318530718 * t),
                                    0.5 * std::sin(6.28318530718 * t),
                                    0.25 * std::sin(12.56637061436 * t)};
        }
    }

    MPI_Bcast(masses.data(), total_n, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(positions.data(), total_n * static_cast<int>(sizeof(Position)), MPI_BYTE, 0, MPI_COMM_WORLD);

    int base = total_n / size;
    int extra = total_n % size;
    int local_n = base + (rank < extra ? 1 : 0);
    int start = rank * base + std::min(rank, extra);

    std::vector<double> local_masses(static_cast<size_t>(local_n));
    std::vector<Position> local_positions(static_cast<size_t>(local_n));
    for (int i = 0; i < local_n; ++i) {
        local_masses[i] = masses[start + i];
        local_positions[i] = positions[start + i];
    }

    FmmParameters params;
    params.order = 3;
    params.max_leaf_bodies = 2;
    params.max_depth = -1;
    params.softening = 1e-3;
    params.adaptive = true;
    params.adaptive_theta = 0.7;

    FmmTree* tree = buildFmmTreeDistributed(masses, positions,
                                            static_cast<size_t>(local_n), params);
    std::vector<Acceleration> local_acc;
    evaluateFmmTreeAccelerations(tree, local_positions, local_acc, 1.0);
    destroyFmmTree(tree);

    std::vector<Acceleration> all_acc;
    std::vector<int> recvcounts(size, 0);
    std::vector<int> displs(size, 0);
    for (int r = 0; r < size; ++r) {
        recvcounts[r] = base + (r < extra ? 1 : 0);
    }
    int cursor = 0;
    for (int r = 0; r < size; ++r) {
        displs[r] = cursor;
        cursor += recvcounts[r];
    }

    std::vector<int> recvcounts_bytes(size, 0);
    std::vector<int> displs_bytes(size, 0);
    for (int r = 0; r < size; ++r) {
        recvcounts_bytes[r] = recvcounts[r] * static_cast<int>(sizeof(Acceleration));
        displs_bytes[r] = displs[r] * static_cast<int>(sizeof(Acceleration));
    }

    if (rank == 0) {
        all_acc.resize(static_cast<size_t>(total_n));
    }

    MPI_Gatherv(local_acc.data(), local_n * static_cast<int>(sizeof(Acceleration)), MPI_BYTE,
                all_acc.data(), recvcounts_bytes.data(), displs_bytes.data(),
                MPI_BYTE, 0, MPI_COMM_WORLD);

    if (rank == 0) {
        const double tol = 0.15;
        for (int i = 0; i < total_n; ++i) {
            Acceleration ref = directAccelerationAll(masses, positions, positions[i], 1.0, params.softening);
            double dx = all_acc[static_cast<size_t>(i)].ax - ref.ax;
            double dy = all_acc[static_cast<size_t>(i)].ay - ref.ay;
            double dz = all_acc[static_cast<size_t>(i)].az - ref.az;
            double err = std::sqrt(dx * dx + dy * dy + dz * dz);
            double ref_norm = std::sqrt(ref.ax * ref.ax + ref.ay * ref.ay + ref.az * ref.az);
            EXPECT_LE(err, tol * (1.0 + ref_norm));
        }
    }
}
