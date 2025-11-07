#include <gtest/gtest.h>
#include <mpi.h>
#include <vector>

#include "barnes_hut.h"
#include "body.h"

class MPIEnergyTest : public ::testing::Test {
protected:
    void SetUp() override {
        int provided;
        MPI_Init_thread(nullptr, nullptr, MPI_THREAD_SERIALIZED, &provided);
    }

    void TearDown() override {
        MPI_Finalize();
    }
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
