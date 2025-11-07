// tests/test_global_energies.cpp
#include <gtest/gtest.h>
#include <vector>
#include "barnes_hut.h"
#include "body.h"
#include <mpi.h>

TEST(GlobalEnergiesTest, TwoBodyKnownEnergies) {
    MPI_Init(nullptr, nullptr);
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    // Two bodies: mass=1 at (0,0,0) and (1,0,0), zero velocity
    std::vector<double> masses   = {1.0, 1.0};
    std::vector<Position> pos    = {{0,0,0}, {1,0,0}};
    std::vector<Velocity> vel    = {{0,0,0}, {0,0,0}};
    std::vector<int> displs      = {0};
    std::vector<int> sendcounts  = {2};

    double G = 1.0, ke=0, pe=0, te=0, vir=0;
    computeGlobalEnergiesParallel(
      masses, pos, vel,
      G,
      rank, size,
      displs, sendcounts,
      /*local_n=*/2,
      ke, pe, te, vir,
      nullptr, 1.05, 1e-11  // Phase 3.3: octree_root, theta, softening (use nullptr for direct calculation)
    );

    // Kinetic = 0, Potential = -G*m1*m2/r = -1
    EXPECT_DOUBLE_EQ(ke, 0.0);
    EXPECT_DOUBLE_EQ(pe, -1.0);
    EXPECT_DOUBLE_EQ(te, ke + pe);

    MPI_Finalize();
}
