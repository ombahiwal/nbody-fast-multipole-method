// tests/test_parallel_omp.cpp
#include <gtest/gtest.h>
#include <vector>
#include "barnes_hut.h"
#include "octree.h"
#include "body.h"
#include <mpi.h>
#include <omp.h>

TEST(ParallelOmpTest, SerialVsParallelAccelerations) {
    MPI_Init(nullptr, nullptr);

    // Two-body scenario
    std::vector<double> masses = {1.0, 1.0};
    std::vector<Position> pos  = {{0,0,0}, {1,0,0}};
    std::vector<double> local_masses = masses;
    std::vector<Position> local_pos  = pos;
    std::vector<Acceleration> acc_serial(2), acc_parallel(2);

    double G       = 1.0;
    double theta   = 0.5;
    double soft    = 0.0;

    // Serial (1 thread)
    omp_set_num_threads(1);
    OctreeNode* octree_root1 = nullptr;
    computeAccelerations(masses, pos, local_masses, local_pos, acc_serial, G, theta, soft, octree_root1);
    if (octree_root1) {
        octree_root1->clear();
        delete octree_root1;
    }

    // Parallel (4 threads)
    omp_set_num_threads(4);
    OctreeNode* octree_root2 = nullptr;
    computeAccelerations(masses, pos, local_masses, local_pos, acc_parallel, G, theta, soft, octree_root2);
    if (octree_root2) {
        octree_root2->clear();
        delete octree_root2;
    }

    for (int i = 0; i < 2; ++i) {
        EXPECT_NEAR(acc_serial[i].ax, acc_parallel[i].ax, 1e-12);
        EXPECT_NEAR(acc_serial[i].ay, acc_parallel[i].ay, 1e-12);
        EXPECT_NEAR(acc_serial[i].az, acc_parallel[i].az, 1e-12);
    }

    MPI_Finalize();
}
