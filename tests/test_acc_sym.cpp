#include <gtest/gtest.h>
#include "barnes_hut.h"
#include "octree.h"
#include "body.h"
#include <vector>

// Test that computeAccelerations produces symmetric and opposite forces for a two-body system
TEST(TestAccelerationSymmetry, TwoBodyOppositeForces) {
    double G = 1.0;
    double theta = 0.5;
    double soft = 0.0;

    // Two bodies of equal mass
    std::vector<double> masses = {1.0, 1.0};
    std::vector<Position> pos = {{0,0,0}, {1,0,0}};
    std::vector<double> local_masses = masses;
    std::vector<Position> local_pos = pos;
    std::vector<Acceleration> acc(2);

    OctreeNode* octree_root = nullptr;
    computeAccelerations(masses, pos, local_masses, local_pos, acc, G, theta, soft, octree_root);
    if (octree_root) {
        octree_root->clear();
        delete octree_root;
    }

    // Forces should be equal in magnitude and opposite in direction
    EXPECT_NEAR(acc[0].ax, -acc[1].ax, 1e-12);
    EXPECT_NEAR(acc[0].ay, -acc[1].ay, 1e-12);
    EXPECT_NEAR(acc[0].az, -acc[1].az, 1e-12);

    // Magnitude should match G*m1*m2/r^2 = 1/1^2 = 1 along x
    EXPECT_NEAR(std::abs(acc[0].ax), G * 1.0 * 1.0 / (1.0 * 1.0), 1e-12);
}
