#include <gtest/gtest.h>
#include <vector>
#include <cmath>
#include "barnes_hut.h"
#include "octree.h"
#include "body.h"
#include "octree_pool.h"
#include <mpi.h>

class BarnesHutTest : public ::testing::Test {
protected:
    void SetUp() override {
        // Common setup
        G = 1.0;       // Simplify G for testing
        theta = 0.5;
        softening = 0.1;
    }

    void TearDown() override {
        // Common cleanup
    }

    double G;
    double theta;
    double softening;
};

TEST_F(BarnesHutTest, ComputeForceBarnesHutSingleBody) {
    // Create a simple tree with one other body
    OctreeNode* root = new OctreeNode(0.0, 0.0, 0.0, 100.0);
    std::vector<double> masses = {10.0};
    std::vector<Position> positions = {{10.0, 0.0, 0.0}};
    root->insertBody(0, masses, positions);

    double mass = 5.0;
    Position position = {0.0, 0.0, 0.0};
    Acceleration acceleration = {0.0, 0.0, 0.0};

    computeForceOnBody(mass, position, acceleration, root, G, theta, softening);

    // Compute expected acceleration directly
    double dx = positions[0].x - position.x;
    double dy = positions[0].y - position.y;
    double dz = positions[0].z - position.z;
    double distSqr = dx * dx + dy * dy + dz * dz + softening * softening;
    double distance = sqrt(distSqr);
    double invDist3 = 1.0 / (distance * distance * distance);
    double expectedForce = G * masses[0] * invDist3;

    EXPECT_NEAR(acceleration.ax, expectedForce * dx, 1e-6);
    EXPECT_NEAR(acceleration.ay, expectedForce * dy, 1e-6);
    EXPECT_NEAR(acceleration.az, expectedForce * dz, 1e-6);

    delete root;
}

TEST_F(BarnesHutTest, ComputeAccelerationsTwoBodies) {
    std::vector<double> masses = {10.0, 20.0};
    std::vector<Position> positions = {{-1.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};

    std::vector<double> local_masses = {10.0};
    std::vector<Position> local_positions = {{-1.0, 0.0, 0.0}};
    std::vector<Acceleration> local_accelerations(1);

    OctreeNode* octree_root = nullptr;
    computeAccelerations(masses, positions, local_masses, local_positions, local_accelerations, G, theta, softening, octree_root);
    if (octree_root) {
        octree_root->clear();
        delete octree_root;
    }

    // Compute expected acceleration directly
    double dx = positions[1].x - positions[0].x;
    double dy = positions[1].y - positions[0].y;
    double dz = positions[1].z - positions[0].z;
    double distSqr = dx * dx + dy * dy + dz * dz + softening * softening;
    double distance = sqrt(distSqr);
    double invDist3 = 1.0 / (distance * distance * distance);
    double expectedForce = G * masses[1] * invDist3;

    EXPECT_NEAR(local_accelerations[0].ax, expectedForce * dx, 1e-6);
    EXPECT_NEAR(local_accelerations[0].ay, expectedForce * dy, 1e-6);
    EXPECT_NEAR(local_accelerations[0].az, expectedForce * dz, 1e-6);
}

TEST_F(BarnesHutTest, BuildOctreeSimple) {
    std::vector<double> masses = {10.0, 20.0};
    std::vector<Position> positions = {{-1.0, -1.0, -1.0}, {1.0, 1.0, 1.0}};
    OctreeNode* root = nullptr;

    buildOctree(masses, positions, root);

    EXPECT_NE(root, nullptr);
    EXPECT_DOUBLE_EQ(root->mass, 30.0);

    // Center of mass
    double comX = (10.0 * (-1.0) + 20.0 * 1.0) / 30.0;
    double comY = (10.0 * (-1.0) + 20.0 * 1.0) / 30.0;
    double comZ = (10.0 * (-1.0) + 20.0 * 1.0) / 30.0;

    EXPECT_DOUBLE_EQ(root->comX, comX);
    EXPECT_DOUBLE_EQ(root->comY, comY);
    EXPECT_DOUBLE_EQ(root->comZ, comZ);

    delete root;
}

TEST_F(BarnesHutTest, BuildOctreeParallelSimple) {
    std::vector<double> masses = {10.0, 20.0, 15.0};
    std::vector<Position> positions = {
        {-1.0, -1.0, -1.0},
        {1.0, 1.0, 1.0},
        {0.5, 0.5, 0.5}
    };
    OctreeNode* root = nullptr;

    buildOctreeParallel(masses, positions, root);

    EXPECT_NE(root, nullptr);
    EXPECT_DOUBLE_EQ(root->mass, 45.0);

    delete root;
}

TEST_F(BarnesHutTest, ComputeAccelerationsMultipleBodies) {
    std::vector<double> masses = {10.0, 20.0, 15.0};
    std::vector<Position> positions = {
        {-1.0, 0.0, 0.0},
        {1.0, 0.0, 0.0},
        {0.0, 1.0, 0.0}
    };

    std::vector<double> local_masses = {10.0};
    std::vector<Position> local_positions = {{-1.0, 0.0, 0.0}};
    std::vector<Acceleration> local_accelerations(1);

    OctreeNode* octree_root = nullptr;
    computeAccelerations(masses, positions, local_masses, local_positions, local_accelerations, G, theta, softening, octree_root);
    if (octree_root) {
        octree_root->clear();
        delete octree_root;
    }

    // Compute expected acceleration directly by summing forces from other bodies
    Acceleration expectedAcc = {0.0, 0.0, 0.0};
    for (size_t i = 1; i < positions.size(); ++i) {
        double dx = positions[i].x - positions[0].x;
        double dy = positions[i].y - positions[0].y;
        double dz = positions[i].z - positions[0].z;
        double distSqr = dx * dx + dy * dy + dz * dz + softening * softening;
        double distance = sqrt(distSqr);
        double invDist3 = 1.0 / (distance * distance * distance);
        double force = G * masses[i] * invDist3;
        expectedAcc.ax += force * dx;
        expectedAcc.ay += force * dy;
        expectedAcc.az += force * dz;
    }

    EXPECT_NEAR(local_accelerations[0].ax, expectedAcc.ax, 1e-6);
    EXPECT_NEAR(local_accelerations[0].ay, expectedAcc.ay, 1e-6);
    EXPECT_NEAR(local_accelerations[0].az, expectedAcc.az, 1e-6);
}

// TEST_F(BarnesHutTest, ComputeGlobalEnergiesParallel) {

//     std::vector<double> masses = {10.0, 20.0, 15.0};
//     std::vector<Position> positions = {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}};
//     std::vector<Velocity> velocities = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};

//     double kinetic_energy = 0.0;
//     double potential_energy = 0.0;
//     double total_energy = 0.0;
//     double virial_equilibrium = 0.0;

//     int rank = 0, size = 1;
//     std::vector<int> displs = {0};
//     std::vector<int> sendcounts = {3};
//     int local_n = 3;
//     MPI_Init(nullptr, nullptr); // Initialize MPI
//     computeGlobalEnergiesParallel(masses, positions, velocities, G, rank, size, displs, sendcounts, local_n,
//                                    kinetic_energy, potential_energy, total_energy, virial_equilibrium);

//     double expected_kinetic_energy = 0.5 * (10.0 + 20.0 + 15.0);
//     EXPECT_NEAR(kinetic_energy, expected_kinetic_energy, 1e-6);
//     EXPECT_LE(potential_energy, 0.0); // Potential energy should be non-positive
//     EXPECT_NEAR(total_energy, kinetic_energy + potential_energy, 1e-6);
//     EXPECT_GT(virial_equilibrium, 0.0); // Virial ratio should be positive
// }

TEST_F(BarnesHutTest, BuildOctreeComplex) {
    std::vector<double> masses = {10.0, 20.0, 15.0, 25.0};
    std::vector<Position> positions = {
        {-1.0, -1.0, -1.0},
        {1.0, 1.0, 1.0},
        {0.5, 0.5, 0.5},
        {-0.5, -0.5, -0.5}
    };

    OctreeNode* root = nullptr;
    buildOctree(masses, positions, root);

    EXPECT_NE(root, nullptr);
    EXPECT_DOUBLE_EQ(root->mass, 70.0);

    double comX = (-10.0 + 20.0 * 1.0 + 15.0 * 0.5 - 25.0 * 0.5) / 70.0;
    double comY = comX;
    double comZ = comX;

    EXPECT_DOUBLE_EQ(root->comX, comX);
    EXPECT_DOUBLE_EQ(root->comY, comY);
    EXPECT_DOUBLE_EQ(root->comZ, comZ);

    delete root;
}

// ==================== Edge Case Tests ====================

TEST_F(BarnesHutTest, ComputeAccelerationsEmpty) {
    std::vector<double> masses;
    std::vector<Position> positions;
    std::vector<double> local_masses;
    std::vector<Position> local_positions;
    std::vector<Acceleration> local_accelerations;

    OctreeNode* octree_root = nullptr;
    computeAccelerations(masses, positions, local_masses, local_positions, 
                        local_accelerations, G, theta, softening, octree_root);
    
    EXPECT_EQ(local_accelerations.size(), 0u);
    // buildOctree creates a root even for empty input (calculates bounds)
    // So octree_root may not be nullptr, but it should be valid
    if (octree_root != nullptr) {
        octree_root->clear();
        delete octree_root;
    }
}

TEST_F(BarnesHutTest, ComputeAccelerationsSingleBody) {
    std::vector<double> masses = {10.0};
    std::vector<Position> positions = {{0.0, 0.0, 0.0}};
    std::vector<double> local_masses = {10.0};
    std::vector<Position> local_positions = {{0.0, 0.0, 0.0}};
    std::vector<Acceleration> local_accelerations(1);

    OctreeNode* octree_root = nullptr;
    computeAccelerations(masses, positions, local_masses, local_positions, 
                        local_accelerations, G, theta, softening, octree_root);
    
    // Single body should have no acceleration (self-interaction)
    EXPECT_NEAR(local_accelerations[0].ax, 0.0, 1e-10);
    EXPECT_NEAR(local_accelerations[0].ay, 0.0, 1e-10);
    EXPECT_NEAR(local_accelerations[0].az, 0.0, 1e-10);
    
    if (octree_root) {
        octree_root->clear();
        delete octree_root;
    }
}

TEST_F(BarnesHutTest, ComputeForceOnBodyNullRoot) {
    double mass = 5.0;
    Position position = {0.0, 0.0, 0.0};
    Acceleration acceleration = {0.0, 0.0, 0.0};

    // Should handle null root gracefully
    computeForceOnBody(mass, position, acceleration, nullptr, G, theta, softening);
    
    // Should remain unchanged
    EXPECT_DOUBLE_EQ(acceleration.ax, 0.0);
    EXPECT_DOUBLE_EQ(acceleration.ay, 0.0);
    EXPECT_DOUBLE_EQ(acceleration.az, 0.0);
}

TEST_F(BarnesHutTest, ComputeForceOnBodyEmptyNode) {
    OctreeNode* root = new OctreeNode(0.0, 0.0, 0.0, 100.0);
    // Empty node, no bodies inserted
    
    double mass = 5.0;
    Position position = {0.0, 0.0, 0.0};
    Acceleration acceleration = {0.0, 0.0, 0.0};

    computeForceOnBody(mass, position, acceleration, root, G, theta, softening);
    
    // Should have no acceleration from empty node
    EXPECT_DOUBLE_EQ(acceleration.ax, 0.0);
    EXPECT_DOUBLE_EQ(acceleration.ay, 0.0);
    EXPECT_DOUBLE_EQ(acceleration.az, 0.0);

    delete root;
}

TEST_F(BarnesHutTest, BuildOctreeEmpty) {
    std::vector<double> masses;
    std::vector<Position> positions;
    OctreeNode* root = nullptr;

    buildOctree(masses, positions, root);
    
    // buildOctree creates a root node even for empty input (to calculate bounds)
    // So root should not be nullptr, but should have zero mass
    if (root != nullptr) {
        EXPECT_DOUBLE_EQ(root->mass, 0.0);
        root->clear();
        delete root;
    }
}

TEST_F(BarnesHutTest, BuildOctreeSingleBody) {
    std::vector<double> masses = {10.0};
    std::vector<Position> positions = {{0.0, 0.0, 0.0}};
    OctreeNode* root = nullptr;

    buildOctree(masses, positions, root);
    
    EXPECT_NE(root, nullptr);
    EXPECT_DOUBLE_EQ(root->mass, 10.0);
    EXPECT_EQ(root->bodyIndex, 0);
    EXPECT_TRUE(root->isLeaf);
    
    delete root;
}

TEST_F(BarnesHutTest, BuildOctreeParallelEmpty) {
    std::vector<double> masses;
    std::vector<Position> positions;
    OctreeNode* root = nullptr;

    buildOctreeParallel(masses, positions, root);
    
    // buildOctreeParallel creates a root node even for empty input (to calculate bounds)
    // So root should not be nullptr, but should have zero mass
    if (root != nullptr) {
        EXPECT_DOUBLE_EQ(root->mass, 0.0);
        root->clear();
        delete root;
    }
}

TEST_F(BarnesHutTest, ComputeForceOnBodySelfInteraction) {
    // Test force on body from itself (should be zero)
    OctreeNode* root = new OctreeNode(0.0, 0.0, 0.0, 100.0);
    std::vector<double> masses = {10.0};
    std::vector<Position> positions = {{10.0, 0.0, 0.0}};
    root->insertBody(0, masses, positions);

    double mass = 10.0;  // Same mass
    Position position = {10.0, 0.0, 0.0};  // Same position
    Acceleration acceleration = {0.0, 0.0, 0.0};

    computeForceOnBody(mass, position, acceleration, root, G, theta, softening);
    
    // Self-interaction should result in zero acceleration
    EXPECT_NEAR(acceleration.ax, 0.0, 1e-10);
    EXPECT_NEAR(acceleration.ay, 0.0, 1e-10);
    EXPECT_NEAR(acceleration.az, 0.0, 1e-10);

    delete root;
}

// ==================== Additional Basic Edge Case Tests ====================

TEST_F(BarnesHutTest, ComputeForceOnBody_VerySmallDistance) {
    // Test self-interaction check (distSqr < 1e-20)
    OctreeNode* root = new OctreeNode(0.0, 0.0, 0.0, 100.0);
    std::vector<double> masses = {10.0};
    std::vector<Position> positions = {{0.0, 0.0, 0.0}}; // Same position
    root->insertBody(0, masses, positions);

    double mass = 10.0;
    Position position = {0.0, 0.0, 0.0}; // Same as body in tree
    Acceleration acceleration = {0.0, 0.0, 0.0};

    computeForceOnBody(mass, position, acceleration, root, G, theta, softening);

    // Should return early (self-interaction), so acceleration should remain zero
    EXPECT_DOUBLE_EQ(acceleration.ax, 0.0);
    EXPECT_DOUBLE_EQ(acceleration.ay, 0.0);
    EXPECT_DOUBLE_EQ(acceleration.az, 0.0);

    root->clear();
    delete root;
}

TEST_F(BarnesHutTest, ComputeForceOnBody_NonLeafNode) {
    // Test force computation with non-leaf node (multipole approximation)
    OctreeNode* root = new OctreeNode(0.0, 0.0, 0.0, 100.0);
    std::vector<double> masses = {10.0, 20.0};
    std::vector<Position> positions = {{10.0, 0.0, 0.0}, {-10.0, 0.0, 0.0}};
    root->insertBody(0, masses, positions);
    root->insertBody(1, masses, positions);

    double mass = 5.0;
    Position position = {50.0, 50.0, 50.0}; // Far away
    Acceleration acceleration = {0.0, 0.0, 0.0};

    computeForceOnBody(mass, position, acceleration, root, G, theta, softening);

    // Should use multipole approximation (non-leaf)
    EXPECT_NE(acceleration.ax, 0.0);
    EXPECT_NE(acceleration.ay, 0.0);
    EXPECT_NE(acceleration.az, 0.0);

    root->clear();
    delete root;
}

TEST_F(BarnesHutTest, ComputeForceOnBody_LeafNodeWithNegativeIndex) {
    // Test leaf node with bodyIndex < 0 (should not compute force)
    OctreeNode* root = new OctreeNode(0.0, 0.0, 0.0, 100.0);
    root->bodyIndex = -1; // No body assigned
    root->isLeaf = true;

    double mass = 5.0;
    Position position = {10.0, 10.0, 10.0};
    Acceleration acceleration = {0.0, 0.0, 0.0};

    computeForceOnBody(mass, position, acceleration, root, G, theta, softening);

    // Should not add force (bodyIndex < 0)
    EXPECT_DOUBLE_EQ(acceleration.ax, 0.0);
    EXPECT_DOUBLE_EQ(acceleration.ay, 0.0);
    EXPECT_DOUBLE_EQ(acceleration.az, 0.0);

    delete root;
}

TEST_F(BarnesHutTest, ComputeAccelerations_WithExistingRoot) {
    // Test computeAccelerations with existing root (incremental update path)
    std::vector<double> masses = {10.0, 20.0};
    std::vector<Position> positions = {{0.0, 0.0, 0.0}, {10.0, 10.0, 10.0}};
    
    std::vector<double> local_masses = {10.0};
    std::vector<Position> local_positions = {{5.0, 5.0, 5.0}};
    std::vector<Acceleration> local_accelerations(1, {0.0, 0.0, 0.0});

    OctreeNodePool pool(10);
    OctreeNode* root = nullptr;

    // First call - builds tree
    computeAccelerations(masses, positions, local_masses, local_positions,
                       local_accelerations, G, theta, softening, root, &pool);
    
    EXPECT_NE(root, nullptr);

    // Second call - updates existing tree
    // Update positions slightly
    positions[0] = {0.1, 0.1, 0.1};
    positions[1] = {10.1, 10.1, 10.1};
    local_accelerations[0] = {0.0, 0.0, 0.0};

    computeAccelerations(masses, positions, local_masses, local_positions,
                       local_accelerations, G, theta, softening, root, &pool);

    // Should use incremental update (root should still exist)
    EXPECT_NE(root, nullptr);
    EXPECT_NE(local_accelerations[0].ax, 0.0);

    pool.deallocate(root);
}

TEST_F(BarnesHutTest, ComputePotentialEnergyOnBody_LeafNode) {
    // Test potential energy computation with leaf node
    OctreeNode* root = new OctreeNode(0.0, 0.0, 0.0, 100.0);
    std::vector<double> masses = {10.0};
    std::vector<Position> positions = {{10.0, 0.0, 0.0}};
    root->insertBody(0, masses, positions);

    double mass = 5.0;
    Position position = {0.0, 0.0, 0.0};

    double potential = computePotentialEnergyOnBody(mass, position, root, G, theta, softening);

    // Potential energy should be computed (can be negative for gravitational potential)
    EXPECT_NE(potential, 0.0);

    root->clear();
    delete root;
}

TEST_F(BarnesHutTest, ComputePotentialEnergyOnBody_NonLeafNode) {
    // Test potential energy computation with non-leaf node
    OctreeNode* root = new OctreeNode(0.0, 0.0, 0.0, 100.0);
    std::vector<double> masses = {10.0, 20.0};
    std::vector<Position> positions = {{10.0, 0.0, 0.0}, {-10.0, 0.0, 0.0}};
    root->insertBody(0, masses, positions);
    root->insertBody(1, masses, positions);

    double mass = 5.0;
    Position position = {50.0, 50.0, 50.0}; // Far away

    double potential = computePotentialEnergyOnBody(mass, position, root, G, theta, softening);

    // Potential energy should be computed (can be negative for gravitational potential)
    EXPECT_NE(potential, 0.0);

    root->clear();
    delete root;
}
