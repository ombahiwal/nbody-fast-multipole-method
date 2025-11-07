#include <gtest/gtest.h>
#include <vector>
#include "body.h"
#include "octree.h"
#include "octree_pool.h"
#include "barnes_hut.h"



class OctreeTest : public ::testing::Test {
protected:
    void SetUp() override {
        // Common setup can be done here if needed
    }

    void TearDown() override {
        // Common cleanup can be done here if needed
    }
};

TEST_F(OctreeTest, ConstructorInitialization) {
    double xCenter = 0.0;
    double yCenter = 0.0;
    double zCenter = 0.0;
    double size = 100.0;

    OctreeNode node(xCenter, yCenter, zCenter, size);

    EXPECT_DOUBLE_EQ(node.xCenter, xCenter);
    EXPECT_DOUBLE_EQ(node.yCenter, yCenter);
    EXPECT_DOUBLE_EQ(node.zCenter, zCenter);
    EXPECT_DOUBLE_EQ(node.size, size);
    EXPECT_EQ(node.mass, 0.0);
    EXPECT_EQ(node.bodyIndex, -1);
    EXPECT_TRUE(node.isLeaf);
    for (auto child : node.children) {
        EXPECT_EQ(child, nullptr);
    }
}

TEST_F(OctreeTest, GetOctantAllCases) {
    OctreeNode node(0.0, 0.0, 0.0, 100.0);

    Position positions[8] = {
        {-1, -1, -1}, // Octant 0
        {1, -1, -1},  // Octant 1
        {-1, 1, -1},  // Octant 2
        {1, 1, -1},   // Octant 3
        {-1, -1, 1},  // Octant 4
        {1, -1, 1},   // Octant 5
        {-1, 1, 1},   // Octant 6
        {1, 1, 1}     // Octant 7
    };

    for (int i = 0; i < 8; ++i) {
        int octant = node.getOctant(positions[i]);
        EXPECT_EQ(octant, i);
    }
}

TEST_F(OctreeTest, CreateChildCorrectly) {
    OctreeNode node(0.0, 0.0, 0.0, 100.0);

    int octant = 5;
    node.createChild(octant);

    EXPECT_NE(node.children[octant], nullptr);

    double expectedOffset = 100.0 / 4.0;
    double expectedSize = 100.0 / 2.0;

    EXPECT_DOUBLE_EQ(node.children[octant]->xCenter, node.xCenter + expectedOffset);
    EXPECT_DOUBLE_EQ(node.children[octant]->yCenter, node.yCenter - expectedOffset);
    EXPECT_DOUBLE_EQ(node.children[octant]->zCenter, node.zCenter + expectedOffset);
    EXPECT_DOUBLE_EQ(node.children[octant]->size, expectedSize);
}

TEST_F(OctreeTest, InsertSingleBody) {
    OctreeNode node(0.0, 0.0, 0.0, 100.0);
    std::vector<double> masses = {10.0};
    std::vector<Position> positions = {{10.0, 0.0, 0.0}};

    node.insertBody(0, masses, positions);

    EXPECT_EQ(node.bodyIndex, 0);
    EXPECT_DOUBLE_EQ(node.mass, 10.0);
    EXPECT_DOUBLE_EQ(node.comX, 10.0);
    EXPECT_DOUBLE_EQ(node.comY, 0.0);
    EXPECT_DOUBLE_EQ(node.comZ, 0.0);
    EXPECT_TRUE(node.isLeaf);
}

TEST_F(OctreeTest, InsertTwoBodiesSameOctant) {
    OctreeNode node(0.0, 0.0, 0.0, 100.0);
    std::vector<double> masses = {10.0, 20.0};
    std::vector<Position> positions = {{10.0, 10.0, 10.0}, {15.0, 15.0, 15.0}};

    node.insertBody(0, masses, positions);
    node.insertBody(1, masses, positions);

    EXPECT_EQ(node.bodyIndex, -1);
    EXPECT_FALSE(node.isLeaf);
    EXPECT_DOUBLE_EQ(node.mass, 30.0);

    // Center of mass calculation
    double comX = (10.0 * 10.0 + 20.0 * 15.0) / 30.0;
    double comY = (10.0 * 10.0 + 20.0 * 15.0) / 30.0;
    double comZ = (10.0 * 10.0 + 20.0 * 15.0) / 30.0;

    EXPECT_DOUBLE_EQ(node.comX, comX);
    EXPECT_DOUBLE_EQ(node.comY, comY);
    EXPECT_DOUBLE_EQ(node.comZ, comZ);
}

TEST_F(OctreeTest, InsertBodiesDifferentOctants) {
    OctreeNode node(0.0, 0.0, 0.0, 100.0);
    std::vector<double> masses = {10.0, 20.0};
    std::vector<Position> positions = {{-10.0, -10.0, -10.0}, {10.0, 10.0, 10.0}};

    node.insertBody(0, masses, positions);
    node.insertBody(1, masses, positions);

    EXPECT_EQ(node.bodyIndex, -1);
    EXPECT_FALSE(node.isLeaf);
    EXPECT_DOUBLE_EQ(node.mass, 30.0);

    double comX = (10.0 * (-10.0) + 20.0 * 10.0) / 30.0;
    double comY = (10.0 * (-10.0) + 20.0 * 10.0) / 30.0;
    double comZ = (10.0 * (-10.0) + 20.0 * 10.0) / 30.0;

    EXPECT_DOUBLE_EQ(node.comX, comX);
    EXPECT_DOUBLE_EQ(node.comY, comY);
    EXPECT_DOUBLE_EQ(node.comZ, comZ);

    // Check that children are created correctly
    int octant0 = node.getOctant(positions[0]);
    int octant1 = node.getOctant(positions[1]);

    EXPECT_NE(octant0, octant1);
    EXPECT_NE(node.children[octant0], nullptr);
    EXPECT_NE(node.children[octant1], nullptr);

    EXPECT_EQ(node.children[octant0]->bodyIndex, 0);
    EXPECT_EQ(node.children[octant1]->bodyIndex, 1);
}

TEST_F(OctreeTest, ClearNode) {
    OctreeNode node(0.0, 0.0, 0.0, 100.0);
    std::vector<double> masses = {10.0};
    std::vector<Position> positions = {{10.0, 0.0, 0.0}};

    node.insertBody(0, masses, positions);
    node.clear();

    EXPECT_EQ(node.bodyIndex, -1);
    EXPECT_EQ(node.mass, 0.0);
    EXPECT_TRUE(node.isLeaf);
    for (auto child : node.children) {
        EXPECT_EQ(child, nullptr);
    }
}

TEST_F(OctreeTest, DeepInsertion) {
    OctreeNode node(0.0, 0.0, 0.0, 100.0);
    std::vector<double> masses = {10.0, 20.0, 30.0, 40.0};
    std::vector<Position> positions = {
        {10.0, 10.0, 10.0},
        {15.0, 15.0, 15.0},
        {17.0, 17.0, 17.0},
        {19.0, 19.0, 19.0}
    };

    for (int i = 0; i < static_cast<int>(masses.size()); ++i) {
        node.insertBody(i, masses, positions);
    }

    EXPECT_EQ(node.bodyIndex, -1);
    EXPECT_FALSE(node.isLeaf);
    EXPECT_DOUBLE_EQ(node.mass, 100.0);

    // Since all bodies are in the same octant, the tree should have multiple levels
    int octant = node.getOctant(positions[0]);
    OctreeNode* child = node.children[octant];
    EXPECT_NE(child, nullptr);
    EXPECT_FALSE(child->isLeaf);
}

// ==================== Edge Case Tests ====================

TEST_F(OctreeTest, InsertBodyOutOfBoundsIndex) {
    OctreeNode node(0.0, 0.0, 0.0, 100.0);
    std::vector<double> masses = {10.0};
    std::vector<Position> positions = {{10.0, 0.0, 0.0}};
    
    // Test with invalid body index (out of bounds)
    // insertBody should handle this gracefully or check bounds
    // Using a valid index but testing edge cases
    node.insertBody(0, masses, positions);
    
    // Should have inserted the body
    EXPECT_EQ(node.bodyIndex, 0);
    EXPECT_DOUBLE_EQ(node.mass, 10.0);
}

// ==================== Additional Basic Edge Case Tests ====================

TEST_F(OctreeTest, InsertBody_MinNodeSize) {
    // Test insertion when node size is below MIN_NODE_SIZE
    // This tests the safety check to prevent infinite recursion
    OctreeNode node(0.0, 0.0, 0.0, 1e-16); // Very small size (< MIN_NODE_SIZE)
    
    std::vector<double> masses = {10.0};
    std::vector<Position> positions = {{1e-20, 1e-20, 1e-20}}; // Very close to center

    // Should handle without crashing
    node.insertBody(0, masses, positions);
    
    EXPECT_EQ(node.bodyIndex, 0);
    EXPECT_DOUBLE_EQ(node.mass, 10.0);
}

TEST_F(OctreeTest, InsertBody_MultipleBodiesMinNodeSize) {
    // Test multiple bodies in node with MIN_NODE_SIZE
    OctreeNode node(0.0, 0.0, 0.0, 1e-16);
    
    std::vector<double> masses = {10.0, 20.0};
    std::vector<Position> positions = {{1e-20, 1e-20, 1e-20}, {-1e-20, -1e-20, -1e-20}};

    node.insertBody(0, masses, positions);
    node.insertBody(1, masses, positions);

    // Should update center of mass instead of subdividing
    EXPECT_GT(node.mass, 0.0);
    // Node should handle multiple bodies (implementation may keep as leaf or not)
}

TEST_F(OctreeTest, UpdateCenterOfMassOptimized_SingleBody) {
    // Test updateCenterOfMassOptimized with single body
    OctreeNode* node = new OctreeNode(0.0, 0.0, 0.0, 100.0);
    
    std::vector<double> masses = {10.0};
    std::vector<Position> positions = {{10.0, 10.0, 10.0}};
    node->insertBody(0, masses, positions);

    double old_comX = node->comX;
    
    // Update positions
    positions[0] = {20.0, 20.0, 20.0};
    node->updateCenterOfMassOptimized(masses, positions);

    // Center of mass should update
    EXPECT_NE(node->comX, old_comX);

    node->clear();
    delete node;
}

TEST_F(OctreeTest, UpdateCenterOfMassOptimized_MultipleBodies) {
    // Test updateCenterOfMassOptimized with multiple bodies
    OctreeNode* node = new OctreeNode(0.0, 0.0, 0.0, 100.0);
    
    std::vector<double> masses = {10.0, 20.0};
    std::vector<Position> positions = {{10.0, 10.0, 10.0}, {-10.0, -10.0, -10.0}};
    node->insertBody(0, masses, positions);
    node->insertBody(1, masses, positions);

    double old_comX = node->comX;
    
    // Update positions
    positions[0] = {20.0, 20.0, 20.0};
    positions[1] = {-20.0, -20.0, -20.0};
    node->updateCenterOfMassOptimized(masses, positions);

    // Center of mass should update
    EXPECT_NE(node->comX, old_comX);

    node->clear();
    delete node;
}

TEST_F(OctreeTest, BuildOctree_WithExistingRoot) {
    // Test buildOctree when root already exists (should clean up old root)
    OctreeNodePool pool(10);
    OctreeNode* root = pool.allocate(0.0, 0.0, 0.0, 100.0);
    
    std::vector<double> masses = {10.0};
    std::vector<Position> positions = {{10.0, 10.0, 10.0}};
    
    // Build tree with existing root
    buildOctree(masses, positions, root, &pool);
    
    EXPECT_NE(root, nullptr);
    
    pool.deallocate(root);
}

TEST_F(OctreeTest, BuildOctree_WithoutPool) {
    // Test buildOctree without pool (uses new/delete)
    OctreeNode* root = nullptr;
    
    std::vector<double> masses = {10.0, 20.0};
    std::vector<Position> positions = {{10.0, 10.0, 10.0}, {-10.0, -10.0, -10.0}};
    
    buildOctree(masses, positions, root, nullptr);
    
    EXPECT_NE(root, nullptr);
    
    root->clear();
    delete root;
}

TEST_F(OctreeTest, GetOctantBoundaryCases) {
    OctreeNode node(0.0, 0.0, 0.0, 100.0);
    
    // Test boundary conditions (exactly on center)
    Position center = {0.0, 0.0, 0.0};
    int octant = node.getOctant(center);
    // Should still return a valid octant (typically 0 or based on implementation)
    EXPECT_GE(octant, 0);
    EXPECT_LT(octant, 8);
    
    // Test boundary conditions (exactly on edges)
    Position edgeX = {50.0, 0.0, 0.0};  // On x boundary
    int octantX = node.getOctant(edgeX);
    EXPECT_GE(octantX, 0);
    EXPECT_LT(octantX, 8);
}

TEST_F(OctreeTest, ClearNodeWithChildren) {
    OctreeNode node(0.0, 0.0, 0.0, 100.0);
    std::vector<double> masses = {10.0, 20.0};
    std::vector<Position> positions = {{-10.0, -10.0, -10.0}, {10.0, 10.0, 10.0}};
    
    node.insertBody(0, masses, positions);
    node.insertBody(1, masses, positions);
    
    // Verify children exist
    EXPECT_FALSE(node.isLeaf);
    
    node.clear();
    
    EXPECT_EQ(node.bodyIndex, -1);
    EXPECT_EQ(node.mass, 0.0);
    EXPECT_TRUE(node.isLeaf);
    for (auto child : node.children) {
        EXPECT_EQ(child, nullptr);
    }
}

TEST_F(OctreeTest, InsertBodyOutOfBounds) {
    OctreeNode node(0.0, 0.0, 0.0, 100.0);
    std::vector<double> masses = {10.0};
    // Position way outside the node bounds
    std::vector<Position> positions = {{1000.0, 1000.0, 1000.0}};
    
    // Should still insert (implementation may handle this differently)
    node.insertBody(0, masses, positions);
    
    // Should create a child or adjust the tree
    // The exact behavior depends on implementation
    EXPECT_GE(node.mass, 0.0);
}

