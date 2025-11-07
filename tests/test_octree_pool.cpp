#include <gtest/gtest.h>
#include "octree_pool.h"
#include "octree.h"

class OctreePoolTest : public ::testing::Test {
protected:
    void SetUp() override {
        pool = new OctreeNodePool(10);
    }

    void TearDown() override {
        delete pool;
    }

    OctreeNodePool* pool;
};

TEST_F(OctreePoolTest, AllocateAndDeallocate) {
    OctreeNode* node1 = pool->allocate(0.0, 0.0, 0.0, 100.0);
    ASSERT_NE(node1, nullptr);
    EXPECT_DOUBLE_EQ(node1->xCenter, 0.0);
    EXPECT_DOUBLE_EQ(node1->yCenter, 0.0);
    EXPECT_DOUBLE_EQ(node1->zCenter, 0.0);
    EXPECT_DOUBLE_EQ(node1->size, 100.0);
    EXPECT_TRUE(node1->isLeaf);
    
    pool->deallocate(node1);
}

TEST_F(OctreePoolTest, MultipleAllocations) {
    OctreeNode* node1 = pool->allocate(0.0, 0.0, 0.0, 100.0);
    OctreeNode* node2 = pool->allocate(10.0, 20.0, 30.0, 50.0);
    
    EXPECT_NE(node1, nullptr);
    EXPECT_NE(node2, nullptr);
    EXPECT_NE(node1, node2); // Should be different nodes
    
    pool->deallocate(node1);
    pool->deallocate(node2);
}

TEST_F(OctreePoolTest, DeallocateNullptr) {
    // Should handle nullptr gracefully
    pool->deallocate(nullptr);
    // Should not crash
}

TEST_F(OctreePoolTest, DeallocateWithChildren) {
    OctreeNode* root = pool->allocate(0.0, 0.0, 0.0, 100.0);
    
    // Create child nodes
    std::vector<double> masses = {10.0, 20.0};
    std::vector<Position> positions = {{-10.0, -10.0, -10.0}, {10.0, 10.0, 10.0}};
    
    root->insertBody(0, masses, positions);
    root->insertBody(1, masses, positions);
    
    // Should have children now
    EXPECT_FALSE(root->isLeaf);
    
    // Deallocate should handle children recursively
    pool->deallocate(root);
    // Should not crash
}

TEST_F(OctreePoolTest, ClearTree) {
    OctreeNode* root = pool->allocate(0.0, 0.0, 0.0, 100.0);
    
    // Create a tree with children
    std::vector<double> masses = {10.0, 20.0, 30.0};
    std::vector<Position> positions = {
        {-10.0, -10.0, -10.0},
        {10.0, 10.0, 10.0},
        {5.0, 5.0, 5.0}
    };
    
    for (int i = 0; i < static_cast<int>(masses.size()); ++i) {
        root->insertBody(i, masses, positions);
    }
    
    // Clear tree should recursively deallocate all nodes
    pool->clearTree(root);
    // Should not crash
}

TEST_F(OctreePoolTest, Reset) {
    // Allocate some nodes
    OctreeNode* node1 = pool->allocate(0.0, 0.0, 0.0, 100.0);
    OctreeNode* node2 = pool->allocate(10.0, 10.0, 10.0, 50.0);
    
    pool->deallocate(node1);
    pool->deallocate(node2);
    
    // Reset should return all nodes to pool
    pool->reset();
    
    // Should be able to allocate again
    OctreeNode* node3 = pool->allocate(0.0, 0.0, 0.0, 100.0);
    EXPECT_NE(node3, nullptr);
    pool->deallocate(node3);
}

TEST_F(OctreePoolTest, PoolGrowth) {
    // Allocate more nodes than initial pool size
    std::vector<OctreeNode*> nodes;
    for (int i = 0; i < 20; ++i) {
        nodes.push_back(pool->allocate(0.0, 0.0, 0.0, 100.0));
    }
    
    // All allocations should succeed (pool should grow)
    for (auto* node : nodes) {
        EXPECT_NE(node, nullptr);
    }
    
    // Deallocate all
    for (auto* node : nodes) {
        pool->deallocate(node);
    }
}

