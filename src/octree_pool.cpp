#include "octree_pool.h"
#include "octree.h"
#include <algorithm>
#include <iostream>
#include <cstdlib>

/**
 * @brief Memory pool for OctreeNode objects.
 *        Pre-allocates nodes to reduce malloc/free overhead during octree construction.
 */

OctreeNodePool::OctreeNodePool(size_t initial_size)
    : initial_size_(initial_size) {
    growPool();
}

OctreeNodePool::~OctreeNodePool() {
    // All nodes are owned by all_nodes_ unique_ptrs, so they'll be automatically deleted
    pool_.clear();
    all_nodes_.clear();
}

OctreeNode* OctreeNodePool::allocate(double xCenter, double yCenter, double zCenter, double size) {
    OctreeNode* node = nullptr;
    
    if (pool_.empty()) {
        growPool();
    }
    
    if (pool_.empty()) {
        // If pool is still empty after growPool, something is very wrong
        std::cerr << "ERROR: OctreeNodePool::allocate() failed - pool is empty after growPool()" << std::endl;
        std::abort();
    }
    
    node = pool_.back();
    pool_.pop_back();
    
    // Reset node state (reuse existing node)
    node->mass = 0.0;
    node->comX = 0.0;
    node->comY = 0.0;
    node->comZ = 0.0;
    node->size = size;
    node->xCenter = xCenter;
    node->yCenter = yCenter;
    node->zCenter = zCenter;
    node->bodyIndex = -1;
    node->isLeaf = true;
    node->children.fill(nullptr);
    
    return node;
}

void OctreeNodePool::deallocate(OctreeNode* node) {
    if (node == nullptr) {
        return;
    }
    
    // Clear children recursively and return them to pool
    for (auto& child : node->children) {
        if (child != nullptr) {
            deallocate(child);
            child = nullptr;
        }
    }
    
    // Reset node state
    node->bodyIndex = -1;
    node->mass = 0.0;
    node->comX = 0.0;
    node->comY = 0.0;
    node->comZ = 0.0;
    node->isLeaf = true;
    node->children.fill(nullptr);
    
    // Return to pool
    pool_.push_back(node);
}

void OctreeNodePool::clearTree(OctreeNode* node) {
    if (node == nullptr) {
        return;
    }
    
    // Recursively clear and return all children
    for (auto& child : node->children) {
        if (child != nullptr) {
            clearTree(child);
            child = nullptr;
        }
    }
    
    // Return node to pool
    deallocate(node);
}

void OctreeNodePool::growPool() {
    size_t grow_size = std::max(initial_size_, static_cast<size_t>(256));
    
    for (size_t i = 0; i < grow_size; ++i) {
        // Create a dummy node (we'll reset it when allocating)
        auto node = std::make_unique<OctreeNode>(0.0, 0.0, 0.0, 1.0);
        OctreeNode* raw_node = node.get();
        all_nodes_.push_back(std::move(node));
        pool_.push_back(raw_node);
    }
}

void OctreeNodePool::reset() {
    // Return all nodes to pool (but keep them allocated)
    // This is called when we want to reuse the entire pool
    // Note: This doesn't actually clear the tree - use clearTree() for that
    pool_.clear();
    
    // Re-add all nodes to pool
    for (auto& node_ptr : all_nodes_) {
        if (node_ptr) {
            pool_.push_back(node_ptr.get());
        }
    }
}

