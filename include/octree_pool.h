/**
 * @file octree_pool.h
 * @brief Memory pool for Barnes-Hut octree nodes.
 */
#ifndef OCTREE_POOL_H
#define OCTREE_POOL_H

#include <vector>
#include <memory>

/**
 * @brief Memory pool for OctreeNode objects to reduce allocation overhead.
 * 
 * Reuses allocated nodes instead of frequent new/delete operations,
 * reducing memory fragmentation and improving octree construction performance.
 */
class OctreeNodePool {
public:
    /**
     * @brief Constructor for OctreeNodePool.
     * 
     * @param initial_size Initial number of nodes to pre-allocate.
     */
    explicit OctreeNodePool(size_t initial_size = 256);

    /**
     * @brief Destructor - frees all allocated nodes.
     */
    ~OctreeNodePool();

    /**
     * @brief Allocates a new node from the pool.
     * 
     * @param xCenter X-coordinate of the node's center
     * @param yCenter Y-coordinate of the node's center
     * @param zCenter Z-coordinate of the node's center
     * @param size    Size of the node (length of one side)
     * @return Pointer to the allocated node
     */
    class OctreeNode* allocate(double xCenter, double yCenter, double zCenter, double size);

    /**
     * @brief Returns a node to the pool for reuse.
     * 
     * @param node Pointer to the node to return
     */
    void deallocate(class OctreeNode* node);

    /**
     * @brief Returns all nodes to the pool (recursively clears and returns children).
     * 
     * @param node Root node to clear
     */
    void clearTree(class OctreeNode* node);

    /**
     * @brief Gets the number of nodes currently in the pool.
     */
    size_t getPoolSize() const { return pool_.size(); }

    /**
     * @brief Gets the total number of nodes allocated (including in use).
     */
    size_t getTotalAllocated() const { return all_nodes_.size(); }

    /**
     * @brief Resets the pool, returning all nodes to available state.
     */
    void reset();

private:
    std::vector<class OctreeNode*> pool_;      ///< Pool of available nodes
    std::vector<std::unique_ptr<class OctreeNode>> all_nodes_; ///< All allocated nodes (for cleanup)
    size_t initial_size_;                      ///< Initial pool size

    /**
     * @brief Grows the pool by allocating more nodes.
     */
    void growPool();
};

#endif // OCTREE_POOL_H
