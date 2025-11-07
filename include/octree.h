#ifndef OCTREE_H
#define OCTREE_H

#include <array>
#include <vector>
#include <body.h>

/**
 * @brief Class representing a node in the octree.
 */
class OctreeNode {
public:
    double mass;      ///< Total mass of bodies in this node
    double comX;      ///< Center of mass X-coordinate
    double comY;      ///< Center of mass Y-coordinate
    double comZ;      ///< Center of mass Z-coordinate
    double size;      ///< Size of the node (length of one side)
    double xCenter;   ///< X-coordinate of the node's center
    double yCenter;   ///< Y-coordinate of the node's center
    double zCenter;   ///< Z-coordinate of the node's center
    int bodyIndex;    ///< Index of the body if this is a leaf node
    bool isLeaf;      ///< Flag indicating if this is a leaf node

    std::array<OctreeNode*, 8> children; ///< Children of this node
    
    // Optimization: Store leaf nodes for fast incremental updates
    mutable std::vector<OctreeNode*> leafNodes; ///< Cache of all leaf nodes (mutable for lazy initialization)
    mutable bool leafNodesCached; ///< Flag indicating if leaf nodes are cached

    /**
     * @brief Constructor for OctreeNode.
     *
     * @param xCenter X-coordinate of the node's center
     * @param yCenter Y-coordinate of the node's center
     * @param zCenter Z-coordinate of the node's center
     * @param size    Size of the node (length of one side)
     */
    OctreeNode(double xCenter, double yCenter, double zCenter, double size);

    /**
     * @brief Destructor for OctreeNode.
     */
    ~OctreeNode();

    /**
     * @brief Inserts a body into the octree node.
     *
     * @param bodyIndex Index of the body to insert
     * @param masses    Vector of masses
     * @param positions Vector of positions
     * @param pool      Optional memory pool for node allocation (Phase 3.2)
     */
    void insertBody(int bodyIndex, const std::vector<double>& masses, const std::vector<Position>& positions, class OctreeNodePool* pool = nullptr);

    /**
     * @brief Clears the octree node and its children.
     * 
     * @param pool Optional memory pool for returning nodes (Phase 3.2)
     */
    void clear(class OctreeNodePool* pool = nullptr);

        /**
     * @brief Determines the octant for a body relative to this node.
     *
     * @param position Position of the body
     * @return Octant index (0-7)
     */
    int getOctant(const Position& position);

    /**
     * @brief Creates a child node in the specified octant.
     *
     * @param index Octant index (0-7)
     * @param pool  Optional memory pool for node allocation (Phase 3.2)
     */
    void createChild(int index, class OctreeNodePool* pool = nullptr);

    /**
     * @brief Phase 2.1: Updates center of mass for this node based on new positions.
     *        Recursively updates children.
     *
     * @param masses    Vector of masses
     * @param positions Vector of positions (updated positions)
     */
    void updateCenterOfMass(const std::vector<double>& masses, const std::vector<Position>& positions);
    
    /**
     * @brief Optimized version: Updates center of mass using cached leaf nodes.
     *        Updates leaves in parallel, then aggregates parents bottom-up.
     *
     * @param masses    Vector of masses
     * @param positions Vector of positions (updated positions)
     */
    void updateCenterOfMassOptimized(const std::vector<double>& masses, const std::vector<Position>& positions);
    
    /**
     * @brief Collects all leaf nodes into a cache for fast updates.
     *        Called once during first update.
     */
    void collectLeafNodes(std::vector<OctreeNode*>& leafList) const;
    
    /**
     * @brief Invalidates the leaf node cache (e.g., when tree is rebuilt).
     */
    void invalidateLeafCache();
    
private:
    /**
     * @brief Helper function to update internal nodes bottom-up.
     */
    void updateInternalNodesRecursive(const std::vector<double>& masses, const std::vector<Position>& positions);


};

#endif // OCTREE_H
