#include "octree.h"
#include "octree_pool.h"
#include <iostream>
#include <cstdlib>
#include <omp.h>

/**
 * @brief Constructor for OctreeNode.
 *
 * @param xCenter X-coordinate of the node's center
 * @param yCenter Y-coordinate of the node's center
 * @param zCenter Z-coordinate of the node's center
 * @param size    Size of the node (length of one side)
 */
OctreeNode::OctreeNode(double xCenter, double yCenter, double zCenter, double size)
    : mass(0.0), comX(0.0), comY(0.0), comZ(0.0), size(size),
      xCenter(xCenter), yCenter(yCenter), zCenter(zCenter),
      bodyIndex(-1), isLeaf(true), leafNodesCached(false) {
    children.fill(nullptr);
}

/**
 * @brief Destructor for OctreeNode.
 */
OctreeNode::~OctreeNode() {
    // Note: Destructor cannot use pool (no way to pass it)
    // This is only called when nodes are truly deleted (not from pool)
    for (auto& child : children) {
        if (child) {
            child->clear();  // Recursive clear without pool
            delete child;
            child = nullptr;
        }
    }
}

/**
 * @brief Inserts a body into the octree node.
 *
 * @param newBodyIndex Index of the body to insert
 * @param masses       Vector of masses
 * @param positions    Vector of positions
 */
void OctreeNode::insertBody(int newBodyIndex, const std::vector<double>& masses, const std::vector<Position>& positions, OctreeNodePool* pool) {
    const Position& newBodyPos = positions[newBodyIndex];
    double newBodyMass = masses[newBodyIndex];

    // Safety check: prevent infinite subdivision if node size becomes too small
    // This prevents stack overflow when bodies are extremely close together
    const double MIN_NODE_SIZE = 1e-15; // Minimum node size in AU (machine precision limit)
    if (size < MIN_NODE_SIZE) {
        // If node is too small, just store the body here to prevent infinite recursion
        if (bodyIndex == -1) {
            bodyIndex = newBodyIndex;
            mass = newBodyMass;
            comX = newBodyPos.x;
            comY = newBodyPos.y;
            comZ = newBodyPos.z;
        } else {
            // Multiple bodies in same tiny node - just update center of mass
            double totalMass = mass + newBodyMass;
            comX = (comX * mass + newBodyPos.x * newBodyMass) / totalMass;
            comY = (comY * mass + newBodyPos.y * newBodyMass) / totalMass;
            comZ = (comZ * mass + newBodyPos.z * newBodyMass) / totalMass;
            mass = totalMass;
        }
        return;
    }

    if (isLeaf) {
        if (bodyIndex == -1) {
            // Leaf node is empty; insert the body here
            bodyIndex = newBodyIndex;
            mass = newBodyMass;
            comX = newBodyPos.x;
            comY = newBodyPos.y;
            comZ = newBodyPos.z;
        } else {
            // Leaf node already has a body; need to subdivide
            int existingBodyIndex = bodyIndex;
            const Position& existingBodyPos = positions[existingBodyIndex];
            double existingBodyMass = masses[existingBodyIndex];
            bodyIndex = -1;
            isLeaf = false;

            // Re-insert the existing body
            int existingOctant = getOctant(existingBodyPos);
            createChild(existingOctant, pool);
            children[existingOctant]->insertBody(existingBodyIndex, masses, positions, pool);

            // Insert the new body
            int newOctant = getOctant(newBodyPos);
            if (children[newOctant] == nullptr) {
                createChild(newOctant, pool);
            }
            children[newOctant]->insertBody(newBodyIndex, masses, positions, pool);

            // Update mass and center of mass
            mass = existingBodyMass + newBodyMass;
            comX = (existingBodyMass * existingBodyPos.x + newBodyMass * newBodyPos.x) / mass;
            comY = (existingBodyMass * existingBodyPos.y + newBodyMass * newBodyPos.y) / mass;
            comZ = (existingBodyMass * existingBodyPos.z + newBodyMass * newBodyPos.z) / mass;
        }
    } else {
        // Internal node; update mass and center of mass
        mass += newBodyMass;
        comX = (comX * (mass - newBodyMass) + newBodyMass * newBodyPos.x) / mass;
        comY = (comY * (mass - newBodyMass) + newBodyMass * newBodyPos.y) / mass;
        comZ = (comZ * (mass - newBodyMass) + newBodyMass * newBodyPos.z) / mass;

        // Insert the body into the appropriate child
        int octant = getOctant(newBodyPos);
        if (children[octant] == nullptr) {
            createChild(octant, pool);
        }
        children[octant]->insertBody(newBodyIndex, masses, positions, pool);
    }
}

/**
 * @brief Determines the octant for a body relative to this node.
 *
 * @param position Position of the body
 * @return Octant index (0-7)
 */
int OctreeNode::getOctant(const Position& position) {
    int octant = 0;
    if (position.x >= xCenter) octant |= 1;
    if (position.y >= yCenter) octant |= 2;
    if (position.z >= zCenter) octant |= 4;
    return octant;
}

/**
 * @brief Creates a child node in the specified octant.
 *
 * @param index Octant index (0-7)
 * @param pool  Optional memory pool for node allocation (Phase 3.2)
 */
void OctreeNode::createChild(int index, OctreeNodePool* pool) {
    double offset = size / 4.0;
    double childSize = size / 2.0;
    double childXCenter = xCenter + ((index & 1) ? offset : -offset);
    double childYCenter = yCenter + ((index & 2) ? offset : -offset);
    double childZCenter = zCenter + ((index & 4) ? offset : -offset);
    
    if (pool != nullptr) {
        // Phase 3.2: Use memory pool
        children[index] = pool->allocate(childXCenter, childYCenter, childZCenter, childSize);
        if (children[index] == nullptr) {
            std::cerr << "ERROR: Failed to allocate child node from pool" << std::endl;
            std::abort();
        }
    } else {
        // Fallback to standard allocation
        children[index] = new OctreeNode(childXCenter, childYCenter, childZCenter, childSize);
        if (children[index] == nullptr) {
            std::cerr << "ERROR: Failed to allocate child node" << std::endl;
            std::abort();
        }
    }
}

/**
 * @brief Clears the octree node and its children.
 * 
 * @param pool Optional memory pool for returning nodes (Phase 3.2)
 */
void OctreeNode::clear(OctreeNodePool* pool) {
    for (auto& child : children) {
        if (child) {
            if (pool != nullptr) {
                // Phase 3.2: Return to pool recursively
                child->clear(pool);
                pool->deallocate(child);
            } else {
                // Fallback to standard deallocation
                child->clear();
                delete child;
            }
            child = nullptr;
        }
    }
    bodyIndex = -1;
    mass = 0.0;
    comX = comY = comZ = 0.0;
    isLeaf = true;
}

/**
 * @brief Phase 2.1: Updates center of mass for this node based on new positions.
 *        Recursively updates children. This allows incremental updates without full rebuild.
 */
void OctreeNode::updateCenterOfMass(const std::vector<double>& masses, const std::vector<Position>& positions) {
    if (isLeaf) {
        // Leaf node: update COM from single body
        if (bodyIndex >= 0 && bodyIndex < (int)masses.size()) {
            mass = masses[bodyIndex];
            comX = positions[bodyIndex].x;
            comY = positions[bodyIndex].y;
            comZ = positions[bodyIndex].z;
        } else {
            mass = 0.0;
            comX = comY = comZ = 0.0;
        }
    } else {
        // Internal node: update children first, then aggregate
        double totalMass = 0.0;
        double weightedX = 0.0, weightedY = 0.0, weightedZ = 0.0;
        
        for (int i = 0; i < 8; ++i) {
            if (children[i] != nullptr) {
                children[i]->updateCenterOfMass(masses, positions);
                if (children[i]->mass > 0.0) {
                    totalMass += children[i]->mass;
                    weightedX += children[i]->mass * children[i]->comX;
                    weightedY += children[i]->mass * children[i]->comY;
                    weightedZ += children[i]->mass * children[i]->comZ;
                }
            }
        }
        
        mass = totalMass;
        if (mass > 0.0) {
            comX = weightedX / mass;
            comY = weightedY / mass;
            comZ = weightedZ / mass;
        } else {
            comX = comY = comZ = 0.0;
        }
    }
}

/**
 * @brief Collects all leaf nodes into a cache for fast updates.
 */
void OctreeNode::collectLeafNodes(std::vector<OctreeNode*>& leafList) const {
    if (isLeaf && bodyIndex >= 0) {
        leafList.push_back(const_cast<OctreeNode*>(this));
    } else {
        for (int i = 0; i < 8; ++i) {
            if (children[i] != nullptr) {
                children[i]->collectLeafNodes(leafList);
            }
        }
    }
}

/**
 * @brief Optimized version: Updates center of mass using cached leaf nodes.
 *        Updates leaves in parallel, then aggregates parents bottom-up.
 *        This is O(N) instead of O(N log N) for the recursive version.
 */
void OctreeNode::updateCenterOfMassOptimized(const std::vector<double>& masses, const std::vector<Position>& positions) {
    // Lazy initialization: collect leaf nodes on first call
    if (!leafNodesCached) {
        collectLeafNodes(leafNodes);
        leafNodesCached = true;
    }
    
    // Phase 1: Update all leaf nodes in parallel (O(N))
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < leafNodes.size(); ++i) {
        OctreeNode* leaf = leafNodes[i];
        if (leaf->bodyIndex >= 0 && leaf->bodyIndex < (int)masses.size()) {
            leaf->mass = masses[leaf->bodyIndex];
            leaf->comX = positions[leaf->bodyIndex].x;
            leaf->comY = positions[leaf->bodyIndex].y;
            leaf->comZ = positions[leaf->bodyIndex].z;
        } else {
            leaf->mass = 0.0;
            leaf->comX = leaf->comY = leaf->comZ = 0.0;
        }
    }
    
    // Phase 2: Update internal nodes bottom-up (recursive helper)
    // We need to traverse from root and update all internal nodes
    updateInternalNodesRecursive(masses, positions);
}

/**
 * @brief Invalidates the leaf node cache (e.g., when tree is rebuilt).
 */
void OctreeNode::invalidateLeafCache() {
    leafNodes.clear();
    leafNodesCached = false;
}

/**
 * @brief Helper function to update internal nodes bottom-up.
 *        Updates all children first, then aggregates parent.
 */
void OctreeNode::updateInternalNodesRecursive(const std::vector<double>& masses, const std::vector<Position>& positions) {
    if (isLeaf) {
        return; // Already updated in Phase 1
    }
    
    // Update all children first (recursively)
    for (int i = 0; i < 8; ++i) {
        if (children[i] != nullptr) {
            children[i]->updateInternalNodesRecursive(masses, positions);
        }
    }
    
    // Aggregate this node's COM from children
    double totalMass = 0.0;
    double weightedX = 0.0, weightedY = 0.0, weightedZ = 0.0;
    
    for (int i = 0; i < 8; ++i) {
        if (children[i] != nullptr && children[i]->mass > 0.0) {
            totalMass += children[i]->mass;
            weightedX += children[i]->mass * children[i]->comX;
            weightedY += children[i]->mass * children[i]->comY;
            weightedZ += children[i]->mass * children[i]->comZ;
        }
    }
    
    mass = totalMass;
    if (mass > 0.0) {
        comX = weightedX / mass;
        comY = weightedY / mass;
        comZ = weightedZ / mass;
    } else {
        comX = comY = comZ = 0.0;
    }
}
