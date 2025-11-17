#include "octree.h"
#include "octree_pool.h"
#include <iostream>
#include <cstdlib>
#include <omp.h>
#include <cmath>
#include <cstdint>

namespace {
constexpr double MIN_NODE_SIZE = 1e-15;            // Minimum practical node size (AU)
constexpr double TIE_BREAK_EPS = MIN_NODE_SIZE;    // Used to break octant ties deterministically

inline double tieBreakValue(int bodyIndex, int axisBit) {
    if (bodyIndex < 0) {
        return 0.0;
    }
    // Simple integer hash to derive deterministic bits per axis
    uint32_t hash = static_cast<uint32_t>(bodyIndex) * 0x9E3779B1u + 0x27d4eb2du;
    bool positive = ((hash >> axisBit) & 1u) != 0u;
    return positive ? TIE_BREAK_EPS : -TIE_BREAK_EPS;
}
}  // namespace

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
      bodyIndex(-1), isLeaf(true) {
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

    if (size < 2.0 * MIN_NODE_SIZE) {
        size = 2.0 * MIN_NODE_SIZE;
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
            int existingOctant = getOctant(existingBodyPos, existingBodyIndex);
            createChild(existingOctant, pool);
            children[existingOctant]->insertBody(existingBodyIndex, masses, positions, pool);

            // Insert the new body
            int newOctant = getOctant(newBodyPos, newBodyIndex);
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
        int octant = getOctant(newBodyPos, newBodyIndex);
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
int OctreeNode::getOctant(const Position& position, int bodyIndex) const {
    auto axisDecision = [&](double coord, double center, int axisBit) {
        double rel = coord - center;
        if (std::abs(rel) < TIE_BREAK_EPS) {
            rel = tieBreakValue(bodyIndex, axisBit);
        }
        return rel >= 0.0;
    };

    int octant = 0;

    if (axisDecision(position.x, xCenter, 0)) octant |= 1;
    if (axisDecision(position.y, yCenter, 1)) octant |= 2;
    if (axisDecision(position.z, zCenter, 2)) octant |= 4;

    return octant;
}

/**
 * @brief Creates a child node in the specified octant.
 *
 * @param index Octant index (0-7)
 * @param pool  Optional memory pool for node allocation
 */
void OctreeNode::createChild(int index, OctreeNodePool* pool) {
    double childSize = size / 2.0;
    if (childSize < MIN_NODE_SIZE) {
        childSize = MIN_NODE_SIZE;
    }
    double offset = childSize / 2.0;
    double childXCenter = xCenter + ((index & 1) ? offset : -offset);
    double childYCenter = yCenter + ((index & 2) ? offset : -offset);
    double childZCenter = zCenter + ((index & 4) ? offset : -offset);
    
    if (pool != nullptr) {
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
 * @param pool Optional memory pool for returning nodes
 */
void OctreeNode::clear(OctreeNodePool* pool) {
    for (auto& child : children) {
        if (child) {
            if (pool != nullptr) {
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
