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
 * @param pool  Optional memory pool for node allocation
 */
void OctreeNode::createChild(int index, OctreeNodePool* pool) {
    double offset = size / 4.0;
    double childSize = size / 2.0;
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
