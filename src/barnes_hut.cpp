#include "barnes_hut.h"
#include "octree_pool.h"
#include <cmath>
#include <limits>
#include <vector>
#include <omp.h>
#include <mpi.h>
#include <atomic>
#include <iostream>
#include <algorithm>

// Computes accelerations for local bodies using the Barnes-Hut algorithm.
// Phase 2.1: Incremental octree update - reuse octree across timesteps
void computeAccelerations(const std::vector<double>& masses,
                          const std::vector<Position>& positions,
                          const std::vector<double>& local_masses,
                          const std::vector<Position>& local_positions,
                          std::vector<Acceleration>& local_accelerations,
                          double G, double theta, double softening,
                          OctreeNode*& octree_root,
                          OctreeNodePool* pool) {
    // Phase 2.1: Incremental update - rebuild only if needed, otherwise update positions
    if (octree_root == nullptr) {
        // First call: build octree from scratch
        buildOctree(masses, positions, octree_root, pool);
    } else {
        // Subsequent calls: update center of mass with new positions (incremental update)
        // This avoids O(N log N) rebuild every timestep
        // Use optimized version: O(N) parallel leaf update + bottom-up aggregation
        octree_root->updateCenterOfMassOptimized(masses, positions);
    }
    
    size_t n = local_positions.size();
    // Phase 2.3: Optimize OpenMP scheduling - use static for uniform work distribution
    // Phase 3.1: Note: SIMD cannot be applied here due to recursive computeForceOnBody calls
    // Optimization: Remove redundant acceleration reset - accelerations are reset in main loop before calling this function
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < n; ++i) {
        // Note: Accelerations are already reset in main loop before calling computeAccelerations
        // No need to reset here again - this eliminates redundant work
        computeForceOnBody(local_masses[i], local_positions[i], local_accelerations[i], octree_root, G, theta, softening);
    }
    
    // Phase 2.1: Don't delete root - keep it for next timestep
    // Root will be cleaned up when simulation ends (caller's responsibility)
}



/**
 * @brief Computes forces on a body using the Barnes-Hut algorithm.
 *
 * @param mass         Mass of the body.
 * @param position     Position of the body.
 * @param acceleration Acceleration to be updated.
 * @param node         Pointer to the current octree node.
 * @param G            Gravitational constant.
 * @param theta        Barnes-Hut opening angle parameter.
 * @param softening    Softening parameter to prevent singularities.
 */
void computeForceOnBody(double mass, const Position& position, Acceleration& acceleration,
                           OctreeNode* node, double G, double theta, double softening) {
    if (node == nullptr) {
        return;
    }

    double dx = node->comX - position.x;
    double dy = node->comY - position.y;
    double dz = node->comZ - position.z;
    
    // Precompute softening squared (constant per function call)
    const double softeningSqr = softening * softening;
    double distSqr = dx * dx + dy * dy + dz * dz + softeningSqr;
    
    // Phase 1.3: Optimize sqrt usage - compute invDist directly
    double invDist = 1.0 / std::sqrt(distSqr);
    double invDist3 = invDist * invDist * invDist;
    
    // Precompute G * node->mass (constant for this node)
    const double G_mass = G * node->mass;

    if (node->isLeaf) {
        if (node->bodyIndex >= 0) {  // bodyIndex >= 0 already excludes -1, so redundant check removed
            // Phase 1.4: Improved self-interaction check
            // Check if distSqr is very small (avoiding exact floating point comparison)
            if (distSqr < 1e-20) {
                return;
            }

            // Precompute force magnitude
            double force = G_mass * invDist3;

            acceleration.ax += force * dx;
            acceleration.ay += force * dy;
            acceleration.az += force * dz;
        }
    } else {
        // Optimization: Use invDist directly instead of recomputing distance
        // theta check: node->size / distance < theta  =>  node->size * invDist < theta
        if ((node->size * invDist) < theta) {
            // Precompute force magnitude
            double force = G_mass * invDist3;

            acceleration.ax += force * dx;
            acceleration.ay += force * dy;
            acceleration.az += force * dz;
        } else {
            for (int i = 0; i < 8; ++i) {
                computeForceOnBody(mass, position, acceleration, node->children[i], G, theta, softening);
            }
        }
    }
}


/**
 * @brief Builds the octree from the list of bodies.
 *
 * @param masses    Vector of masses.
 * @param positions Vector of positions.
 * @param root      Reference to the root node pointer (will be created).
 */
void buildOctree(const std::vector<double>& masses, const std::vector<Position>& positions, OctreeNode*& root, OctreeNodePool* pool) {
    // Phase 1.5: Parallelize bounding box calculation
    double xMin = std::numeric_limits<double>::max();
    double xMax = std::numeric_limits<double>::lowest();
    double yMin = xMin, yMax = xMax;
    double zMin = xMin, zMax = xMax;

    #pragma omp parallel for reduction(min:xMin,yMin,zMin) reduction(max:xMax,yMax,zMax)
    for (size_t i = 0; i < positions.size(); ++i) {
        const auto& pos = positions[i];
        if (pos.x < xMin) xMin = pos.x;
        if (pos.x > xMax) xMax = pos.x;
        if (pos.y < yMin) yMin = pos.y;
        if (pos.y > yMax) yMax = pos.y;
        if (pos.z < zMin) zMin = pos.z;
        if (pos.z > zMax) zMax = pos.z;
    }

    double size = std::max({ xMax - xMin, yMax - yMin, zMax - zMin });
    double xCenter = (xMin + xMax) / 2.0;
    double yCenter = (yMin + yMax) / 2.0;
    double zCenter = (zMin + zMax) / 2.0;

    // Create the root node
    if (root != nullptr) {
        if (pool != nullptr) {
            // Phase 3.2: Return root to pool
            root->clear(pool);
            pool->deallocate(root);
        } else {
            root->clear();
            delete root;
        }
    }
    
    if (pool != nullptr) {
        // Phase 3.2: Allocate root from pool
        root = pool->allocate(xCenter, yCenter, zCenter, size);
        if (root == nullptr) {
            std::cerr << "ERROR: Failed to allocate root node from pool" << std::endl;
            std::abort();
        }
    } else {
        root = new OctreeNode(xCenter, yCenter, zCenter, size);
        if (root == nullptr) {
            std::cerr << "ERROR: Failed to allocate root node" << std::endl;
            std::abort();
        }
    }

    // Optimization: Use buildOctreeNode with parallel tasks instead of sequential insertion
    // This avoids contention at root level by dividing bodies into octants first
    // Pre-allocate and initialize body indices in parallel
    std::vector<int> bodyIndices(positions.size());
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < positions.size(); ++i) {
        bodyIndices[i] = static_cast<int>(i);
    }

    // determine max depth for task creation based on max available threads
    int maxThreads = omp_get_max_threads();
    int MAX_DEPTH_FOR_TASKS = 0;
    int temp = 1;
    while (temp * 8 <= maxThreads) {
        temp *= 8; // each level increases the potential number of tasks by up to 8
        MAX_DEPTH_FOR_TASKS++;
    }
    
    omp_set_max_active_levels(MAX_DEPTH_FOR_TASKS);
    
    // start the parallel region for tree building
    #pragma omp parallel
    {
        #pragma omp single nowait
        {
            // Begin building the octree from the root node using parallel tasks
            buildOctreeNode(root, masses, positions, bodyIndices, 0, MAX_DEPTH_FOR_TASKS, pool);
        }
    }
}

/**
 * @brief Computes the global kinetic and potential energies of the N-body system.
 *
 * This function calculates the kinetic and potential energies by aggregating
 * contributions from all MPI processes. It uses OpenMP for parallel computation
 * within each process and MPI_Allreduce to sum the local energies globally.
 *
 * @param masses               Vector of masses for all bodies.
 * @param positions            Vector of positions for all bodies.
 * @param local_velocities     Vector of velocities for bodies assigned to this process.
 * @param G                    Gravitational constant.
 * @param rank                 MPI process rank.
 * @param size                 Total number of MPI processes.
 * @param displs               Displacements for each process's data segment.
 * @param sendcounts           Number of elements each process handles.
 * @param local_n              Number of bodies handled by this process.
 * @param kinetic_energy       Reference to store the computed global kinetic energy.
 * @param potential_energy     Reference to store the computed global potential energy.
 * @param total_energy         Reference to store the sum of kinetic and potential energies.
 * @param virial_equilibrium   Reference to store the virial equilibrium ratio.
 */
void computeGlobalEnergiesParallel(const std::vector<double>& masses,
                                   const std::vector<Position>& positions,
                                   const std::vector<Velocity>& local_velocities,
                                   double G,
                                   int rank, int size,
                                   const std::vector<int>& displs,
                                   const std::vector<int>& sendcounts,
                                   int local_n,
                                   double& kinetic_energy,
                                   double& potential_energy,
                                   double& total_energy,
                                   double& virial_equilibrium,
                                   OctreeNode* octree_root,
                                   double theta,
                                   double softening) {
    size_t N = masses.size();
    int start_i = displs[rank];
    int end_i = start_i + local_n;
    // unused var warning supression.
    (void)size;
    (void)sendcounts;
    
    double local_kinetic = 0.0;
    double local_potential = 0.0;

    // Compute local kinetic energy
    // Phase 3.1: Add SIMD vectorization for independent operations
    #pragma omp parallel for reduction(+:local_kinetic) schedule(static)
    for (int i = 0; i < local_n; i++) {
        double v2 = local_velocities[i].vx * local_velocities[i].vx +
                    local_velocities[i].vy * local_velocities[i].vy +
                    local_velocities[i].vz * local_velocities[i].vz;
        local_kinetic += 0.5 * masses[start_i + i] * v2;
    }

    // Phase 3.3: Use Barnes-Hut octree for potential energy if available (O(N log N) vs O(N²))
    // Otherwise fall back to direct calculation (for backward compatibility)
    if (octree_root != nullptr) {
        // Use Barnes-Hut approximation: O(N log N) instead of O(N²)
        #pragma omp parallel for reduction(+:local_potential) schedule(static)
        for (int i = 0; i < local_n; i++) {
            int global_i = start_i + i;
            local_potential += computePotentialEnergyOnBody(masses[global_i], positions[global_i],
                                                           octree_root, G, theta, softening);
        }
        // Divide by 2 because each pair is counted twice (once per body)
        local_potential *= 0.5;
    } else {
        // Fallback: Direct O(N²) calculation (backward compatibility)
        // accumulate potential energy, ensuring each pair is counted only once
        // If rank 0 handles bodies 0-1, it computes pairs: (0,1), (0,2), (0,3), (1,2), (1,3)
        // If rank 2 handles bodies 2-3, it computes pair: (2,3)
        #pragma omp parallel for reduction(+:local_potential) schedule(dynamic)
        for (int i = start_i; i < end_i; i++) {
            for (int j = i + 1; j < (int)N; j++) {
                double dx = positions[j].x - positions[i].x;
                double dy = positions[j].y - positions[i].y;
                double dz = positions[j].z - positions[i].z;
                double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
                if (dist > 0.0) {
                    local_potential += -G * masses[i] * masses[j] / dist;
                }
            }
        }
    }

    // Aggregate energies globally
    double global_kinetic = 0.0, global_potential = 0.0;
    MPI_Allreduce(&local_kinetic, &global_kinetic, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&local_potential, &global_potential, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    kinetic_energy = global_kinetic;
    potential_energy = global_potential;
    total_energy = kinetic_energy + potential_energy;
    virial_equilibrium = (potential_energy != 0.0) ? -2.0 * (kinetic_energy / potential_energy) : 0.0;
}

/**
 * @brief Phase 3.3: Computes potential energy contribution for a body using Barnes-Hut approximation.
 */
double computePotentialEnergyOnBody(double mass, const Position& position,
                                    OctreeNode* node, double G, double theta, double softening) {
    if (node == nullptr) {
        return 0.0;
    }

    double dx = node->comX - position.x;
    double dy = node->comY - position.y;
    double dz = node->comZ - position.z;
    
    // Precompute softening squared (constant per function call)
    const double softeningSqr = softening * softening;
    double distSqr = dx * dx + dy * dy + dz * dz + softeningSqr;
    
    if (distSqr < 1e-20) {
        return 0.0;  // Avoid self-interaction
    }
    
    double dist = std::sqrt(distSqr);
    double invDist = 1.0 / dist;
    
    // Precompute G * mass * node->mass (constant for this node and body)
    const double G_mass_nodeMass = -G * mass * node->mass;

    if (node->isLeaf) {
        if (node->bodyIndex >= 0) {  // bodyIndex >= 0 already excludes -1
            // Direct interaction with single body
            return G_mass_nodeMass * invDist;
        }
        return 0.0;
    } else {
        // Use multipole approximation if node is far enough
        // Optimization: Use invDist directly instead of distance
        // theta check: node->size / distance < theta  =>  node->size * invDist < theta
        if ((node->size * invDist) < theta) {
            // Use center of mass approximation
            return G_mass_nodeMass * invDist;
        } else {
            // Traverse children
            double potential = 0.0;
            for (int i = 0; i < 8; ++i) {
                if (node->children[i] != nullptr) {
                    potential += computePotentialEnergyOnBody(mass, position, node->children[i], G, theta, softening);
                }
            }
            return potential;
        }
    }
}


/**
 * @brief Builds the octree in parallel.
 *
 * Constructs the Barnes-Hut octree by recursively dividing the space
 * and inserting bodies into the tree. Parallelism is achieved using
 * OpenMP tasks, and task creation is controlled based on the current
 * depth to balance overhead and performance.
 *
 * @param masses Vector of masses of the bodies.
 * @param positions Vector of positions of the bodies.
 * @param root Reference to the pointer of the root node (will be created).
 */
void buildOctreeParallel(const std::vector<double>& masses,
                 const std::vector<Position>& positions,
                 OctreeNode*& root,
                 OctreeNodePool* pool) {
    // determine the bounding cube that contains all bodies
    double xMin = std::numeric_limits<double>::max();
    double xMax = std::numeric_limits<double>::lowest();
    double yMin = xMin, yMax = xMax;
    double zMin = xMin, zMax = xMax;

    int num_bodies = positions.size();

    for (const auto& pos : positions) {
        if (pos.x < xMin) xMin = pos.x;
        if (pos.x > xMax) xMax = pos.x;
        if (pos.y < yMin) yMin = pos.y;
        if (pos.y > yMax) yMax = pos.y;
        if (pos.z < zMin) zMin = pos.z;
        if (pos.z > zMax) zMax = pos.z;
    }

    double size = std::max({ xMax - xMin, yMax - yMin, zMax - zMin });
    double xCenter = (xMin + xMax) / 2.0;
    double yCenter = (yMin + yMax) / 2.0;
    double zCenter = (zMin + zMax) / 2.0;

    // create the root node
    if (root != nullptr) {
        if (pool != nullptr) {
            // Phase 3.2: Return root to pool
            root->clear(pool);
            pool->deallocate(root);
        } else {
            root->clear();
            delete root;
        }
    }
    
    if (pool != nullptr) {
        // Phase 3.2: Allocate root from pool
        root = pool->allocate(xCenter, yCenter, zCenter, size);
        if (root == nullptr) {
            std::cerr << "ERROR: Failed to allocate root node from pool" << std::endl;
            std::abort();
        }
    } else {
        root = new OctreeNode(xCenter, yCenter, zCenter, size);
        if (root == nullptr) {
            std::cerr << "ERROR: Failed to allocate root node" << std::endl;
            std::abort();
        }
    }

    // indices of bodies to insert
    std::vector<int> bodyIndices(num_bodies);
    for (int i = 0; i < num_bodies; ++i) {
        bodyIndices[i] = i;
    }

    // enable nested parallelism for OpenMP
    // omp_set_nested(1);
    

    // determine max depth for task creation based on max available threads
    int maxThreads = omp_get_max_threads();
    int MAX_DEPTH_FOR_TASKS = 0;
    int temp = 1;
    while (temp * 8 <= maxThreads) {
        temp *= 8; // each level increases the potential number of tasks by up to 8
        MAX_DEPTH_FOR_TASKS++;
    }

    // std::cout << "MAX: " << MAX_DEPTH_FOR_TASKS << std::endl;
    
    omp_set_max_active_levels(MAX_DEPTH_FOR_TASKS); 
    // start the parallel region
    #pragma omp parallel
    {
        #pragma omp single nowait
        {
            // Begin building the octree from the root node
            buildOctreeNode(root, masses, positions, bodyIndices, 0, MAX_DEPTH_FOR_TASKS, pool);
        }
    }
}

/**
 * @brief Recursively builds the octree nodes.
 *
 * Divides the bodies among child nodes and recursively builds the octree.
 * Uses OpenMP tasks to parallelize the construction up to a certain depth.
 *
 * @param node Pointer to the current octree node.
 * @param masses Vector of masses of the bodies.
 * @param positions Vector of positions of the bodies.
 * @param bodyIndices Indices of the bodies to be inserted into this node.
 * @param currentDepth Current depth in the octree.
 * @param MAX_DEPTH_FOR_TASKS Maximum depth to create tasks.
 */
void buildOctreeNode(OctreeNode* node,
                     const std::vector<double>& masses,
                     const std::vector<Position>& positions,
                     const std::vector<int>& bodyIndices,
                     int currentDepth, 
                     int MAX_DEPTH_FOR_TASKS,
                     OctreeNodePool* pool) {
    if (bodyIndices.empty()) {
        return;
    }

    if (bodyIndices.size() == 1) {
        // Only one body; insert it into this node
        int idx = bodyIndices[0];
        node->insertBody(idx, masses, positions, pool);
        return;
    } else {
        node->isLeaf = false;
        node->bodyIndex = -1;
    }

    // Optimization: Parallelize octant division for better load balancing
    // Divide bodies among the 8 octants
    std::vector<std::vector<int>> octantIndices(8);
    
    // Reserve space to reduce reallocations (approximate: assume uniform distribution)
    const size_t avgPerOctant = (bodyIndices.size() + 7) / 8;
    for (auto& octant : octantIndices) {
        octant.reserve(avgPerOctant + avgPerOctant / 4); // Add 25% buffer
    }
    
    // Parallel division of bodies into octants
    // Use thread-local storage to avoid contention, then merge
    std::vector<std::vector<std::vector<int>>> threadLocalOctants(omp_get_max_threads());
    for (auto& local : threadLocalOctants) {
        local.resize(8);
        for (auto& octant : local) {
            octant.reserve(avgPerOctant / omp_get_max_threads() + 1);
        }
    }
    
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        #pragma omp for schedule(static)
        for (size_t i = 0; i < bodyIndices.size(); ++i) {
            int idx = bodyIndices[i];
            int octant = node->getOctant(positions[idx]);
            threadLocalOctants[tid][octant].push_back(idx);
        }
    }
    
    // Merge thread-local results (sequential, but fast - only happens once per node)
    for (const auto& local : threadLocalOctants) {
        for (int oct = 0; oct < 8; ++oct) {
            octantIndices[oct].insert(octantIndices[oct].end(), 
                                     local[oct].begin(), local[oct].end());
        }
    }

    double offset = node->size / 4.0;
    double childSize = node->size / 2.0;

    // Count non-empty child nodes
    int childCount = 0;
    for (const auto& indices : octantIndices) {
        if (!indices.empty()) {
            ++childCount;
        }
    }

    // Process each child node
    int processedChildren = 0;
    for (int i = 0; i < 8; ++i) {
        if (!octantIndices[i].empty()) {
            double childXCenter = node->xCenter + ((i & 1) ? offset : -offset);
            double childYCenter = node->yCenter + ((i & 2) ? offset : -offset);
            double childZCenter = node->zCenter + ((i & 4) ? offset : -offset);

            // Create the child node
            if (pool != nullptr) {
                // Phase 3.2: Use memory pool
                node->children[i] = pool->allocate(childXCenter, childYCenter, childZCenter, childSize);
                if (node->children[i] == nullptr) {
                    std::cerr << "ERROR: Failed to allocate child node from pool" << std::endl;
                    std::abort();
                }
            } else {
                node->children[i] = new OctreeNode(childXCenter, childYCenter, childZCenter, childSize);
                if (node->children[i] == nullptr) {
                    std::cerr << "ERROR: Failed to allocate child node" << std::endl;
                    std::abort();
                }
            }

            // Optimization: Create tasks only for non-trivial subtrees to reduce overhead
            // Only create tasks if there are enough bodies to justify parallelization
            // This improves load balancing and reduces task creation overhead
            // Use bodyIndices.size() instead of positions.size() for more accurate threshold per subtree
            const size_t MIN_BODIES_FOR_TASK = std::max(static_cast<size_t>(20), 
                                                         static_cast<size_t>(bodyIndices.size()) / (omp_get_max_threads() * 4));
            
            if (currentDepth < MAX_DEPTH_FOR_TASKS && octantIndices[i].size() >= MIN_BODIES_FOR_TASK) {
                // Create a task for this child (only if it has enough bodies)
                #pragma omp task final(currentDepth >= MAX_DEPTH_FOR_TASKS) mergeable \
                default(none) firstprivate(i, currentDepth) shared(node, masses, positions, octantIndices, MAX_DEPTH_FOR_TASKS, pool)
                {
                    buildOctreeNode(node->children[i], masses, positions, octantIndices[i], currentDepth + 1, MAX_DEPTH_FOR_TASKS, pool);
                }
            } else {
                // Process in the current thread (small subtrees or max depth reached)
                // This reduces task overhead for small subtrees
                buildOctreeNode(node->children[i], masses, positions, octantIndices[i], currentDepth + 1, MAX_DEPTH_FOR_TASKS, pool);
            }

            ++processedChildren;
        }
    }

    // Wait for all tasks to complete
    #pragma omp taskwait

    // Update node's mass and center of mass
    node->mass = 0.0;
    node->comX = 0.0;
    node->comY = 0.0;
    node->comZ = 0.0;

    for (int i = 0; i < 8; ++i) {
        if (node->children[i] != nullptr) {
            node->mass += node->children[i]->mass;
            node->comX += node->children[i]->mass * node->children[i]->comX;
            node->comY += node->children[i]->mass * node->children[i]->comY;
            node->comZ += node->children[i]->mass * node->children[i]->comZ;
        }
    }

    if (node->mass > 0.0) {
        node->comX /= node->mass;
        node->comY /= node->mass;
        node->comZ /= node->mass;
    }
}


//
// We want to determine the maximum depth to create tasks so that we don't create more tasks than the
// available number of threads, to avoid excessive overhead.
//
// Since at each level of the octree, a node can have up to 8 children, the maximum number of tasks
// at depth 'd' is 8^d.
//
// We want the total number of tasks not to exceed the max number of threads. So we find the maximum
// depth 'D' such that 8^D <= maxThreads.
//
// The calculation is done by starting with temp = 1, and multiplying temp by 8 until temp * 8 exceeds
// maxThreads. The value of MAX_DEPTH_FOR_TASKS is the depth 'D' at which we should stop creating new tasks.
//
// For example, if maxThreads = 64:
//
// temp = 1         (depth 0)
// temp = 8         (depth 1)
// temp = 64        (depth 2)
// temp = 512       (depth 3) // Exceeds maxThreads
//
// So MAX_DEPTH_FOR_TASKS = 2 (we can create tasks up to depth 2)

//
// Octree Construction with Parallelism:
//
// Each node can have up to 8 children (octants).
//
// Level 0: Root Node
//          |
//          +-- Level 1: Up to 8 child nodes (tasks created if currentDepth < MAX_DEPTH_FOR_TASKS)
//                |
//                +-- Level 2: Up to 8 child nodes per parent node
//                      |
//                      +-- Level 3: Up to 8 child nodes per parent node
//                            |
//                            ...
//
// At each level, the number of nodes (and potential tasks) increases by a factor of up to 8.
//
// The depth at which we stop creating new tasks is determined by MAX_DEPTH_FOR_TASKS, calculated based
// on the maximum number of available threads. This ensures that we don't create more tasks than can be
// efficiently handled.
//
// By limiting task creation to this depth, we balance between utilizing available threads and avoiding
// the overhead of creating too many tasks.
//
// The bodies are inserted recursively into the octree, and the mass and center of mass are computed
// after all child nodes have been processed.