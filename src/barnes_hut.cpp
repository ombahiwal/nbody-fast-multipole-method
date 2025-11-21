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
void computeAccelerations(const std::vector<double>& masses,
                          const std::vector<Position>& positions,
                          const std::vector<double>& local_masses,
                          const std::vector<Position>& local_positions,
                          std::vector<Acceleration>& local_accelerations,
                          double G, double theta, double softening,
                          OctreeNode*& octree_root,
                          OctreeNodePool* pool) {
    // Build octree from scratch every timestep (correct Barnes-Hut algorithm)
    if (octree_root != nullptr) {
        if (pool != nullptr) {
            octree_root->clear(pool);
            pool->deallocate(octree_root);
        } else {
            octree_root->clear();
            delete octree_root;
        }
        octree_root = nullptr;
    }
    buildOctree(masses, positions, octree_root, pool);
    
    size_t n = local_positions.size();
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < n; ++i) {
        local_accelerations[i].ax = 0.0;
        local_accelerations[i].ay = 0.0;
        local_accelerations[i].az = 0.0;
        computeForceOnBody(local_masses[i], local_positions[i], local_accelerations[i], octree_root, G, theta, softening);
    }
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
    
    // CRITICAL: Barnes-Hut theta criterion must use GEOMETRIC distance (without softening)
    // Softening is ONLY for force calculation to prevent singularities
    // Using softened distance in theta criterion breaks the algorithm's accuracy guarantee
    double distSqr_geometric = dx * dx + dy * dy + dz * dz;
    double distance_geometric = sqrt(distSqr_geometric);

    if (node->isLeaf) {
        if (node->bodyIndex >= 0) {
            // Avoid self-interaction (check geometric distance)
            if (distSqr_geometric < 1e-20) {
                return;
            }

            // Force calculation uses SOFTENED distance
            double distSqr_softened = distSqr_geometric + softening * softening;
            double distance_softened = sqrt(distSqr_softened);
            double invDist = 1.0 / distance_softened;
            double invDist3 = invDist * invDist * invDist;
            double force = G * node->mass * invDist3;

            acceleration.ax += force * dx;
            acceleration.ay += force * dy;
            acceleration.az += force * dz;
        }
    } else {
        // Barnes-Hut criterion: use GEOMETRIC distance (not softened)
        // From slides: "Use pseudo-bodies if: edge_length / d < θ"
        // where d is the TRUE geometric distance
        if ((node->size / distance_geometric) < theta) {
            // Use approximation - force calculation uses SOFTENED distance
            double distSqr_softened = distSqr_geometric + softening * softening;
            double distance_softened = sqrt(distSqr_softened);
            double invDist = 1.0 / distance_softened;
            double invDist3 = invDist * invDist * invDist;
            double force = G * node->mass * invDist3;

            acceleration.ax += force * dx;
            acceleration.ay += force * dy;
            acceleration.az += force * dz;
        } else {
            // Traverse children - node too close for approximation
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
    if (positions.empty()) {
        if (root != nullptr) {
            if (pool != nullptr) {
                root->clear(pool);
                pool->deallocate(root);
            } else {
                root->clear();
                delete root;
            }
            root = nullptr;
        }
        return;
    }

    double xMin = std::numeric_limits<double>::max();
    double xMax = std::numeric_limits<double>::lowest();
    double yMin = xMin, yMax = xMax;
    double zMin = xMin, zMax = xMax;

    for (const auto& pos : positions) {
        if (pos.x < xMin) xMin = pos.x;
        if (pos.x > xMax) xMax = pos.x;
        if (pos.y < yMin) yMin = pos.y;
        if (pos.y > yMax) yMax = pos.y;
        if (pos.z < zMin) zMin = pos.z;
        if (pos.z > zMax) zMax = pos.z;
    }

    double size = std::max({ xMax - xMin, yMax - yMin, zMax - zMin });
    double xCenter = (xMin + xMax) * 0.5;
    double yCenter = (yMin + yMax) * 0.5;
    double zCenter = (zMin + zMax) * 0.5;

    auto assignRoot = [&](OctreeNode* newRoot) {
        if (root != nullptr) {
            if (pool != nullptr) {
                root->clear(pool);
                pool->deallocate(root);
            } else {
                root->clear();
                delete root;
            }
        }
        root = newRoot;
    };

    if (pool != nullptr) {
        OctreeNode* newRoot = pool->allocate(xCenter, yCenter, zCenter, size);
        if (newRoot == nullptr) {
            std::cerr << "ERROR: Failed to allocate root node from pool" << std::endl;
            std::abort();
        }
        assignRoot(newRoot);
    } else {
        OctreeNode* newRoot = new OctreeNode(xCenter, yCenter, zCenter, size);
        if (newRoot == nullptr) {
            std::cerr << "ERROR: Failed to allocate root node" << std::endl;
            std::abort();
        }
        assignRoot(newRoot);
    }

    for (size_t i = 0; i < positions.size(); ++i) {
        root->insertBody(static_cast<int>(i), masses, positions, pool);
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
    #pragma omp parallel for reduction(+:local_kinetic) schedule(static)
    for (int i = 0; i < local_n; i++) {
        double v2 = local_velocities[i].vx * local_velocities[i].vx +
                    local_velocities[i].vy * local_velocities[i].vy +
                    local_velocities[i].vz * local_velocities[i].vz;
        local_kinetic += 0.5 * masses[start_i + i] * v2;
    }

    // Use Barnes-Hut octree for potential energy if available (O(N log N) vs O(N²))
    // Otherwise fall back to direct calculation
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
                double distSqr = dx*dx + dy*dy + dz*dz;
                if (distSqr <= 0.0) {
                    continue;
                }
                double dist = std::sqrt(distSqr);
                local_potential += -G * masses[i] * masses[j] / dist;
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

double computePotentialEnergyOnBody(double mass, const Position& position,
                                    OctreeNode* node, double G, double theta, double softening) {
    if (node == nullptr) {
        return 0.0;
    }

    double dx = node->comX - position.x;
    double dy = node->comY - position.y;
    double dz = node->comZ - position.z;

    double distSqr_geometric = dx * dx + dy * dy + dz * dz;
    if (distSqr_geometric < 1e-20) {
        return 0.0;  // Avoid self-interaction
    }

    double distance_geometric = std::sqrt(distSqr_geometric);
    double distSqr_softened = distSqr_geometric + softening * softening;
    double distance_softened = std::sqrt(distSqr_softened);

    if (node->isLeaf) {
        if (node->bodyIndex >= 0) {
            return -G * mass * node->mass / distance_softened;
        }
        return 0.0;
    }

    if ((node->size / distance_geometric) < theta) {
        return -G * mass * node->mass / distance_softened;
    }

    double potential = 0.0;
    for (int i = 0; i < 8; ++i) {
        if (node->children[i] != nullptr) {
            potential += computePotentialEnergyOnBody(mass, position, node->children[i], G, theta, softening);
        }
    }
    return potential;
}