#ifndef FMM_H
#define FMM_H

#include <vector>
#include <cstddef>
#include "body.h"

struct FmmParameters {
    int order = 3;              // Expansion order (p)
    int max_leaf_bodies = 100;  // Maximum bodies per leaf
    int max_depth = -1;         // Fixed depth override (>=0). -1 = auto uniform depth.
    bool adaptive = false;      // Enable adaptive octree refinement (currently disabled).
    double adaptive_theta = 2.0; // Adaptive MAC threshold (unused; adaptive disabled).
    int adaptive_max_depth = -1; // Adaptive-only max depth override (unused; adaptive disabled).
    double softening = 1e-11;   // Softening parameter (AU)
    bool use_fixed_root = false;  // Use provided root bounds for distributed runs
    Position root_min{};          // Global min corner when use_fixed_root = true
    double root_size = 0.0;       // Global root size when use_fixed_root = true
    int dense_level = -1;         // Densify nodes up to this level (-1 = none)
};

struct FmmBroadcastData {
    int order = 0;
    int leaf_level = 0;
    double root_size = 1.0;
    Position min_corner{};
    double softening = 0.0;
    std::vector<int> leaf_ix;
    std::vector<int> leaf_iy;
    std::vector<int> leaf_iz;
    std::vector<double> leaf_center;     // packed xyz, size = 3 * leaf_count
    std::vector<double> leaf_local;      // packed locals, size = leaf_count * ncoeff
    std::vector<int> neighbor_offsets;   // size = leaf_count + 1
    std::vector<int> neighbors;          // flattened neighbor indices
    std::vector<int> particle_offsets;   // size = leaf_count + 1
    std::vector<int> particles;          // flattened particle indices
};

class FmmTree;

void computeAccelerationsFMM(const std::vector<double>& masses,
                             const std::vector<Position>& positions,
                             const std::vector<double>& local_masses,
                             const std::vector<Position>& local_positions,
                             std::vector<Acceleration>& local_accelerations,
                             double G,
                             FmmTree*& tree,
                             const FmmParameters& params);

void computePotentialsFMM(const std::vector<Position>& local_positions,
                          std::vector<double>& local_potentials,
                          const FmmTree* tree);

void computeGlobalEnergiesParallelFMM(const std::vector<double>& masses,
                                      const std::vector<Position>& positions,
                                      const std::vector<Position>& local_positions,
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
                                      const FmmTree* tree,
                                      double softening = 0.0);

bool buildFmmBroadcastData(const std::vector<double>& masses,
                           const std::vector<Position>& positions,
                           const FmmParameters& params,
                           FmmBroadcastData& out);

void evaluateFmmBroadcastAccelerations(const FmmBroadcastData& data,
                                       const std::vector<double>& masses,
                                       const std::vector<Position>& positions,
                                       const std::vector<Position>& targets,
                                       std::vector<Acceleration>& acc,
                                       double G);

void evaluateFmmBroadcastPotentials(const FmmBroadcastData& data,
                                    const std::vector<double>& masses,
                                    const std::vector<Position>& positions,
                                    const std::vector<Position>& targets,
                                    std::vector<double>& pot);

void computeGlobalEnergiesParallelFMMBroadcast(const FmmBroadcastData& data,
                                               const std::vector<double>& masses,
                                               const std::vector<Position>& positions,
                                               const std::vector<Position>& local_positions,
                                               const std::vector<Velocity>& local_velocities,
                                               double G,
                                               int rank, int size,
                                               const std::vector<int>& displs,
                                               const std::vector<int>& sendcounts,
                                               int local_n,
                                               double& kinetic_energy,
                                               double& potential_energy,
                                               double& total_energy,
                                               double& virial_equilibrium);

void destroyFmmTree(FmmTree*& tree);

// Distributed helpers (opaque FmmTree, controlled via functions below).
FmmTree* buildFmmTreeDistributed(const std::vector<double>& masses,
                                 const std::vector<Position>& positions,
                                 size_t local_count,
                                 const FmmParameters& params);

void recomputeFmmLocals(FmmTree* tree);

void evaluateFmmTreeAccelerations(const FmmTree* tree,
                                  const std::vector<Position>& targets,
                                  std::vector<Acceleration>& acc,
                                  double G);

void evaluateFmmTreePotentials(const FmmTree* tree,
                               const std::vector<Position>& targets,
                               std::vector<double>& pot);

void exportFmmMultipolesInBox(const FmmTree* tree,
                              int level,
                              int ix_min, int ix_max,
                              int iy_min, int iy_max,
                              int iz_min, int iz_max,
                              std::vector<int>& keys,
                              std::vector<double>& coeffs);

void importFmmMultipolesByKey(FmmTree* tree,
                              int level,
                              const std::vector<int>& keys,
                              const std::vector<double>& coeffs);

void exportFmmDenseMultipoles(const FmmTree* tree,
                              int max_level,
                              std::vector<double>& coeffs);

void importFmmDenseMultipoles(FmmTree* tree,
                              int max_level,
                              const std::vector<double>& coeffs);

void computeGlobalEnergiesDistributedFMM(const std::vector<double>& local_masses,
                                         const std::vector<Position>& local_positions,
                                         const std::vector<Velocity>& local_velocities,
                                         double G,
                                         double softening,
                                         double& kinetic_energy,
                                         double& potential_energy,
                                         double& total_energy,
                                         double& virial_equilibrium,
                                         const FmmTree* tree);

#endif // FMM_H
