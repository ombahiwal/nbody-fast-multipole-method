#ifndef FMM_H
#define FMM_H

#include <vector>
#include "body.h"

struct FmmParameters {
    int order = 3;              // Expansion order (p)
    int max_leaf_bodies = 100;  // Maximum bodies per leaf
    int max_depth = -1;         // Fixed depth override (-1 = auto)
    double softening = 1e-11;   // Softening parameter (AU)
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

#endif // FMM_H
