#ifndef FMM_H
#define FMM_H

#include <vector>
#include "body.h"

struct FmmParameters {
    int order = 4;              // Expansion order (p)
    int max_leaf_bodies = 100;  // Maximum bodies per leaf
    int max_depth = -1;         // Fixed depth override (-1 = auto)
    double softening = 1e-11;   // Softening parameter (AU)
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
                                      const FmmTree* tree);

void destroyFmmTree(FmmTree*& tree);

#endif // FMM_H
