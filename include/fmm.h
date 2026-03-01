/**
 * @file fmm.h
 * @brief Public API for the Fast Multipole Method (FMM) solver.
 */
#ifndef FMM_H
#define FMM_H

#include <vector>
#include <cstddef>
#include "body.h"

/**
 * @brief Configuration for FMM tree construction and evaluation.
 *
 * Units must match the input positions (softening in same units).
 * Note: some fields apply only to uniform (non-adaptive) or adaptive modes.
 */
struct FmmParameters {
    int order = 4;              // Expansion order (p)
    int max_leaf_bodies = 100;  // Maximum bodies per leaf
    int max_depth = -1;         // Fixed depth override (>=0). -1 = auto uniform depth.
    bool adaptive = false;       // Enable adaptive octree refinement.
    double adaptive_theta = 0.5; // Adaptive MAC threshold (<=0 disables MAC and forces direct descent).
    int adaptive_task_depth = -1; // Adaptive interaction-list task depth (-1 = auto).
    bool adaptive_shared_cache = true; // Adaptive M2L shared cache for same-level offsets.
    int adaptive_max_depth = -1; // Adaptive-only max depth override.
    double theta = 0.0;         // Well-separation parameter (s / d < theta). 0 = unused.
    double softening = 1e-11;   // Softening parameter (AU)
    int near_field_radius = 1; // Uniform FMM: near-field radius in leaf-cell units (>=1).
    int uniform_depth_bias = 0; // Uniform FMM: extra levels to add when auto depth is used (>=0).
    bool uniform_mac_lists = false; // Uniform tree + MAC-built U/V/W/X lists (uses adaptive lists without adaptive tree).
    bool use_fixed_root = false;  // Use provided root bounds for distributed runs
    Position root_min{};          // Global min corner when use_fixed_root = true
    double root_size = 0.0;       // Global root size when use_fixed_root = true
    int dense_level = -1;         // Densify nodes up to this level (-1 = none)
};

/// @brief Summary statistics for adaptive MAC list construction.
struct FmmAdaptiveListStats {
    int leaf_count = 0;
    int node_count = 0;
    int leaf_level = 0;
    int max_depth_limit = 0;
    int max_leaf_occupancy = 0;
    long long u_count = 0;
    long long v_count = 0;
    long long w_count = 0;
    long long x_count = 0;
};

/// @brief Packed data for broadcast-based FMM evaluation in MPI mode.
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

/// @brief Opaque FMM tree handle used for repeated evaluations.
class FmmTree;

/// @brief Compute accelerations using FMM (builds or reuses tree).
void computeAccelerationsFMM(const std::vector<double>& masses,
                             const std::vector<Position>& positions,
                             const std::vector<double>& local_masses,
                             const std::vector<Position>& local_positions,
                             std::vector<Acceleration>& local_accelerations,
                             double G,
                             FmmTree*& tree,
                             const FmmParameters& params);

/// @brief Compute potentials using a previously built FMM tree.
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

bool updateFmmTreeDistributed(FmmTree*& tree,
                              const std::vector<double>& masses,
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

// Evaluate FMM components separately: local-expansion (far-field) and near-field P2P.
void evaluateFmmTreeComponents(const FmmTree* tree,
                               const std::vector<Position>& targets,
                               std::vector<Acceleration>& acc_local,
                               std::vector<Acceleration>& acc_near,
                               double G);

int fmmLeafLevel(const FmmTree* tree);
Position fmmMinCorner(const FmmTree* tree);
double fmmRootSize(const FmmTree* tree);
int fmmLocateLeaf(const FmmTree* tree, const Position& pos);
bool getFmmAdaptiveListStats(const FmmTree* tree, FmmAdaptiveListStats* out);

// Debug helper: return kernel series coefficients for 1/r (with softening) at offset.
std::vector<double> computeKernelSeriesPublic(double dx, double dy, double dz, double softening, int order);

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

// Adaptive LET helpers (region is a target sphere for MAC acceptance).
void exportFmmAdaptiveMultipolesForRegion(const FmmTree* tree,
                                          const Position& region_center,
                                          double region_radius,
                                          double theta,
                                          std::vector<int>& keys,
                                          std::vector<double>& coeffs);

void importFmmAdaptiveMultipolesByKey(FmmTree* tree,
                                      const std::vector<int>& keys,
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
