/**
 * @file io.h
 * @brief Input/output helpers for datasets and visualization.
 */
#ifndef IO_H
#define IO_H

#include <vector>
#include <string>
#include "body.h"
#include "tinyxml2.h"


// function to read csv and populate vectors, with optional max_bodies limit
bool readCSV(const std::string& filename,
             std::vector<double>& masses,
             std::vector<Position>& positions,
             std::vector<Velocity>& velocities,
             std::vector<std::string>& names,
             std::vector<int>& orbit_classes,
             int max_bodies);

// function to save intermediate simulation state for visualization
void saveState(const std::string& vs_dir, int vs_counter,
               const std::vector<double>& masses,
               const std::vector<Position>& positions,
               const std::vector<Velocity>& velocities);

// function to write a vtp file for visualization
void writeVTPFile(int rank, int vs_counter,
                 const std::vector<double> &local_masses,
                 const std::vector<Position> &local_positions,
                 const std::vector<Velocity> &local_velocities,
                 const std::vector<Acceleration> &local_accelerations,
                 const std::vector<std::string> &local_names,
                 const std::vector<int> &local_orbit_classes,
                 const std::vector<int> &local_ids,
                 double kinetic_energy,
                 double potential_energy,
                 double total_energy,
                 double virial_equilibrium,
                 const std::string &vs_dir);

 // function to update (or create) a pvd file that references all vtp files for the given timestep
 void updatePVDFile(const std::string &pvdFilename,
                   int size,
                   int vs_counter,
                   double current_time,
                   const std::string &vs_dir);

// Reference CSV functionality removed - not needed for simulation

// function to save final simulation state to CSV with name, mass, positions, velocities
void saveFinalStateCSV(const std::string& output_filename,
                       const std::vector<double>& masses,
                       const std::vector<Position>& positions,
                       const std::vector<Velocity>& velocities,
                       const std::vector<std::string>& names);

#endif
