#include <iostream>
#include <vector>
#include <string>
#include <mpi.h>
#include <omp.h>
#include <filesystem>
#include <cstddef> // for offsetof
#include <cmath>
#include <sstream>
#include <iomanip>
#include <algorithm>
#include <cctype>
#include "body.h"
#include "io.h"
#include "barnes_hut.h"
#include "fmm.h"
#include "octree_pool.h"
#include "integration.h"
#include "octree.h"
#include "cxxopts.hpp"
#include "logger.h"
#include "tinyxml2.h"
#include "parse_time.h"
#include <stdexcept>

namespace fs = std::filesystem;

namespace {
void broadcastFmmData(FmmBroadcastData& data, int rank, MPI_Comm comm) {
    int meta_int[2] = {0, 0};
    if (rank == 0) {
        meta_int[0] = data.order;
        meta_int[1] = data.leaf_level;
    }
    MPI_Bcast(meta_int, 2, MPI_INT, 0, comm);
    data.order = meta_int[0];
    data.leaf_level = meta_int[1];

    double meta_double[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    if (rank == 0) {
        meta_double[0] = data.root_size;
        meta_double[1] = data.min_corner.x;
        meta_double[2] = data.min_corner.y;
        meta_double[3] = data.min_corner.z;
        meta_double[4] = data.softening;
    }
    MPI_Bcast(meta_double, 5, MPI_DOUBLE, 0, comm);
    data.root_size = meta_double[0];
    data.min_corner = Position{meta_double[1], meta_double[2], meta_double[3]};
    data.softening = meta_double[4];

    int counts[4] = {0, 0, 0, 0};
    if (rank == 0) {
        counts[0] = static_cast<int>(data.leaf_ix.size());
        counts[1] = static_cast<int>(data.leaf_local.size());
        counts[2] = static_cast<int>(data.neighbors.size());
        counts[3] = static_cast<int>(data.particles.size());
    }
    MPI_Bcast(counts, 4, MPI_INT, 0, comm);

    const int leaf_count = counts[0];
    if (rank != 0) {
        data.leaf_ix.assign(leaf_count, 0);
        data.leaf_iy.assign(leaf_count, 0);
        data.leaf_iz.assign(leaf_count, 0);
        data.leaf_center.assign(static_cast<size_t>(leaf_count) * 3u, 0.0);
        data.leaf_local.assign(static_cast<size_t>(counts[1]), 0.0);
        data.neighbor_offsets.assign(static_cast<size_t>(leaf_count) + 1u, 0);
        data.neighbors.assign(static_cast<size_t>(counts[2]), 0);
        data.particle_offsets.assign(static_cast<size_t>(leaf_count) + 1u, 0);
        data.particles.assign(static_cast<size_t>(counts[3]), 0);
    }

    if (leaf_count == 0) {
        return;
    }

    MPI_Bcast(data.leaf_ix.data(), leaf_count, MPI_INT, 0, comm);
    MPI_Bcast(data.leaf_iy.data(), leaf_count, MPI_INT, 0, comm);
    MPI_Bcast(data.leaf_iz.data(), leaf_count, MPI_INT, 0, comm);
    MPI_Bcast(data.leaf_center.data(), leaf_count * 3, MPI_DOUBLE, 0, comm);
    MPI_Bcast(data.leaf_local.data(), counts[1], MPI_DOUBLE, 0, comm);
    MPI_Bcast(data.neighbor_offsets.data(), leaf_count + 1, MPI_INT, 0, comm);
    MPI_Bcast(data.neighbors.data(), counts[2], MPI_INT, 0, comm);
    MPI_Bcast(data.particle_offsets.data(), leaf_count + 1, MPI_INT, 0, comm);
    MPI_Bcast(data.particles.data(), counts[3], MPI_INT, 0, comm);
}
}  // namespace

int main(int argc, char* argv[]) {
    int provided;

    // initialize mpi with thread support
    MPI_Init_thread(&argc, &argv, MPI_THREAD_MULTIPLE, &provided);

    // check the level of thread support provided
    if (provided < MPI_THREAD_FUNNELED) {
        std::cerr << "mpi does not provide the required threading level" << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    // OpenMP Thread Configuration
    // Thread affinity can be set via environment variables for better cache performance:
    //   export OMP_PROC_BIND=close
    //   export OMP_PLACES=cores
    #ifdef _OPENMP
    if (getenv("OMP_NUM_THREADS") == nullptr) {
        omp_set_num_threads(omp_get_max_threads());
    }
    #endif

    auto total_start = MPI_Wtime(); // start timing the total process

    // custom mpi type for acceleration, position and velocities 
    MPI_Datatype MPI_VECTOR;
    MPI_Type_contiguous(3, MPI_DOUBLE, &MPI_VECTOR);
    MPI_Type_commit(&MPI_VECTOR);


    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank); // get current process rank
    MPI_Comm_size(MPI_COMM_WORLD, &size); // get total number of processes

    // default simulation parameters
    const double G = 1.48812e-34; // gravitational constant in AU^3 kg^-1 day^-2
    double softening = 1e-11;     // softening parameter in AU
    double theta = 0.5;           // barnes-hut opening angle parameter
    double dt_val = 1.0;          // time step in days
    double t_end_val = 365.25;    // end time in days (default 1 year)
    double vs_val = 1.0;          // visualization step in days
    std::string vs_dir = "sim";   // output directory for visualization data
    std::string filename;         // input filename
    std::string method = "fmm";   // force algorithm: fmm or bh
    int fmm_order = 3;            // FMM expansion order
    int fmm_leaf = 100;           // FMM max bodies per leaf
    int fmm_depth = -1;           // FMM fixed depth override (-1 = auto)

    std::string dt_str;
    std::string t_end_str;
    std::string vs_str;
    int body_count = -1; // if not provided, use all bodies
    bool write_pvd = true;
    bool write_final_csv = true;

    try {
        // set up command-line options using cxxopts
        cxxopts::Options options(argv[0], "n-body simulation with mpi & fmm/barnes-hut");
        options.add_options()
            // define command-line options
            ("f,file", "input file", cxxopts::value<std::string>())
            ("d,dt", "time step (e.g., 1d)", cxxopts::value<std::string>()->default_value("1d"))
            ("t,t_end", "end time (e.g., 1y)", cxxopts::value<std::string>()->default_value("1y"))
            ("v,vs", "visualization step", cxxopts::value<std::string>()->default_value("1d"))
            ("o,vs_dir", "output directory", cxxopts::value<std::string>()->default_value("sim"))
            ("method", "force algorithm: fmm or bh", cxxopts::value<std::string>()->default_value("fmm"))
            ("theta", "barnes-hut parameter (bh only)", cxxopts::value<double>()->default_value("0.5"))
            ("fmm-p", "fmm expansion order", cxxopts::value<int>()->default_value("3"))
            ("fmm-leaf", "fmm max bodies per leaf", cxxopts::value<int>()->default_value("100"))
            ("fmm-depth", "fmm fixed depth override (-1 = auto)", cxxopts::value<int>()->default_value("-1"))
            ("s,softening", "softening parameter", cxxopts::value<double>()->default_value("1e-11"))
            ("b,bodies", "number of bodies to simulate", cxxopts::value<int>()->default_value("-1"))
            ("log", "enable logging")
            ("benchmark", "disable PVD/final CSV outputs (benchmark mode)")
            ("h,help", "show usage");

        // parse the command-line arguments
        auto result = options.parse(argc, argv);

        // if help is requested, display usage and exit
        if (result.count("help")) {
            if (rank == 0) std::cout << options.help() << std::endl;
            MPI_Finalize();
            return 0;
        }

        // check if logging is enabled
        logging_enabled = result.count("log");
        if (result.count("benchmark")) {
            write_pvd = false;
            write_final_csv = false;
        }

        // Reference CSV options removed - not needed for simulation

        // get input filename
        if (result.count("file")) {
            filename = result["file"].as<std::string>();
        } else {
            if (rank == 0) std::cerr << "error: input file not specified. use --file <filename>" << std::endl;
            MPI_Finalize();
            return 1;
        }

        // parse other parameters
        dt_str = result["dt"].as<std::string>();
        t_end_str = result["t_end"].as<std::string>();
        vs_str = result["vs"].as<std::string>();
        vs_dir = result["vs_dir"].as<std::string>();
        method = result["method"].as<std::string>();
        theta = result["theta"].as<double>();
        fmm_order = result["fmm-p"].as<int>();
        fmm_leaf = result["fmm-leaf"].as<int>();
        fmm_depth = result["fmm-depth"].as<int>();
        softening = result["softening"].as<double>();
        body_count = result["bodies"].as<int>();

        dt_val = parseTime(dt_str);
        t_end_val = parseTime(t_end_str);
        vs_val = parseTime(vs_str);

        std::transform(method.begin(), method.end(), method.begin(),
                       [](unsigned char c) { return static_cast<char>(std::tolower(c)); });

        // validate parameters
        if (dt_val <= 0 || t_end_val <= 0 || vs_val <= 0 || softening < 0) {
            throw std::invalid_argument("invalid or missing parameters.");
        }
        if (method != "fmm" && method != "bh") {
            throw std::invalid_argument("invalid --method (use fmm or bh).");
        }
        if (method == "bh" && theta <= 0) {
            throw std::invalid_argument("invalid --theta for Barnes-Hut.");
        }
        if (method == "fmm") {
            if (fmm_order <= 0 || fmm_leaf <= 0) {
                throw std::invalid_argument("invalid fmm parameters (order and leaf must be positive).");
            }
            if (fmm_depth < -1) {
                throw std::invalid_argument("invalid fmm depth (use -1 for auto or >= 0).");
            }
        }
    } catch (const std::exception& e) {
        // handle exceptions during argument parsing
        if (rank == 0) std::cerr << "error: " << e.what() << std::endl;
        MPI_Finalize();
        return 1;
    }

    // log the number of threads available
    LOG(rank, "threads available: " << omp_get_max_threads());

    // log simulation parameters
    if (rank == 0) {
        LOG(0, "simulation parameters:");
        LOG(0, "  file: " << filename << ", dt: " << dt_str << ", t_end: " << t_end_str);
        LOG(0, "  method: " << method << ", softening: " << softening);
        if (method == "bh") {
            LOG(0, "  theta: " << theta);
        } else {
            LOG(0, "  fmm order: " << fmm_order << ", fmm leaf: " << fmm_leaf << ", fmm depth: " << fmm_depth);
        }
        LOG(0, "  visualization every " << vs_str << " to " << vs_dir);
        if (body_count > 0) {
            LOG(0, "  limiting number of bodies to " << body_count);
        } else {
            LOG(0, "  using all bodies from csv");
        }
    }

    // create visualization directory if it doesn't exist
    if (rank == 0 && !fs::exists(vs_dir) && !fs::create_directories(vs_dir)) {
        std::cerr << "error: could not create directory: " << vs_dir << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

   

    std::vector<double> masses;            // vector to store masses of bodies
    std::vector<Position> positions;       // vector to store positions of bodies
    std::vector<Velocity> velocities;      // vector to store velocities of bodies
    std::vector<std::string> names;        // vector to store names of bodies
    std::vector<int> orbit_classes;        // vector to store orbit classes

    int num_bodies = 0; // total number of bodies
    if (rank == 0) {
        // read csv and limit the number of bodies if specified
        if (!readCSV(filename, masses, positions, velocities, names, orbit_classes, body_count)) {
            std::cerr << "error: could not read file: " << filename << std::endl;
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        num_bodies = (int)masses.size(); // get the actual number of bodies read

        LOG(0, "loaded " << num_bodies << " bodies" << ((body_count > 0 && body_count < num_bodies) ? " (truncated)" : "") << ".");
    }

     // construct pvd filename including body count
    std::string input_stem = fs::path(filename).stem().string();
    std::string pvdFilename = "sim_" + input_stem + "_dt" + dt_str + "_tend" + t_end_str + "_vs" + vs_str + "_bodies" + std::to_string(num_bodies) + ".pvd";

    // broadcast the number of bodies to all processes
    MPI_Bcast(&num_bodies, 1, MPI_INT, 0, MPI_COMM_WORLD);

    // resize vectors on other processes based on the number of bodies
    if (rank != 0) {
        masses.resize(num_bodies);
        positions.resize(num_bodies);
        velocities.resize(num_bodies);
        names.resize(num_bodies);
        orbit_classes.resize(num_bodies);
    }

    // Initialize algorithm-specific structures
    size_t pool_size = std::min(static_cast<size_t>(65536), std::max(static_cast<size_t>(8192), static_cast<size_t>(num_bodies / 20)));
    OctreeNode* octree_root = nullptr;
    OctreeNodePool* octree_pool = nullptr;
    FmmTree* fmm_tree = nullptr;
    FmmBroadcastData fmm_bcast;
    FmmParameters fmm_params;
    fmm_params.order = fmm_order;
    fmm_params.max_leaf_bodies = fmm_leaf;
    fmm_params.max_depth = fmm_depth;
    fmm_params.softening = softening;

    if (method == "bh") {
        bool enable_octree_pool = true;
    #ifdef _OPENMP
        enable_octree_pool = (omp_get_max_threads() <= 1);
    #endif

        if (enable_octree_pool) {
            try {
                octree_pool = new OctreeNodePool(pool_size);
            } catch (const std::bad_alloc& e) {
                if (rank == 0) {
                    std::cerr << "ERROR: Failed to allocate memory pool: " << e.what() << std::endl;
                }
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
        } else if (rank == 0 && logging_enabled) {
            LOG(0, "Octree memory pool disabled for multi-threaded build to avoid shared-state contention.");
        }
    }

    // broadcast masses and positions to all processes
    MPI_Bcast(masses.data(), num_bodies, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(positions.data(), num_bodies, MPI_VECTOR, 0, MPI_COMM_WORLD);
    
    // Step 1 from slides (page 17): Barycentric velocity correction
    // Adjust initial velocities: ⃗ui = (Σj mj·⃗vj) / (Σj mj); ⃗vi = ⃗vi - ⃗ui
    // This ensures center of mass is at rest, required for energy/momentum conservation
    if (rank == 0) {
        double total_mass = 0.0;
        double vx_cm = 0.0, vy_cm = 0.0, vz_cm = 0.0;
        
        // Compute center of mass velocity
        for (int i = 0; i < num_bodies; i++) {
            total_mass += masses[i];
            vx_cm += masses[i] * velocities[i].vx;
            vy_cm += masses[i] * velocities[i].vy;
            vz_cm += masses[i] * velocities[i].vz;
        }
        vx_cm /= total_mass;
        vy_cm /= total_mass;
        vz_cm /= total_mass;
        
        // Subtract center of mass velocity from all bodies
        for (int i = 0; i < num_bodies; i++) {
            velocities[i].vx -= vx_cm;
            velocities[i].vy -= vy_cm;
            velocities[i].vz -= vz_cm;
        }
        
        LOG(0, "Barycentric correction applied: v_cm = (" << vx_cm << ", " << vy_cm << ", " << vz_cm << ")");
    }
    
    // Broadcast corrected velocities to all processes
    MPI_Bcast(velocities.data(), num_bodies, MPI_VECTOR, 0, MPI_COMM_WORLD);

    // determine the number of bodies per process
    int bodies_per_proc = num_bodies / size; // base number of bodies per process
    int remainder = num_bodies % size;       // extra bodies to distribute

    std::vector<int> sendcounts(size), displs(size, 0);
    {
        int offset = 0;
        for (int i = 0; i < size; i++) {
            sendcounts[i] = bodies_per_proc + (i < remainder ? 1 : 0);
            displs[i] = offset;
            offset += sendcounts[i];
        }
    }

    int local_n = sendcounts[rank]; // number of bodies for this process

    // prepare to scatter names
    int max_name_len = 0;
    if (rank == 0) {
        for (auto &nm : names) {
            int len = (int)nm.size();
            if (len > max_name_len) max_name_len = len;
        }
    }
    MPI_Bcast(&max_name_len, 1, MPI_INT, 0, MPI_COMM_WORLD);

    int chunk_size = max_name_len + 1; // allocate extra space for null terminator
    std::vector<char> all_names_buffer;
    std::vector<int> name_sendcounts(size), name_displs(size, 0);
    if (rank == 0) {
        all_names_buffer.resize(num_bodies * chunk_size);
        for (int i = 0; i < num_bodies; i++) {
            std::string &nm = names[i];
            int len = (int)nm.size();
            if (len > max_name_len) len = max_name_len;
            std::memcpy(&all_names_buffer[i * chunk_size], nm.c_str(), len);
            for (int c = len; c < chunk_size; c++) {
                all_names_buffer[i * chunk_size + c] = '\0';
            }
        }

        for (int i = 0; i < size; i++) {
            name_sendcounts[i] = sendcounts[i] * chunk_size;
        }

        int off = 0;
        for (int i = 0; i < size; i++) {
            name_displs[i] = off;
            off += name_sendcounts[i];
        }
    }

    std::vector<char> local_name_buffer(local_n * chunk_size);
    MPI_Scatterv(all_names_buffer.data(), name_sendcounts.data(), name_displs.data(), MPI_CHAR,
                 local_name_buffer.data(), local_n * chunk_size, MPI_CHAR,
                 0, MPI_COMM_WORLD);

    std::vector<std::string> local_names(local_n);
    for (int i = 0; i < local_n; i++) {
        local_names[i] = std::string(&local_name_buffer[i * chunk_size]);
    }

    // local data for each process
    std::vector<double> local_masses(local_n);
    std::vector<Position> local_positions(local_n);
    std::vector<Velocity> local_velocities(local_n);
    std::vector<int> local_orbit_classes(local_n);

    // scatter masses to all processes
    MPI_Scatterv(masses.data(), sendcounts.data(), displs.data(), MPI_DOUBLE,
                 local_masses.data(), local_n, MPI_DOUBLE, 0, MPI_COMM_WORLD);

    // Scatter positions
    MPI_Scatterv(positions.data(), sendcounts.data(), displs.data(), MPI_VECTOR,
                local_positions.data(), local_n, MPI_VECTOR, 0, MPI_COMM_WORLD);

    // Scatter velocities
    MPI_Scatterv(velocities.data(), sendcounts.data(), displs.data(), MPI_VECTOR,
                local_velocities.data(), local_n, MPI_VECTOR, 0, MPI_COMM_WORLD);

    // scatter orbit_classes to all processes
    MPI_Scatterv(orbit_classes.data(), sendcounts.data(), displs.data(), MPI_INT,
                 local_orbit_classes.data(), local_n, MPI_INT, 0, MPI_COMM_WORLD);

    LOG(rank, "process " << rank << " received " << local_n << " bodies starting at index " << displs[rank]);

    auto simulation_start = MPI_Wtime(); // start simulation timing

    double t = 0.0;      // current simulation time in days
    int step = 0;        // simulation step counter
    int vs_counter = 0;  // visualization counter

    std::vector<Acceleration> local_accelerations(local_n);

    auto compute_fmm_accelerations = [&]() {
        if (size > 1) {
            if (rank == 0) {
                buildFmmBroadcastData(masses, positions, fmm_params, fmm_bcast);
            }
            broadcastFmmData(fmm_bcast, rank, MPI_COMM_WORLD);
            evaluateFmmBroadcastAccelerations(fmm_bcast, masses, positions, local_positions,
                                              local_accelerations, G);
        } else {
            computeAccelerationsFMM(masses, positions, local_masses, local_positions, local_accelerations,
                                    G, fmm_tree, fmm_params);
        }
    };

    auto compute_fmm_energies = [&](double& kinetic, double& potential, double& total, double& virial) {
        if (size > 1) {
            computeGlobalEnergiesParallelFMMBroadcast(fmm_bcast, masses, positions, local_positions,
                                                      local_velocities, G, rank, size, displs,
                                                      sendcounts, local_n, kinetic, potential, total, virial);
        } else {
            computeGlobalEnergiesParallelFMM(masses, positions, local_positions, local_velocities, G,
                                             rank, size, displs, sendcounts, local_n,
                                             kinetic, potential, total, virial, fmm_tree, fmm_params.softening);
        }
    };

    // compute initial accelerations
    if (method == "bh") {
        computeAccelerations(masses, positions, local_masses, local_positions, local_accelerations,
                             G, theta, softening, octree_root, octree_pool);
    } else {
        compute_fmm_accelerations();
    }

    // Track initial energy for conservation check
    double initial_kinetic = 0.0, initial_potential = 0.0, initial_total = 0.0, initial_virial = 0.0;
    if (method == "bh") {
        computeGlobalEnergiesParallel(masses, positions, local_velocities, G,
                                    rank, size, displs, sendcounts, local_n,
                                    initial_kinetic, initial_potential, initial_total, initial_virial,
                                    octree_root, theta, softening);
    } else {
        compute_fmm_energies(initial_kinetic, initial_potential, initial_total, initial_virial);
    }
    if (rank == 0) {
        LOG(0, "Initial energy - KE: " << initial_kinetic << ", PE: " << initial_potential << ", Total: " << initial_total);
    }

    auto write_visualization_step = [&](double current_time) {
        double kinetic_energy = 0.0;
        double potential_energy = 0.0;
        double total_energy = 0.0;
        double virial_equilibrium = 0.0;

        if (method == "bh") {
            computeGlobalEnergiesParallel(masses, positions, local_velocities, G,
                                          rank, size, displs, sendcounts, local_n,
                                          kinetic_energy, potential_energy, total_energy, virial_equilibrium,
                                          octree_root, theta, softening);
        } else {
            compute_fmm_energies(kinetic_energy, potential_energy, total_energy, virial_equilibrium);
        }

        int body_id_offset = displs[rank];
        writeVTPFile(rank, vs_counter,
                     local_masses, local_positions, local_velocities,
                     local_accelerations, local_names, local_orbit_classes,
                     body_id_offset,
                     kinetic_energy, potential_energy, total_energy, virial_equilibrium,
                     vs_dir);

        MPI_Barrier(MPI_COMM_WORLD);
        if (rank == 0) {
            if (write_pvd) {
                updatePVDFile(pvdFilename, size, vs_counter, current_time, vs_dir);
            }
            LOG(0, "saved state for visualization step " << vs_counter);
        }
        vs_counter++;
    };

    // Visualize initial state before stepping
    write_visualization_step(0.0);

    // main simulation loop
    while (t < t_end_val) {
        // perform leapfrog integration, update positions and half-step velocities
        leapfrogIntegration(local_positions, local_velocities, local_accelerations, dt_val);

        // advance simulation time
        t += dt_val;
        step++;

        // gather updated positions from all processes for next acceleration calculation
        MPI_Allgatherv(local_positions.data(), local_n, MPI_VECTOR,
                       positions.data(), sendcounts.data(), displs.data(), MPI_VECTOR,
                       MPI_COMM_WORLD);

        // compute new accelerations based on updated positions
        if (method == "bh") {
            computeAccelerations(masses, positions, local_masses, local_positions, local_accelerations,
                                 G, theta, softening, octree_root, octree_pool);
        } else {
            compute_fmm_accelerations();
        }

        // update velocities by another half step using new accelerations
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < local_n; i++) {
            local_velocities[i].vx += local_accelerations[i].ax * dt_val * 0.5;
            local_velocities[i].vy += local_accelerations[i].ay * dt_val * 0.5;
            local_velocities[i].vz += local_accelerations[i].az * dt_val * 0.5;
        }

        // check if it's time to save visualization data
        const double eps = 1e-9;
        if (t + eps >= vs_counter * vs_val) {
            write_visualization_step(t);
        }
    }

    auto simulation_end = MPI_Wtime(); // end simulation timing
    LOG(0, "simulation completed.");

    // Gather final velocities from all processes for final state saving
    MPI_Allgatherv(local_velocities.data(), local_n, MPI_VECTOR,
                   velocities.data(), sendcounts.data(), displs.data(), MPI_VECTOR,
                   MPI_COMM_WORLD);

    // Compute summed position components (slides metric) using MPI reduction
    double local_sum_x = 0.0, local_sum_y = 0.0, local_sum_z = 0.0;
    #pragma omp parallel for reduction(+:local_sum_x, local_sum_y, local_sum_z)
    for (int i = 0; i < local_n; ++i) {
        local_sum_x += local_positions[i].x;
        local_sum_y += local_positions[i].y;
        local_sum_z += local_positions[i].z;
    }

    double summed_dist_x = 0.0, summed_dist_y = 0.0, summed_dist_z = 0.0;
    MPI_Reduce(&local_sum_x, &summed_dist_x, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(&local_sum_y, &summed_dist_y, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(&local_sum_z, &summed_dist_z, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);

    // CRITICAL: Compute final energy BEFORE destroying the tree (to avoid O(N²) fallback)
    double final_kinetic = 0.0, final_potential = 0.0, final_total = 0.0, final_virial = 0.0;
    if (method == "bh") {
        computeGlobalEnergiesParallel(masses, positions, local_velocities, G,
                                    rank, size, displs, sendcounts, local_n,
                                    final_kinetic, final_potential, final_total, final_virial,
                                    octree_root, theta, softening);
    } else {
        compute_fmm_energies(final_kinetic, final_potential, final_total, final_virial);
    }
    
    // Compute energy conservation error (relative energy drift)
    double energy_drift = std::abs(final_total - initial_total) / std::abs(initial_total);

    // Clean up algorithm-specific structures AFTER energy computation
    if (method == "bh") {
        if (octree_root != nullptr) {
            if (octree_pool != nullptr) {
                octree_root->clear(octree_pool);
                octree_pool->deallocate(octree_root);
            } else {
                octree_root->clear();
                delete octree_root;
            }
            octree_root = nullptr;
        }

        delete octree_pool;
        octree_pool = nullptr;
    } else {
        destroyFmmTree(fmm_tree);
    }

    // Output timing and energy metrics
    if (rank == 0) {
        // Save final state CSV with name, mass, positions, velocities
        // Extract scenario number (scenario1 or scenario2) from input filename
        // to ensure output is scenario1_save.csv or scenario2_save.csv per requirements
        namespace fs = std::filesystem;
        fs::path input_path(filename);
        std::string input_stem = input_path.stem().string();
        
        // Extract scenario name (scenario1 or scenario2) from input filename
        // This handles cases like "scenario2_converted.csv" -> "scenario2_save.csv"
        std::string scenario_name;
        if (input_stem.find("scenario1") == 0) {
            scenario_name = "scenario1";
        } else if (input_stem.find("scenario2") == 0) {
            scenario_name = "scenario2";
        } else {
            // Fallback: use input stem as-is if pattern doesn't match
            scenario_name = input_stem;
        }
        
        std::string output_filename = (input_path.parent_path() / (scenario_name + "_save.csv")).string();
        if (write_final_csv) {
            saveFinalStateCSV(output_filename, masses, positions, velocities, names);
            LOG(0, "saved final state to " << output_filename);
        }
        
        LOG(0, "Final energy - KE: " << final_kinetic << ", PE: " << final_potential << ", Total: " << final_total);
        LOG(0, "Energy drift: " << (energy_drift * 100.0) << "% (relative error)");

        std::cout << "SIMULATION_TIME: " << (simulation_end - simulation_start) << std::endl;
        std::cout << "TOTAL_TIME: " << (MPI_Wtime() - total_start) << std::endl;
        std::cout << "INITIAL_ENERGY: " << initial_total << std::endl;
        std::cout << "FINAL_ENERGY: " << final_total << std::endl;
        std::cout << "ENERGY_DRIFT: " << energy_drift << std::endl;
        std::cout << "SUMMED_DIST: " << summed_dist_x << " " << summed_dist_y << " " << summed_dist_z << std::endl;
    }


    // clean up mpi datatypes and finalize mpi
    MPI_Type_free(&MPI_VECTOR);
    MPI_Finalize();

    return 0;
}
