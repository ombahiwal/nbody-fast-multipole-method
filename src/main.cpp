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
#include <cstdint>
#include <unordered_map>
#include <cstring>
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
#include "morton.h"
#include <stdexcept>

namespace fs = std::filesystem;

namespace {
int effectiveNearRadius(const FmmParameters& params) {
    int radius = std::max(1, std::min(params.near_field_radius, 3));
    return radius;
}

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

struct IntBox {
    int min_x = 0;
    int max_x = -1;
    int min_y = 0;
    int max_y = -1;
    int min_z = 0;
    int max_z = -1;
    bool empty = true;
};

int coordToIndex(double coord, double min_coord, double root_size, int dim) {
    double u = (coord - min_coord) / root_size;
    if (u < 0.0) {
        u = 0.0;
    }
    if (u >= 1.0) {
        u = std::nextafter(1.0, 0.0);
    }
    int idx = static_cast<int>(u * static_cast<double>(dim));
    if (idx < 0) {
        idx = 0;
    }
    if (idx >= dim) {
        idx = dim - 1;
    }
    return idx;
}

IntBox computeIndexBox(const std::vector<Position>& positions,
                       const Position& min_corner,
                       double root_size,
                       int level) {
    IntBox box;
    if (positions.empty()) {
        return box;
    }
    int dim = 1 << level;
    box.empty = false;
    box.min_x = box.min_y = box.min_z = dim - 1;
    box.max_x = box.max_y = box.max_z = 0;
    for (const auto& pos : positions) {
        int ix = coordToIndex(pos.x, min_corner.x, root_size, dim);
        int iy = coordToIndex(pos.y, min_corner.y, root_size, dim);
        int iz = coordToIndex(pos.z, min_corner.z, root_size, dim);
        box.min_x = std::min(box.min_x, ix);
        box.min_y = std::min(box.min_y, iy);
        box.min_z = std::min(box.min_z, iz);
        box.max_x = std::max(box.max_x, ix);
        box.max_y = std::max(box.max_y, iy);
        box.max_z = std::max(box.max_z, iz);
    }
    return box;
}

void expandBox(IntBox& box, int halo, int dim) {
    if (box.empty) {
        return;
    }
    box.min_x = std::max(0, box.min_x - halo);
    box.min_y = std::max(0, box.min_y - halo);
    box.min_z = std::max(0, box.min_z - halo);
    box.max_x = std::min(dim - 1, box.max_x + halo);
    box.max_y = std::min(dim - 1, box.max_y + halo);
    box.max_z = std::min(dim - 1, box.max_z + halo);
}

bool indexInBox(int ix, int iy, int iz, const IntBox& box) {
    if (box.empty) {
        return false;
    }
    return ix >= box.min_x && ix <= box.max_x &&
           iy >= box.min_y && iy <= box.max_y &&
           iz >= box.min_z && iz <= box.max_z;
}

struct Bounds {
    Position min_corner{};
    double root_size = 1.0;
};

Bounds computeGlobalBoundsMPI(const std::vector<Position>& local_positions, MPI_Comm comm) {
    double local_min[3] = {std::numeric_limits<double>::max(),
                           std::numeric_limits<double>::max(),
                           std::numeric_limits<double>::max()};
    double local_max[3] = {std::numeric_limits<double>::lowest(),
                           std::numeric_limits<double>::lowest(),
                           std::numeric_limits<double>::lowest()};

    for (const auto& pos : local_positions) {
        local_min[0] = std::min(local_min[0], pos.x);
        local_min[1] = std::min(local_min[1], pos.y);
        local_min[2] = std::min(local_min[2], pos.z);
        local_max[0] = std::max(local_max[0], pos.x);
        local_max[1] = std::max(local_max[1], pos.y);
        local_max[2] = std::max(local_max[2], pos.z);
    }

    double global_min[3];
    double global_max[3];
    MPI_Allreduce(local_min, global_min, 3, MPI_DOUBLE, MPI_MIN, comm);
    MPI_Allreduce(local_max, global_max, 3, MPI_DOUBLE, MPI_MAX, comm);

    double size_x = global_max[0] - global_min[0];
    double size_y = global_max[1] - global_min[1];
    double size_z = global_max[2] - global_min[2];
    double size = std::max({size_x, size_y, size_z});
    if (size <= 0.0) {
        size = 1e-6;
    }
    size *= 1.0001;

    Bounds out;
    out.root_size = size;
    out.min_corner = Position{
        0.5 * (global_min[0] + global_max[0]) - 0.5 * size,
        0.5 * (global_min[1] + global_max[1]) - 0.5 * size,
        0.5 * (global_min[2] + global_max[2]) - 0.5 * size
    };
    return out;
}

int computeLeafLevel(int global_n, int max_leaf, int max_depth) {
    if (max_depth >= 0) {
        return max_depth;
    }
    if (global_n <= std::max(1, max_leaf)) {
        return 0;
    }
    double ratio = static_cast<double>(global_n) / static_cast<double>(std::max(1, max_leaf));
    int level = static_cast<int>(std::ceil(std::log(ratio) / std::log(8.0)));
    return std::max(0, level);
}

int choosePartitionLevel(int leaf_level, int size) {
    if (leaf_level <= 1 || size <= 1) {
        return 0;
    }
    int level = 0;
    long long cells = 1;
    long long target = static_cast<long long>(size) * 2;
    while (cells < target && level < leaf_level) {
        ++level;
        cells *= 8;
    }
    level = std::max(1, std::min(level, leaf_level - 1));
    return level;
}

std::vector<uint64_t> computeMortonSplitters(const std::vector<uint64_t>& local_keys,
                                             int size,
                                             MPI_Comm comm) {
    const int oversample = 4;
    std::vector<uint64_t> samples;
    int local_n = static_cast<int>(local_keys.size());
    int sample_count = std::min(local_n, oversample * std::max(1, size - 1));
    samples.reserve(sample_count);
    if (local_n > 0 && sample_count > 0) {
        for (int i = 1; i <= sample_count; ++i) {
            int idx = static_cast<int>((static_cast<long long>(i) * local_n) / (sample_count + 1));
            if (idx >= 0 && idx < local_n) {
                samples.push_back(local_keys[static_cast<size_t>(idx)]);
            }
        }
    }

    int local_samples = static_cast<int>(samples.size());
    std::vector<int> recvcounts(size, 0);
    MPI_Gather(&local_samples, 1, MPI_INT, recvcounts.data(), 1, MPI_INT, 0, comm);

    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    std::vector<int> displs(size, 0);
    int total_samples = 0;
    if (rank == 0) {
        for (int i = 0; i < size; ++i) {
            displs[i] = total_samples;
            total_samples += recvcounts[i];
        }
    }

    std::vector<uint64_t> all_samples;
    if (rank == 0) {
        all_samples.resize(static_cast<size_t>(total_samples));
    }
    MPI_Gatherv(samples.data(), local_samples, MPI_UINT64_T,
                all_samples.data(), recvcounts.data(), displs.data(),
                MPI_UINT64_T, 0, comm);

    std::vector<uint64_t> splitters(std::max(0, size - 1), 0);
    if (rank == 0 && total_samples > 0) {
        std::sort(all_samples.begin(), all_samples.end());
        for (int i = 1; i < size; ++i) {
            int idx = static_cast<int>((static_cast<long long>(i) * total_samples) / size);
            if (idx >= total_samples) {
                idx = total_samples - 1;
            }
            splitters[static_cast<size_t>(i - 1)] = all_samples[static_cast<size_t>(idx)];
        }
    }

    MPI_Bcast(splitters.data(), static_cast<int>(splitters.size()), MPI_UINT64_T, 0, comm);
    return splitters;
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
    int fmm_order = 4;            // FMM expansion order
    int fmm_leaf = 100;           // FMM max bodies per leaf
    int fmm_depth = -1;           // FMM fixed depth override (-1 = auto)
    double fmm_theta = 0.5;       // FMM well-separation parameter (s / d < theta)
    int fmm_near_radius = 1;      // Uniform FMM near-field radius (leaf-cell units)
    int fmm_depth_bias = 0;       // Uniform FMM auto-depth bias (extra levels)
    bool fmm_uniform_mac = false; // Uniform tree + MAC-built lists
    std::string fmm_accuracy = "auto"; // FMM accuracy preset: auto|high
    bool fmm_adaptive = false;    // Enable adaptive FMM tree
    double fmm_adaptive_theta = 0.5; // Adaptive MAC threshold
    int fmm_adaptive_task_depth = -1; // Adaptive task depth (-1 = auto)
    int fmm_adaptive_max_depth = -1; // Adaptive-only max depth override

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
            ("fmm-p", "fmm expansion order", cxxopts::value<int>()->default_value("4"))
            ("fmm-leaf", "fmm max bodies per leaf", cxxopts::value<int>()->default_value("100"))
            ("fmm-depth", "fmm fixed depth override (-1 = auto)", cxxopts::value<int>()->default_value("-1"))
            ("fmm-theta", "fmm well-separation parameter", cxxopts::value<double>()->default_value("0.5"))
            ("fmm-near-radius", "uniform FMM near-field radius (>=1, leaf-cell units)",
             cxxopts::value<int>()->default_value("1"))
            ("fmm-depth-bias", "uniform FMM auto-depth bias (>=0 extra levels)",
             cxxopts::value<int>()->default_value("0"))
            ("fmm-uniform-mac", "uniform tree with MAC-built interaction lists (U/V/W/X)")
            ("fmm-accuracy", "fmm accuracy preset: auto|high", cxxopts::value<std::string>()->default_value("auto"))
            ("fmm-adaptive", "enable adaptive FMM tree")
            ("fmm-adaptive-theta", "adaptive MAC threshold", cxxopts::value<double>()->default_value("0.5"))
            ("fmm-adaptive-task-depth", "adaptive task depth (-1 = auto)", cxxopts::value<int>()->default_value("-1"))
            ("fmm-adaptive-max-depth", "adaptive max depth override (-1 = auto)", cxxopts::value<int>()->default_value("-1"))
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
        fmm_theta = result["fmm-theta"].as<double>();
        fmm_near_radius = result["fmm-near-radius"].as<int>();
        fmm_depth_bias = result["fmm-depth-bias"].as<int>();
        fmm_uniform_mac = result.count("fmm-uniform-mac") > 0;
        fmm_accuracy = result["fmm-accuracy"].as<std::string>();
        fmm_adaptive = result.count("fmm-adaptive") > 0;
        fmm_adaptive_theta = result["fmm-adaptive-theta"].as<double>();
        fmm_adaptive_task_depth = result["fmm-adaptive-task-depth"].as<int>();
        fmm_adaptive_max_depth = result["fmm-adaptive-max-depth"].as<int>();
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
            if (fmm_theta <= 0.0) {
                throw std::invalid_argument("invalid fmm theta (must be > 0).");
            }
            if (fmm_near_radius < 1) {
                throw std::invalid_argument("invalid fmm near radius (must be >= 1).");
            }
            if (fmm_depth_bias < 0) {
                throw std::invalid_argument("invalid fmm depth bias (must be >= 0).");
            }
            if (fmm_adaptive && fmm_uniform_mac) {
                throw std::invalid_argument("invalid fmm parameters (uniform MAC lists require adaptive=false).");
            }
            if (fmm_accuracy != "auto" && fmm_accuracy != "high") {
                throw std::invalid_argument("invalid fmm accuracy preset (use auto or high).");
            }
            if (fmm_adaptive_theta <= 0.0) {
                throw std::invalid_argument("invalid fmm adaptive theta (must be > 0).");
            }
            if (fmm_adaptive_task_depth < -1) {
                throw std::invalid_argument("invalid fmm adaptive task depth (use -1 for auto or >= 0).");
            }
            if (fmm_adaptive_max_depth < -1) {
                throw std::invalid_argument("invalid fmm adaptive max depth (use -1 for auto or >= 0).");
            }
            if (fmm_accuracy == "high") {
                // Favor accuracy by forcing a shallow tree and larger leaves.
                fmm_depth = 1;
                fmm_leaf = std::max(fmm_leaf, 1000);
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
            LOG(0, "  fmm order: " << fmm_order << ", fmm leaf: " << fmm_leaf << ", fmm depth: " << fmm_depth
                                  << ", fmm theta: " << fmm_theta << ", fmm near radius: " << fmm_near_radius
                                  << ", fmm depth bias: " << fmm_depth_bias
                                  << ", fmm uniform MAC: " << (fmm_uniform_mac ? "true" : "false")
                                  << ", fmm accuracy: " << fmm_accuracy
                                  << ", fmm adaptive: " << (fmm_adaptive ? "true" : "false")
                                  << ", fmm adaptive theta: " << fmm_adaptive_theta
                                  << ", fmm adaptive task depth: " << fmm_adaptive_task_depth
                                  << ", fmm adaptive max depth: " << fmm_adaptive_max_depth);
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
    fmm_params.adaptive = fmm_adaptive;
    fmm_params.adaptive_theta = fmm_adaptive_theta;
    fmm_params.adaptive_task_depth = fmm_adaptive_task_depth;
    fmm_params.adaptive_max_depth = fmm_adaptive_max_depth;
    fmm_params.theta = fmm_theta;
    fmm_params.softening = softening;
    fmm_params.near_field_radius = fmm_near_radius;
    fmm_params.uniform_depth_bias = fmm_depth_bias;
    fmm_params.uniform_mac_lists = fmm_uniform_mac;

    if (fmm_params.adaptive && size > 1 && rank == 0 && logging_enabled) {
        LOG(0, "Adaptive FMM enabled for multi-rank run; using adaptive LET exchange.");
    }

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

    std::vector<int> local_ids(local_n);
    for (int i = 0; i < local_n; ++i) {
        local_ids[i] = displs[rank] + i;
    }

    auto simulation_start = MPI_Wtime(); // start simulation timing

    double t = 0.0;      // current simulation time in days
    int vs_counter = 0;  // visualization counter

    std::vector<Acceleration> local_accelerations(local_n);
    std::vector<double> fmm_eval_masses;
    std::vector<Position> fmm_eval_positions;

    bool fmm_use_broadcast = false;
    auto compute_fmm_accelerations = [&]() {
        fmm_use_broadcast = false;
        if (size <= 1) {
            positions = local_positions;
            computeAccelerationsFMM(masses, positions, local_masses, local_positions, local_accelerations,
                                    G, fmm_tree, fmm_params);
            return;
        }
        constexpr int kMaxHardDepth = 20;
        const int global_n = num_bodies;

        Bounds bounds = computeGlobalBoundsMPI(local_positions, MPI_COMM_WORLD);
        int leaf_level = computeLeafLevel(global_n, fmm_leaf, fmm_depth);
        if (fmm_depth < 0) {
            leaf_level = std::min(leaf_level, kMaxHardDepth);
        }
        if (logging_enabled) {
            LOG(0, "FMM_LEVELS: leaf_level=" << leaf_level
                                             << " fmm_depth=" << fmm_depth
                                             << " fmm_leaf=" << fmm_leaf
                                             << " n=" << global_n);
        }
        int partition_level = 0;

        int iter_guard = 0;
        while (true) {
            partition_level = choosePartitionLevel(leaf_level, size);
            if (partition_level == 0 && size > 1) {
                partition_level = 1;
            }
            if (partition_level == 0) {
                if (logging_enabled) {
                    LOG(0, "FMM_PATH: broadcast (partition_level=0)");
                }
                std::vector<int> gather_counts(size, 0);
                MPI_Allgather(&local_n, 1, MPI_INT, gather_counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
                std::vector<int> gather_displs(size, 0);
                int total_gather = 0;
                for (int r = 0; r < size; ++r) {
                    gather_displs[r] = total_gather;
                    total_gather += gather_counts[r];
                }
                masses.resize(total_gather);
                positions.resize(total_gather);
                MPI_Allgatherv(local_masses.data(), local_n, MPI_DOUBLE,
                               masses.data(), gather_counts.data(), gather_displs.data(), MPI_DOUBLE,
                               MPI_COMM_WORLD);
                MPI_Allgatherv(local_positions.data(), local_n, MPI_VECTOR,
                               positions.data(), gather_counts.data(), gather_displs.data(), MPI_VECTOR,
                               MPI_COMM_WORLD);
                if (rank == 0) {
                    buildFmmBroadcastData(masses, positions, fmm_params, fmm_bcast);
                }
                broadcastFmmData(fmm_bcast, rank, MPI_COMM_WORLD);
                evaluateFmmBroadcastAccelerations(fmm_bcast, masses, positions, local_positions,
                                                  local_accelerations, G);
                fmm_use_broadcast = true;
                return;
            }

            const int dim_part = 1 << partition_level;
            std::vector<uint64_t> keys(local_n, 0);
            for (int i = 0; i < local_n; ++i) {
                int ix = coordToIndex(local_positions[i].x, bounds.min_corner.x, bounds.root_size, dim_part);
                int iy = coordToIndex(local_positions[i].y, bounds.min_corner.y, bounds.root_size, dim_part);
                int iz = coordToIndex(local_positions[i].z, bounds.min_corner.z, bounds.root_size, dim_part);
                keys[static_cast<size_t>(i)] = mortonEncode3D(static_cast<uint32_t>(ix),
                                                             static_cast<uint32_t>(iy),
                                                             static_cast<uint32_t>(iz));
            }

            std::vector<uint64_t> sorted_keys = keys;
            std::sort(sorted_keys.begin(), sorted_keys.end());
            std::vector<uint64_t> splitters = computeMortonSplitters(sorted_keys, size, MPI_COMM_WORLD);

            std::vector<int> sendcounts(size, 0);
            std::vector<int> destinations(local_n, 0);
            for (int i = 0; i < local_n; ++i) {
                auto it = std::upper_bound(splitters.begin(), splitters.end(), keys[static_cast<size_t>(i)]);
                int dest = static_cast<int>(it - splitters.begin());
                destinations[i] = dest;
                sendcounts[dest] += 1;
            }

            std::vector<int> sdispls(size, 0);
            int total_send = 0;
            for (int r = 0; r < size; ++r) {
                sdispls[r] = total_send;
                total_send += sendcounts[r];
            }

            std::vector<double> send_masses(total_send);
            std::vector<Position> send_positions(total_send);
            std::vector<Velocity> send_velocities(total_send);
            std::vector<int> send_orbits(total_send);
            std::vector<int> send_ids(total_send);
            std::vector<char> send_names(static_cast<size_t>(total_send) * static_cast<size_t>(chunk_size), '\0');

            std::vector<int> cursors = sdispls;
            for (int i = 0; i < local_n; ++i) {
                int dest = destinations[i];
                int idx = cursors[dest]++;
                send_masses[idx] = local_masses[i];
                send_positions[idx] = local_positions[i];
                send_velocities[idx] = local_velocities[i];
                send_orbits[idx] = local_orbit_classes[i];
                send_ids[idx] = local_ids[i];
                const std::string& name = local_names[i];
                size_t offset = static_cast<size_t>(idx) * static_cast<size_t>(chunk_size);
                size_t copy_len = std::min(name.size(), static_cast<size_t>(chunk_size - 1));
                std::memcpy(send_names.data() + offset, name.c_str(), copy_len);
                send_names[offset + copy_len] = '\0';
            }

            std::vector<int> recvcounts(size, 0);
            MPI_Alltoall(sendcounts.data(), 1, MPI_INT, recvcounts.data(), 1, MPI_INT, MPI_COMM_WORLD);

            std::vector<int> rdispls(size, 0);
            int total_recv = 0;
            for (int r = 0; r < size; ++r) {
                rdispls[r] = total_recv;
                total_recv += recvcounts[r];
            }

            std::vector<double> recv_masses(total_recv);
            std::vector<Position> recv_positions(total_recv);
            std::vector<Velocity> recv_velocities(total_recv);
            std::vector<int> recv_orbits(total_recv);
            std::vector<int> recv_ids(total_recv);
            std::vector<char> recv_names(static_cast<size_t>(total_recv) * static_cast<size_t>(chunk_size), '\0');

            MPI_Alltoallv(send_masses.data(), sendcounts.data(), sdispls.data(), MPI_DOUBLE,
                          recv_masses.data(), recvcounts.data(), rdispls.data(), MPI_DOUBLE, MPI_COMM_WORLD);
            MPI_Alltoallv(send_positions.data(), sendcounts.data(), sdispls.data(), MPI_VECTOR,
                          recv_positions.data(), recvcounts.data(), rdispls.data(), MPI_VECTOR, MPI_COMM_WORLD);
            MPI_Alltoallv(send_velocities.data(), sendcounts.data(), sdispls.data(), MPI_VECTOR,
                          recv_velocities.data(), recvcounts.data(), rdispls.data(), MPI_VECTOR, MPI_COMM_WORLD);
            MPI_Alltoallv(send_orbits.data(), sendcounts.data(), sdispls.data(), MPI_INT,
                          recv_orbits.data(), recvcounts.data(), rdispls.data(), MPI_INT, MPI_COMM_WORLD);
            MPI_Alltoallv(send_ids.data(), sendcounts.data(), sdispls.data(), MPI_INT,
                          recv_ids.data(), recvcounts.data(), rdispls.data(), MPI_INT, MPI_COMM_WORLD);

            std::vector<int> name_sendcounts(size, 0);
            std::vector<int> name_sdispls(size, 0);
            std::vector<int> name_recvcounts(size, 0);
            std::vector<int> name_rdispls(size, 0);
            for (int r = 0; r < size; ++r) {
                name_sendcounts[r] = sendcounts[r] * chunk_size;
                name_sdispls[r] = sdispls[r] * chunk_size;
                name_recvcounts[r] = recvcounts[r] * chunk_size;
                name_rdispls[r] = rdispls[r] * chunk_size;
            }

            MPI_Alltoallv(send_names.data(), name_sendcounts.data(), name_sdispls.data(), MPI_CHAR,
                          recv_names.data(), name_recvcounts.data(), name_rdispls.data(), MPI_CHAR, MPI_COMM_WORLD);

            local_n = total_recv;
            local_masses = std::move(recv_masses);
            local_positions = std::move(recv_positions);
            local_velocities = std::move(recv_velocities);
            local_orbit_classes = std::move(recv_orbits);
            local_ids = std::move(recv_ids);

            local_names.assign(local_n, "");
            for (int i = 0; i < local_n; ++i) {
                local_names[i] = std::string(&recv_names[static_cast<size_t>(i) * static_cast<size_t>(chunk_size)]);
            }

            local_accelerations.assign(local_n, Acceleration{0.0, 0.0, 0.0});

            int dim_leaf = 1 << leaf_level;
            std::unordered_map<int, int> counts;
            counts.reserve(static_cast<size_t>(local_n));
            int local_max = 0;
            for (int i = 0; i < local_n; ++i) {
                int ix = coordToIndex(local_positions[i].x, bounds.min_corner.x, bounds.root_size, dim_leaf);
                int iy = coordToIndex(local_positions[i].y, bounds.min_corner.y, bounds.root_size, dim_leaf);
                int iz = coordToIndex(local_positions[i].z, bounds.min_corner.z, bounds.root_size, dim_leaf);
                int key = (ix * dim_leaf + iy) * dim_leaf + iz;
                int count = ++counts[key];
                if (count > local_max) {
                    local_max = count;
                }
            }

            int global_max = 0;
            MPI_Allreduce(&local_max, &global_max, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);

            if (fmm_depth >= 0 || global_max <= fmm_leaf || leaf_level >= kMaxHardDepth) {
                break;
            }

            ++leaf_level;
            ++iter_guard;
            if (iter_guard > (kMaxHardDepth + 2)) {
                break;
            }
        }
        if (logging_enabled) {
            LOG(0, "FMM_PATH: distributed (partition_level=" << partition_level
                                                             << ", leaf_level=" << leaf_level << ")");
        }

        IntBox local_leaf_box = computeIndexBox(local_positions, bounds.min_corner, bounds.root_size, leaf_level);
        int box_send[7] = {local_leaf_box.min_x, local_leaf_box.max_x,
                           local_leaf_box.min_y, local_leaf_box.max_y,
                           local_leaf_box.min_z, local_leaf_box.max_z,
                           local_leaf_box.empty ? 1 : 0};
        std::vector<int> all_boxes(static_cast<size_t>(size) * 7u, 0);
        MPI_Allgather(box_send, 7, MPI_INT, all_boxes.data(), 7, MPI_INT, MPI_COMM_WORLD);

        std::vector<IntBox> leaf_boxes(size);
        for (int r = 0; r < size; ++r) {
            IntBox box;
            box.min_x = all_boxes[static_cast<size_t>(r) * 7u];
            box.max_x = all_boxes[static_cast<size_t>(r) * 7u + 1u];
            box.min_y = all_boxes[static_cast<size_t>(r) * 7u + 2u];
            box.max_y = all_boxes[static_cast<size_t>(r) * 7u + 3u];
            box.min_z = all_boxes[static_cast<size_t>(r) * 7u + 4u];
            box.max_z = all_boxes[static_cast<size_t>(r) * 7u + 5u];
            box.empty = all_boxes[static_cast<size_t>(r) * 7u + 6u] != 0;
            leaf_boxes[r] = box;
        }

        const int dim_leaf = 1 << leaf_level;
        int halo_radius = effectiveNearRadius(fmm_params);
        if (fmm_params.adaptive && logging_enabled) {
            LOG(rank, "ADAPTIVE_HALO_RADIUS: near_field_radius=" << halo_radius);
        }
        std::vector<IntBox> halo_boxes = leaf_boxes;
        for (int r = 0; r < size; ++r) {
            expandBox(halo_boxes[r], halo_radius, dim_leaf);
        }

        std::vector<int> ghost_sendcounts(size, 0);
        std::vector<int> ghost_dest(local_n, 0);
        std::vector<int> leaf_ix(local_n, 0);
        std::vector<int> leaf_iy(local_n, 0);
        std::vector<int> leaf_iz(local_n, 0);
        for (int i = 0; i < local_n; ++i) {
            leaf_ix[i] = coordToIndex(local_positions[i].x, bounds.min_corner.x, bounds.root_size, dim_leaf);
            leaf_iy[i] = coordToIndex(local_positions[i].y, bounds.min_corner.y, bounds.root_size, dim_leaf);
            leaf_iz[i] = coordToIndex(local_positions[i].z, bounds.min_corner.z, bounds.root_size, dim_leaf);
        }

        std::vector<std::vector<int>> ghost_lists(size);
        for (int i = 0; i < local_n; ++i) {
            for (int r = 0; r < size; ++r) {
                if (r == rank) {
                    continue;
                }
                if (indexInBox(leaf_ix[i], leaf_iy[i], leaf_iz[i], halo_boxes[r])) {
                    ghost_lists[r].push_back(i);
                }
            }
        }

        for (int r = 0; r < size; ++r) {
            ghost_sendcounts[r] = static_cast<int>(ghost_lists[r].size());
        }

        std::vector<int> ghost_sdispls(size, 0);
        int ghost_total_send = 0;
        for (int r = 0; r < size; ++r) {
            ghost_sdispls[r] = ghost_total_send;
            ghost_total_send += ghost_sendcounts[r];
        }

        std::vector<double> ghost_send_masses(ghost_total_send);
        std::vector<Position> ghost_send_positions(ghost_total_send);
        std::vector<int> ghost_cursor = ghost_sdispls;
        for (int r = 0; r < size; ++r) {
            for (int idx : ghost_lists[r]) {
                int pos = ghost_cursor[r]++;
                ghost_send_masses[pos] = local_masses[idx];
                ghost_send_positions[pos] = local_positions[idx];
            }
        }

        std::vector<int> ghost_recvcounts(size, 0);
        MPI_Alltoall(ghost_sendcounts.data(), 1, MPI_INT, ghost_recvcounts.data(), 1, MPI_INT, MPI_COMM_WORLD);

        std::vector<int> ghost_rdispls(size, 0);
        int ghost_total_recv = 0;
        for (int r = 0; r < size; ++r) {
            ghost_rdispls[r] = ghost_total_recv;
            ghost_total_recv += ghost_recvcounts[r];
        }

        std::vector<double> ghost_recv_masses(ghost_total_recv);
        std::vector<Position> ghost_recv_positions(ghost_total_recv);

        MPI_Alltoallv(ghost_send_masses.data(), ghost_sendcounts.data(), ghost_sdispls.data(), MPI_DOUBLE,
                      ghost_recv_masses.data(), ghost_recvcounts.data(), ghost_rdispls.data(), MPI_DOUBLE, MPI_COMM_WORLD);
        MPI_Alltoallv(ghost_send_positions.data(), ghost_sendcounts.data(), ghost_sdispls.data(), MPI_VECTOR,
                      ghost_recv_positions.data(), ghost_recvcounts.data(), ghost_rdispls.data(), MPI_VECTOR, MPI_COMM_WORLD);

        fmm_eval_masses = local_masses;
        fmm_eval_positions = local_positions;
        fmm_eval_masses.insert(fmm_eval_masses.end(), ghost_recv_masses.begin(), ghost_recv_masses.end());
        fmm_eval_positions.insert(fmm_eval_positions.end(), ghost_recv_positions.begin(), ghost_recv_positions.end());

        if (fmm_params.adaptive) {
            FmmParameters dist_params = fmm_params;
            dist_params.use_fixed_root = true;
            dist_params.root_min = bounds.min_corner;
            dist_params.root_size = bounds.root_size;

            destroyFmmTree(fmm_tree);
            fmm_tree = buildFmmTreeDistributed(fmm_eval_masses, fmm_eval_positions,
                                               static_cast<size_t>(local_n), dist_params);

            const int ncoeff = (fmm_order + 1) * (fmm_order + 2) * (fmm_order + 3) / 6;
            const double cell_size = bounds.root_size / static_cast<double>(1 << leaf_level);

            std::vector<Position> region_centers(size);
            std::vector<double> region_radii(size, 0.0);
            for (int r = 0; r < size; ++r) {
                const IntBox& box = leaf_boxes[r];
                if (box.empty) {
                    region_centers[r] = Position{0.0, 0.0, 0.0};
                    region_radii[r] = 0.0;
                    continue;
                }
                double min_x = bounds.min_corner.x + static_cast<double>(box.min_x) * cell_size;
                double min_y = bounds.min_corner.y + static_cast<double>(box.min_y) * cell_size;
                double min_z = bounds.min_corner.z + static_cast<double>(box.min_z) * cell_size;
                double max_x = bounds.min_corner.x + static_cast<double>(box.max_x + 1) * cell_size;
                double max_y = bounds.min_corner.y + static_cast<double>(box.max_y + 1) * cell_size;
                double max_z = bounds.min_corner.z + static_cast<double>(box.max_z + 1) * cell_size;
                region_centers[r] = Position{0.5 * (min_x + max_x),
                                             0.5 * (min_y + max_y),
                                             0.5 * (min_z + max_z)};
                double dx = max_x - min_x;
                double dy = max_y - min_y;
                double dz = max_z - min_z;
                region_radii[r] = 0.5 * std::sqrt(dx * dx + dy * dy + dz * dz);
            }

            std::vector<std::vector<int>> send_keys(size);
            std::vector<std::vector<double>> send_coeffs(size);
            auto aggregate_by_level = [&](const std::vector<int>& keys,
                                          const std::vector<double>& coeffs) {
                std::vector<int> merged_keys;
                std::vector<double> merged_coeffs;
                if (keys.empty()) {
                    return std::pair<std::vector<int>, std::vector<double>>{merged_keys, merged_coeffs};
                }
                struct LevelBucket {
                    std::unordered_map<int, std::vector<double>> by_key;
                };
                std::map<int, LevelBucket> levels;
                size_t node_count = keys.size() / 2;
                for (size_t i = 0; i < node_count; ++i) {
                    int level = keys[i * 2];
                    int key = keys[i * 2 + 1];
                    auto& bucket = levels[level].by_key[key];
                    if (bucket.empty()) {
                        bucket.assign(static_cast<size_t>(ncoeff), 0.0);
                    }
                    const double* src = coeffs.data() + i * static_cast<size_t>(ncoeff);
                    for (int c = 0; c < ncoeff; ++c) {
                        bucket[static_cast<size_t>(c)] += src[c];
                    }
                }
                for (auto& level_entry : levels) {
                    std::vector<int> keys_sorted;
                    keys_sorted.reserve(level_entry.second.by_key.size());
                    for (const auto& kv : level_entry.second.by_key) {
                        keys_sorted.push_back(kv.first);
                    }
                    std::sort(keys_sorted.begin(), keys_sorted.end());
                    for (int key : keys_sorted) {
                        merged_keys.push_back(level_entry.first);
                        merged_keys.push_back(key);
                        const auto& bucket = level_entry.second.by_key[key];
                        merged_coeffs.insert(merged_coeffs.end(), bucket.begin(), bucket.end());
                    }
                }
                return std::pair<std::vector<int>, std::vector<double>>{merged_keys, merged_coeffs};
            };
            for (int r = 0; r < size; ++r) {
                if (r == rank || leaf_boxes[r].empty) {
                    continue;
                }
                exportFmmAdaptiveMultipolesForRegion(fmm_tree, region_centers[r], region_radii[r],
                                                     fmm_params.adaptive_theta,
                                                     send_keys[r], send_coeffs[r]);
                if (!send_keys[r].empty()) {
                    auto merged = aggregate_by_level(send_keys[r], send_coeffs[r]);
                    send_keys[r].swap(merged.first);
                    send_coeffs[r].swap(merged.second);
                }
            }

            if (logging_enabled) {
                long long export_nodes = 0;
                long long export_coeffs = 0;
                for (int r = 0; r < size; ++r) {
                    export_nodes += static_cast<long long>(send_keys[r].size() / 2);
                    export_coeffs += static_cast<long long>(send_coeffs[r].size());
                }
                LOG(rank, "ADAPTIVE_LET_EXPORT: nodes=" << export_nodes
                                                       << " coeffs=" << export_coeffs);
            }

            std::vector<int> mp_sendcounts(size, 0);
            std::vector<int> mp_sendcounts_coeff(size, 0);
            for (int r = 0; r < size; ++r) {
                mp_sendcounts[r] = static_cast<int>(send_keys[r].size());
                mp_sendcounts_coeff[r] = static_cast<int>(send_coeffs[r].size());
            }

            std::vector<int> mp_recvcounts(size, 0);
            std::vector<int> mp_recvcounts_coeff(size, 0);
            MPI_Alltoall(mp_sendcounts.data(), 1, MPI_INT, mp_recvcounts.data(), 1, MPI_INT, MPI_COMM_WORLD);
            MPI_Alltoall(mp_sendcounts_coeff.data(), 1, MPI_INT, mp_recvcounts_coeff.data(), 1, MPI_INT, MPI_COMM_WORLD);

            std::vector<int> mp_sdispls(size, 0);
            std::vector<int> mp_sdispls_coeff(size, 0);
            std::vector<int> mp_rdispls(size, 0);
            std::vector<int> mp_rdispls_coeff(size, 0);
            int mp_total_send = 0;
            int mp_total_send_coeff = 0;
            int mp_total_recv = 0;
            int mp_total_recv_coeff = 0;
            for (int r = 0; r < size; ++r) {
                mp_sdispls[r] = mp_total_send;
                mp_sdispls_coeff[r] = mp_total_send_coeff;
                mp_rdispls[r] = mp_total_recv;
                mp_rdispls_coeff[r] = mp_total_recv_coeff;
                mp_total_send += mp_sendcounts[r];
                mp_total_send_coeff += mp_sendcounts_coeff[r];
                mp_total_recv += mp_recvcounts[r];
                mp_total_recv_coeff += mp_recvcounts_coeff[r];
            }

            std::vector<int> send_keys_flat(mp_total_send);
            std::vector<double> send_coeffs_flat(mp_total_send_coeff);
            for (int r = 0; r < size; ++r) {
                if (send_keys[r].empty()) {
                    continue;
                }
                std::copy(send_keys[r].begin(), send_keys[r].end(),
                          send_keys_flat.begin() + mp_sdispls[r]);
                std::copy(send_coeffs[r].begin(), send_coeffs[r].end(),
                          send_coeffs_flat.begin() + mp_sdispls_coeff[r]);
            }

            std::vector<int> recv_keys_flat(mp_total_recv);
            std::vector<double> recv_coeffs_flat(mp_total_recv_coeff);
            MPI_Alltoallv(send_keys_flat.data(), mp_sendcounts.data(), mp_sdispls.data(), MPI_INT,
                          recv_keys_flat.data(), mp_recvcounts.data(), mp_rdispls.data(), MPI_INT, MPI_COMM_WORLD);
            MPI_Alltoallv(send_coeffs_flat.data(), mp_sendcounts_coeff.data(), mp_sdispls_coeff.data(), MPI_DOUBLE,
                          recv_coeffs_flat.data(), mp_recvcounts_coeff.data(), mp_rdispls_coeff.data(), MPI_DOUBLE, MPI_COMM_WORLD);

            if (!recv_keys_flat.empty()) {
                if (static_cast<int>(recv_keys_flat.size()) % 2 != 0 ||
                    static_cast<int>(recv_coeffs_flat.size()) !=
                        (static_cast<int>(recv_keys_flat.size()) / 2) * ncoeff) {
                    if (rank == 0) {
                        std::cerr << "ERROR: adaptive LET receive size mismatch." << std::endl;
                    }
                    MPI_Abort(MPI_COMM_WORLD, 1);
                }
                auto merged = aggregate_by_level(recv_keys_flat, recv_coeffs_flat);
                // Level-aware aggregation ensures each (level,key) imported once per rank.
                importFmmAdaptiveMultipolesByKey(fmm_tree, merged.first, merged.second);
            }

            if (logging_enabled) {
                long long import_nodes = static_cast<long long>(recv_keys_flat.size() / 2);
                long long import_coeffs = static_cast<long long>(recv_coeffs_flat.size());
                LOG(rank, "ADAPTIVE_LET_IMPORT: nodes=" << import_nodes
                                                       << " coeffs=" << import_coeffs);
            }

            recomputeFmmLocals(fmm_tree);
            evaluateFmmTreeAccelerations(fmm_tree, local_positions, local_accelerations, G);
            return;
        }

        FmmParameters dist_params = fmm_params;
        dist_params.max_depth = leaf_level;
        dist_params.use_fixed_root = true;
        dist_params.root_min = bounds.min_corner;
        dist_params.root_size = bounds.root_size;
        dist_params.dense_level = partition_level;

        bool reused_distributed_tree = updateFmmTreeDistributed(
            fmm_tree, fmm_eval_masses, fmm_eval_positions, static_cast<size_t>(local_n), dist_params);
        if (logging_enabled) {
            LOG(0, "FMM_DISTRIBUTED_TREE_REUSED: " << (reused_distributed_tree ? 1 : 0));
        }

        std::vector<double> dense_coeffs;
        exportFmmDenseMultipoles(fmm_tree, partition_level, dense_coeffs);
        if (!dense_coeffs.empty()) {
            std::vector<double> global_dense = dense_coeffs;
            MPI_Allreduce(dense_coeffs.data(), global_dense.data(),
                          static_cast<int>(dense_coeffs.size()), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            importFmmDenseMultipoles(fmm_tree, partition_level, global_dense);
        }

        const int ncoeff = (fmm_order + 1) * (fmm_order + 2) * (fmm_order + 3) / 6;
        for (int level = partition_level + 1; level <= leaf_level; ++level) {
            int dim = 1 << level;
            int shift = leaf_level - level;
            std::vector<IntBox> level_boxes(size);
            for (int r = 0; r < size; ++r) {
                IntBox box = leaf_boxes[r];
                if (box.empty) {
                    level_boxes[r] = box;
                    continue;
                }
                box.min_x >>= shift;
                box.max_x >>= shift;
                box.min_y >>= shift;
                box.max_y >>= shift;
                box.min_z >>= shift;
                box.max_z >>= shift;
                expandBox(box, 3, dim);
                level_boxes[r] = box;
            }

            std::vector<std::vector<int>> send_keys(size);
            std::vector<std::vector<double>> send_coeffs(size);
            for (int r = 0; r < size; ++r) {
                if (r == rank || level_boxes[r].empty) {
                    continue;
                }
                exportFmmMultipolesInBox(fmm_tree, level,
                                         level_boxes[r].min_x, level_boxes[r].max_x,
                                         level_boxes[r].min_y, level_boxes[r].max_y,
                                         level_boxes[r].min_z, level_boxes[r].max_z,
                                         send_keys[r], send_coeffs[r]);
            }

            std::vector<int> mp_sendcounts(size, 0);
            std::vector<int> mp_sendcounts_coeff(size, 0);
            for (int r = 0; r < size; ++r) {
                mp_sendcounts[r] = static_cast<int>(send_keys[r].size());
                mp_sendcounts_coeff[r] = mp_sendcounts[r] * ncoeff;
            }

            std::vector<int> mp_recvcounts(size, 0);
            std::vector<int> mp_recvcounts_coeff(size, 0);
            MPI_Alltoall(mp_sendcounts.data(), 1, MPI_INT, mp_recvcounts.data(), 1, MPI_INT, MPI_COMM_WORLD);
            MPI_Alltoall(mp_sendcounts_coeff.data(), 1, MPI_INT, mp_recvcounts_coeff.data(), 1, MPI_INT, MPI_COMM_WORLD);

            std::vector<int> mp_sdispls(size, 0);
            std::vector<int> mp_sdispls_coeff(size, 0);
            std::vector<int> mp_rdispls(size, 0);
            std::vector<int> mp_rdispls_coeff(size, 0);
            int mp_total_send = 0;
            int mp_total_send_coeff = 0;
            int mp_total_recv = 0;
            int mp_total_recv_coeff = 0;
            for (int r = 0; r < size; ++r) {
                mp_sdispls[r] = mp_total_send;
                mp_sdispls_coeff[r] = mp_total_send_coeff;
                mp_rdispls[r] = mp_total_recv;
                mp_rdispls_coeff[r] = mp_total_recv_coeff;
                mp_total_send += mp_sendcounts[r];
                mp_total_send_coeff += mp_sendcounts_coeff[r];
                mp_total_recv += mp_recvcounts[r];
                mp_total_recv_coeff += mp_recvcounts_coeff[r];
            }

            std::vector<int> send_keys_flat(mp_total_send);
            std::vector<double> send_coeffs_flat(mp_total_send_coeff);
            for (int r = 0; r < size; ++r) {
                if (send_keys[r].empty()) {
                    continue;
                }
                std::copy(send_keys[r].begin(), send_keys[r].end(),
                          send_keys_flat.begin() + mp_sdispls[r]);
                std::copy(send_coeffs[r].begin(), send_coeffs[r].end(),
                          send_coeffs_flat.begin() + mp_sdispls_coeff[r]);
            }

            std::vector<int> recv_keys_flat(mp_total_recv);
            std::vector<double> recv_coeffs_flat(mp_total_recv_coeff);
            MPI_Alltoallv(send_keys_flat.data(), mp_sendcounts.data(), mp_sdispls.data(), MPI_INT,
                          recv_keys_flat.data(), mp_recvcounts.data(), mp_rdispls.data(), MPI_INT, MPI_COMM_WORLD);
            MPI_Alltoallv(send_coeffs_flat.data(), mp_sendcounts_coeff.data(), mp_sdispls_coeff.data(), MPI_DOUBLE,
                          recv_coeffs_flat.data(), mp_recvcounts_coeff.data(), mp_rdispls_coeff.data(), MPI_DOUBLE, MPI_COMM_WORLD);

            if (!recv_keys_flat.empty()) {
                importFmmMultipolesByKey(fmm_tree, level, recv_keys_flat, recv_coeffs_flat);
            }
        }

        recomputeFmmLocals(fmm_tree);
        evaluateFmmTreeAccelerations(fmm_tree, local_positions, local_accelerations, G);
    };

    auto compute_fmm_energies = [&](double& kinetic, double& potential, double& total, double& virial) {
        if (size <= 1) {
            computeGlobalEnergiesParallelFMM(masses, positions, local_positions, local_velocities, G,
                                             rank, size, displs, sendcounts, local_n,
                                             kinetic, potential, total, virial, fmm_tree, fmm_params.softening);
        } else if (fmm_use_broadcast) {
            computeGlobalEnergiesParallelFMMBroadcast(fmm_bcast, masses, positions, local_positions,
                                                      local_velocities, G, rank, size, displs, sendcounts,
                                                      local_n, kinetic, potential, total, virial);
        } else {
            computeGlobalEnergiesDistributedFMM(local_masses, local_positions, local_velocities, G,
                                                fmm_params.softening,
                                                kinetic, potential, total, virial, fmm_tree);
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

        writeVTPFile(rank, vs_counter,
                     local_masses, local_positions, local_velocities,
                     local_accelerations, local_names, local_orbit_classes,
                     local_ids,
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
        // gather updated positions from all processes for next acceleration calculation
        if (method == "bh") {
            MPI_Allgatherv(local_positions.data(), local_n, MPI_VECTOR,
                           positions.data(), sendcounts.data(), displs.data(), MPI_VECTOR,
                           MPI_COMM_WORLD);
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

    // Gather final velocities from all processes for final state saving (BH uses global layout)
    if (method == "bh") {
        MPI_Allgatherv(local_velocities.data(), local_n, MPI_VECTOR,
                       velocities.data(), sendcounts.data(), displs.data(), MPI_VECTOR,
                       MPI_COMM_WORLD);
    }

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

    if (method == "fmm" && write_final_csv) {
        std::vector<int> gather_counts(size, 0);
        MPI_Allgather(&local_n, 1, MPI_INT, gather_counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
        std::vector<int> gather_displs(size, 0);
        int total_gather = 0;
        for (int r = 0; r < size; ++r) {
            gather_displs[r] = total_gather;
            total_gather += gather_counts[r];
        }

        std::vector<double> all_masses;
        std::vector<Position> all_positions;
        std::vector<Velocity> all_velocities;
        std::vector<int> all_ids;
        std::vector<char> all_names;
        std::vector<char> local_name_buffer_gather(static_cast<size_t>(local_n) * static_cast<size_t>(chunk_size), '\0');
        for (int i = 0; i < local_n; ++i) {
            size_t offset = static_cast<size_t>(i) * static_cast<size_t>(chunk_size);
            const std::string& nm = local_names[i];
            size_t len = std::min(nm.size(), static_cast<size_t>(chunk_size - 1));
            std::memcpy(local_name_buffer_gather.data() + offset, nm.c_str(), len);
            local_name_buffer_gather[offset + len] = '\0';
        }

        if (rank == 0) {
            all_masses.resize(total_gather);
            all_positions.resize(total_gather);
            all_velocities.resize(total_gather);
            all_ids.resize(total_gather);
            all_names.resize(static_cast<size_t>(total_gather) * static_cast<size_t>(chunk_size), '\0');
        }

        double* masses_recv = (rank == 0) ? all_masses.data() : nullptr;
        Position* pos_recv = (rank == 0) ? all_positions.data() : nullptr;
        Velocity* vel_recv = (rank == 0) ? all_velocities.data() : nullptr;
        int* ids_recv = (rank == 0) ? all_ids.data() : nullptr;

        MPI_Gatherv(local_masses.data(), local_n, MPI_DOUBLE,
                    masses_recv, gather_counts.data(), gather_displs.data(), MPI_DOUBLE,
                    0, MPI_COMM_WORLD);
        MPI_Gatherv(local_positions.data(), local_n, MPI_VECTOR,
                    pos_recv, gather_counts.data(), gather_displs.data(), MPI_VECTOR,
                    0, MPI_COMM_WORLD);
        MPI_Gatherv(local_velocities.data(), local_n, MPI_VECTOR,
                    vel_recv, gather_counts.data(), gather_displs.data(), MPI_VECTOR,
                    0, MPI_COMM_WORLD);
        MPI_Gatherv(local_ids.data(), local_n, MPI_INT,
                    ids_recv, gather_counts.data(), gather_displs.data(), MPI_INT,
                    0, MPI_COMM_WORLD);

        std::vector<int> name_counts(size, 0);
        std::vector<int> name_displs(size, 0);
        for (int r = 0; r < size; ++r) {
            name_counts[r] = gather_counts[r] * chunk_size;
            name_displs[r] = gather_displs[r] * chunk_size;
        }
        char* names_recv = (rank == 0) ? all_names.data() : nullptr;
        MPI_Gatherv(local_name_buffer_gather.data(), local_n * chunk_size, MPI_CHAR,
                    names_recv, name_counts.data(), name_displs.data(), MPI_CHAR,
                    0, MPI_COMM_WORLD);

        if (rank == 0) {
            masses.assign(num_bodies, 0.0);
            positions.assign(num_bodies, Position{});
            velocities.assign(num_bodies, Velocity{});
            names.assign(num_bodies, "");
            for (int i = 0; i < total_gather; ++i) {
                int id = all_ids[i];
                if (id < 0 || id >= num_bodies) {
                    continue;
                }
                masses[id] = all_masses[i];
                positions[id] = all_positions[i];
                velocities[id] = all_velocities[i];
                names[id] = std::string(&all_names[static_cast<size_t>(i) * static_cast<size_t>(chunk_size)]);
            }
        }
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
