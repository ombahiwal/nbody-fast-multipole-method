#include "kepler_to_cartesian.h"
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <iomanip>
#include <limits>
#include <unordered_set>

namespace {
double computeDefaultAlbedo(const std::string& classType) {
    // Deterministic representative values derived from the ranges in Slides.pdf
    if (classType == "AMO" || classType == "APO" || classType == "ATE" || classType == "IEO" ||
        classType == "MCA" || classType == "PAA" || classType == "HYA" || classType == "AST") {
        return 0.50;  // Near-Earth / inner classes, high reflectivity
    }
    if (classType == "IMB") {
        return 0.0665;  // Midpoint of [0.030, 0.103]
    }
    if (classType == "MBA") {
        return 0.15;  // Midpoint of [0.097, 0.203]
    }
    if (classType == "OMB") {
        return 0.3485;  // Midpoint of [0.197, 0.500]
    }
    if (classType == "CEN") {
        return 0.6;  // Midpoint of [0.450, 0.750]
    }
    if (classType == "TJN") {
        return 0.156;  // Midpoint of [0.124, 0.188]
    }
    if (classType == "TNO") {
        return 0.076;  // Midpoint of [0.022, 0.130]
    }
    return 0.15;  // Generic fallback
}
}  // namespace

// Convert orbital elements to Cartesian state vectors
Body* convertKeplerToCartesian(const OrbitalElements& elem) {

    // Use mu from orbital elements (can be different for satellites)
    double mu = elem.mu;
    
    double inclination = elem.inclination;
    double argOfPeriapsis = elem.argOfPeriapsis;
    double longOfAscNode = elem.longOfAscNode;
    double meanAnomaly = elem.meanAnomaly;

    // Propagate mean anomaly from epoch to reference time (J2000.0)
    const double desiredTime = 2451544.5; // Julian Date for J2000.0
    double deltaTime = desiredTime - elem.epoch; // Δt in days, elem.epoch is t0
    double meanMotion = sqrt(mu / pow(elem.semiMajorAxis, 3)); // Ensure a is in AU
    meanAnomaly += meanMotion * deltaTime;
    meanAnomaly = fmod(meanAnomaly, 2 * M_PI); // Normalize to [0, 2π]
    if (meanAnomaly < 0) meanAnomaly += 2 * M_PI;


    // Solve Kepler's Equation for Eccentric Anomaly (E)
    double E = meanAnomaly; // Initial guess
    const double tolerance = 1e-8;
    int maxIterations = 100;
    for (int i = 0; i < maxIterations; ++i) {
        double f = E - elem.eccentricity * sin(E) - meanAnomaly;
        double f_prime = 1 - elem.eccentricity * cos(E);
        double delta = -f / f_prime;
        E += delta;
        if (fabs(delta) < tolerance) {
            break;
        }
    }

    // Compute True Anomaly (ν)
    double trueAnomaly = 2 * atan2(
        sqrt(1 + elem.eccentricity) * sin(E / 2),
        sqrt(1 - elem.eccentricity) * cos(E / 2)
    );

    // Compute distance (r)
    double r = elem.semiMajorAxis * (1 - elem.eccentricity * cos(E));

    // Position in orbital plane
    double x_orb = r * cos(trueAnomaly);
    double y_orb = r * sin(trueAnomaly);

    // Velocity in orbital plane
    double h = sqrt(mu * elem.semiMajorAxis) / r;
    double vx_orb = h * (-sin(E));
    double vy_orb = h * sqrt(1 - elem.eccentricity * elem.eccentricity) * cos(E);

    // Rotate to inertial frame
    double cos_Omega = cos(longOfAscNode);
    double sin_Omega = sin(longOfAscNode);
    double cos_i = cos(inclination);
    double sin_i = sin(inclination);
    double cos_omega = cos(argOfPeriapsis);
    double sin_omega = sin(argOfPeriapsis);

    // Rotation matrix components
    double R11 = cos_Omega * cos_omega - sin_Omega * sin_omega * cos_i;
    double R12 = -cos_Omega * sin_omega - sin_Omega * cos_omega * cos_i;
    // double R13 = sin_Omega * sin_i;
    double R21 = sin_Omega * cos_omega + cos_Omega * sin_omega * cos_i;
    double R22 = -sin_Omega * sin_omega + cos_Omega * cos_omega * cos_i;
    // double R23 = -cos_Omega * sin_i;
    double R31 = sin_omega * sin_i;
    double R32 = cos_omega * sin_i;
    // double R33 = cos_i;

    // Position in inertial frame
    double x = R11 * x_orb + R12 * y_orb;
    double y = R21 * x_orb + R22 * y_orb;
    double z = R31 * x_orb + R32 * y_orb;

    // Velocity in inertial frame
    double vx = R11 * vx_orb + R12 * vy_orb;
    double vy = R21 * vx_orb + R22 * vy_orb;
    double vz = R31 * vx_orb + R32 * vy_orb;

    // Create and return the Body object
    Body* body = new Body;
    // body->mass = elem.mass;
    body->x = x;
    body->y = y;
    body->z = z;
    body->vx = vx;
    body->vy = vy;
    body->vz = vz;
    body->ax = 0.0;
    body->ay = 0.0;
    body->az = 0.0;

    return body;
}


bool convertOrbitalElementsToCSV(const std::string& inputFilename, const std::string& outputFilename, bool filterMBA, int maxBodies, const std::vector<std::string>& excludeClasses) {
    std::ifstream inputFile(inputFilename);
    if (!inputFile.is_open()) {
        std::cerr << "Error opening input file: " << inputFilename << std::endl;
        return false;
    }

    std::ofstream outputFile(outputFilename);
    if (!outputFile.is_open()) {
        std::cerr << "Error opening output file: " << outputFilename << std::endl;
        return false;
    }

    // Set precision in scientific notation for double precision
    outputFile << std::setprecision(std::numeric_limits<double>::max_digits10);

    std::string line;

    // Read the header line
    if (!std::getline(inputFile, line)) {
        std::cerr << "Empty file or error reading input file: " << inputFilename << std::endl;
        return false;
    }

    // Process the header to map column names to indices
    std::istringstream headerStream(line);
    std::vector<std::string> headers;
    std::string header;
    while (std::getline(headerStream, header, ',')) {
        // Remove surrounding quotes from each header
        if (!header.empty() && header.front() == '"' && header.back() == '"') {
            header = header.substr(1, header.size() - 2);
        }
        headers.push_back(header);
    }

    // Map headers to indices
    std::unordered_map<std::string, int> headerMap;
    for (size_t i = 0; i < headers.size(); ++i) {
        headerMap[headers[i]] = static_cast<int>(i);
    }
    // std::cerr << "Header Map:\n";
    // for (const auto& [key, value] : headerMap) {
    //     std::cerr << "  " << key << " -> " << value << "\n";
    // }

    outputFile << "id,name,class,mass,pos_x,pos_y,pos_z,vel_x,vel_y,vel_z\n";

    struct ParsedRow {
        std::string name;
        std::string classType;
        std::string centralBody;
        double mass;
        OrbitalElements elements;
        bool isSatellite;
        bool isCentralBody;
    };

    std::vector<ParsedRow> parsedRows;
    parsedRows.reserve(16384);

    int bodiesRetained = 0;  // Track number of bodies retained for output
    
    while (std::getline(inputFile, line)) {
        // Check if we've reached the body limit (only applies if maxBodies > 0)
        if (maxBodies > 0 && bodiesRetained >= maxBodies) {
            break;  // Stop reading when limit is reached
        }
        std::istringstream iss(line);
        std::vector<std::string> tokens;
        std::string token;

        // Split the line into tokens
        while (std::getline(iss, token, ',')) {
            tokens.push_back(token);
        }

        int tokens_size = static_cast<int>(tokens.size());
        // Initialize essential variables
        std::string name = "";  // Default to empty string for missing names
        std::string classType = "";
        double mass = 0.0;
        double albedo = 0.0;
        double diameter = 0.0;

        // Extract `name`
        if (headerMap.count("name") && headerMap["name"] < tokens_size ) {
            name = tokens[headerMap["name"]];
        }

        // Extract and validate `class`
        if (headerMap.count("class") && headerMap["class"] < tokens_size && !tokens[headerMap["class"]].empty()) {
            classType = tokens[headerMap["class"]];
        } else {
            std::cerr << "Missing class field for row. Skipping..." << std::endl;
            continue; // Skip if `class` is missing
        }

        // Check if this class should be excluded
        bool shouldExclude = false;
        for (const auto& excludeClass : excludeClasses) {
            if (classType == excludeClass) {
                shouldExclude = true;
                break;
            }
        }
        if (shouldExclude) {
            continue; // Skip excluded classes
        }

        // Determine central body (default to Sun if absent)
        std::string centralBody = "Sun";
        if (headerMap.count("central_body") && headerMap["central_body"] < tokens_size && !tokens[headerMap["central_body"]].empty()) {
            centralBody = tokens[headerMap["central_body"]];
        }

        // Extract or approximate `mass`
        // Priority: 1) Direct mass, 2) GM (gravitational parameter), 3) diameter + density
        if (headerMap.count("mass") && headerMap["mass"] < tokens_size  && !tokens[headerMap["mass"]].empty()) {
            mass = std::stod(tokens[headerMap["mass"]]);
        } else if (headerMap.count("GM") && headerMap["GM"] < tokens_size && !tokens[headerMap["GM"]].empty()) {
            double GM = std::stod(tokens[headerMap["GM"]]); // in km³/s²
            const double G_SI = 6.67430e-20; // km³/(kg·s²)
            mass = GM / G_SI; // in kg
        }

        // Extract or approximate `albedo`
        if (headerMap.count("albedo") && headerMap["albedo"] < tokens_size  && !tokens[headerMap["albedo"]].empty()) {
            albedo = std::stod(tokens[headerMap["albedo"]]);
        } else {
            albedo = computeDefaultAlbedo(classType);
            std::cout << "Missing albedo for body: " << name
                      << ". Using deterministic default " << albedo
                      << " for class '" << classType << "'.\n";
        }

        // Extract or approximate `diameter`
        if (headerMap.count("diameter") && headerMap["diameter"] < tokens_size  && !tokens[headerMap["diameter"]].empty()) {
            diameter = std::stod(tokens[headerMap["diameter"]]); //should be in km for asteroids 
        } else if (headerMap.count("H") && headerMap["H"] < tokens_size  && !tokens[headerMap["H"]].empty()) {
            double H = std::stod(tokens[headerMap["H"]]);
            diameter = 1329 * std::pow(albedo, -0.5) * std::pow(10, -0.2 * H); // in km
            std::cout << "Missing diameter for body: " << name << ". Approximated using albedo and H-magnitude.\n";
        }

        // Filter MBA asteroids: must have diameter >= 10 km (requirement for Scenario 1 only)
        if (filterMBA && classType == "MBA") {
            if (diameter <= 0.0) {
                continue;
            }
            if (diameter < 10.0) {
                continue;
            }
        }

        // Calculate mass if still missing
        if (mass == 0.0 && diameter > 0.0) {
            double rho;
            if (albedo < 0.1) {
                rho = 1380; // C-type (Chondrite)
            } else if (albedo <= 0.2) {
                rho = 2710; // S-type (Stony)
            } else {
                rho = 5320; // M-type (Nickel-Iron)
            }
            double radius = (diameter / 2.0) * 1000.0; // km -> m
            mass = (4.0 / 3.0) * M_PI * std::pow(radius, 3) * rho;
        }
        
        if (mass == 0.0) {
            std::cerr << "Mass could not be approximated for body: " << name
                    << ". Check if diameter and other properties are valid.\n";
        }

        // Parse orbital elements
        OrbitalElements elem;
        if (headerMap.count("e") && headerMap["e"] < tokens_size  && !tokens[headerMap["e"]].empty() &&
            headerMap.count("a") && headerMap["a"] < tokens_size  && !tokens[headerMap["a"]].empty() &&
            headerMap.count("i") && headerMap["i"] < tokens_size  && !tokens[headerMap["i"]].empty() &&
            headerMap.count("om") && headerMap["om"] < tokens_size  && !tokens[headerMap["om"]].empty() &&
            headerMap.count("w") && headerMap["w"] < tokens_size  && !tokens[headerMap["w"]].empty() &&
            headerMap.count("ma") && headerMap["ma"] < tokens_size  && !tokens[headerMap["ma"]].empty() &&
            headerMap.count("epoch") && headerMap["epoch"] < tokens_size  && !tokens[headerMap["epoch"]].empty()) {
            elem.eccentricity = std::stod(tokens[headerMap["e"]]);
            elem.semiMajorAxis = std::stod(tokens[headerMap["a"]]);
            elem.inclination = std::stod(tokens[headerMap["i"]]) * M_PI / 180.0;
            elem.longOfAscNode = std::stod(tokens[headerMap["om"]]) * M_PI / 180.0;
            elem.argOfPeriapsis = std::stod(tokens[headerMap["w"]]) * M_PI / 180.0;
            elem.meanAnomaly = std::stod(tokens[headerMap["ma"]]) * M_PI / 180.0;
            elem.epoch = std::stod(tokens[headerMap["epoch"]]);
        } else {
            std::cerr << "Missing essential orbital elements for row: " << line << ". Skipping..." << std::endl;
            continue;
        }

        const double G = 1.48812e-34; // Gravitational constant in AU^3 kg^-1 day^-2
        const double mass_sun = 1.98847e30;     // Mass of the Sun in kg
        elem.mu = G * mass_sun;

        ParsedRow row;
        row.name = name;
        row.classType = classType;
        row.centralBody = centralBody;
        row.mass = mass;
        row.elements = elem;
        row.isSatellite = (classType == "SAT");
        row.isCentralBody = (classType == "PLA" || classType == "DWA");

        parsedRows.push_back(std::move(row));
        bodiesRetained++;  // Increment counter for each body retained
    }

    // Build central body state map (planets + dwarf planets) before handling satellites
    struct BodyState {
        double mass;
        double x, y, z;
        double vx, vy, vz;
    };

    std::unordered_map<std::string, BodyState> centralBodies;
    centralBodies.reserve(parsedRows.size());

    for (const auto& row : parsedRows) {
        if (!row.isCentralBody) {
            continue;
        }

        Body* body = convertKeplerToCartesian(row.elements);
        if (body == nullptr) {
            continue;
        }

        centralBodies[row.name] = BodyState{
            row.mass, body->x, body->y, body->z, body->vx, body->vy, body->vz
        };
        delete body;
    }

    // Second pass: convert rows in original order and write output
    int id = 0;
    for (const auto& row : parsedRows) {
        OrbitalElements elem = row.elements;

        if (row.isSatellite) {
            auto it = centralBodies.find(row.centralBody);
            if (it != centralBodies.end()) {
                const double G = 1.48812e-34;
                elem.mu = G * it->second.mass;
            }
        }

        Body* body = convertKeplerToCartesian(elem);
        if (body == nullptr) {
            std::cerr << "Failed to convert orbital elements for body: " << row.name << std::endl;
            continue;
        }

        if (row.isSatellite) {
            auto it = centralBodies.find(row.centralBody);
            if (it != centralBodies.end()) {
                body->x  += it->second.x;
                body->y  += it->second.y;
                body->z  += it->second.z;
                body->vx += it->second.vx;
                body->vy += it->second.vy;
                body->vz += it->second.vz;
            } else {
                std::cerr << "Warning: central body '" << row.centralBody
                          << "' not found for satellite '" << row.name << "'. Using heliocentric state." << std::endl;
            }
        }

        outputFile << id << ","
                   << row.name << ","
                   << row.classType << ","
                   << row.mass << ","
                   << body->x << ","
                   << body->y << ","
                   << body->z << ","
                   << body->vx << ","
                   << body->vy << ","
                   << body->vz << "\n";

        delete body;
        id++;
    }

    inputFile.close();
    outputFile.close();

    return true;
}


namespace {
struct PositionKey {
    long long qx;
    long long qy;
    long long qz;

    bool operator==(const PositionKey& other) const {
        return qx == other.qx && qy == other.qy && qz == other.qz;
    }
};

struct PositionKeyHasher {
    size_t operator()(const PositionKey& key) const noexcept {
        size_t h1 = std::hash<long long>{}(key.qx);
        size_t h2 = std::hash<long long>{}(key.qy);
        size_t h3 = std::hash<long long>{}(key.qz);
        return h1 ^ (h2 << 1) ^ (h3 << 2);
    }
};

inline long long quantizePosition(double value) {
    constexpr double kScale = 1e9; // Quantize to the nanometer-equivalent in AU to avoid FP noise
    return static_cast<long long>(std::llround(value * kScale));
}

bool buildPositionKey(const std::vector<std::string>& tokens, PositionKey& key) {
    if (tokens.size() <= 6) {
        return false;
    }

    try {
        double x = std::stod(tokens[4]);
        double y = std::stod(tokens[5]);
        double z = std::stod(tokens[6]);
        key.qx = quantizePosition(x);
        key.qy = quantizePosition(y);
        key.qz = quantizePosition(z);
        return true;
    } catch (const std::exception&) {
        return false;
    }
}
} // namespace

void combineCSVFiles(const std::string& inputFile1, const std::string& inputFile2, const std::string& outputFile) {
    std::ifstream file1(inputFile1);
    std::ifstream file2(inputFile2);
    std::ofstream output(outputFile);

    if (!file1.is_open() || !file2.is_open() || !output.is_open()) {
        std::cerr << "Error: Unable to open one or more files!" << std::endl;
        return;
    }

    std::unordered_set<std::string> uniqueNames; // Fallback dedup for rows without valid position
    std::unordered_set<PositionKey, PositionKeyHasher> uniquePositions;
    std::string line;
    int currentID = 0; // Continuous ID starting from 0

    // Read and write headers (assuming both files have the same headers)
    if (std::getline(file1, line)) {
        output << line << "\n"; // Write header to the output file
    } else {
        std::cerr << "Error: File 1 is empty or invalid!" << std::endl;
        return;
    }

    // Insert Sun manually at origin with reference mass and epoch
    // Sun/Sol must always be manually added at the coordinates origin
    uniqueNames.insert("Sun");
    uniquePositions.insert(PositionKey{0, 0, 0});
    output << currentID++ << ",Sun,STA,1.98847e+30,0,0,0,0,0,0\n";

    // Helper function to process a file
    auto processFile = [&](std::ifstream& file) {
        while (std::getline(file, line)) {
            std::istringstream iss(line);
            std::vector<std::string> tokens;
            std::string token;

            // Split the line into tokens
            while (std::getline(iss, token, ',')) {
                tokens.push_back(token);
            }

            if (tokens.size() > 1) { // Ensure the line has at least two columns
                std::string name = tokens[1]; // "name" is the second column

                PositionKey key{};
                bool hasPosition = buildPositionKey(tokens, key);
                bool isDuplicate = false;

                if (hasPosition) {
                    if (uniquePositions.find(key) != uniquePositions.end()) {
                        std::cerr << "Duplicate position detected for body: " << name << "\n";
                        isDuplicate = true;
                    } else {
                        uniquePositions.insert(key);
                    }
                } else if (!name.empty()) {
                    if (uniqueNames.find(name) != uniqueNames.end()) {
                        std::cerr << "Duplicate name (no position data) detected for body: " << name << "\n";
                        isDuplicate = true;
                    } else {
                        uniqueNames.insert(name);
                    }
                }

                if (!isDuplicate) {
                    tokens[0] = std::to_string(currentID++); // Update the ID column to be continuous
                    for (size_t i = 0; i < tokens.size(); ++i) {
                        output << tokens[i];
                        if (i < tokens.size() - 1) output << ","; // Add commas between tokens
                    }
                    output << "\n";
                }
            }
        }
    };

    // Process both files
    processFile(file1);
    // Skip header in File 2
    if (std::getline(file2, line)) {
        // Do nothing (skip the header)
    }
    processFile(file2);

    std::cout << "Files combined successfully into: " << outputFile << std::endl;

    file1.close();
    file2.close();
    output.close();
}