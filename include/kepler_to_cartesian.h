/**
 * @file kepler_to_cartesian.h
 * @brief Orbital element conversion helpers.
 */
#ifndef KEPLER_TO_CARTESIAN_H
#define KEPLER_TO_CARTESIAN_H
#include <string>
#include <vector>

// Structure representing orbital elements of a celestial body
struct OrbitalElements {
    // double mass;
    double eccentricity;
    double semiMajorAxis;
    double inclination;
    double argOfPeriapsis;
    double longOfAscNode;
    double meanAnomaly;
    double epoch;
    double mu;  // Standard gravitational parameter (AU^3/day^2)
};

// structure representing a  body (using state vectors)
struct Body {
    int index;             // unique index of body 
    double mass;        // mass of the body
    double x, y, z;     // position coordinates
    double vx, vy, vz;  // velocity components
    double ax, ay, az;  // acceleration components
    std::string name;   // name of the body
};

// Read 
// Convert orbital elements to Cartesian state vectors
Body* convertKeplerToCartesian(const OrbitalElements& elem);

// Function to convert orbital elements CSV to state vector CSV
// filterMBA: if true, filter MBA asteroids with diameter < 10 km (for scenario1)
// maxBodies: maximum number of bodies to convert (0 = unlimited, only applies to asteroids file)
// excludeClasses: vector of orbit class names to exclude (e.g., {"TNO", "CEN", "AST"})
bool convertOrbitalElementsToCSV(const std::string& inputFilename, const std::string& outputFilename, bool filterMBA = false, int maxBodies = 0, const std::vector<std::string>& excludeClasses = {});

// Function to combine two CSV files into one, removing duplicates based on the "name" column
void combineCSVFiles(const std::string& inputFile1, const std::string& inputFile2, const std::string& outputFile);

#endif 
