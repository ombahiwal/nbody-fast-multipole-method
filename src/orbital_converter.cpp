#include <iostream>
#include <fstream>
#include "kepler_to_cartesian.h"
#include <cxxopts.hpp>
#include <filesystem>

namespace fs = std::filesystem;

int main(int argc, char* argv[]) {
    try {
        cxxopts::Options options(argv[0], "orbital elements to Cartesian converter");
        options.add_options()
            ("p,planets", "planets and moons orbital elements file", cxxopts::value<std::string>())
            ("a,asteroids", "asteroids orbital elements file", cxxopts::value<std::string>())
            ("o,output", "output Cartesian CSV file", cxxopts::value<std::string>())
            ("filter-mba", "filter MBA asteroids with diameter < 10km (for scenario1)", cxxopts::value<bool>()->default_value("false"))
            ("max-bodies", "maximum number of bodies to convert (0 = unlimited)", cxxopts::value<int>()->default_value("0"))
            ("exclude-classes", "comma-separated list of orbit classes to exclude (e.g., TNO,CEN,AST,SAT)", cxxopts::value<std::string>()->default_value(""))
            ("h,help", "show usage");

        auto result = options.parse(argc, argv);

        if (result.count("help")) {
            std::cout << options.help() << std::endl;
            return 0;
        }

        if (!result.count("planets") || !result.count("asteroids") || !result.count("output")) {
            std::cerr << "Error: must specify --planets, --asteroids, and --output" << std::endl;
            std::cerr << "Usage: " << argv[0] << " --planets <file> --asteroids <file> --output <file>" << std::endl;
            return 1;
        }

        std::string planetsFile = result["planets"].as<std::string>();
        std::string asteroidsFile = result["asteroids"].as<std::string>();
        std::string outputFile = result["output"].as<std::string>();
        bool filterMBA = result.count("filter-mba") > 0 && result["filter-mba"].as<bool>();
        int maxBodies = result["max-bodies"].as<int>();
        
        // Parse exclude classes
        std::vector<std::string> excludeClasses;
        std::string excludeStr = result["exclude-classes"].as<std::string>();
        if (!excludeStr.empty()) {
            std::istringstream iss(excludeStr);
            std::string class_name;
            while (std::getline(iss, class_name, ',')) {
                // Trim whitespace
                class_name.erase(0, class_name.find_first_not_of(" \t"));
                class_name.erase(class_name.find_last_not_of(" \t") + 1);
                if (!class_name.empty()) {
                    excludeClasses.push_back(class_name);
                }
            }
        }

        // Step 1: Convert planets and moons (never filter MBA or exclude classes for planets/moons)
        // Planets and moons are always kept regardless of any filters
        std::string planetsCartesian = "temp_planets_cartesian.csv";
        std::cout << "Converting planets and moons from: " << planetsFile << std::endl;
        std::cout << "Note: Planets and moons are always kept (no filtering applied)" << std::endl;
        if (!convertOrbitalElementsToCSV(planetsFile, planetsCartesian, false, 0, {})) {
            std::cerr << "Failed to convert planets and moons" << std::endl;
            return 1;
        }
        std::cout << "Planets and moons converted to: " << planetsCartesian << std::endl;

        // Count planets/moons for limit calculation
        int planetCount = 0;
        if (maxBodies > 0) {
            std::ifstream countPlanets(planetsCartesian);
            if (countPlanets.is_open()) {
                std::string header;
                std::getline(countPlanets, header); // Skip header
                std::string line;
                while (std::getline(countPlanets, line)) {
                    if (!line.empty()) planetCount++;
                }
                countPlanets.close();
            }
        }

        // Step 2: Convert asteroids (apply MBA filter and default exclusions)
        std::string asteroidsCartesian = "temp_asteroids_cartesian.csv";
        std::cout << "Converting asteroids from: " << asteroidsFile << std::endl;
        std::cout << "Note: Very distant objects (TNO, CEN, AST, SAT) are excluded by default" << std::endl;
        if (filterMBA) {
            std::cout << "MBA filtering enabled: excluding asteroids with diameter < 10km" << std::endl;
        }
        int asteroidLimit = 0;
        if (maxBodies > 0) {
            asteroidLimit = maxBodies - planetCount;
            if (asteroidLimit > 0) {
                std::cout << "Maximum bodies limit: " << maxBodies << " total (planets/moons: " << planetCount << ", asteroids: " << asteroidLimit << ")" << std::endl;
            } else {
                std::cout << "Maximum bodies limit: " << maxBodies << " total (all planets/moons already included, no asteroids needed)" << std::endl;
            }
        }
        // Add default exclusions for very distant objects (always applied)
        std::vector<std::string> defaultExclusions = {"TNO", "CEN", "AST", "SAT"};
        std::vector<std::string> allExclusions = defaultExclusions;
        
        // Add user-specified exclusions (avoid duplicates)
        for (const auto& userExclude : excludeClasses) {
            bool isDuplicate = false;
            for (const auto& defaultExclude : defaultExclusions) {
                if (userExclude == defaultExclude) {
                    isDuplicate = true;
                    break;
                }
            }
            if (!isDuplicate) {
                allExclusions.push_back(userExclude);
            }
        }
        
        if (!allExclusions.empty()) {
            std::cout << "Excluding orbit classes: ";
            for (size_t i = 0; i < allExclusions.size(); ++i) {
                std::cout << allExclusions[i];
                if (i < allExclusions.size() - 1) std::cout << ", ";
            }
            std::cout << std::endl;
        }
        if (!convertOrbitalElementsToCSV(asteroidsFile, asteroidsCartesian, filterMBA, asteroidLimit, allExclusions)) {
            std::cerr << "Failed to convert asteroids" << std::endl;
            return 1;
        }
        std::cout << "Asteroids converted to: " << asteroidsCartesian << std::endl;

        // Step 3: Merge both files
        std::cout << "Merging converted files..." << std::endl;
        combineCSVFiles(planetsCartesian, asteroidsCartesian, outputFile);
        
        // Count bodies in the output file
        std::ifstream countFile(outputFile);
        if (!countFile.is_open()) {
            std::cerr << "Error: Could not open output file for counting: " << outputFile << std::endl;
            return 1;
        }
        std::string headerLine;
        std::getline(countFile, headerLine); // Skip header
        int bodyCount = 0;
        std::string line;
        while (std::getline(countFile, line)) {
            if (!line.empty()) {
                bodyCount++;
            }
        }
        countFile.close();
        
        // If output filename contains "scenario2", rename to include body count
        fs::path outputPath(outputFile);
        std::string outputStem = outputPath.stem().string();
        if (outputStem.find("scenario2") == 0) {
            // Extract base name (scenario2) and construct new filename
            std::string newFilename = "scenario2_" + std::to_string(bodyCount) + ".csv";
            fs::path newOutputPath = outputPath.parent_path() / newFilename;
            
            // Rename the file
            if (fs::exists(outputFile)) {
                fs::rename(outputFile, newOutputPath);
                outputFile = newOutputPath.string();
                std::cout << "Renamed output to: " << outputFile << std::endl;
            }
        }
        
        std::cout << "Merged output written to: " << outputFile << std::endl;
        std::cout << "Total bodies: " << bodyCount << std::endl;

        // Clean up temporary files
        if (fs::exists(planetsCartesian)) fs::remove(planetsCartesian);
        if (fs::exists(asteroidsCartesian)) fs::remove(asteroidsCartesian);

        std::cout << "Conversion complete!" << std::endl;
        return 0;

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
}
