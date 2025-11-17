#include <gtest/gtest.h>

#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

namespace {

struct BodyState {
    double x{};
    double y{};
    double z{};
    double vx{};
    double vy{};
    double vz{};
};

std::unordered_map<std::string, BodyState> loadStates(const std::filesystem::path& csv_path) {
    std::unordered_map<std::string, BodyState> states;
    std::ifstream input(csv_path);
    if (!input.is_open()) {
        throw std::runtime_error("Unable to open catalog: " + csv_path.string());
    }

    std::string line;
    if (!std::getline(input, line)) {
        return states;
    }

    while (std::getline(input, line)) {
        if (line.empty()) {
            continue;
        }
        std::stringstream ss(line);
        std::string token;
        std::vector<std::string> tokens;
        while (std::getline(ss, token, ',')) {
            tokens.push_back(token);
        }
        if (tokens.size() < 10) {
            continue;
        }
        const std::string& name = tokens[1];
        BodyState state{
            std::stod(tokens[4]),
            std::stod(tokens[5]),
            std::stod(tokens[6]),
            std::stod(tokens[7]),
            std::stod(tokens[8]),
            std::stod(tokens[9])
        };
        states[name] = state;
    }
    return states;
}

}  // namespace

TEST(ScenarioCatalogValidation, MajorBodiesMatchEphemeris) {
    const std::filesystem::path csv_path =
        std::filesystem::path(TEST_PROJECT_ROOT) / "data" / "scenario1.csv";
    auto states = loadStates(csv_path);

    ASSERT_NE(states.count("Sun"), 0U);
    const auto& sun = states.at("Sun");
    EXPECT_DOUBLE_EQ(sun.x, 0.0);
    EXPECT_DOUBLE_EQ(sun.y, 0.0);
    EXPECT_DOUBLE_EQ(sun.z, 0.0);
    EXPECT_DOUBLE_EQ(sun.vx, 0.0);
    EXPECT_DOUBLE_EQ(sun.vy, 0.0);
    EXPECT_DOUBLE_EQ(sun.vz, 0.0);

    ASSERT_NE(states.count("Earth"), 0U);
    const auto& earth = states.at("Earth");
    EXPECT_NEAR(earth.x, -0.16852464838587761, 1e-9);
    EXPECT_NEAR(earth.y, 0.96878330490703057, 1e-9);
    EXPECT_NEAR(earth.z, -4.1204902784772669e-06, 1e-9);
    EXPECT_NEAR(earth.vx, -0.017233803161241911, 1e-9);
    EXPECT_NEAR(earth.vy, -0.0030076353509434078, 1e-9);

    ASSERT_NE(states.count("Jupiter"), 0U);
    const auto& jupiter = states.at("Jupiter");
    EXPECT_NEAR(jupiter.x, 4.0034604886935394, 1e-9);
    EXPECT_NEAR(jupiter.y, 2.935353187887876, 1e-9);
    EXPECT_NEAR(jupiter.z, -0.10182304439881817, 1e-9);
    EXPECT_NEAR(jupiter.vx, -0.004561543175793329, 1e-9);
    EXPECT_NEAR(jupiter.vy, 0.0064441554878494041, 1e-9);

    ASSERT_NE(states.count("Saturn"), 0U);
    const auto& saturn = states.at("Saturn");
    EXPECT_NEAR(saturn.x, 6.4085560355059279, 1e-9);
    EXPECT_NEAR(saturn.y, 6.5680427526219543, 1e-9);
    EXPECT_NEAR(saturn.z, -0.36912728806812189, 1e-9);
    EXPECT_NEAR(saturn.vx, -0.0042898984080352674, 1e-9);
    EXPECT_NEAR(saturn.vy, 0.003891408446303373, 1e-9);
}


