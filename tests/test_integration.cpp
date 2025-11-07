#include <gtest/gtest.h>
#include <vector>
#include "body.h"


void leapfrogIntegration(std::vector<Position>& positions,
                         std::vector<Velocity>& velocities,
                         const std::vector<Acceleration>& accelerations,
                         double dt);

TEST(LeapfrogIntegrationTest, ZeroAcceleration) {
    std::vector<Position> positions = {{0, 0, 0}};
    std::vector<Velocity> velocities = {{1, 2, 3}};
    std::vector<Acceleration> accelerations = {{0, 0, 0}};
    double dt = 1.0;

    leapfrogIntegration(positions, velocities, accelerations, dt);

    EXPECT_DOUBLE_EQ(positions[0].x, 1.0);
    EXPECT_DOUBLE_EQ(positions[0].y, 2.0);
    EXPECT_DOUBLE_EQ(positions[0].z, 3.0);

    EXPECT_DOUBLE_EQ(velocities[0].vx, 1.0);
    EXPECT_DOUBLE_EQ(velocities[0].vy, 2.0);
    EXPECT_DOUBLE_EQ(velocities[0].vz, 3.0);
}

TEST(LeapfrogIntegrationTest, NegativeAcceleration) {
    std::vector<Position> positions = {{0, 0, 0}};
    std::vector<Velocity> velocities = {{1, 0, 0}};
    std::vector<Acceleration> accelerations = {{-1, 0, 0}};
    double dt = 1.0;

    leapfrogIntegration(positions, velocities, accelerations, dt);

    EXPECT_DOUBLE_EQ(positions[0].x, 0.5);
    EXPECT_DOUBLE_EQ(positions[0].y, 0.0);
    EXPECT_DOUBLE_EQ(positions[0].z, 0.0);

    EXPECT_DOUBLE_EQ(velocities[0].vx, 0.5);
    EXPECT_DOUBLE_EQ(velocities[0].vy, 0.0);
    EXPECT_DOUBLE_EQ(velocities[0].vz, 0.0);
}

TEST(LeapfrogIntegrationTest, MultipleBodies) {
    std::vector<Position> positions = {{0, 0, 0}, {1, 1, 1}};
    std::vector<Velocity> velocities = {{1, 0, 0}, {0, 1, 0}};
    std::vector<Acceleration> accelerations = {{0, 1, 0}, {1, 0, 0}};
    double dt = 1.0;

    leapfrogIntegration(positions, velocities, accelerations, dt);

    EXPECT_DOUBLE_EQ(positions[0].x, 1.0);
    EXPECT_DOUBLE_EQ(positions[0].y, 0.5);
    EXPECT_DOUBLE_EQ(positions[0].z, 0.0);

    EXPECT_DOUBLE_EQ(positions[1].x, 1.5);
    EXPECT_DOUBLE_EQ(positions[1].y, 2.0);
    EXPECT_DOUBLE_EQ(positions[1].z, 1.0);

    EXPECT_DOUBLE_EQ(velocities[0].vx, 1.0);
    EXPECT_DOUBLE_EQ(velocities[0].vy, 0.5);
    EXPECT_DOUBLE_EQ(velocities[0].vz, 0.0);

    EXPECT_DOUBLE_EQ(velocities[1].vx, 0.5);
    EXPECT_DOUBLE_EQ(velocities[1].vy, 1.0);
    EXPECT_DOUBLE_EQ(velocities[1].vz, 0.0);
}

// ==================== Edge Case Tests ====================

TEST(LeapfrogIntegrationTest, EmptyVectors) {
    std::vector<Position> positions;
    std::vector<Velocity> velocities;
    std::vector<Acceleration> accelerations;
    
    // Should handle empty vectors gracefully
    leapfrogIntegration(positions, velocities, accelerations, 1.0);
    
    EXPECT_TRUE(positions.empty());
    EXPECT_TRUE(velocities.empty());
}

TEST(LeapfrogIntegrationTest, ZeroDt) {
    std::vector<Position> positions = {{1.0, 2.0, 3.0}};
    std::vector<Velocity> velocities = {{0.1, 0.2, 0.3}};
    std::vector<Acceleration> accelerations = {{0.01, 0.02, 0.03}};
    
    Position initial_pos = positions[0];
    Velocity initial_vel = velocities[0];
    
    leapfrogIntegration(positions, velocities, accelerations, 0.0);
    
    // With dt=0, positions and velocities should remain unchanged
    EXPECT_DOUBLE_EQ(positions[0].x, initial_pos.x);
    EXPECT_DOUBLE_EQ(velocities[0].vx, initial_vel.vx);
}

TEST(LeapfrogIntegrationTest, NegativeDt) {
    std::vector<Position> positions = {{1.0, 2.0, 3.0}};
    std::vector<Velocity> velocities = {{0.1, 0.2, 0.3}};
    std::vector<Acceleration> accelerations = {{0.01, 0.02, 0.03}};
    
    Position initial_pos = positions[0];
    
    leapfrogIntegration(positions, velocities, accelerations, -0.5);
    
    // Should handle negative dt (backward integration)
    EXPECT_NE(positions[0].x, initial_pos.x);
}
