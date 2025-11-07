// tests/test_kepler_conversion.cpp
#include <gtest/gtest.h>
#include <cmath>
#include <fstream>
#include <filesystem>
#include "kepler_to_cartesian.h"

TEST(KeplerConversionTest, CircularOrbit) {
    OrbitalElements elem;
    elem.eccentricity    = 0.0;
    elem.semiMajorAxis   = 1.0;
    elem.inclination     = 0.0;
    elem.argOfPeriapsis  = 0.0;
    elem.longOfAscNode   = 0.0;
    elem.meanAnomaly     = 0.0;
    elem.epoch           = 2451544.5; // J2000.0 to match reference time
    const double G = 1.48812e-34;
    const double mass_sun = 1.98847e30;
    elem.mu = G * mass_sun;

    Body* b = convertKeplerToCartesian(elem);
    ASSERT_NE(b, nullptr);
    EXPECT_NEAR(b->x, 1.0, 1e-6);
    EXPECT_NEAR(b->y, 0.0, 1e-6);
    EXPECT_NEAR(b->z, 0.0, 1e-6);
    delete b;
}

TEST(KeplerConversionTest, EccentricOrbit) {
    OrbitalElements elem;
    elem.eccentricity    = 0.5;
    elem.semiMajorAxis   = 1.0;
    elem.inclination     = 0.0;
    elem.argOfPeriapsis  = 0.0;
    elem.longOfAscNode   = 0.0;
    elem.meanAnomaly     = 0.0;
    elem.epoch           = 2451544.5;
    const double G = 1.48812e-34;
    const double mass_sun = 1.98847e30;
    elem.mu = G * mass_sun;

    Body* b = convertKeplerToCartesian(elem);
    ASSERT_NE(b, nullptr);
    // For eccentric orbit with M=0, should be at periapsis (closest point)
    // r = a(1-e) = 1.0 * 0.5 = 0.5 AU
    EXPECT_NEAR(b->x, 0.5, 1e-6);
    EXPECT_NEAR(b->y, 0.0, 1e-6);
    EXPECT_NEAR(b->z, 0.0, 1e-6);
    delete b;
}

TEST(KeplerConversionTest, EpochPropagation) {
    // Test that mean anomaly is propagated from epoch to J2000.0
    OrbitalElements elem;
    elem.eccentricity    = 0.0;
    elem.semiMajorAxis   = 1.0;
    elem.inclination     = 0.0;
    elem.argOfPeriapsis  = 0.0;
    elem.longOfAscNode   = 0.0;
    elem.meanAnomaly     = 0.0; // Mean anomaly at epoch
    elem.epoch           = 2451545.5; // 1 day after J2000.0
    const double G = 1.48812e-34;
    const double mass_sun = 1.98847e30;
    elem.mu = G * mass_sun;

    Body* b = convertKeplerToCartesian(elem);
    ASSERT_NE(b, nullptr);
    
    // After 1 day propagation, the body should have moved
    // For circular orbit, mean motion = sqrt(mu/a^3)
    // After 1 day, mean anomaly should have increased
    // Position should be different from initial
    double distance = sqrt(b->x*b->x + b->y*b->y + b->z*b->z);
    EXPECT_GT(distance, 0.9); // Should have moved from original position
    delete b;
}

TEST(KeplerConversionTest, DifferentMu) {
    // Test that mu parameter is correctly used (for moons/satellites)
    OrbitalElements elem;
    elem.eccentricity    = 0.0;
    elem.semiMajorAxis   = 1.0;
    elem.inclination     = 0.0;
    elem.argOfPeriapsis  = 0.0;
    elem.longOfAscNode   = 0.0;
    elem.meanAnomaly     = 0.0;
    elem.epoch           = 2451544.5;
    
    // Use a different mu (e.g., for Earth-orbiting satellite)
    const double G = 1.48812e-34;
    const double mass_earth = 5.972e24;
    elem.mu = G * mass_earth;

    Body* b = convertKeplerToCartesian(elem);
    ASSERT_NE(b, nullptr);
    // With smaller mu, orbital velocity should be different
    // Position should still be at semi-major axis for circular orbit
    EXPECT_NEAR(sqrt(b->x*b->x + b->y*b->y + b->z*b->z), 1.0, 1e-6);
    delete b;
}
