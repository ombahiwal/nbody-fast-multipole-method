// tests/test_kepler_conversion.cpp
#include <gtest/gtest.h>
#include <cmath>
#include "kepler_to_cartesian.h"

TEST(KeplerConversionTest, CircularOrbit) {
    OrbitalElements elem;
    elem.eccentricity    = 0.0;
    elem.semiMajorAxis   = 1.0;
    elem.inclination     = 0.0;
    elem.argOfPeriapsis  = 0.0;
    elem.longOfAscNode   = 0.0;
    elem.meanAnomaly     = 0.0;
    elem.epoch           = 0.0;

    Body* b = convertKeplerToCartesian(elem);
    ASSERT_NE(b, nullptr);
    EXPECT_NEAR(b->x, 1.0, 1e-6);
    EXPECT_NEAR(b->y, 0.0, 1e-6);
    EXPECT_NEAR(b->z, 0.0, 1e-6);
    delete b;
}
