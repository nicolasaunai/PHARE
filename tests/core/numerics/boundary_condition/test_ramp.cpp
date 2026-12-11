// The ramp of a driven boundary value: factor(t) = sin^2(pi t / (2 duration)) between 0 and the
// duration, 0 before, 1 after; no ramp (duration 0): 1 at every time.

#include "core/numerics/boundary_condition/ramp.hpp"

#include "gtest/gtest.h"

#include <cmath>

using namespace PHARE::core;


TEST(Ramp, risesFromZeroToOneOverItsDuration)
{
    double const duration = 2.5;
    Ramp const ramp{.duration = duration};
    EXPECT_TRUE(ramp.ramps());
    EXPECT_EQ(0., ramp.factor(-1.));
    EXPECT_EQ(0., ramp.factor(0.));
    EXPECT_NEAR(0.5, ramp.factor(0.5 * duration), 1e-15); // sin^2(pi / 4)
    EXPECT_NEAR((1. - std::sqrt(2.) / 2.) / 2., ramp.factor(0.25 * duration), 1e-15); // sin^2(pi/8)
    EXPECT_EQ(1., ramp.factor(duration));
    EXPECT_EQ(1., ramp.factor(2. * duration));
}


TEST(Ramp, isMonotonicAndStartsWithAZeroSlope)
{
    Ramp const ramp{.duration = 1.};
    double previous = 0.;
    for (int i = 1; i <= 100; ++i)
    {
        double const factor = ramp.factor(0.01 * i);
        EXPECT_GE(factor, previous) << "t = " << 0.01 * i;
        previous = factor;
    }
    // zero slope at t = 0: the first 1 % of the time gives (pi 0.01 / 2)^2 = 2.5e-4, not 1e-2
    EXPECT_LT(ramp.factor(0.01), 3e-4);
}


TEST(Ramp, withoutADurationTheFactorIsOneAtEveryTime)
{
    Ramp const none{};
    EXPECT_FALSE(none.ramps());
    for (double const time : {-1., 0., 1e-12, 3.})
        EXPECT_EQ(1., none.factor(time)) << "t = " << time;
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
