// Tests of ballisticAdvance (ballistic_advance.hpp): a particle at a known (iCell, delta, v) lands
// at the expected cell and delta. Meshsize 0.5 and dt 0.25 give a move of v / 2 cells, exact in
// binary arithmetic.

#include "core/data/particles/particle.hpp"
#include "core/numerics/boundary_condition/ballistic_advance.hpp"

#include "gtest/gtest.h"

#include <array>
#include <vector>

using namespace PHARE::core;

namespace
{
constexpr double meshSize = 0.5;
constexpr double dt       = 0.25;


Particle<1> advanced1D(int const cell, double const delta, double const velocity)
{
    std::vector<Particle<1>> particles{{1., {cell}, {delta}, {velocity, 0.1, 0.2}}};
    ballisticAdvance(particles, {meshSize}, dt);
    return particles[0];
}
} // namespace


TEST(BallisticAdvance, 1DStaysInTheCell)
{
    auto const particle = advanced1D(3, 0.25, 1.);
    EXPECT_EQ(particle.iCell[0], 3);
    EXPECT_DOUBLE_EQ(particle.delta[0], 0.75);
}


TEST(BallisticAdvance, 1DCrossesTheUpperEdge)
{
    auto const particle = advanced1D(3, 0.25, 3.); // +1.5 cells
    EXPECT_EQ(particle.iCell[0], 4);
    EXPECT_DOUBLE_EQ(particle.delta[0], 0.75);
}


TEST(BallisticAdvance, 1DCrossesTheLowerEdge)
{
    auto const particle = advanced1D(3, 0.25, -1.); // -0.5 cell
    EXPECT_EQ(particle.iCell[0], 2);
    EXPECT_DOUBLE_EQ(particle.delta[0], 0.75);
}


TEST(BallisticAdvance, 1DLandsOnAnEdgeIsInTheCellOnTheRight)
{
    auto const particle = advanced1D(3, 0.5, 1.); // +0.5 cell: position 4.0
    EXPECT_EQ(particle.iCell[0], 4);
    EXPECT_DOUBLE_EQ(particle.delta[0], 0.);
}


TEST(BallisticAdvance, 1DCrossesSeveralCellsDownward)
{
    auto const particle = advanced1D(3, 0.25, -9.); // -4.5 cells: position 3.25 - 4.5 = -1.25
    EXPECT_EQ(particle.iCell[0], -2);
    EXPECT_DOUBLE_EQ(particle.delta[0], 0.75);
}


TEST(BallisticAdvance, 1DNegativeCellIndex)
{
    auto const particle = advanced1D(-1, 0.25, -1.); // -0.5 cell
    EXPECT_EQ(particle.iCell[0], -2);
    EXPECT_DOUBLE_EQ(particle.delta[0], 0.75);
}


TEST(BallisticAdvance, 1DNegativeCellIndexMovingUp)
{
    auto const particle = advanced1D(-1, 0.75, 1.); // +0.5 cell: position -0.25 + 0.5
    EXPECT_EQ(particle.iCell[0], 0);
    EXPECT_DOUBLE_EQ(particle.delta[0], 0.25);
}


TEST(BallisticAdvance, VelocityIsUnchanged)
{
    auto const particle = advanced1D(3, 0.25, 3.);
    EXPECT_EQ(particle.v, (std::array<double, 3>{3., 0.1, 0.2}));
}


TEST(BallisticAdvance, 2DEachDirectionOnItsOwn)
{
    std::vector<Particle<2>> particles{{1., {0, 5}, {0.5, 0.5}, {1., -2., 0.7}}};
    ballisticAdvance(particles, {meshSize, meshSize}, dt);

    EXPECT_EQ(particles[0].iCell[0], 1); // 0.5 + 0.5 = 1.0
    EXPECT_DOUBLE_EQ(particles[0].delta[0], 0.);
    EXPECT_EQ(particles[0].iCell[1], 4); // 0.5 - 1.0 = -0.5
    EXPECT_DOUBLE_EQ(particles[0].delta[1], 0.5);
    EXPECT_EQ(particles[0].v, (std::array<double, 3>{1., -2., 0.7}));
}


TEST(BallisticAdvance, 2DUsesTheMeshSizeOfEachDirection)
{
    std::vector<Particle<2>> particles{{1., {0, 0}, {0., 0.}, {1., 1., 0.}}};
    ballisticAdvance(particles, {0.5, 0.125}, dt); // +0.5 cell along x, +2 cells along y

    EXPECT_EQ(particles[0].iCell[0], 0);
    EXPECT_DOUBLE_EQ(particles[0].delta[0], 0.5);
    EXPECT_EQ(particles[0].iCell[1], 2);
    EXPECT_DOUBLE_EQ(particles[0].delta[1], 0.);
}


TEST(BallisticAdvance, 3DBothDirectionsOfEachAxis)
{
    std::vector<Particle<3>> particles{
        {1., {0, 0, 0}, {0.75, 0.25, 0.25}, {1., -1., -5.}}, // +0.5, -0.5, -2.5
        {1., {-4, 2, 7}, {0.25, 0.75, 0.5}, {-1., 1., 4.}}}; // -0.5, +0.5, +2
    ballisticAdvance(particles, {meshSize, meshSize, meshSize}, dt);

    EXPECT_EQ(particles[0].iCell, (std::array<int, 3>{1, -1, -3}));
    EXPECT_DOUBLE_EQ(particles[0].delta[0], 0.25);
    EXPECT_DOUBLE_EQ(particles[0].delta[1], 0.75);
    EXPECT_DOUBLE_EQ(particles[0].delta[2], 0.75);

    EXPECT_EQ(particles[1].iCell, (std::array<int, 3>{-5, 3, 9}));
    EXPECT_DOUBLE_EQ(particles[1].delta[0], 0.75);
    EXPECT_DOUBLE_EQ(particles[1].delta[1], 0.25);
    EXPECT_DOUBLE_EQ(particles[1].delta[2], 0.5);
}


TEST(BallisticAdvance, DeltaStaysInZeroOne)
{
    // a position just below an integer must not give delta == 1
    std::vector<Particle<1>> particles{{1., {0}, {0.}, {-1e-18 * meshSize / dt, 0., 0.}}};
    ballisticAdvance(particles, {meshSize}, dt);

    EXPECT_GE(particles[0].delta[0], 0.);
    EXPECT_LT(particles[0].delta[0], 1.);
}


TEST(BallisticAdvance, ASingleParticleCanBeAdvanced)
{
    Particle<1> particle{1., {2}, {0.5}, {2., 0., 0.}}; // +1 cell
    ballisticAdvance(particle, {meshSize}, dt);

    EXPECT_EQ(particle.iCell[0], 3);
    EXPECT_DOUBLE_EQ(particle.delta[0], 0.5);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
