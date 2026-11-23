// Known gaps of the inflow face: these tests check the right physics and FAIL today. They run
// under the ctest label "inflow_known_gaps", apart from the tests that must pass.
// Each one prints the measured value next to the target.
//
// B7: a wind so fast that a particle crosses more than the stock in one step.
//
//     stock thickness  w dx            (w = particle ghost width: 1 cell at order 1)
//     distance in dt   |V_n| dt        here 1.5 dx
//
//         ┌── stock ──┐ face
//     ....│ 1 cell    │▶ domain
//      ↑ the particles that should come in from here (1 to 1.5 dx away) are never drawn
//
// The face then lets in at most n dx / dt per unit time (the whole stock, each step) instead of
// about n V_n: 10 instead of 15 here. The user decided (2026-11-23) on a WARNING at setup in
// python, no thicker stock: this test stays red, the warning tells the user.

#include "inflow_updater_fixture.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <iostream>

using namespace PHARE::core;
using namespace PHARE::core::inflow_test;

namespace
{
/** flux through an order-1 face whose wind crosses @p cellsPerStep cells per step */
void fastWindAtOrder1(double const cellsPerStep)
{
    using S                  = Setup2D<1>;
    double constexpr dt      = 0.01;
    double const u           = cellsPerStep * dx / dt;
    double constexpr vth     = 0.1 * dx / dt;
    std::uint32_t const ppc  = 500;
    std::size_t const nSteps = 10;

    // 40 cells along x (the particles move at most 17 cells), 24 along y, strip of 4 cells
    S::Box_t const box{{0, 0}, {39, 23}};
    World<1> world{{"protons"}, {box}};
    world.copyPush = false;
    S::Inflow_t inflow{1., {u, 0., 0.}, {vth, vth, vth}, ParticleBoundaryInfo{"protons", ppc, 7}};
    auto const& face = faces2D[0];
    auto const strip = beyond(box, face, S::ghostWidth, 10, 13);
    world.rules[0].push_back({&inflow, 0, face.location, strip});

    world.init(0.);
    for (std::size_t step = 1; step <= nSteps; ++step)
    {
        world.step(step * dt);
        auto& stock = world.patches[0]->pops[0]->levelGhost;
        stock.erase_in(beyond(box, face, 1, -1, 9));
        stock.erase_in(beyond(box, face, 1, 14, 24));
    }

    double weight = 0.;
    for (auto const& p : world.patches[0]->pops[0]->domain)
        weight += p.weight;
    double const measured = weight * (dx * dx) / (4 * dx) / (nSteps * dt);
    double const expected = FaceFlux{1., u, vth, 2. * vth * vth}.number();
    double const ceiling  = 1. * dx / dt; // the whole stock, each step

    std::cout << "[measured] B7 V_n dt = " << cellsPerStep << " dx, order 1: flux " << measured
              << ", target " << expected << " (the most a 1-cell stock can give: " << ceiling
              << ")\n";
    EXPECT_NEAR(expected, measured, 0.04 * expected)
        << "the stock is thinner than what a particle crosses in one step: the flux is too low";
}
} // namespace

TEST(InflowKnownGaps, aWindCrossing1Point2CellsPerStepComesInAtItsFullFlux)
{
    fastWindAtOrder1(1.2);
}

TEST(InflowKnownGaps, aWindCrossing1Point5CellsPerStepComesInAtItsFullFlux)
{
    fastWindAtOrder1(1.5);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
