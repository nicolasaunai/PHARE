// The ions a planet absorbs in one push, by the way they come into it.
//
// 2D, order 1 (particle ghost width 1), dx = 0.1. E = B = 0: straight lines. The planet is centred
// on the node (10, 10), its radius is 3.6 cells: on the rows y = 9 and y = 10 it fills the cells x
// = 7 to x = 12. The followed ions move by half a cell along x and start 0.3 cell before x = 7.

#include "inflow_updater_fixture.hpp"

#include "core/utilities/box/box_spans.hpp"

#include "gtest/gtest.h"

#include <numeric>
#include <random>

using namespace PHARE::core;
using namespace PHARE::core::inflow_test;

namespace
{
using S           = Setup2D<1>;
using Patch_t     = Patch<1>;
using Box_t       = S::Box_t;
using Particle_t  = S::Particle_t;
using Surrounding = Patch_t::Surroundings;

constexpr double dt = 0.01;
constexpr double vx = 0.5 * dx / dt;

std::optional const planet{Planet<2>{{1., 1.}, 0.36}};
auto const dict = makeDict({"protons"});

Particle_t enteringThePlanet()
{
    return {0.25, {6, 10}, {0.7, 0.5}, {vx, 1., -2.}};
}

Particle_t passingBy()
{
    return {0.5, {6, 2}, {0.7, 0.5}, {vx, 0., 0.}};
}

double totalOf(auto const& field)
{
    return std::accumulate(std::begin(field), std::end(field), 0.);
}

// nothing left of the ion: neither in the patch, nor sent to a neighbour, nor deposited
void expectNoTrace(Patch_t& patch)
{
    auto& pop = *patch.pops[0];
    EXPECT_EQ(pop.domain.size(), 0u);
    EXPECT_EQ(pop.patchGhost.size(), 0u);
    EXPECT_EQ(pop.levelGhost.size(), 0u);
    EXPECT_EQ(totalOf(*pop.density), 0.);
}

auto const& absorbedBy(Patch_t& patch)
{
    return (*std::begin(patch.ions)).absorbed();
}

void expectCounted(AbsorbedIons const& absorbed, Particle_t const& ion)
{
    double const mass = ion.weight * dx * dx;
    EXPECT_EQ(absorbed.particles, 1u);
    EXPECT_DOUBLE_EQ(absorbed.mass, mass);
    for (std::size_t i = 0; i < 3; ++i)
        EXPECT_DOUBLE_EQ(absorbed.momentum[i], mass * ion.v[i]);
    EXPECT_DOUBLE_EQ(absorbed.kineticEnergy,
                     0.5 * mass
                         * (ion.v[0] * ion.v[0] + ion.v[1] * ion.v[1] + ion.v[2] * ion.v[2]));
}

} // namespace


TEST(PlanetInTheTrialPush, takesTheDomainIonsOutOfTheMomentsWithoutCountingThem)
{
    Patch_t patch{dict, {{0, 0}, {19, 19}}, {}, {.planet = planet}};
    patch.pops[0]->domain.push_back(enteringThePlanet());
    patch.push(dt, UpdaterMode::domain_only);

    EXPECT_EQ(totalOf(*patch.pops[0]->density), 0.);
    EXPECT_EQ(patch.pops[0]->domain.size(), 1u); // the arrays stay at the time n
    EXPECT_EQ(absorbedBy(patch).particles, 0u);
}

TEST(PlanetInTheTrialPush, takesTheLevelGhostIonsOutOfTheMomentsWithoutCountingThem)
{
    // the planet starts on the first column of the refined patch
    Patch_t patch{dict, {{7, 0}, {19, 19}}, {}, {.isRootLevel = false, .planet = planet}};
    patch.pops[0]->levelGhost.push_back(enteringThePlanet());
    patch.push(dt, UpdaterMode::domain_only);

    EXPECT_EQ(totalOf(*patch.pops[0]->density), 0.);
    EXPECT_EQ(patch.pops[0]->levelGhost.size(), 1u);
    EXPECT_EQ(absorbedBy(patch).particles, 0u);
}

TEST(PlanetInTheRealPush, absorbsAndCountsADomainIon)
{
    Patch_t patch{dict, {{0, 0}, {19, 19}}, {}, {.planet = planet}};
    patch.pops[0]->domain.push_back(enteringThePlanet());
    patch.push(dt, UpdaterMode::all);

    expectNoTrace(patch);
    expectCounted(absorbedBy(patch), enteringThePlanet());
}

TEST(PlanetInTheRealPush, leavesTheOtherIonsAlone)
{
    Patch_t patch{dict, {{0, 0}, {19, 19}}, {}, {.planet = planet}};
    Patch_t free{dict, {{0, 0}, {19, 19}}};
    for (auto* p : {&patch, &free})
        p->pops[0]->domain.push_back(passingBy());
    patch.pops[0]->domain.push_back(enteringThePlanet());

    for (auto* p : {&patch, &free})
        p->push(dt, UpdaterMode::all);

    ASSERT_EQ(patch.pops[0]->domain.size(), 1u);
    EXPECT_EQ(patch.pops[0]->domain[0], free.pops[0]->domain[0]);
    for (std::size_t i = 0; i < free.pops[0]->density.size(); ++i)
        EXPECT_EQ(patch.pops[0]->density.data()[i], free.pops[0]->density.data()[i]);
}

TEST(PlanetInTheRealPush, absorbsAnIonLeavingForTheNeighbourBeforeItIsSent)
{
    Box_t const left{{0, 0}, {6, 19}}, right{{7, 0}, {19, 19}};
    Patch_t patch{dict, left, {left, right}, {.planet = planet}};
    patch.pops[0]->domain.push_back(enteringThePlanet());
    patch.push(dt, UpdaterMode::all);

    expectNoTrace(patch);
    expectCounted(absorbedBy(patch), enteringThePlanet());
}

TEST(PlanetInTheRealPush, leavesTheCountToTheCoarserLevelOutOfTheRefinedOne)
{
    Patch_t patch{dict, {{0, 0}, {6, 19}}, {}, {.isRootLevel = false, .planet = planet}};
    patch.pops[0]->domain.push_back(enteringThePlanet());
    patch.push(dt, UpdaterMode::all);

    expectNoTrace(patch);
    EXPECT_EQ(absorbedBy(patch).particles, 0u);
}

TEST(PlanetInTheRealPush, leavesTheCountToTheFinerLevelInRefinedCells)
{
    Patch_t patch{dict,
                  {{0, 0}, {19, 19}},
                  {},
                  {.planet = planet, .coveredByFinerLevel = {{{7, 10}, {8, 11}}}}};
    patch.pops[0]->domain.push_back(enteringThePlanet());
    auto nextRow     = enteringThePlanet();
    nextRow.iCell[1] = 9; // absorbed in the cell (7, 9), not refined
    patch.pops[0]->domain.push_back(nextRow);
    patch.push(dt, UpdaterMode::all);

    expectNoTrace(patch);
    expectCounted(absorbedBy(patch), nextRow);
}

TEST(PlanetInTheRealPush, countsOnceTheLevelGhostIonHeldByTwoPatches)
{
    // the ghost cell (6, 9) is shared, the ion goes into the cell (7, 9) of the lower patch
    Box_t const lower{{7, 0}, {19, 9}}, upper{{7, 10}, {19, 19}};
    Surrounding const refined{.isRootLevel = false, .planet = planet};
    Patch_t patches[]{{dict, lower, {lower, upper}, refined},
                      {dict, upper, {lower, upper}, refined}};
    auto ion     = enteringThePlanet();
    ion.iCell[1] = 9;
    for (auto& patch : patches)
    {
        patch.pops[0]->levelGhost.push_back(ion);
        patch.push(dt, UpdaterMode::all);
        expectNoTrace(patch);
    }
    expectCounted(absorbedBy(patches[0]), ion);
    EXPECT_EQ(absorbedBy(patches[1]).particles, 0u);
}

TEST(PlanetInTheRealPush, removesTheIonsOfTheGhostLayerWithoutCountingThem)
{
    // the ghost row y = 13, beyond the refined patch, crosses the planet too
    Patch_t patch{dict, {{0, 0}, {19, 12}}, {}, {.isRootLevel = false, .planet = planet}};
    Particle_t const ion{0.25, {9, 13}, {0.3, 0.5}, {vx, 0., 0.}};
    ASSERT_TRUE(PlanetCells(planet, patch.layout)(ion.iCell));
    patch.pops[0]->levelGhost.push_back(ion);
    patch.push(dt, UpdaterMode::all);

    expectNoTrace(patch);
    EXPECT_EQ(absorbedBy(patch).particles, 0u);
}

TEST(PlanetInTheRealPush, totalsAreThoseOfTheMissingIons)
{
    Patch_t patch{dict, {{0, 0}, {19, 19}}, {}, {.planet = planet}};
    PlanetCells const insidePlanet{planet, patch.layout};
    auto& domain = patch.pops[0]->domain;

    std::mt19937_64 generator{3};
    std::uniform_real_distribution<> inCell{0., 1.}, component{-8., 8.};
    AbsorbedIons total;
    auto const add = [](AbsorbedIons& sum, auto const& ions) {
        for (auto const& ion : ions)
            sum.add(ion.v, ion.weight * dx * dx);
    };
    for_each_point(Box_t{{2, 2}, {17, 17}}, [&](auto const& cell) {
        for (int i = 0; i < 20; ++i)
            if (!insidePlanet(cell))
                domain.push_back(
                    Particle_t{inCell(generator),
                               {cell[0], cell[1]},
                               {inCell(generator), inCell(generator)},
                               {component(generator), component(generator), component(generator)}});
    });
    add(total, domain);
    patch.push(dt, UpdaterMode::all);
    AbsorbedIons kept;
    add(kept, domain);

    auto const& absorbed = absorbedBy(patch);
    EXPECT_GT(absorbed.particles, 50u);
    EXPECT_EQ(absorbed.particles, total.particles - kept.particles);
    double const roundOff = 1e-13;
    EXPECT_NEAR(absorbed.mass, total.mass - kept.mass, roundOff * total.mass);
    EXPECT_NEAR(absorbed.kineticEnergy, total.kineticEnergy - kept.kineticEnergy,
                roundOff * total.kineticEnergy);
    for (std::size_t i = 0; i < 3; ++i)
        EXPECT_NEAR(absorbed.momentum[i], total.momentum[i] - kept.momentum[i],
                    roundOff * 8. * total.mass);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
