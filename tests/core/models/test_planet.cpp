#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "core/models/planet.hpp"
#include "core/utilities/box/box_spans.hpp"

#include "gtest/gtest.h"

#include <cstddef>
#include <limits>

using namespace PHARE::core;

namespace
{
template<std::size_t dim>
using GridLayout_t = PHARE_Types<PHARE::SimOpts{dim, 1}>::Hybrid::GridLayout_t;

auto patchOf(Box<int, 2> const& box, double const dx)
{
    return GridLayout_t<2>{
        {dx, dx},
        {static_cast<std::uint32_t>(box.shape()[0]), static_cast<std::uint32_t>(box.shape()[1])},
        {box.lower[0] * dx, box.lower[1] * dx},
        box};
}

PHARE::initializer::PHAREDict declaration(double const radius)
{
    PHARE::initializer::PHAREDict simulation;
    simulation["planet"]["center"]["x"] = 3.;
    simulation["planet"]["center"]["y"] = 4.;
    simulation["planet"]["radius"]      = radius;
    return simulation;
}
} // namespace


TEST(Planet, containsItsSurface)
{
    Planet<2> const disc{{1., 2.}, 5.};
    EXPECT_TRUE(disc.contains({1., 2.}));
    EXPECT_TRUE(disc.contains({4., 6.})); // 3, 4, 5
    EXPECT_FALSE(disc.contains({4., 6.0001}));

    Planet<3> const sphere{{1., 2., 3.}, 3.};
    EXPECT_TRUE(sphere.contains({2., 4., 5.})); // 1, 2, 2
    EXPECT_FALSE(sphere.contains({2., 4., 5.0001}));
}

TEST(Planet, reachesABoxWhenItHoldsAPointOfIt)
{
    Planet<2> const planet{{5., 5.}, 1.};
    std::array const dx{0.5, 0.5};
    EXPECT_TRUE(planet.reaches(Box<int, 2>{{0, 0}, {19, 19}}, dx));   // the planet is inside
    EXPECT_TRUE(planet.reaches(Box<int, 2>{{10, 10}, {10, 10}}, dx)); // the box is inside
    EXPECT_TRUE(planet.reaches(Box<int, 2>{{0, 0}, {7, 19}}, dx));    // up to x = 4
    EXPECT_FALSE(planet.reaches(Box<int, 2>{{0, 0}, {6, 19}}, dx));   // up to x = 3.5
    // its corner (4, 4) is in the square around the disc, not in the disc
    EXPECT_FALSE(planet.reaches(Box<int, 2>{{0, 0}, {7, 7}}, dx));
}

TEST(Planet, isInTheBoxOfItsCells)
{
    Planet<2> const planet{{5., 6.2}, 1.};
    // from 4 to 6 and from 5.2 to 7.2 in cells of 0.5, and one more cell on each side
    EXPECT_EQ(planet.boxOfItsCells(std::array{0.5, 0.5}), (Box<int, 2>{{7, 9}, {13, 15}}));
}

TEST(Planet, isReadFromTheSimulationIfDeclared)
{
    EXPECT_FALSE(Planet<2>::FROM(PHARE::initializer::PHAREDict{}));

    auto const planet = Planet<2>::FROM(declaration(2.));
    ASSERT_TRUE(planet);
    EXPECT_TRUE(planet->contains({3., 6.}));
    EXPECT_FALSE(planet->contains({6., 3.}));

    EXPECT_THROW((void)Planet<2>::FROM(declaration(0.)), std::runtime_error);
    EXPECT_THROW((void)Planet<2>::FROM(declaration(std::numeric_limits<double>::quiet_NaN())),
                 std::runtime_error);
}

TEST(Planet, hasNoInteriorUnlessDeclared)
{
    EXPECT_FALSE(Planet<2>::FROM(declaration(2.))->hasInterior());

    auto simulation                            = declaration(2.);
    simulation["planet"]["mantle_resistivity"] = 5.;
    auto const allMantle                       = Planet<2>::FROM(simulation);
    EXPECT_TRUE(allMantle->hasInterior());
    EXPECT_TRUE(allMantle->isResistive());
    EXPECT_FALSE(allMantle->coreContains({3., 4.}));
    EXPECT_EQ(allMantle->resistivityAt({3., 4.}), 5.);

    simulation["planet"]["core_radius"] = 1.;
    auto const withCore                 = Planet<2>::FROM(simulation);
    EXPECT_TRUE(withCore->coreContains({3., 5.})); // on its surface
    EXPECT_FALSE(withCore->coreContains({3., 5.0001}));
    EXPECT_EQ(withCore->resistivityAt({3., 5.}), 0.);
    EXPECT_EQ(withCore->resistivityAt({3., 5.0001}), 5.);

    Planet<2> const allCore{{3., 4.}, 2., PlanetInterior{2.}};
    EXPECT_TRUE(allCore.hasInterior());
    EXPECT_FALSE(allCore.isResistive());
}

TEST(Planet, refusesAnImpossibleInterior)
{
    auto const nan = std::numeric_limits<double>::quiet_NaN();
    for (auto const& interior :
         {PlanetInterior{0., 1.}, PlanetInterior{2.1, 1.}, PlanetInterior{nan, 1.},
          PlanetInterior{1., 0.}, PlanetInterior{1., nan}, PlanetInterior{std::nullopt, -1.},
          PlanetInterior{2., 1.}})
        EXPECT_THROW((Planet<2>{{3., 4.}, 2., interior}), std::runtime_error);
}

// centre on a cell centre and radius of 2 cells: the centres of the cells (2, 0) and (0, 2) from
// it are on the surface
TEST(PlanetCells, areThoseWhoseCentreIsInThePlanet)
{
    std::optional const planet{Planet<2>{{10.5, 10.5}, 2.}};
    PlanetCells const insidePlanet{planet, patchOf({{0, 0}, {19, 19}}, 1.)};

    std::size_t nbrCells = 0;
    for_each_point(Box<int, 2>{{0, 0}, {19, 19}},
                   [&](auto const& cell) { nbrCells += insidePlanet(cell); });
    EXPECT_EQ(nbrCells, 13u); // points of the integer lattice with i^2 + j^2 <= 4

    EXPECT_TRUE(insidePlanet(Point{12, 10}));
    EXPECT_FALSE(insidePlanet(Point{12, 11}));
    EXPECT_FALSE(insidePlanet.empty());
}

TEST(PlanetCells, areTheSameForPatchesSharingACell)
{
    std::optional const planet{Planet<2>{{1.03, 0.97}, 0.41}};
    PlanetCells const left{planet, patchOf({{0, 0}, {9, 19}}, 0.1)};
    PlanetCells const right{planet, patchOf({{10, 0}, {19, 19}}, 0.1)};
    for_each_point(Box<int, 2>{{9, 0}, {10, 19}},
                   [&](auto const& cell) { EXPECT_EQ(left(cell), right(cell)); });
}

TEST(PlanetCells, areNoneOutOfReachOrWithoutPlanet)
{
    std::optional const planet{Planet<2>{{10.5, 10.5}, 2.}};
    PlanetCells const farAway{planet, patchOf({{0, 0}, {15, 15}}, 0.5)};
    EXPECT_TRUE(PlanetCells(planet, patchOf({{0, 0}, {6, 19}}, 1.)).empty());
    EXPECT_FALSE(PlanetCells(planet, patchOf({{0, 0}, {7, 19}}, 1.)).empty()); // by its ghosts
    EXPECT_TRUE(farAway.empty());
    EXPECT_FALSE(farAway(Point{10, 10}));

    PlanetCells const noPlanet{std::optional<Planet<2>>{}, patchOf({{0, 0}, {19, 19}}, 1.)};
    EXPECT_TRUE(noPlanet.empty());
    EXPECT_FALSE(noPlanet(Point{10, 10}));
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
