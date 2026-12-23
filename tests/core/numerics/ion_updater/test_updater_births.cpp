// The ions a source creates in a patch.
//
// 2D, order 1, dx = 0.1 on level 0. In a step dt a cell where the rate is S receives
// floor(lambda + U) macro-particles of weight w, lambda = S dt / w, U uniform in [0, 1[: lambda on
// average, with the variance f (1 - f), f the fractional part of lambda. All the bounds below are
// 4 standard deviations of that law.

#include "inflow_updater_fixture.hpp"

#include "core/numerics/ion_updater/ion_births.hpp"
#include "core/utilities/box/box_spans.hpp"

#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <string>
#include <tuple>
#include <vector>

using namespace PHARE::core;
using namespace PHARE::core::inflow_test;

namespace
{
using S          = Setup2D<1>;
using Patch_t    = Patch<1>;
using Box_t      = S::Box_t;
using Particle_t = S::Particle_t;
using Births_t   = IonBirths<S::Ions, S::GridLayout>;
using Rate       = std::function<double(double, double)>;

constexpr double dt     = 0.01;
constexpr double weight = 0.004;
constexpr double mass   = 4.;
constexpr double vth    = 0.3;
constexpr std::array V{1., -2., 0.5};

Box_t const wholeDomain{{0, 0}, {19, 19}};

PHARE::initializer::InitFunction<2> asInitFunction(Rate rate)
{
    return [rate](auto const& x, auto const& y) -> std::shared_ptr<Span<double>> {
        std::vector<double> rates(x.size());
        std::transform(x.begin(), x.end(), y.begin(), rates.begin(), rate);
        return std::make_shared<VectorSpan<double>>(std::move(rates));
    };
}

// lambda from 0 to 3 across the domain [0, 2] x [0, 2] on level 0. Bilinear: the sum over the cell
// centres is the integral, on any mesh
double variedRate(double const x, double const y)
{
    return 0.75 * x * y * weight / dt;
}
constexpr double integralOfVariedRate = 3. * weight / dt;

// lambda = 5 everywhere
double uniformRate(double, double)
{
    return 5. * weight / dt;
}

auto dictWith(Rate const& rate, std::vector<std::string> const& names = {"sodium"},
              std::size_t const seed = 12)
{
    auto dict = makeDict(names);
    for (std::size_t i = 0; i < names.size(); ++i)
    {
        auto& pop                                   = dict["ions"]["pop" + std::to_string(i)];
        pop["mass"]                                 = mass;
        pop["particle_initializer"]["init"]["seed"] = std::optional{seed};
        pop["source"]["rate"]                       = asInitFunction(rate);
        pop["source"]["thermal_velocity"]           = vth;
        pop["source"]["weight"]                     = weight;
        pop["source"]["velocity"]["x"]              = V[0];
        pop["source"]["velocity"]["y"]              = V[1];
        pop["source"]["velocity"]["z"]              = V[2];
    }
    return dict;
}

void createIons(Patch_t& patch, int const nbrSteps = 1, double const timeStep = dt)
{
    Births_t const births{patch.ions, patch.boxing};
    for (int step = 0; step < nbrSteps; ++step)
        births.create(patch.ions, step * timeStep, (step + 1) * timeStep);
}

auto const& createdIn(Patch_t& patch)
{
    return (*std::begin(patch.ions)).created();
}

auto sortedIons(std::vector<Patch_t*> const& patches, std::size_t const pop = 0)
{
    std::vector<Particle_t> ions;
    for (auto* patch : patches)
        ions.insert(ions.end(), patch->pops[pop]->domain.begin(), patch->pops[pop]->domain.end());
    auto const asTuple
        = [](Particle_t const& ion) { return std::tie(ion.iCell, ion.delta, ion.v); };
    std::ranges::sort(ions, {}, asTuple);
    return ions;
}

double totalOf(auto const& field)
{
    return std::accumulate(std::begin(field), std::end(field), 0.);
}

} // namespace


TEST(AnIonSource, createsTheMassOfItsRateOnEachLevel)
{
    // the same region and the same time on both levels, 1e4 cells x steps on the coarse one
    auto const dict = dictWith(variedRate);
    for (int const level : {0, 1})
    {
        int const ratio = 1 << level, nbrSteps = 25 * ratio * ratio;
        double const timeStep = dt / (ratio * ratio);
        Patch_t patch{dict,
                      {{0, 0}, {20 * ratio - 1, 20 * ratio - 1}},
                      {},
                      {.isRootLevel = level == 0, .level = level}};

        double nbrExpected = 0., variance = 0.;
        for_each_point(patch.box, [&](auto const& cell) {
            auto const centre   = patch.layout.cellCenteredCoordinates(cell);
            double const lambda = variedRate(centre[0], centre[1]) * timeStep / weight;
            double const f      = lambda - std::floor(lambda);
            nbrExpected += nbrSteps * lambda;
            variance += nbrSteps * f * (1. - f);
        });
        createIons(patch, nbrSteps, timeStep);

        auto const& created       = createdIn(patch);
        double const bound        = 4. * std::sqrt(variance);
        double const massPerIon   = mass * weight * patch.layout.cellVolume();
        double const massExpected = mass * integralOfVariedRate * nbrSteps * timeStep;
        std::cout << "BIRTHS level " << level << ": " << created.particles << " expected "
                  << nbrExpected << " +- " << bound << ", mass " << created.mass << " expected "
                  << massExpected << " +- " << bound * massPerIon << "\n";
        EXPECT_GT(nbrExpected, 40. * bound);
        EXPECT_NEAR(static_cast<double>(created.particles), nbrExpected, bound);
        EXPECT_NEAR(created.mass, massExpected, bound * massPerIon);
    }
}

TEST(AnIonSource, countsAndDepositsTheIonsItAddsToTheDomain)
{
    auto const dict = dictWith(uniformRate);
    Patch_t patch{dict, wholeDomain};
    createIons(patch, 3);

    auto const& domain = patch.pops[0]->domain;
    ASSERT_EQ(domain.size(), 5u * 400u * 3u); // lambda is whole: no luck
    EXPECT_TRUE(domain.is_consistent());

    IonTally expected;
    for (auto const& ion : domain)
    {
        EXPECT_EQ(ion.weight, weight);
        expected.add(ion.v, mass * weight * dx * dx);
    }
    auto const& created = createdIn(patch);
    EXPECT_EQ(created.particles, expected.particles);
    EXPECT_DOUBLE_EQ(created.mass, expected.mass);
    EXPECT_DOUBLE_EQ(created.kineticEnergy, expected.kineticEnergy);

    double const roundOff = 1e-11;
    EXPECT_NEAR(totalOf(patch.pops[0]->density) * mass * dx * dx, created.mass,
                roundOff * created.mass);
    for (std::size_t i = 0; i < 3; ++i)
    {
        EXPECT_DOUBLE_EQ(created.momentum[i], expected.momentum[i]);
        EXPECT_NEAR(totalOf(patch.pops[0]->flux[i]) * mass * dx * dx, created.momentum[i],
                    roundOff * created.mass);
    }
}

TEST(AnIonSource, drawsUniformPositionsAndMaxwellianVelocities)
{
    auto const dict = dictWith(uniformRate);
    Patch_t patch{dict, wholeDomain};
    createIons(patch, 10);
    auto const& domain = patch.pops[0]->domain;
    double const n     = static_cast<double>(domain.size());

    auto const meanOf = [&](auto const& valueOf) {
        return std::accumulate(domain.begin(), domain.end(), 0.,
                               [&](double sum, auto const& ion) { return sum + valueOf(ion); })
               / n;
    };
    for (std::size_t i = 0; i < 2; ++i)
    {
        // uniform: variance 1/12, fourth central moment 1/80
        EXPECT_NEAR(meanOf([&](auto& ion) { return ion.delta[i]; }), 0.5, 4 / std::sqrt(12 * n));
        EXPECT_NEAR(meanOf([&](auto& ion) { return std::pow(ion.delta[i] - 0.5, 2); }), 1. / 12,
                    4 * std::sqrt((1. / 80 - 1. / 144) / n));
    }
    for (std::size_t i = 0; i < 3; ++i)
    {
        EXPECT_NEAR(meanOf([&](auto& ion) { return ion.v[i]; }), V[i], 4 * vth / std::sqrt(n));
        EXPECT_NEAR(meanOf([&](auto& ion) { return std::pow(ion.v[i] - V[i], 2); }), vth * vth,
                    4 * vth * vth * std::sqrt(2 / n));
    }
}

TEST(AnIonSource, createsNothingInGhostCellsNorInCellsOfAnotherPatchNorInThePlanet)
{
    std::optional const planet{Planet<2>{{1., 1.}, 0.36}};
    Box_t const ofAnotherPatch{{0, 0}, {4, 19}};
    auto const dict = dictWith(uniformRate);
    Patch_t patch{dict, wholeDomain, {}, {.planet = planet, .nonOwnedBoxes = {ofAnotherPatch}}};
    createIons(patch);

    PlanetCells const insidePlanet{planet, patch.layout};
    std::size_t nbrBirthCells = 0;
    for_each_point(grow(wholeDomain, S::ghostWidth), [&](auto const& cell) {
        bool const isBirthCell
            = isIn(cell, wholeDomain) and not isIn(cell, ofAnotherPatch) and not insidePlanet(cell);
        nbrBirthCells += isBirthCell;
        EXPECT_EQ(patch.pops[0]->domain.nbr_particles_in(cell.toArray()), isBirthCell ? 5u : 0u);
    });
    EXPECT_EQ(patch.pops[0]->domain.size(), 5 * nbrBirthCells);
    EXPECT_LT(nbrBirthCells, 300u); // the planet did take some
}

TEST(AnIonSource, createsUnderAFinerLevelButLeavesTheCountToIt)
{
    Box_t const refined{{4, 4}, {9, 13}};
    auto const dict = dictWith(uniformRate);
    Patch_t patch{dict, wholeDomain, {}, {.coveredByFinerLevel = {refined}}};
    createIons(patch);

    EXPECT_EQ(patch.pops[0]->domain.size(), 5u * 400u);
    EXPECT_EQ(createdIn(patch).particles, 5u * (400u - refined.size()));
}

TEST(AnIonSource, createsTheSameIonsWhateverThePatches)
{
    auto const dict = dictWith(variedRate);
    Patch_t whole{dict, wholeDomain};
    Patch_t left{dict, {{0, 0}, {6, 19}}}, lowerRight{dict, {{7, 0}, {19, 10}}},
        upperRight{dict, {{7, 11}, {19, 19}}};
    for (auto* patch : {&whole, &left, &lowerRight, &upperRight})
        createIons(*patch, 4);

    ASSERT_GT(whole.pops[0]->domain.size(), 1000u);
    EXPECT_EQ(sortedIons({&whole}), sortedIons({&left, &lowerRight, &upperRight}));
}

TEST(AnIonSource, createsOtherIonsForEachSeedStepLevelAndPopulation)
{
    auto const dict = dictWith(uniformRate, {"sodium", "helium"});
    Patch_t patch{dict, wholeDomain}, later{dict, wholeDomain},
        finer{dict, wholeDomain, {}, {.isRootLevel = false, .level = 1}};
    auto const dictWithOtherSeed = dictWith(uniformRate, {"sodium", "helium"}, 13);
    Patch_t reseeded{dictWithOtherSeed, wholeDomain};
    Births_t{patch.ions, patch.boxing}.create(patch.ions, 0., dt);
    Births_t{reseeded.ions, reseeded.boxing}.create(reseeded.ions, 0., dt);
    Births_t{later.ions, later.boxing}.create(later.ions, dt, 2 * dt);
    Births_t{finer.ions, finer.boxing}.create(finer.ions, 0., dt);

    auto const reference       = sortedIons({&patch});
    auto const nbrInCommonWith = [&](std::vector<Particle_t> const& others) {
        return std::ranges::count_if(reference, [&](auto const& ion) {
            return std::ranges::any_of(others,
                                       [&](auto const& other) { return other.delta == ion.delta; });
        });
    };
    EXPECT_EQ(nbrInCommonWith(sortedIons({&reseeded})), 0);
    EXPECT_EQ(nbrInCommonWith(sortedIons({&later})), 0);
    EXPECT_EQ(nbrInCommonWith(sortedIons({&finer})), 0);
    EXPECT_EQ(nbrInCommonWith(sortedIons({&patch}, 1)), 0);
}

TEST(AnIonSource, withARateOf0ChangesNothing)
{
    auto const dict = dictWith([](double, double) { return 0.; });
    Patch_t patch{dict, wholeDomain};
    createIons(patch, 10);
    EXPECT_EQ(patch.pops[0]->domain.size(), 0u);
    EXPECT_EQ(createdIn(patch).particles, 0u);
    EXPECT_EQ(totalOf(patch.pops[0]->density), 0.);
}

TEST(AnIonSource, refusesAMeaninglessRateWeightOrThermalVelocityAndNoSeed)
{
    for (double const rate :
         {-1., std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()})
    {
        auto const dict = dictWith([=](double x, double) { return x > 1.9 ? rate : 1.; });
        Patch_t patch{dict, wholeDomain};
        EXPECT_THROW((Births_t{patch.ions, patch.boxing}), std::runtime_error);
    }
    for (std::string const key : {"weight", "thermal_velocity"})
    {
        auto dict                           = dictWith(uniformRate);
        dict["ions"]["pop0"]["source"][key] = -1.;
        EXPECT_THROW(S::Ions{dict["ions"]}, std::runtime_error);
    }
    auto dict                                                    = dictWith(uniformRate);
    dict["ions"]["pop0"]["particle_initializer"]["init"]["seed"] = std::optional<std::size_t>{};
    EXPECT_THROW(S::Ions{dict["ions"]}, std::runtime_error);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
