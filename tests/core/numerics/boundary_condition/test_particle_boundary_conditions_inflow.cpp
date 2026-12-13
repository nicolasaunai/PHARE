// Tests of the inflow particle boundary condition: the refill and deposit stages.

#include "core/data/particles/particle_array.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition_inflow.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition_none.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition_open.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition_reflective.hpp"

#include "hybrid_bc_test_fixtures.hpp"

#include "gtest/gtest.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using namespace PHARE::core;


TEST(FrontOfOwnCells, cutsAFaceBoxToThePatchAlongTheFace)
{
    Box<int, 2> const domain{{0, 0}, {9, 7}};
    // x-lower face, ghost width 1: it also covers the cells in front of the neighbours (y=-1, 8)
    Box<int, 2> const faceBox{{-1, -1}, {-1, 8}};

    EXPECT_EQ((Box<int, 2>{{-1, 0}, {-1, 7}}), frontOfOwnCells(faceBox, domain));
}

TEST(FrontOfOwnCells, keepsACornerBoxWhole)
{
    Box<int, 2> const domain{{0, 0}, {9, 7}};
    Box<int, 2> const cornerBox{{-2, -2}, {-1, -1}}; // beyond x-lower and y-lower

    EXPECT_EQ(cornerBox, frontOfOwnCells(cornerBox, domain));
}



TEST(BoxMinus, givesTheCellsOutsideTheHoleOnce)
{
    Box<int, 2> const box{{0, 0}, {9, 9}};
    Box<int, 2> const hole{{3, 4}, {5, 6}};

    auto const parts = boxMinus(box, hole);

    std::size_t cells = 0;
    for (auto const& part : parts)
    {
        cells += part.size();
        EXPECT_FALSE(part * hole); // no cell of the hole
        for (auto const& other : parts)
            if (&other != &part)
            {
                EXPECT_FALSE(part * other); // no cell twice
            }
    }
    EXPECT_EQ(box.size() - hole.size(), cells);
}

TEST(BoxMinus, keepsTheBoxWhenTheHoleIsElsewhere)
{
    Box<int, 2> const box{{0, 0}, {3, 3}};
    auto const parts = boxMinus(box, Box<int, 2>{{10, 10}, {12, 12}});
    ASSERT_EQ(1u, parts.size());
    EXPECT_EQ(box, parts[0]);
}



TEST(StrayBoxes, areTheCellsInsideInFrontOfTheNeighbours)
{
    Box<int, 2> const domain{{0, 0}, {9, 7}};

    // x-lower face, ghost width 2: x in [-2, -1], y in front of the patch and 2 cells beyond
    auto const lower = strayBoxes(Box<int, 2>{{-2, -2}, {-1, 9}}, domain);
    ASSERT_EQ(2u, lower.size());
    EXPECT_EQ((Box<int, 2>{{0, -2}, {1, -1}}), lower[0]);
    EXPECT_EQ((Box<int, 2>{{0, 8}, {1, 9}}), lower[1]);

    // x-upper face, ghost width 1
    auto const upper = strayBoxes(Box<int, 2>{{10, -1}, {10, 8}}, domain);
    ASSERT_EQ(2u, upper.size());
    EXPECT_EQ((Box<int, 2>{{9, -1}, {9, -1}}), upper[0]);
    EXPECT_EQ((Box<int, 2>{{9, 8}, {9, 8}}), upper[1]);
}

TEST(StrayBoxes, noneForACornerBox)
{
    Box<int, 2> const domain{{0, 0}, {9, 7}};
    EXPECT_TRUE(strayBoxes(Box<int, 2>{{-2, -2}, {-1, -1}}, domain).empty());
}

TEST(StrayBoxes, anEdgeBoxIn3DCanHaveStraysAlongItsLength)
{
    Box<int, 3> const domain{{0, 0, 0}, {9, 7, 5}};
    // beyond x-lower and y-lower (codim 2), along z also in front of the z-neighbours
    auto const strays = strayBoxes(Box<int, 3>{{-1, -1, -1}, {-1, -1, 6}}, domain);
    ASSERT_EQ(2u, strays.size());
    EXPECT_EQ((Box<int, 3>{{0, 0, -1}, {0, 0, -1}}), strays[0]);
    EXPECT_EQ((Box<int, 3>{{0, 0, 6}, {0, 0, 6}}), strays[1]);
}



struct InflowMoments2D : testing::Test
{
    using ParticleArrayT = ParticleArray<2>;
    using InflowT        = ParticleBoundaryConditionInflow<ParticleArrayT, Field2D, GridLayout2D>;
    using data_type      = InflowT::data_type;

    static constexpr double density = 2.;
    static constexpr std::uint32_t ppc = 50;
    static constexpr double time       = 0.37;

    GridLayout2D layout{{0.1, 0.1}, {nCellsX2D, nCellsY2D}, {0.0, 0.0}};
    Box<int, 2> const particleBox = grow(layout.AMRBox(), 1);

    // x-lower face, with the cells in front of the neighbours along y
    Box<int, 2> const ghostBox{{-1, -1}, {-1, static_cast<int>(nCellsY2D)}};

    InflowT inflow{density, {1., 0., 0.}, {.3, .3, .3}, ParticleBoundaryInfo{"protons", ppc, 42}};

    struct Moments
    {
        Moments(GridLayout2D const& layout)
            : rho{"rho", HybridQuantity::Scalar::rho, layout.allocSize(HybridQuantity::Scalar::rho)}
            , F{"F", layout, HybridQuantity::Vector::V}
        {
            rho.zero();
            for (std::size_t c = 0; c < 3; ++c)
                F[c].zero();
        }
        Grid2D rho;
        UsableTensorField<2, 1> F;
    };

    struct Arrays
    {
        Arrays(Box<int, 2> const& box)
            : domain{box}
            , patchGhost{box}
            , stock{box}
        {
        }
        ParticleArrayT domain, patchGhost, stock;
    };

    data_type dataOf(Arrays& a, Moments& m)
    {
        return data_type{a.domain, a.patchGhost, a.stock, *(&m.rho), m.F};
    }

    void apply(ParticleBoundaryStage stage, Arrays& a, Moments& m, double const t = time)
    {
        apply(inflow, stage, a, m, t);
    }

    void apply(InflowT& condition, ParticleBoundaryStage stage, Arrays& a, Moments& m,
               double const t = time)
    {
        auto data = dataOf(a, m);
        condition.apply(stage, data, BoundaryLocation::XLower, ghostBox, layout, t, /*dt=*/0.);
    }

    static void expectSameParticles(ParticleArrayT const& a, ParticleArrayT const& b)
    {
        ASSERT_EQ(a.size(), b.size());
        for (std::size_t i = 0; i < a.size(); ++i)
            EXPECT_EQ(a[i], b[i]) << "particle " << i;
    }
};


TEST_F(InflowMoments2D, predictedMomentsDepositsWhatMomentsDepositsAfterARefill)
{
    // all push: the stock is drawn at `time` (here by Init, as Refill would), then deposited
    Arrays refilled{particleBox};
    Moments fromStock{layout};
    apply(ParticleBoundaryStage::Init, refilled, fromStock);
    apply(ParticleBoundaryStage::Moments, refilled, fromStock);

    // push of copies: the real stock is empty here (it would be at the start of the step)
    Arrays notMoved{particleBox};
    Moments fromTempDraw{layout};
    apply(ParticleBoundaryStage::PredictedRefill, notMoved, fromTempDraw);
    apply(ParticleBoundaryStage::PredictedMoments, notMoved, fromTempDraw);

    EXPECT_EQ(0u, notMoved.stock.size()); // the temp stock is not put in the real one

    auto const& a = fromStock.rho;
    auto const& b = fromTempDraw.rho;
    for (std::size_t i = 0; i < a.size(); ++i)
        EXPECT_DOUBLE_EQ(a.data()[i], b.data()[i]);
    for (std::size_t c = 0; c < 3; ++c)
        for (std::size_t i = 0; i < a.size(); ++i)
            EXPECT_DOUBLE_EQ(fromStock.F[c].data()[i], fromTempDraw.F[c].data()[i]);
}


TEST_F(InflowMoments2D, depositsOnlyTheCellsInFrontOfThePatch)
{
    for (auto const stage : {ParticleBoundaryStage::Moments, ParticleBoundaryStage::PredictedMoments})
    {
        Arrays arrays{particleBox};
        Moments moments{layout};
        apply(ParticleBoundaryStage::Init, arrays, moments);
        apply(ParticleBoundaryStage::PredictedRefill, arrays, moments); // no effect on Moments
        apply(stage, arrays, moments);

        // the stock covers the whole ghost box (nCellsY2D + 2 cells)...
        EXPECT_EQ((nCellsY2D + 2) * ppc, arrays.stock.size());

        // ...but only the nCellsY2D cells in front of the patch are deposited. The weights of a
        // particle sum to 1 over the nodes, so the sum of rho is the total weight deposited.
        double total = 0.;
        for (std::size_t i = 0; i < moments.rho.size(); ++i)
            total += moments.rho.data()[i];
        EXPECT_NEAR(density * nCellsY2D, total, 1e-10);
    }
}


// Refill reuses the stock that PredictedRefill drew at the same time: it must be exactly the
// stock a Refill alone would draw (same particles, same order), so the result does not change.
TEST_F(InflowMoments2D, refillAfterPredictedRefillGivesTheStockOfARefillAlone)
{
    double const start = 0.32; // the stock of the start of the step, emptied by Refill

    InflowT alone{density, {1., 0., 0.}, {.3, .3, .3}, ParticleBoundaryInfo{"protons", ppc, 42}};
    Arrays expected{particleBox};
    Moments unused{layout};
    apply(alone, ParticleBoundaryStage::Init, expected, unused, start);
    apply(alone, ParticleBoundaryStage::Refill, expected, unused);

    Arrays reused{particleBox};
    Moments moments{layout};
    apply(ParticleBoundaryStage::Init, reused, moments, start);
    apply(ParticleBoundaryStage::PredictedRefill, reused, moments);
    EXPECT_EQ((nCellsY2D + 2) * ppc, reused.stock.size()); // the real stock is not touched
    apply(ParticleBoundaryStage::PredictedMoments, reused, moments);
    apply(ParticleBoundaryStage::Refill, reused, moments);

    EXPECT_EQ((nCellsY2D + 2) * ppc, reused.stock.size());
    expectSameParticles(expected.stock, reused.stock);
}

// A stock kept for another time is not used: Refill draws, as without PredictedRefill.
TEST_F(InflowMoments2D, refillDrawsWhenTheKeptStockIsForAnotherTime)
{
    InflowT alone{density, {1., 0., 0.}, {.3, .3, .3}, ParticleBoundaryInfo{"protons", ppc, 42}};
    Arrays expected{particleBox};
    Moments unused{layout};
    apply(alone, ParticleBoundaryStage::Refill, expected, unused);

    Arrays reused{particleBox};
    Moments moments{layout};
    apply(ParticleBoundaryStage::PredictedRefill, reused, moments, time - 0.01);
    apply(ParticleBoundaryStage::Refill, reused, moments);

    expectSameParticles(expected.stock, reused.stock);
}

// A kept stock is used once: a second Refill at the same time draws again (the same particles,
// draws are keyed), so the box still holds one stock, not two.
TEST_F(InflowMoments2D, aKeptStockIsUsedOnce)
{
    Arrays arrays{particleBox};
    Moments moments{layout};
    apply(ParticleBoundaryStage::PredictedRefill, arrays, moments);
    apply(ParticleBoundaryStage::Refill, arrays, moments);
    apply(ParticleBoundaryStage::Refill, arrays, moments);

    EXPECT_EQ((nCellsY2D + 2) * ppc, arrays.stock.size());
}

// PredictedMoments deposits the temp stock of PredictedRefill: without it (or with one of
// another time) there is nothing right to deposit, so it stops.
TEST_F(InflowMoments2D, predictedMomentsNeedsAPredictedRefillAtTheSameTime)
{
    Arrays arrays{particleBox};
    Moments moments{layout};
    EXPECT_THROW(apply(ParticleBoundaryStage::PredictedMoments, arrays, moments),
                 std::runtime_error);

    apply(ParticleBoundaryStage::PredictedRefill, arrays, moments, time - 0.01);
    EXPECT_THROW(apply(ParticleBoundaryStage::PredictedMoments, arrays, moments),
                 std::runtime_error);
}


// C1: what each stage puts where, counted.
//
//     Init             stock = cells(ghost box) x ppc particles, ppc in each cell, weight n / ppc
//     PredictedRefill  the real stock is not touched (bit for bit)
//     Refill x K       still one stock: the box never holds two
//     Moments          sum of rho = n x (cells in front of the patch), sum of F = that x V
TEST_F(InflowMoments2D, initDrawsPpcParticlesOfWeightNOverPpcInEachCellOfTheBox)
{
    Arrays arrays{particleBox};
    Moments moments{layout};
    apply(ParticleBoundaryStage::Init, arrays, moments);

    EXPECT_EQ(ghostBox.size() * ppc, arrays.stock.size());
    EXPECT_EQ(0u, arrays.domain.size());
    EXPECT_EQ(0u, arrays.patchGhost.size());

    std::map<std::array<int, 2>, std::size_t> perCell;
    for (auto const& p : arrays.stock)
    {
        EXPECT_DOUBLE_EQ(density / ppc, p.weight);
        EXPECT_TRUE(isIn(p.iCell, ghostBox));
        ++perCell[p.iCell];
    }
    EXPECT_EQ(ghostBox.size(), perCell.size());
    for (auto const& [cell, count] : perCell)
        EXPECT_EQ(ppc, count);
}

TEST_F(InflowMoments2D, predictedRefillDoesNotTouchTheRealStock)
{
    Arrays arrays{particleBox};
    Moments moments{layout};
    apply(ParticleBoundaryStage::Init, arrays, moments, time - 0.01);
    std::vector<ParticleArrayT::value_type> const before(arrays.stock.begin(), arrays.stock.end());

    apply(ParticleBoundaryStage::PredictedRefill, arrays, moments);

    ASSERT_EQ(before.size(), arrays.stock.size());
    for (std::size_t i = 0; i < before.size(); ++i)
        EXPECT_EQ(before[i], arrays.stock[i]) << "particle " << i;
    EXPECT_EQ(0u, arrays.domain.size());
}

TEST_F(InflowMoments2D, refillKeepsOneStockStepAfterStep)
{
    Arrays arrays{particleBox};
    Moments moments{layout};
    double const dt = 0.01;
    apply(ParticleBoundaryStage::Init, arrays, moments, 0.);
    for (std::size_t step = 1; step <= 10; ++step)
    {
        double const t = step * dt;
        if (step % 2) // with and without a PredictedRefill before
            apply(ParticleBoundaryStage::PredictedRefill, arrays, moments, t);
        apply(ParticleBoundaryStage::Refill, arrays, moments, t);
        EXPECT_EQ(ghostBox.size() * ppc, arrays.stock.size()) << "step " << step;
    }
}

TEST_F(InflowMoments2D, momentsDepositsTheDensityAndTheFluxOfTheWind)
{
    Arrays arrays{particleBox};
    Moments moments{layout};
    apply(ParticleBoundaryStage::Init, arrays, moments);
    apply(ParticleBoundaryStage::Moments, arrays, moments);

    // the weights of a particle sum to 1 over the nodes: the sum over the nodes is the sum over
    // the particles deposited (the cells in front of the patch only)
    auto const sum = [](auto const& field) {
        double s = 0.;
        for (std::size_t i = 0; i < field.size(); ++i)
            s += field.data()[i];
        return s;
    };
    double const cells = nCellsY2D;
    EXPECT_NEAR(density * cells, sum(moments.rho), 1e-10);

    // exact, no noise: the deposit is the sum of w v over the particles in front of the patch.
    // A particle lost, counted twice or deposited with a wrong weight shows at 1e-10.
    auto const ownBox = frontOfOwnCells(ghostBox, layout.AMRBox());
    std::array<double, 3> wv{0., 0., 0.};
    std::size_t deposited = 0;
    for (auto const& p : arrays.stock)
        if (isIn(p.iCell, ownBox))
        {
            ++deposited;
            for (std::size_t c = 0; c < 3; ++c)
                wv[c] += p.weight * p.v[c];
        }
    ASSERT_EQ(ownBox.size() * ppc, deposited);
    for (std::size_t c = 0; c < 3; ++c)
        EXPECT_NEAR(wv[c], sum(moments.F[c]), 1e-10) << "component " << c;

    // statistical: those particles are a Maxwellian of mean V = (1, 0, 0), vth = 0.3. The sum of
    // F is n cells <v>, and <v> over N = 400 particles has the noise vth / sqrt(N) = 0.015, so
    // sigma(sum F) = n cells 0.015 = 0.24. Bound: 3 sigma.
    double const sigma = density * cells * 0.3 / std::sqrt(static_cast<double>(deposited));
    EXPECT_NEAR(density * cells * 1., sum(moments.F[0]), 3. * sigma);
    EXPECT_NEAR(0., sum(moments.F[1]), 3. * sigma);
    EXPECT_NEAR(0., sum(moments.F[2]), 3. * sigma);
}


// A driven face that starts smoothly: the stock drawn at time t moves at factor(t) x V, with the
// density and the thermal velocity unchanged. It is the stock of an unramped wind of velocity
// factor(t) x V (same key, same particles), so its mean velocity is factor(t) x V.
TEST_F(InflowMoments2D, withARampTheStockOfTimeTMovesAtTheRampedVelocity)
{
    double const duration = 2.;
    std::array<double, 3> const V{1., -0.4, 0.2};
    std::array<double, 3> const vth{.3, .3, .3};
    ParticleBoundaryInfo const pop{"protons", ppc, 42};
    InflowT ramped{density, V, vth, pop, Ramp{.duration = duration}};

    struct At
    {
        double time;
        double factor; // sin^2(pi t / (2 duration)), by hand
    };
    for (auto const at : {At{0., 0.}, At{0.5 * duration, 0.5}, At{2. * duration, 1.}})
    {
        SCOPED_TRACE("t = " + std::to_string(at.time));
        std::array<double, 3> rampedV{};
        for (std::size_t c = 0; c < 3; ++c)
            rampedV[c] = Ramp{.duration = duration}.factor(at.time) * V[c];
        InflowT reference{density, rampedV, vth, pop};

        Arrays withRamp{particleBox}, withoutRamp{particleBox};
        Moments moments{layout};
        apply(ramped, ParticleBoundaryStage::Init, withRamp, moments, at.time);
        apply(reference, ParticleBoundaryStage::Init, withoutRamp, moments, at.time);
        expectSameParticles(withRamp.stock, withoutRamp.stock);

        // the mean velocity: vth / sqrt(N) of noise, N = ghost cells x ppc = 500
        std::array<double, 3> mean{0., 0., 0.};
        for (auto const& p : withRamp.stock)
            for (std::size_t c = 0; c < 3; ++c)
                mean[c] += p.v[c] / static_cast<double>(withRamp.stock.size());
        double const sigma = 0.3 / std::sqrt(static_cast<double>(withRamp.stock.size()));
        for (std::size_t c = 0; c < 3; ++c)
            EXPECT_NEAR(at.factor * V[c], mean[c], 3. * sigma) << "component " << c;
    }
}


// The stages of a step run at their own time: PredictedRefill and Refill of a step share the new
// time, so the Refill reuses the kept stock, ramped as at that time.
TEST_F(InflowMoments2D, withARampRefillGivesTheStockOfItsOwnTime)
{
    double const duration = 2.;
    double const t        = 0.3;
    InflowT ramped{density,
                   {1., 0., 0.},
                   {.3, .3, .3},
                   ParticleBoundaryInfo{"protons", ppc, 42},
                   Ramp{.duration = duration}};

    Arrays stepped{particleBox}, drawnAtT{particleBox};
    Moments moments{layout};
    apply(ramped, ParticleBoundaryStage::Init, stepped, moments, 0.);
    apply(ramped, ParticleBoundaryStage::PredictedRefill, stepped, moments, t);
    apply(ramped, ParticleBoundaryStage::Refill, stepped, moments, t);

    InflowT fresh{density,
                  {1., 0., 0.},
                  {.3, .3, .3},
                  ParticleBoundaryInfo{"protons", ppc, 42},
                  Ramp{.duration = duration}};
    apply(fresh, ParticleBoundaryStage::Init, drawnAtT, moments, t);
    expectSameParticles(stepped.stock, drawnAtT.stock);
}


// C3: the draws are keyed. Same key, same particles; change one part of the key (time,
// population, level, seed) and the particles change.
namespace
{
template<typename Layout>
std::vector<ParticleArray<2>::value_type> drawOnce(double const time, std::string const& name,
                                                   std::size_t const seed, Layout const& layout,
                                                   Box<int, 2> const& ghostBox)
{
    using InflowT = ParticleBoundaryConditionInflow<ParticleArray<2>, Field2D, GridLayout2D>;
    InflowT inflow{2., {1., 0., 0.}, {.3, .3, .3}, ParticleBoundaryInfo{name, 20, seed}};
    auto const box = grow(layout.AMRBox(), 2);
    ParticleArray<2> domain{box}, patchGhost{box}, stock{box};
    Grid2D rho{"rho", HybridQuantity::Scalar::rho, layout.allocSize(HybridQuantity::Scalar::rho)};
    UsableTensorField<2, 1> F{"F", layout, HybridQuantity::Vector::V};
    InflowT::data_type data{domain, patchGhost, stock, *(&rho), F};
    inflow.apply(ParticleBoundaryStage::Init, data, BoundaryLocation::XLower, ghostBox, layout,
                 time, /*dt=*/0.);
    return {stock.begin(), stock.end()};
}

std::size_t countSame(auto const& a, auto const& b)
{
    std::size_t same = 0;
    for (std::size_t i = 0; i < std::min(a.size(), b.size()); ++i)
        same += (a[i].delta == b[i].delta and a[i].v == b[i].v);
    return same;
}
} // namespace

// StepStart is for conditions that need the duration of the coming step before anything moves
// (the Daughton injection). None of these acts then: the step is unchanged for them.
TEST(StepStart, noExistingConditionActsThen)
{
    using ParticleArrayT = ParticleArray<2>;
    ParticleBoundaryConditionInflow<ParticleArrayT, Field2D, GridLayout2D> const inflow{
        1., {1., 0., 0.}, {.3, .3, .3}, ParticleBoundaryInfo{"protons", 10, 1}};
    ParticleBoundaryConditionOpen<ParticleArrayT, Field2D, GridLayout2D> const open;
    ParticleBoundaryConditionReflective<ParticleArrayT, Field2D, GridLayout2D> const reflective;
    ParticleBoundaryConditionNone<ParticleArrayT, Field2D, GridLayout2D> const none;

    EXPECT_FALSE(inflow.actsAt(ParticleBoundaryStage::StepStart));
    EXPECT_FALSE(open.actsAt(ParticleBoundaryStage::StepStart));
    EXPECT_FALSE(reflective.actsAt(ParticleBoundaryStage::StepStart));
    EXPECT_FALSE(none.actsAt(ParticleBoundaryStage::StepStart));

    // the inflow still acts at every other stage
    for (auto const stage : {ParticleBoundaryStage::Init, ParticleBoundaryStage::PredictedRefill,
                             ParticleBoundaryStage::PredictedMoments, ParticleBoundaryStage::Refill,
                             ParticleBoundaryStage::Moments, ParticleBoundaryStage::Leavers})
        EXPECT_TRUE(inflow.actsAt(stage));
}


TEST(InflowKeyedDraws, sameKeySameParticlesAnyOtherKeyOtherParticles)
{
    GridLayout2D const level0{{0.1, 0.1}, {nCellsX2D, nCellsY2D}, {0.0, 0.0}};
    GridLayout2D const level1{
        {0.1, 0.1}, {nCellsX2D, nCellsY2D}, {0.0, 0.0}, level0.AMRBox(), /*level*/ 1};
    Box<int, 2> const ghostBox{{-1, -1}, {-1, static_cast<int>(nCellsY2D)}};

    auto const ref = drawOnce(0.5, "protons", 42, level0, ghostBox);
    ASSERT_EQ(ghostBox.size() * 20, ref.size());

    auto const again = drawOnce(0.5, "protons", 42, level0, ghostBox);
    ASSERT_EQ(ref.size(), again.size());
    for (std::size_t i = 0; i < ref.size(); ++i)
        EXPECT_EQ(ref[i], again[i]);

    EXPECT_EQ(0u, countSame(ref, drawOnce(0.51, "protons", 42, level0, ghostBox))) << "time";
    EXPECT_EQ(0u, countSame(ref, drawOnce(0.5, "alphas", 42, level0, ghostBox))) << "population";
    EXPECT_EQ(0u, countSame(ref, drawOnce(0.5, "protons", 43, level0, ghostBox))) << "seed";
    EXPECT_EQ(0u, countSame(ref, drawOnce(0.5, "protons", 42, level1, ghostBox))) << "level";
}


// B3: the constructor refuses a wind that has no meaning. pyphare already refuses these, but a
// dict written by hand (or a future caller) reaches the C++ directly: negative weights or NaN
// velocities would then run silently.
TEST(InflowConstructor, refusesAWindWithoutMeaning)
{
    using InflowT  = ParticleBoundaryConditionInflow<ParticleArray<2>, Field2D, GridLayout2D>;
    auto const pop = ParticleBoundaryInfo{"protons", 10, 42};
    double const nan = std::numeric_limits<double>::quiet_NaN();
    double const inf = std::numeric_limits<double>::infinity();
    std::array<double, 3> const V{1., 0., 0.}, vth{.3, .3, .3};

    EXPECT_NO_THROW((InflowT{1., V, vth, pop}));
    EXPECT_NO_THROW((InflowT{1., V, {0., 0., 0.}, pop})); // a cold beam is fine

    for (double const n : {0., -1., nan, inf})
        EXPECT_THROW((InflowT{n, V, vth, pop}), std::runtime_error) << "density " << n;
    for (double const t : {-0.1, nan, inf})
        EXPECT_THROW((InflowT{1., V, {.3, t, .3}, pop}), std::runtime_error) << "vth " << t;
    for (double const v : {nan, inf})
        EXPECT_THROW((InflowT{1., {1., 0., v}, vth, pop}), std::runtime_error) << "velocity " << v;
}

TEST(InflowConstructor, theMessageNamesThePopulationAndTheValue)
{
    using InflowT = ParticleBoundaryConditionInflow<ParticleArray<2>, Field2D, GridLayout2D>;
    try
    {
        InflowT{-2., {1., 0., 0.}, {.3, .3, .3}, ParticleBoundaryInfo{"alphas", 10, 42}};
        FAIL() << "no throw";
    }
    catch (std::runtime_error const& e)
    {
        std::string const what = e.what();
        EXPECT_NE(std::string::npos, what.find("alphas")) << what;
        EXPECT_NE(std::string::npos, what.find("density")) << what;
        EXPECT_NE(std::string::npos, what.find("-2")) << what;
    }
}


// The plasma of the face may depend on the position and the time: the stock of a cell is the
// Maxwellian of the plasma at the centre of that cell, at the time of the draw.
namespace
{
using Profile2D = FaceProfile<2>;

// a user function f(x, y, t), as pyphare gives it: one value per point
Profile2D profileOf(double (*f)(double x, double y, double t))
{
    return Profile2D::fromUserFunction([f](Span<double const> const& x, Span<double const> const& y,
                                           double const t) -> std::shared_ptr<Span<double>> {
        std::vector<double> values(x.size());
        for (std::size_t point = 0; point < values.size(); ++point)
            values[point] = f(x[point], y[point], t);
        return std::make_shared<VectorSpan<double>>(std::move(values));
    });
}
} // namespace

TEST_F(InflowMoments2D, drawsInEachCellThePlasmaOfThatCellAtThatTime)
{
    // the density grows along the face, V_y with the time; cold along y: v_y is V_y exactly
    InflowT varying{
        profileOf([](double, double y, double) { return 1. + y; }),
        {Profile2D{1.}, profileOf([](double, double, double t) { return 0.5 * t; }), Profile2D{0.}},
        {Profile2D{.3}, Profile2D{0.}, Profile2D{.3}},
        ParticleBoundaryInfo{"protons", ppc, 42}};
    Arrays arrays{particleBox};
    Moments moments{layout};

    apply(varying, ParticleBoundaryStage::Init, arrays, moments, time);

    EXPECT_EQ(ghostBox.size() * ppc, arrays.stock.size());
    double const dy = 0.1;
    for (auto const& particle : arrays.stock)
    {
        double const yOfCellCentre = (particle.iCell[1] + 0.5) * dy;
        EXPECT_DOUBLE_EQ((1. + yOfCellCentre) / ppc, particle.weight);
        EXPECT_DOUBLE_EQ(0.5 * time, particle.v[1]);
    }
}

TEST_F(InflowMoments2D, functionsThatGiveTheNumbersDrawTheSameParticles)
{
    InflowT fromFunctions{
        profileOf([](double, double, double) { return density; }),
        {profileOf([](double, double, double) { return 1.; }), Profile2D{0.}, Profile2D{0.}},
        {Profile2D{.3}, profileOf([](double, double, double) { return .3; }), Profile2D{.3}},
        ParticleBoundaryInfo{"protons", ppc, 42}};
    Arrays fromNumbers{particleBox}, drawn{particleBox};
    Moments moments{layout};

    apply(inflow, ParticleBoundaryStage::Init, fromNumbers, moments);
    apply(fromFunctions, ParticleBoundaryStage::Init, drawn, moments);

    expectSameParticles(fromNumbers.stock, drawn.stock); // bit for bit
}

TEST_F(InflowMoments2D, aCellWithNoDensityDrawsNothing)
{
    // a jet through the upper part of the face: nothing below y = 0.2 (cells j < 2)
    InflowT jet{profileOf([](double, double y, double) { return y < 0.2 ? 0. : 1.; }),
                {Profile2D{1.}, Profile2D{0.}, Profile2D{0.}},
                {Profile2D{.3}, Profile2D{.3}, Profile2D{.3}},
                ParticleBoundaryInfo{"protons", ppc, 42}};
    Arrays arrays{particleBox};
    Moments moments{layout};

    apply(jet, ParticleBoundaryStage::Init, arrays, moments);

    ASSERT_FALSE(arrays.stock.size() == 0);
    for (auto const& particle : arrays.stock)
        EXPECT_GE(particle.iCell[1], 2);
}

// a number without meaning is refused by the constructor; the value of a function can only be
// refused when it is drawn
TEST_F(InflowMoments2D, refusesAFunctionThatGivesAPlasmaWithoutMeaning)
{
    std::array<Profile2D, 3> const V{Profile2D{1.}, Profile2D{0.}, Profile2D{0.}};
    std::array<Profile2D, 3> const vth{Profile2D{.3}, Profile2D{.3}, Profile2D{.3}};
    auto const pop = ParticleBoundaryInfo{"protons", ppc, 42};
    auto const nan
        = [](double, double, double) { return std::numeric_limits<double>::quiet_NaN(); };
    Arrays arrays{particleBox};
    Moments moments{layout};

    InflowT negativeDensity{profileOf([](double, double y, double) { return 0.3 - y; }), V, vth,
                            pop};
    EXPECT_THROW(apply(negativeDensity, ParticleBoundaryStage::Init, arrays, moments),
                 std::runtime_error);

    InflowT nanVelocity{Profile2D{1.}, {profileOf(nan), Profile2D{0.}, Profile2D{0.}}, vth, pop};
    EXPECT_THROW(apply(nanVelocity, ParticleBoundaryStage::Init, arrays, moments),
                 std::runtime_error);

    InflowT negativeVth{
        Profile2D{1.},
        V,
        {Profile2D{.3}, profileOf([](double, double, double) { return -0.1; }), Profile2D{.3}},
        pop};
    EXPECT_THROW(apply(negativeVth, ParticleBoundaryStage::Init, arrays, moments),
                 std::runtime_error);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
