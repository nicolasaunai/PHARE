// Tests of the Daughton open-face condition (particle_boundary_condition_daughton.hpp) on one
// patch: what each stage does to the particle arrays, the moments and the per-node state.

#include "core/data/ions/particle_initializers/maxwellian_particle_initializer.hpp"
#include "core/data/particles/particle_array.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition_daughton.hpp"

#include "hybrid_bc_test_fixtures.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using namespace PHARE::core;

namespace
{
constexpr double inf = std::numeric_limits<double>::infinity();

template<std::size_t dim>
double positionAlong(Particle<dim> const& p, std::size_t const d)
{
    return p.iCell[d] + p.delta[d];
}
} // namespace


struct DaughtonFace2D : testing::Test
{
    using ParticleArrayT = ParticleArray<2>;
    using DaughtonT      = ParticleBoundaryConditionDaughton<ParticleArrayT, Field2D, GridLayout2D>;
    using data_type      = DaughtonT::data_type;
    using Sums           = daughton::Sums;

    static constexpr double density      = 2.;
    static constexpr std::uint32_t ppc   = 100;
    static constexpr double dx           = 0.1;
    static constexpr double dt           = 0.01;
    std::array<double, 3> const velocity{0.3, 0.1, 0.};
    std::array<double, 3> const vth{1., 0.8, 0.6};

    GridLayout2D layout{{dx, dx}, {nCellsX2D, nCellsY2D}, {0.0, 0.0}};
    Box<int, 2> const particleBox = grow(layout.AMRBox(), 2);

    // x faces, with the cells in front of the neighbours along y
    Box<int, 2> const lowerGhostBox{{-1, -1}, {-1, static_cast<int>(nCellsY2D)}};
    Box<int, 2> const upperGhostBox{{static_cast<int>(nCellsX2D), -1},
                                    {static_cast<int>(nCellsX2D), static_cast<int>(nCellsY2D)}};

    DaughtonT make(DaughtonOptions const& options, std::uint32_t const particlesPerCell = ppc) const
    {
        return DaughtonT{ParticleBoundaryInfo{"protons", particlesPerCell, 7}, options};
    }

    // a face held at a known state: every face node (both x faces) set to the Maxwellian of
    // (density, velocity, vth), never updated (tau_R = +infinity)
    DaughtonT held(std::uint32_t const particlesPerCell = ppc, double const n = density) const
    {
        auto d = make({.tauR = inf}, particlesPerCell);
        for (int const i : {0, static_cast<int>(nCellsX2D)})
            for (int j = -1; j <= static_cast<int>(nCellsY2D) + 1; ++j)
                d.setNodeState({i, j}, daughton::maxwellianSums(n, velocity, vth));
        return d;
    }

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

    void apply(DaughtonT& condition, ParticleBoundaryStage const stage, Arrays& a, Moments& m,
               double const time, double const step = dt,
               BoundaryLocation const location = BoundaryLocation::XLower)
    {
        data_type data{a.domain, a.patchGhost, a.stock, *(&m.rho), m.F};
        auto const& box = location == BoundaryLocation::XLower ? lowerGhostBox : upperGhostBox;
        condition.apply(stage, data, location, box, layout, time, step);
    }

    // expected new particles per face cell and step, for the held state
    double expectedPerCell() const
    {
        double const Vt   = std::sqrt(2.) * vth[0];
        double const flux = daughton::inwardFlux(density, velocity[0], Vt);
        return daughton::expectedCount(flux, dt, dx, density / ppc);
    }
};



// ---------------------------------------------------------------- stages

TEST_F(DaughtonFace2D, actsAtTheStagesOfThePlanOnly)
{
    auto const d = make({});
    EXPECT_TRUE(d.actsAt(ParticleBoundaryStage::StepStart));
    EXPECT_TRUE(d.actsAt(ParticleBoundaryStage::PredictedMoments));
    EXPECT_TRUE(d.actsAt(ParticleBoundaryStage::Refill));
    EXPECT_TRUE(d.actsAt(ParticleBoundaryStage::Moments));
    EXPECT_TRUE(d.actsAt(ParticleBoundaryStage::Leavers));
    EXPECT_FALSE(d.actsAt(ParticleBoundaryStage::Init));
    EXPECT_FALSE(d.actsAt(ParticleBoundaryStage::PredictedRefill));
}


// ---------------------------------------------------------------- StepStart: count and entry

TEST_F(DaughtonFace2D, aHeldStateInjectsTheExactFluxOverManySteps)
{
    auto d = held();
    Arrays arrays{particleBox};
    Moments moments{layout};
    int const steps = 300;
    std::size_t total = 0;
    for (int k = 0; k < steps; ++k)
    {
        arrays.stock.clear();
        apply(d, ParticleBoundaryStage::StepStart, arrays, moments, k * dt);
        total += arrays.stock.size();
    }
    // the counter keeps the fraction: off by less than one particle per face cell
    double const expected = expectedPerCell() * nCellsY2D * steps;
    EXPECT_NEAR(expected, static_cast<double>(total), nCellsY2D) << "expected " << expected;
}

TEST_F(DaughtonFace2D, newParticlesStartOutsideAndOneStraightStepBringsThemIn)
{
    auto d = held();
    Arrays arrays{particleBox};
    Moments moments{layout};
    apply(d, ParticleBoundaryStage::StepStart, arrays, moments, 0.);
    ASSERT_GT(arrays.stock.size(), 0u);

    for (auto const& p : arrays.stock)
    {
        EXPECT_EQ(-1, p.iCell[0]); // beyond the x-lower face
        EXPECT_GT(p.v[0], 0.);     // inward
        EXPECT_DOUBLE_EQ(density / ppc, p.weight);
        double const end = positionAlong(p, 0) + p.v[0] * dt / dx;
        EXPECT_GE(end, 0.);                          // inside after the step
        EXPECT_LE(end, p.v[0] * dt / dx + 1e-12);   // at depth r v dt, r < 1
        EXPECT_TRUE(isIn(p.iCell, lowerGhostBox));
    }
}

TEST_F(DaughtonFace2D, onTheUpperFaceTheyComeInTheOtherWay)
{
    auto d = held();
    Arrays arrays{particleBox};
    Moments moments{layout};
    apply(d, ParticleBoundaryStage::StepStart, arrays, moments, 0., dt, BoundaryLocation::XUpper);
    ASSERT_GT(arrays.stock.size(), 0u);
    for (auto const& p : arrays.stock)
    {
        EXPECT_EQ(static_cast<int>(nCellsX2D), p.iCell[0]);
        EXPECT_LT(p.v[0], 0.);
        EXPECT_LT(positionAlong(p, 0) + p.v[0] * dt / dx, static_cast<double>(nCellsX2D));
    }
}

TEST_F(DaughtonFace2D, aZeroDtDrawsNothing)
{
    auto d = held();
    Arrays arrays{particleBox};
    Moments moments{layout};
    apply(d, ParticleBoundaryStage::StepStart, arrays, moments, 0., 0.);
    EXPECT_EQ(0u, arrays.stock.size());
}

TEST_F(DaughtonFace2D, theSameTimeGivesTheSameParticlesAnotherTimeOthers)
{
    auto d1 = held();
    auto d2 = held();
    Arrays a1{particleBox}, a2{particleBox}, a3{particleBox};
    Moments m{layout};
    apply(d1, ParticleBoundaryStage::StepStart, a1, m, 0.5);
    apply(d2, ParticleBoundaryStage::StepStart, a2, m, 0.5);
    ASSERT_EQ(a1.stock.size(), a2.stock.size());
    for (std::size_t i = 0; i < a1.stock.size(); ++i)
        EXPECT_EQ(a1.stock[i], a2.stock[i]);

    apply(d2, ParticleBoundaryStage::StepStart, a3, m, 0.51);
    ASSERT_GT(a3.stock.size(), 0u);
    EXPECT_NE(a1.stock[0].v, a3.stock[0].v);
}


TEST_F(DaughtonFace2D, theWeightOfANewParticleIsTheFittedDensityOverPpc)
{
    // a 4 times smaller density gives 4 times lighter particles, and about as many of them
    auto dense = held(ppc, density);
    auto light = held(ppc, density / 4.);
    Arrays a1{particleBox}, a2{particleBox};
    Moments m{layout};
    std::size_t n1 = 0, n2 = 0;
    for (int k = 0; k < 100; ++k)
    {
        a1.stock.clear();
        a2.stock.clear();
        apply(dense, ParticleBoundaryStage::StepStart, a1, m, k * dt);
        apply(light, ParticleBoundaryStage::StepStart, a2, m, k * dt);
        n1 += a1.stock.size();
        n2 += a2.stock.size();
        for (auto const& p : a2.stock)
            EXPECT_DOUBLE_EQ(density / 4. / ppc, p.weight);
    }
    ASSERT_GT(n2, 0u);
    EXPECT_NEAR(static_cast<double>(n1), static_cast<double>(n2), nCellsY2D);
}

TEST_F(DaughtonFace2D, aNodeNeverFittedInjectsNothing)
{
    // no fit (dt = 0 at StepStart): the nodes hold no state
    auto d = make({});
    Arrays arrays{particleBox};
    Moments moments{layout};
    apply(d, ParticleBoundaryStage::StepStart, arrays, moments, 0., 0.);
    apply(d, ParticleBoundaryStage::StepStart, arrays, moments, 0.1);
    EXPECT_EQ(0u, arrays.stock.size()); // empty domain: the first fit measures nothing either
}


// ---------------------------------------------------------------- Refill, Leavers: what stays

TEST_F(DaughtonFace2D, refillErasesWhatDidNotComeInLeaversHandsTheStraysOver)
{
    auto d = make({});
    Arrays arrays{particleBox};
    Moments moments{layout};
    using P = Particle<2>;
    arrays.stock.push_back(P{0.1, {-1, 3}, {0.5, 0.5}, {1., 0., 0.}}); // still beyond the face
    arrays.stock.push_back(P{0.1, {0, static_cast<int>(nCellsY2D)}, {0.5, 0.5}, {1., 1., 0.}}); // in a neighbour's cell

    apply(d, ParticleBoundaryStage::Refill, arrays, moments, 0.);
    ASSERT_EQ(1u, arrays.stock.size());
    EXPECT_EQ(static_cast<int>(nCellsY2D), arrays.stock[0].iCell[1]);

    apply(d, ParticleBoundaryStage::Leavers, arrays, moments, 0.);
    EXPECT_EQ(0u, arrays.stock.size());
    ASSERT_EQ(1u, arrays.patchGhost.size()); // the exchange gives it to the neighbour
}


// ---------------------------------------------------------------- StepStart: the fit

TEST_F(DaughtonFace2D, theFitOfAUniformMaxwellianGivesItsMoments)
{
    // no memory (tau_R = 0): the state is what it measured
    auto d = make({.tauR = 0., .spaceFilter = true});
    Arrays arrays{particleBox};
    Moments moments{layout};
    loadMaxwellianInBox(arrays.domain, layout.AMRBox(), density, velocity, vth, 2000, 11,
                        fnv1a64("protons"), 0);
    apply(d, ParticleBoundaryStage::StepStart, arrays, moments, 1.);

    for (int j = 0; j <= static_cast<int>(nCellsY2D); ++j) // the end nodes too (doubled)
    {
        auto const m = daughton::toMoments(d.nodeState({0, j}));
        EXPECT_NEAR(density, m.n, 0.05 * density) << "node " << j;
        EXPECT_NEAR(velocity[0], m.U[0], 0.05) << "node " << j;
        EXPECT_NEAR(velocity[1], m.U[1], 0.05) << "node " << j;
        for (std::size_t a = 0; a < 3; ++a)
            EXPECT_NEAR(vth[a] * vth[a], m.P[daughton::pairIndex(a, a)] / m.n,
                        0.06 * vth[a] * vth[a])
                << "node " << j << " component " << a;
        EXPECT_NEAR(0., m.P[daughton::pairIndex(0, 1)] / m.n, 0.05) << "node " << j;
    }
}

TEST_F(DaughtonFace2D, theFitOnTheUpperFaceUsesTheNodesInsideItToo)
{
    auto d = make({.tauR = 0.});
    Arrays arrays{particleBox};
    Moments moments{layout};
    loadMaxwellianInBox(arrays.domain, layout.AMRBox(), density, velocity, vth, 2000, 13,
                        fnv1a64("protons"), 0);
    apply(d, ParticleBoundaryStage::StepStart, arrays, moments, 1., dt, BoundaryLocation::XUpper);
    auto const m = daughton::toMoments(d.nodeState({static_cast<int>(nCellsX2D), 4}));
    EXPECT_NEAR(density, m.n, 0.05 * density);
    EXPECT_NEAR(velocity[0], m.U[0], 0.05);
}

TEST_F(DaughtonFace2D, theFirstFitSetsTheStateThenItRelaxesWithMemoryTauR)
{
    // first fit: the state is what it measured (empty domain: 0). Second fit, with plasma: the
    // state moves the fraction R toward the new measure
    DaughtonOptions const options{.tauR = 0.3};
    auto d = make(options);
    Arrays arrays{particleBox};
    Moments moments{layout};
    EXPECT_DOUBLE_EQ(0., d.nodeState({0, 4}).s0); // never fitted: empty

    apply(d, ParticleBoundaryStage::StepStart, arrays, moments, 1.);
    EXPECT_NEAR(0., d.nodeState({0, 4}).s0, 1e-12); // the first measure

    loadMaxwellianInBox(arrays.domain, layout.AMRBox(), density, velocity, vth, 2000, 3,
                        fnv1a64("protons"), 0);
    arrays.stock.clear();
    apply(d, ParticleBoundaryStage::StepStart, arrays, moments, 1. + dt);
    double const R = 1. - std::exp(-dt / options.tauR); // tau_R in PHARE time
    EXPECT_NEAR(R * density, d.nodeState({0, 4}).s0, 0.05 * R * density);
}

TEST_F(DaughtonFace2D, aNodeMetLaterStartsFromWhatItMeasures)
{
    // as after a regrid onto this rank: a node fitted for the first time at a later time takes
    // its measure, whatever its memory
    DaughtonOptions const options{.tauR = 0.3};
    auto d = make(options);
    Arrays arrays{particleBox};
    Moments moments{layout};
    apply(d, ParticleBoundaryStage::StepStart, arrays, moments, 1.); // x-lower nodes: 0
    loadMaxwellianInBox(arrays.domain, layout.AMRBox(), density, velocity, vth, 2000, 9,
                        fnv1a64("protons"), 0);
    arrays.stock.clear();
    apply(d, ParticleBoundaryStage::StepStart, arrays, moments, 1. + dt, dt,
          BoundaryLocation::XUpper); // x-upper nodes, met later
    EXPECT_NEAR(0., d.nodeState({0, 4}).s0, 1e-12);
    EXPECT_NEAR(density, d.nodeState({static_cast<int>(nCellsX2D), 4}).s0, 0.05 * density);
}

TEST_F(DaughtonFace2D, aNodeIsFittedOncePerTime)
{
    // two patches of this rank share a node: the second one at the same time does nothing
    DaughtonOptions const options{.tauR = 0.3};
    auto d = make(options);
    Arrays arrays{particleBox};
    Moments moments{layout};
    apply(d, ParticleBoundaryStage::StepStart, arrays, moments, 1.); // first measure: 0
    loadMaxwellianInBox(arrays.domain, layout.AMRBox(), density, velocity, vth, 2000, 5,
                        fnv1a64("protons"), 0);
    arrays.stock.clear();
    apply(d, ParticleBoundaryStage::StepStart, arrays, moments, 1.); // same time: no update
    EXPECT_NEAR(0., d.nodeState({0, 4}).s0, 1e-12);
    arrays.stock.clear();
    apply(d, ParticleBoundaryStage::StepStart, arrays, moments, 1. + dt);
    double const R = 1. - std::exp(-dt / options.tauR);
    EXPECT_NEAR(R * density, d.nodeState({0, 4}).s0, 0.05 * R * density);
}

TEST_F(DaughtonFace2D, leaversDoesNotFit)
{
    // the fit is at StepStart, after the exchange; Leavers only hands the strays over
    auto d = make({.tauR = 0.});
    Arrays arrays{particleBox};
    Moments moments{layout};
    loadMaxwellianInBox(arrays.domain, layout.AMRBox(), density, velocity, vth, 200, 4,
                        fnv1a64("protons"), 0);
    apply(d, ParticleBoundaryStage::Leavers, arrays, moments, 1.);
    EXPECT_DOUBLE_EQ(0., d.nodeState({0, 4}).s0); // still never fitted
}


// ---------------------------------------------------------------- the ghost layer

TEST_F(DaughtonFace2D, theGhostLayerDepositsTheFitDensityInFrontOfTheOwnCells)
{
    // ppc particles of weight n / ppc per ghost cell: the deposit adds n per ghost cell (the
    // order-1 weights of a particle add up to 1), over the own cells only
    auto d = held(1000);
    Arrays arrays{particleBox};
    Moments moments{layout};
    apply(d, ParticleBoundaryStage::Moments, arrays, moments, 0.);

    double rho = 0., Fx = 0.;
    for (std::size_t i = 0; i < moments.rho.size(); ++i)
    {
        rho += moments.rho.data()[i];
        Fx += moments.F[0].data()[i];
    }
    EXPECT_NEAR(density * nCellsY2D, rho, 1e-9);
    EXPECT_NEAR(density * velocity[0] * nCellsY2D, Fx, 0.05 * density * nCellsY2D);
    EXPECT_EQ(0u, arrays.stock.size()); // deposit only, never kept
}

TEST_F(DaughtonFace2D, predictedMomentsDepositsWhatMomentsDeposits)
{
    auto d = held();
    Arrays arrays{particleBox};
    Moments m1{layout}, m2{layout};
    apply(d, ParticleBoundaryStage::PredictedMoments, arrays, m1, 0.3);
    apply(d, ParticleBoundaryStage::Moments, arrays, m2, 0.3);
    for (std::size_t i = 0; i < m1.rho.size(); ++i)
        EXPECT_EQ(m1.rho.data()[i], m2.rho.data()[i]);
}


// ---------------------------------------------------------------- what the user gives

TEST_F(DaughtonFace2D, refusesOptionsWithoutMeaning)
{
    auto const build = [&](DaughtonOptions o, std::uint32_t p) {
        return DaughtonT{ParticleBoundaryInfo{"protons", p, 1}, o};
    };
    EXPECT_THROW(build({.tauR = -1.}, ppc), std::runtime_error);
    EXPECT_THROW(build({.tauR = NAN}, ppc), std::runtime_error);
    EXPECT_THROW(build({}, 0), std::runtime_error);
    EXPECT_NO_THROW(build({.tauR = 0.}, ppc));  // no time filter
    EXPECT_NO_THROW(build({.tauR = inf}, ppc)); // held (tests)
    EXPECT_DOUBLE_EQ(0., make({}).options().tauR); // default: no time filter
    EXPECT_FALSE(make({}).options().spaceFilter);  // default: no space filter
}


// ---------------------------------------------------------------- the sum fields (D8)

struct SumFields
{
    SumFields(GridLayout2D const& layout)
    {
        for (std::size_t k = 0; k < daughton::nbrSums; ++k)
        {
            grids.emplace_back("sum" + std::to_string(k), HybridQuantity::Scalar::rho,
                               layout.allocSize(HybridQuantity::Scalar::rho), 0.);
        }
        for (std::size_t k = 0; k < daughton::nbrSums; ++k)
            ptrs[k] = &grids[k];
    }
    std::vector<Grid2D> grids;
    std::array<Field2D*, daughton::nbrSums> ptrs{};
};

TEST_F(DaughtonFace2D, depositSumsPutsEachParticleOnItsFourNodesWithTheOrder1Hat)
{
    SumFields f{layout};
    ParticleArrayT particles{particleBox};
    particles.push_back(Particle<2>{0.5, {2, 3}, {0.25, 0.5}, {2., -1., 3.}});
    daughton::depositSums(particles, f.ptrs, layout, [](auto const&) { return true; });

    // node (2, 3): (1 - 0.25)(1 - 0.5) = 0.375 of the weight; node (3, 4): 0.25 * 0.5
    auto const s = daughton::readSums(f.ptrs, layout, {2, 3});
    EXPECT_DOUBLE_EQ(0.375 * 0.5, s.s0);
    EXPECT_DOUBLE_EQ(0.375 * 0.5 * 2., s.s1[0]);
    EXPECT_DOUBLE_EQ(0.375 * 0.5 * -1. * 3., s.s2[daughton::pairIndex(1, 2)]);
    EXPECT_DOUBLE_EQ(0.125 * 0.5, daughton::readSums(f.ptrs, layout, {3, 4}).s0);

    double total = 0.;
    for (std::size_t i = 0; i < f.grids[0].size(); ++i)
        total += f.grids[0].data()[i];
    EXPECT_DOUBLE_EQ(0.5, total); // the hat weights add up to 1
}

TEST_F(DaughtonFace2D, theFitFromTheSumFieldsAgreesWithTheFitFromTheParticlesOnAPhysicalFace)
{
    // no neighbour along the face (the ghost box stops at the patch): the end nodes are half
    // covered in both paths (doubled), and box9 clamps there. The sum fields get the ghost layer
    // at Moments (drawn from the start-up fit) where the particle path doubles the face node's
    // inner half: the same plasma, up to the noise of the draws
    Box<int, 2> const noOverhang{{-1, 0}, {-1, static_cast<int>(nCellsY2D) - 1}};
    for (bool const spaceFilter : {true, false})
    {
    SCOPED_TRACE("spaceFilter " + std::to_string(spaceFilter));
    DaughtonOptions const options{.tauR = 0., .spaceFilter = spaceFilter};
    auto fromParticles = make(options);
    auto fromFields    = make(options);

    Arrays a1{particleBox}, a2{particleBox};
    Moments m{layout};
    loadMaxwellianInBox(a1.domain, layout.AMRBox(), density, velocity, vth, 200, 5,
                        fnv1a64("protons"), 0);
    a2.domain = a1.domain;
    SumFields f{layout};
    daughton::depositSums(a2.domain, f.ptrs, layout, [](auto const&) { return true; });

    data_type d1{a1.domain, a1.patchGhost, a1.stock, *(&m.rho), m.F};
    data_type d2{a2.domain, a2.patchGhost, a2.stock, *(&m.rho), m.F, f.ptrs};
    fromParticles.apply(ParticleBoundaryStage::StepStart, d1, BoundaryLocation::XLower, noOverhang,
                        layout, 1., dt);
    fromFields.apply(ParticleBoundaryStage::Moments, d2, BoundaryLocation::XLower, noOverhang,
                     layout, 1., dt);
    fromFields.apply(ParticleBoundaryStage::StepStart, d2, BoundaryLocation::XLower, noOverhang,
                     layout, 1., dt);
    for (int j = 0; j <= static_cast<int>(nCellsY2D); ++j)
    {
        auto const p = daughton::toMoments(fromParticles.nodeState({0, j}));
        auto const q = daughton::toMoments(fromFields.nodeState({0, j}));
        EXPECT_NEAR(p.n, q.n, 0.06 * density) << "node " << j;
        EXPECT_NEAR(p.U[0], q.U[0], 0.06) << "node " << j;
        EXPECT_NEAR(p.P[daughton::pairIndex(1, 1)] / p.n, q.P[daughton::pairIndex(1, 1)] / q.n,
                    0.08 * vth[1] * vth[1])
            << "node " << j;
    }
    }
}

TEST_F(DaughtonFace2D, withANeighbourTheFieldsAreTrustedAtTheEndNodes)
{
    // ghost box reaching beyond the patch along the face: a neighbour (or a periodic image) is
    // there, and the border sums completed the end node. Here only this patch deposited: the end
    // node holds half the plasma, and the fit takes it as it is (no doubling)
    DaughtonOptions const options{.tauR = 0.};
    auto d = make(options);
    Arrays a{particleBox};
    Moments m{layout};
    loadMaxwellianInBox(a.domain, layout.AMRBox(), density, velocity, vth, 400, 7,
                        fnv1a64("protons"), 0);
    SumFields f{layout};
    daughton::depositSums(a.domain, f.ptrs, layout, [](auto const&) { return true; });
    data_type data{a.domain, a.patchGhost, a.stock, *(&m.rho), m.F, f.ptrs};
    d.apply(ParticleBoundaryStage::Moments, data, BoundaryLocation::XLower, lowerGhostBox, layout,
            1., dt); // start-up: state from the particles, ghost layer into the sums
    d.apply(ParticleBoundaryStage::StepStart, data, BoundaryLocation::XLower, lowerGhostBox, layout,
            1., dt);
    EXPECT_NEAR(density, d.nodeState({0, 4}).s0, 0.05 * density);  // inside: complete
    // end node: node -1 got nothing, node 0 half, node 1 all: box9 = 1/4 0 + 1/2 1/2 + 1/4 1
    EXPECT_NEAR(0.5 * density, d.nodeState({0, 0}).s0, 0.05 * density);
}


// ---------------------------------------------------------------- decision B (2026-12-02)

TEST_F(DaughtonFace2D, theFitReadsTheFaceNodeAndTheNextOne)
{
    // plasma in the first cell column only: the face node sees it with the inner half of its hat
    // (1/2 n, doubled: n) and node 1 with the other half (1/2 n): 3/4 n + 1/4 n/2 = 0.875 n. The
    // fit on nodes 1 and 2 (before decision B) gave 3/4 n/2 = 0.375 n
    auto d = make({.tauR = 0., .spaceFilter = true});
    Arrays arrays{particleBox};
    Moments moments{layout};
    Box<int, 2> const firstColumn{{0, 0}, {0, static_cast<int>(nCellsY2D) - 1}};
    loadMaxwellianInBox(arrays.domain, firstColumn, density, velocity, vth, 4000, 21,
                        fnv1a64("protons"), 0);
    apply(d, ParticleBoundaryStage::StepStart, arrays, moments, 1.);
    EXPECT_NEAR(0.875 * density, d.nodeState({0, 4}).s0, 0.03 * density);
}

TEST_F(DaughtonFace2D, withoutSpaceFilterEachFaceNodeKeepsItsOwnSums)
{
    // plasma in the first cell column, rows 0..3 only: with no filter node 4 (row 4 lower edge)
    // sees the half of row 3 only along y and the face node only (inner half doubled) along x:
    // n/2. box9 mixes in node 1 (n/4) and the neighbours along y
    Box<int, 2> const corner{{0, 0}, {0, 3}};
    auto d = make({.tauR = 0., .spaceFilter = false});
    Arrays arrays{particleBox};
    Moments moments{layout};
    loadMaxwellianInBox(arrays.domain, corner, density, velocity, vth, 4000, 21,
                        fnv1a64("protons"), 0);
    apply(d, ParticleBoundaryStage::StepStart, arrays, moments, 1.);
    EXPECT_NEAR(0.5 * density, d.nodeState({0, 4}).s0, 0.03 * density);
    EXPECT_NEAR(density, d.nodeState({0, 2}).s0, 0.05 * density);
    EXPECT_NEAR(0., d.nodeState({0, 5}).s0, 1e-12); // box9 along y would give it n/8
}

TEST_F(DaughtonFace2D, theGhostLayerGoesIntoTheSumsAtMomentsOnly)
{
    // the held state, an empty domain: the ghost layer (cell -1) gives the outer half of the face
    // node's hat, 1/2 n, and nothing at node 1; PredictedMoments does not touch the sums (they are
    // zeroed and filled at Moments only)
    auto d = held(1000);
    Arrays a{particleBox};
    Moments m{layout};
    SumFields f{layout};
    data_type data{a.domain, a.patchGhost, a.stock, *(&m.rho), m.F, f.ptrs};
    d.apply(ParticleBoundaryStage::PredictedMoments, data, BoundaryLocation::XLower, lowerGhostBox,
            layout, 0.5, dt);
    EXPECT_EQ(0., daughton::readSums(f.ptrs, layout, {0, 4}).s0);
    d.apply(ParticleBoundaryStage::Moments, data, BoundaryLocation::XLower, lowerGhostBox, layout,
            0.5, dt);
    EXPECT_NEAR(0.5 * density, daughton::readSums(f.ptrs, layout, {0, 4}).s0, 0.05 * density);
    EXPECT_NEAR(0.5 * density * velocity[0], daughton::readSums(f.ptrs, layout, {0, 4}).s1[0],
                0.05 * density);
    EXPECT_EQ(0., daughton::readSums(f.ptrs, layout, {1, 4}).s0);
}

TEST_F(DaughtonFace2D, aUniformPlasmaStaysUniformWithTheGhostLayerInTheFaceNode)
{
    // as a run: start-up Moments (fit from the particles, ghost layer into the sums), then each
    // step a StepStart fit from the sums and a Moments. The face node is full every time (without
    // the ghost layer the fit would give 3/4 1/2 + 1/4 = 0.625 of the density)
    auto d = make({.tauR = 0., .spaceFilter = true});
    Arrays a{particleBox};
    Moments m{layout};
    SumFields f{layout};
    loadMaxwellianInBox(a.domain, layout.AMRBox(), density, velocity, vth, 1000, 17,
                        fnv1a64("protons"), 0);
    data_type data{a.domain, a.patchGhost, a.stock, *(&m.rho), m.F, f.ptrs};

    for (int k = 0; k < 2; ++k)
    {
        double const t = 1. + k * dt;
        for (auto& g : f.grids)
            g.zero();
        daughton::depositSums(a.domain, f.ptrs, layout, [](auto const&) { return true; });
        d.apply(ParticleBoundaryStage::Moments, data, BoundaryLocation::XLower, lowerGhostBox,
                layout, t, dt);
        a.stock.clear();
        d.apply(ParticleBoundaryStage::StepStart, data, BoundaryLocation::XLower, lowerGhostBox,
                layout, t, dt);
        EXPECT_NEAR(density, d.nodeState({0, 4}).s0, 0.05 * density) << "step " << k;
        EXPECT_NEAR(velocity[0], daughton::toMoments(d.nodeState({0, 4})).U[0], 0.05)
            << "step " << k;
    }
}

TEST_F(DaughtonFace2D, theStartUpMomentsFitsTheFaceFromTheParticlesBeforeTheGhostLayer)
{
    // no fit yet: Moments first gives the face nodes the state of the domain particles, so the
    // ghost layer completes the face node (n per ghost cell, as for a held state)
    auto d = make({}, 1000);
    Arrays a{particleBox};
    Moments m{layout};
    loadMaxwellianInBox(a.domain, layout.AMRBox(), density, velocity, vth, 1000, 23,
                        fnv1a64("protons"), 0);
    apply(d, ParticleBoundaryStage::Moments, a, m, 0.);
    EXPECT_NEAR(density, d.nodeState({0, 4}).s0, 0.05 * density);
    double rho = 0.;
    for (std::size_t i = 0; i < m.rho.size(); ++i)
        rho += m.rho.data()[i];
    EXPECT_NEAR(density * nCellsY2D, rho, 0.05 * density * nCellsY2D);
}

TEST_F(DaughtonFace2D, momentsKeepsAnExistingState)
{
    // a face node with a state is not refitted at Moments (only StepStart fits)
    auto d = held();
    Arrays a{particleBox};
    Moments m{layout};
    loadMaxwellianInBox(a.domain, layout.AMRBox(), 3. * density, velocity, vth, 200, 29,
                        fnv1a64("protons"), 0);
    apply(d, ParticleBoundaryStage::Moments, a, m, 0.);
    EXPECT_DOUBLE_EQ(density, d.nodeState({0, 4}).s0);
}


// ---------------------------------------------------------------- 1D

TEST(DaughtonFace1D, aHeldStateInjectsTheExactFluxOverManySteps)
{
    using DaughtonT = ParticleBoundaryConditionDaughton<ParticleArray<1>, Field1D, GridLayout1D>;
    double const n = 1., dx = 0.2, dt = 0.02;
    std::array<double, 3> const V{-0.2, 0., 0.}, vth{0.7, 0.7, 0.7};
    std::uint32_t const ppc = 50;
    DaughtonT d{ParticleBoundaryInfo{"protons", ppc, 3},
                {.tauR = std::numeric_limits<double>::infinity()}};
    d.setNodeState({0}, daughton::maxwellianSums(n, V, vth));

    GridLayout1D layout{{dx}, {nCells}, {0.0}};
    ParticleArray<1> domain{grow(layout.AMRBox(), 2)}, patchGhost{grow(layout.AMRBox(), 2)},
        stock{grow(layout.AMRBox(), 2)};
    Grid1D rho{"rho", HybridQuantity::Scalar::rho, layout.allocSize(HybridQuantity::Scalar::rho)};
    UsableTensorField<1, 1> F{"F", layout, HybridQuantity::Vector::V};
    DaughtonT::data_type data{domain, patchGhost, stock, *(&rho), F};
    Box<int, 1> const ghostBox{{-1}, {-1}};

    int const steps = 500;
    std::size_t total = 0;
    for (int k = 0; k < steps; ++k)
    {
        stock.clear();
        d.apply(ParticleBoundaryStage::StepStart, data, BoundaryLocation::XLower, ghostBox, layout,
                k * dt, dt);
        total += stock.size();
    }
    double const flux     = daughton::inwardFlux(n, V[0], std::sqrt(2.) * vth[0]);
    double const expected = daughton::expectedCount(flux, dt, dx, n / ppc) * steps;
    EXPECT_NEAR(expected, static_cast<double>(total), 1.);
}


// ---------------------------------------------------------------- interpolation orders 1, 2, 3
// The face must work at every order: the particle ghost width is 1 cell at order 1 and 2 cells
// at orders 2 and 3, and the deposit stencil has order + 1 nodes (2026-12-09, user).

template<typename Order>
struct DaughtonOrder2D : testing::Test
{
    static constexpr std::size_t order = Order::value;
    static constexpr PHARE::SimOpts sim{.dimension = 2, .interp_order = order};
    static constexpr PHARE::HybridFieldOptions<sim> fieldOptions{};
    using Layout         = GridLayout<PHARE::HybridOptions<fieldOptions>{}>;
    using ParticleArrayT = ParticleArray<2>;
    using DaughtonT      = ParticleBoundaryConditionDaughton<ParticleArrayT, Field2D, Layout>;

    static constexpr int w    = fieldOptions.particle_ghost_width;
    static constexpr int gw   = fieldOptions.field_ghost_width;
    static constexpr int nX   = 12, nY = 10;
    static constexpr double n = 2., dx = 0.1, dt = 0.01;
    std::array<double, 3> const V{0.3, 0.1, 0.}, vth{1., 0.8, 0.6};

    Layout layout{{dx, dx}, {nX, nY}, {0.0, 0.0}};
    Box<int, 2> const particleBox = grow(layout.AMRBox(), w + 1);
    // the lower x face's particle ghost box: w cells thick, cells in front of the y ghosts too
    Box<int, 2> const ghostBox{{-w, -w}, {-1, nY - 1 + w}};

    ParticleArrayT domain{particleBox}, patchGhost{particleBox}, stock{particleBox};
    Grid2D rho{"rho", HybridQuantity::Scalar::rho, layout.allocSize(HybridQuantity::Scalar::rho)};
    UsableTensorField<2, 1> F{"F", layout, HybridQuantity::Vector::V};

    DaughtonOrder2D()
    {
        rho.zero();
        for (std::size_t c = 0; c < 3; ++c)
            F[c].zero();
    }

    // every face node held at the Maxwellian (n, V, vth), never updated
    DaughtonT held(std::uint32_t const ppc)
    {
        DaughtonT d{ParticleBoundaryInfo{"protons", ppc, 7}, {.tauR = inf}};
        for (int j = -w; j <= nY + w; ++j)
            d.setNodeState({0, j}, daughton::maxwellianSums(n, V, vth));
        return d;
    }

    void apply(DaughtonT& d, ParticleBoundaryStage const stage, double const time)
    {
        typename DaughtonT::data_type data{domain, patchGhost, stock, *(&rho), F};
        d.apply(stage, data, BoundaryLocation::XLower, ghostBox, layout, time, dt);
    }

    // mean of a primal field over the nodes of column i (AMR) whose y stencil is complete
    double columnMean(auto const& field, int const i) const
    {
        double sum = 0.;
        int count  = 0;
        for (int j = w; j <= nY - w; ++j, ++count)
            sum += field(gw + i, gw + j);
        return sum / count;
    }
};

using Orders = testing::Types<std::integral_constant<std::size_t, 1>,
                              std::integral_constant<std::size_t, 2>,
                              std::integral_constant<std::size_t, 3>>;
TYPED_TEST_SUITE(DaughtonOrder2D, Orders);

TYPED_TEST(DaughtonOrder2D, theGhostLayerFillsEveryParticleGhostCell)
{
    // deposit only: ppc particles of weight n / ppc in each of the w ghost cells in front of the
    // own cells, and the weights of each particle add up to 1 at any order
    auto d = this->held(200);
    this->apply(d, ParticleBoundaryStage::Moments, 0.);
    double total = 0.;
    for (std::size_t i = 0; i < this->rho.size(); ++i)
        total += this->rho.data()[i];
    EXPECT_NEAR(this->n * this->w * this->nY, total, 1e-9);
    EXPECT_EQ(0u, this->stock.size());
}

TYPED_TEST(DaughtonOrder2D, aUniformPlasmaGivesTheSameMomentsOnTheFaceNodeAsInside)
{
    // inside particles + ghost layer: the face node must hold the full n and flux, as the nodes
    // inside do (without the ghost layer it would hold about half)
    std::uint32_t const ppc = 2000;
    auto d                  = this->held(ppc);
    loadMaxwellianInBox(this->domain, this->layout.AMRBox(), this->n, this->V, this->vth, ppc, 11,
                        fnv1a64("protons"), 0);
    Interpolator<2, TestFixture::order>{}(this->domain, this->rho, this->F, this->layout);
    this->apply(d, ParticleBoundaryStage::Moments, 0.);

    double const nFace = this->columnMean(this->rho, 0);
    double nInside     = 0.;
    for (int i = this->w + 1; i <= this->nX - this->w - 1; ++i)
        nInside += this->columnMean(this->rho, i) / (this->nX - 2 * this->w - 1);
    EXPECT_NEAR(this->n, nInside, 0.01 * this->n);
    EXPECT_NEAR(nInside, nFace, 0.02 * this->n) << "order " << TestFixture::order;
    EXPECT_NEAR(this->n * this->V[0], this->columnMean(this->F[0], 0), 0.08)
        << "order " << TestFixture::order;
}

TYPED_TEST(DaughtonOrder2D, newParticlesStartInTheGhostCellsAndComeInAtTheHeldFlux)
{
    std::uint32_t const ppc = 100;
    auto d                  = this->held(ppc);
    int const steps         = 300;
    std::size_t total       = 0;
    for (int k = 0; k < steps; ++k)
    {
        this->stock.clear();
        this->apply(d, ParticleBoundaryStage::StepStart, k * this->dt);
        for (auto const& p : this->stock)
        {
            EXPECT_LE(-this->w, p.iCell[0]);
            EXPECT_GE(-1, p.iCell[0]);
        }
        total += this->stock.size();
    }
    double const flux = daughton::inwardFlux(this->n, this->V[0], std::sqrt(2.) * this->vth[0]);
    double const expected
        = daughton::expectedCount(flux, this->dt, this->dx, this->n / ppc) * this->nY * steps;
    EXPECT_NEAR(expected, static_cast<double>(total), this->nY);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
