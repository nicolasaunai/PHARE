// Tests of the open-face particle condition (particle_boundary_condition_open.hpp): without a
// ghost state it is the old stub (particles leave, strays handed over); with one it keeps a
// private reservoir beyond the face (IMPL_SPEC_v1 section 1.5, tasks T7, T8, T12).
//
// The updater is played by hand: a straight push (E = B = 0) of the domain particles, leavers
// dropped, then the deposit of the domain, in the order SolverPPC calls the stages.

#include "core/data/ions/particle_initializers/maxwellian_particle_initializer.hpp"
#include "core/data/particles/particle_array.hpp"
#include "core/numerics/boundary_condition/ballistic_advance.hpp"
#include "core/numerics/boundary_condition/daughton_face_sums.hpp"
#include "core/numerics/boundary_condition/open_face_ghost_state.hpp"
#include "core/numerics/boundary_condition/open_face_state.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition_open.hpp"
#include "core/numerics/interpolator/interpolator.hpp"
#include "core/utilities/box/box_spans.hpp"

#include "hybrid_bc_test_fixtures.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <iostream>
#include <memory>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace PHARE::core;

namespace
{
constexpr std::size_t xNormal = 0;

//! the ghost state of a drifting Maxwellian of thermal velocity vth (one population)
daughton::Moments maxwellianGhost(double const n, std::array<double, 3> const& U,
                                  std::array<double, 3> const& vth)
{
    return daughton::toMoments(daughton::maxwellianSums(n, U, vth));
}

//! a face (normal x) whose every cell of @p faceCells holds @p ghost, with no wave (a = 0)
template<std::size_t dim>
std::shared_ptr<OpenFaceState<dim>> uniformState(daughton::Moments const& ghost,
                                                 Box<int, dim> const& faceCells)
{
    OpenFaceOptions const options{.stiffness = 0., .totalPressureRef = 0., .maxAmplitude = 0.2};
    auto state = std::make_shared<OpenFaceState<dim>>(options, xNormal);
    for_each_point(faceCells, [&](auto const& cell) {
        state->set(0, cell.toArray(), FaceCellGhost{.a = 0., .cf = 0., .populations = {ghost}});
    });
    return state;
}

//! E[v ; v > 0] for v ~ N(u, vth^2): inward number flux per unit density
double inwardNumberFlux(double const u, double const vth)
{
    return vth / std::sqrt(2. * std::numbers::pi) * std::exp(-u * u / (2. * vth * vth))
           + u / 2. * (1. + std::erf(u / (std::sqrt(2.) * vth)));
}

//! E[v^2 ; v > 0] for v ~ N(u, vth^2): inward normal momentum flux per unit mass density
double inwardMomentumFlux(double const u, double const vth)
{
    return (u * u + vth * vth) / 2. * (1. + std::erf(u / (std::sqrt(2.) * vth)))
           + u * vth / std::sqrt(2. * std::numbers::pi) * std::exp(-u * u / (2. * vth * vth));
}

//! what came in through a face: number, normal momentum (weight times inward speed) and the
//! sum of its squares (the variance of the momentum, the draws being independent)
struct Entrants
{
    std::size_t count      = 0;
    double weight          = 0.;
    double momentum        = 0.;
    double momentumSquares = 0.;

    Entrants& operator+=(Entrants const& other)
    {
        count += other.count;
        weight += other.weight;
        momentum += other.momentum;
        momentumSquares += other.momentumSquares;
        return *this;
    }

    template<typename Particles>
    void add(Particles const& particles, double const inward)
    {
        for (auto const& particle : particles)
        {
            double const momentumIn = particle.weight * inward * particle.v[xNormal];
            ++count;
            weight += particle.weight;
            momentum += momentumIn;
            momentumSquares += momentumIn * momentumIn;
        }
    }
};

template<typename FieldT>
double totalOf(FieldT const& field)
{
    double total = 0.;
    for (std::size_t i = 0; i < field.size(); ++i)
        total += field.data()[i];
    return total;
}

template<typename ParticleArrayT>
auto contentOf(ParticleArrayT const& particles)
{
    return std::vector<typename ParticleArrayT::value_type>(particles.begin(), particles.end());
}

//! std::cerr written into a string while it lives
struct CerrCapture
{
    CerrCapture()
        : previous{std::cerr.rdbuf(captured.rdbuf())}
    {
    }
    ~CerrCapture() { std::cerr.rdbuf(previous); }
    std::size_t occurrencesOf(std::string const& what) const
    {
        auto const text   = captured.str();
        std::size_t count = 0;
        for (auto at = text.find(what); at != std::string::npos; at = text.find(what, at + 1))
            ++count;
        return count;
    }
    std::ostringstream captured;
    std::streambuf* previous;
};
} // namespace



// ======================================================================== one 2D patch, order 1

struct OpenFace2D : testing::Test
{
    using ParticleArrayT = ParticleArray<2>;
    using OpenT          = ParticleBoundaryConditionOpen<ParticleArrayT, Field2D, GridLayout2D>;
    using data_type      = OpenT::data_type;
    using Particle_t     = Particle<2>;
    using Stage          = ParticleBoundaryStage;

    static constexpr double density    = 2.;
    static constexpr std::uint32_t ppc = 100;
    static constexpr double dx         = 0.1;
    static constexpr double dt         = 0.01;
    static constexpr int nX            = static_cast<int>(nCellsX2D);
    static constexpr int nY            = static_cast<int>(nCellsY2D);
    std::array<double, 3> const vth{1., 0.8, 0.6};

    GridLayout2D layout{{dx, dx}, {nCellsX2D, nCellsY2D}, {0.0, 0.0}};
    Box<int, 2> const particleBox = grow(layout.AMRBox(), 2);

    // x faces, with the cells in front of the neighbours along y (as on a periodic y)
    Box<int, 2> const lowerGhostBox{{-1, -1}, {-1, nY}};
    Box<int, 2> const upperGhostBox{{nX, -1}, {nX, nY}};
    Box<int, 2> const faceCells{{0, -2}, {0, nY + 2}};

    OpenT make(daughton::Moments const& ghost) const
    {
        return OpenT{ParticleBoundaryInfo{"protons", ppc, 7}, uniformState<2>(ghost, faceCells), 0};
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

    struct SumFields
    {
        SumFields(GridLayout2D const& layout)
        {
            for (std::size_t k = 0; k < daughton::nbrSums; ++k)
                grids.emplace_back("sum" + std::to_string(k), HybridQuantity::Scalar::rho,
                                   layout.allocSize(HybridQuantity::Scalar::rho), 0.);
            for (std::size_t k = 0; k < daughton::nbrSums; ++k)
                ptrs[k] = &grids[k];
        }
        std::vector<Grid2D> grids;
        std::array<Field2D*, daughton::nbrSums> ptrs{};
    };

    void apply(OpenT& condition, Stage const stage, Arrays& a, Moments& m, double const time,
               double const step = dt, BoundaryLocation const location = BoundaryLocation::XLower,
               std::array<Field2D*, daughton::nbrSums> const& sums = {})
    {
        data_type data{a.domain, a.patchGhost, a.stock, *(&m.rho), m.F};
        data.sums       = sums;
        auto const& box = location == BoundaryLocation::XLower ? lowerGhostBox : upperGhostBox;
        condition.apply(stage, data, location, box, layout, time, step);
    }

    //! the stages of one step with an empty domain: what came in, own cells and strays
    struct StepResult
    {
        Entrants own, strays;
    };
    StepResult step(OpenT& condition, Arrays& a, Moments& m, double const time,
                    BoundaryLocation const location)
    {
        double const inward = location == BoundaryLocation::XLower ? 1. : -1.;
        a.domain.clear();
        a.patchGhost.clear();
        apply(condition, Stage::StepStart, a, m, time, dt, location);
        apply(condition, Stage::Refill, a, m, time + dt, dt, location);
        apply(condition, Stage::Leavers, a, m, time + dt, dt, location);
        StepResult result;
        result.own.add(a.domain, inward);
        result.strays.add(a.patchGhost, inward);
        return result;
    }
};



// ---------------------------------------------------------------- without a ghost state

TEST(OpenWithoutGhostState, actsAtTheStagesOfTheOldStubOnly)
{
    using ParticleArrayT = ParticleArray<2>;
    using OpenT          = ParticleBoundaryConditionOpen<ParticleArrayT, Field2D, GridLayout2D>;
    OpenT const byDefault;
    OpenT const nullState{ParticleBoundaryInfo{"protons", 10, 1}, nullptr, 0};

    for (auto const* open : {&byDefault, &nullState})
    {
        EXPECT_EQ(ParticleBoundaryConditionType::Open, open->getType());
        EXPECT_TRUE(open->actsAt(ParticleBoundaryStage::PredictedMoments));
        EXPECT_TRUE(open->actsAt(ParticleBoundaryStage::Moments));
        EXPECT_TRUE(open->actsAt(ParticleBoundaryStage::Leavers));
        EXPECT_FALSE(open->actsAt(ParticleBoundaryStage::Init));
        EXPECT_FALSE(open->actsAt(ParticleBoundaryStage::StepStart));
        EXPECT_FALSE(open->actsAt(ParticleBoundaryStage::PredictedRefill));
        EXPECT_FALSE(open->actsAt(ParticleBoundaryStage::Refill));
        EXPECT_TRUE(open->handsStraysOver());
        EXPECT_FALSE(open->usesFaceSums());
    }
}

TEST_F(OpenFace2D, withoutGhostStateOnlyTheStraysOfTheStockAreHandedOver)
{
    OpenT open;
    Arrays arrays{particleBox};
    Moments moments{layout};
    arrays.stock.push_back(Particle_t{0.1, {-1, 3}, {0.5, 0.5}, {1., 0., 0.}}); // beyond the face
    arrays.stock.push_back(Particle_t{0.2, {0, nY}, {0.5, 0.5}, {1., 1., 0.}}); // neighbour's cell
    auto const stockBefore = contentOf(arrays.stock);

    for (auto const stage : {Stage::PredictedMoments, Stage::Moments})
    {
        apply(open, stage, arrays, moments, 0.5);
        EXPECT_EQ(stockBefore, contentOf(arrays.stock));
        EXPECT_EQ(0u, arrays.domain.size());
        EXPECT_EQ(0u, arrays.patchGhost.size());
        EXPECT_EQ(0., totalOf(moments.rho));
    }

    apply(open, Stage::Leavers, arrays, moments, 0.5);
    ASSERT_EQ(1u, arrays.stock.size());
    EXPECT_EQ(-1, arrays.stock[0].iCell[0]);
    ASSERT_EQ(1u, arrays.patchGhost.size()); // the exchange gives it to the neighbour
    EXPECT_EQ(0.2, arrays.patchGhost[0].weight);
}


// ---------------------------------------------------------------- with a ghost state: stages

TEST_F(OpenFace2D, withAGhostStateActsAtTheStagesOfTheReservoir)
{
    auto const open = make(maxwellianGhost(density, {0.3, 0.1, 0.}, vth));
    EXPECT_TRUE(open.actsAt(Stage::StepStart));
    EXPECT_TRUE(open.actsAt(Stage::PredictedMoments));
    EXPECT_TRUE(open.actsAt(Stage::Refill));
    EXPECT_TRUE(open.actsAt(Stage::Moments));
    EXPECT_TRUE(open.actsAt(Stage::Leavers));
    EXPECT_FALSE(open.actsAt(Stage::Init));
    EXPECT_FALSE(open.actsAt(Stage::PredictedRefill));
    EXPECT_FALSE(open.handsStraysOver()); // the updater never sees the reservoir
    EXPECT_FALSE(open.usesFaceSums());    // the fit sums the domain particles themselves
}

TEST_F(OpenFace2D, refusesAPopulationWithoutParticlesPerCell)
{
    auto const state = uniformState<2>(maxwellianGhost(density, {0., 0., 0.}, vth), faceCells);
    EXPECT_THROW((OpenT{ParticleBoundaryInfo{"protons", 0, 1}, state, 0}), std::runtime_error);
    EXPECT_NO_THROW((OpenT{ParticleBoundaryInfo{"protons", 0, 1}, nullptr, 0})); // as the stub
}

TEST_F(OpenFace2D, aFullStepNeverTouchesLevelGhostParticles)
{
    auto open = make(maxwellianGhost(density, {0.5, 2., 0.}, vth));
    Arrays arrays{particleBox};
    Moments moments{layout};
    arrays.stock.push_back(Particle_t{0.3, {-1, 2}, {0.5, 0.5}, {1., 0., 0.}});
    auto const stockBefore = contentOf(arrays.stock);
    for (auto const stage : {Stage::StepStart, Stage::PredictedMoments, Stage::Refill,
                             Stage::Moments, Stage::Leavers})
    {
        apply(open, stage, arrays, moments, 0.5);
        EXPECT_EQ(stockBefore, contentOf(arrays.stock));
    }
}

TEST_F(OpenFace2D, atLevelCreationMomentsDepositsTheGhostLayerOnly)
{
    // dt = 0: ppc particles of weight n / ppc per ghost cell in front of the own cells, and the
    // deposit weights of a particle add up to 1: n per ghost cell. Nothing is kept
    auto open = make(maxwellianGhost(density, {0.3, 0.1, 0.}, vth));
    Arrays arrays{particleBox};
    Moments moments{layout};
    apply(open, Stage::Moments, arrays, moments, 0., /*step=*/0.);
    EXPECT_NEAR(density * nY, totalOf(moments.rho), 1e-9);
    EXPECT_EQ(0u, arrays.domain.size());
    EXPECT_EQ(0u, arrays.patchGhost.size());
    EXPECT_EQ(0u, arrays.stock.size());
}


// ---------------------------------------------------------------- T8: the inward flux

TEST_F(OpenFace2D, theEntrantsCarryTheMaxwellianInwardFluxOnBothFaces)
{
    int const steps = 200;
    for (auto const location : {BoundaryLocation::XLower, BoundaryLocation::XUpper})
    {
        double const inward = location == BoundaryLocation::XLower ? 1. : -1.;
        // drift toward the inside: +vth (in), 0, -vth (out)
        for (double const driftIn : {vth[0], 0., -vth[0]})
        {
            SCOPED_TRACE("location " + std::to_string(static_cast<int>(location)) + ", drift in "
                         + std::to_string(driftIn));
            auto open = make(maxwellianGhost(density, {inward * driftIn, 0.2, 0.}, vth));
            Arrays arrays{particleBox};
            Moments moments{layout};

            Entrants total;
            for (int k = 0; k < steps; ++k)
            {
                auto const result = step(open, arrays, moments, 0.5 + k * dt, location);
                for (auto const& particle : arrays.domain)
                {
                    EXPECT_TRUE(isIn(particle.iCell, layout.AMRBox()));
                }
                total += result.own;
                total += result.strays;
            }

            // per face cell and step: Gamma dt / (w dx) particles of weight w = n / ppc
            double const cellsSteps    = static_cast<double>(nY * steps);
            double const expectedCount = cellsSteps * ppc * dt / dx * inwardNumberFlux(driftIn, vth[0]);
            double const expectedMomentum
                = cellsSteps * density * dt / dx * inwardMomentumFlux(driftIn, vth[0]);

            ASSERT_GT(total.count, 0u);
            EXPECT_NEAR(expectedCount, static_cast<double>(total.count), 3. * std::sqrt(expectedCount));
            EXPECT_NEAR(expectedMomentum, total.momentum, 3. * std::sqrt(total.momentumSquares));
        }
    }
}


// ---------------------------------------------------------------- T8: strays

TEST_F(OpenFace2D, aStrayIsDepositedOnceAndHandedOverOnce)
{
    // a fast drift along y: many entrants of the top face cell land in the neighbour's cell above
    auto open = make(maxwellianGhost(density, {1., 3., 0.}, vth));
    Arrays arrays{particleBox};
    Moments moments{layout};
    SumFields sums{layout};
    double const time = 0.5;

    apply(open, Stage::StepStart, arrays, moments, time);
    apply(open, Stage::Refill, arrays, moments, time + dt);
    Entrants own;
    own.add(arrays.domain, 1.);
    apply(open, Stage::Moments, arrays, moments, time + dt, dt, BoundaryLocation::XLower, sums.ptrs);
    apply(open, Stage::Leavers, arrays, moments, time + dt);

    Entrants strays;
    strays.add(arrays.patchGhost, 1.);
    ASSERT_GT(own.count, 0u);
    ASSERT_GT(strays.count, 0u);
    auto const neighbourCells = strayBoxes(lowerGhostBox, layout.AMRBox());
    for (auto const& stray : arrays.patchGhost)
    {
        EXPECT_FALSE(isIn(stray.iCell, layout.AMRBox()));
        EXPECT_TRUE(isIn(stray.iCell, neighbourCells));
    }

    // rho: ghost layer (n per ghost cell) + entrants + strays, each once. The sum fields are a
    // Daughton face's: the open face leaves them alone (its fit sums the domain particles)
    EXPECT_NEAR(density * nY + own.weight + strays.weight, totalOf(moments.rho), 1e-9);
    EXPECT_EQ(0., totalOf(sums.grids[0]));

    // the step is forgotten: no second hand-over, no second deposit
    apply(open, Stage::Leavers, arrays, moments, time + dt);
    EXPECT_EQ(strays.count, arrays.patchGhost.size());
    Moments again{layout};
    apply(open, Stage::Moments, arrays, again, time + dt);
    EXPECT_NEAR(density * nY, totalOf(again.rho), 1e-9);
}


// ---------------------------------------------------------------- T8: 1 patch or 2 patches

namespace
{
//! a patch of the 2D order-1 test layout along an x-lower open face, its y ends facing
//! neighbours (the ghost box overhangs by one cell)
struct PatchAlongTheFace
{
    using Fixture = OpenFace2D;
    using OpenT   = Fixture::OpenT;

    PatchAlongTheFace(Box<int, 2> const& cells, std::shared_ptr<OpenFaceState<2>> const& state)
        : layout{{Fixture::dx, Fixture::dx},
                 {static_cast<std::uint32_t>(cells.shape()[0]),
                  static_cast<std::uint32_t>(cells.shape()[1])},
                 {cells.lower[0] * Fixture::dx, cells.lower[1] * Fixture::dx},
                 cells}
        , ghostBox{{-1, cells.lower[1] - 1}, {-1, cells.upper[1] + 1}}
        , arrays{grow(cells, 2)}
        , moments{layout}
        , open{ParticleBoundaryInfo{"protons", Fixture::ppc, 7}, state, 0}
    {
    }

    void apply(ParticleBoundaryStage const stage, double const time)
    {
        OpenT::data_type data{arrays.domain, arrays.patchGhost, arrays.stock, *(&moments.rho),
                              moments.F};
        open.apply(stage, data, BoundaryLocation::XLower, ghostBox, layout, time, Fixture::dt);
    }

    void step(double const time)
    {
        arrays.domain.clear();
        arrays.patchGhost.clear();
        apply(ParticleBoundaryStage::StepStart, time);
        apply(ParticleBoundaryStage::Refill, time + Fixture::dt);
        apply(ParticleBoundaryStage::Leavers, time + Fixture::dt);
    }

    GridLayout2D layout;
    Box<int, 2> ghostBox;
    Fixture::Arrays arrays;
    Fixture::Moments moments;
    OpenT open;
};
} // namespace

TEST_F(OpenFace2D, onePatchAlongTheFaceGivesWhatTwoPatchesGive)
{
    // same keys (seed, time, population, level, ghost cell): the same particles come in, whatever
    // the patch that draws them. What one patch takes in its cells, the other two take in their
    // own cells or hand over as strays
    auto const state = uniformState<2>(maxwellianGhost(density, {0.5, 2., 0.}, vth), faceCells);
    PatchAlongTheFace whole{Box<int, 2>{{0, 0}, {nX - 1, nY - 1}}, state};
    PatchAlongTheFace lower{Box<int, 2>{{0, 0}, {nX - 1, nY / 2 - 1}}, state};
    PatchAlongTheFace upper{Box<int, 2>{{0, nY / 2}, {nX - 1, nY - 1}}, state};

    Entrants wholeIn, wholeStrays, halvesIn, halvesStrays, seamStrays;
    for (int k = 0; k < 20; ++k)
    {
        double const time = 0.5 + k * dt;
        for (auto* patch : {&whole, &lower, &upper})
            patch->step(time);

        wholeIn.add(whole.arrays.domain, 1.);
        wholeStrays.add(whole.arrays.patchGhost, 1.);
        for (auto* half : {&lower, &upper})
        {
            halvesIn.add(half->arrays.domain, 1.);
            halvesStrays.add(half->arrays.patchGhost, 1.);
            for (auto const& stray : half->arrays.patchGhost)
            {
                if (isIn(stray.iCell, whole.layout.AMRBox()))
                {
                    seamStrays.add(std::array{stray}, 1.);
                }
            }
        }
    }

    ASSERT_GT(seamStrays.count, 0u); // the seam is crossed
    EXPECT_EQ(wholeIn.count + wholeStrays.count, halvesIn.count + halvesStrays.count);
    EXPECT_EQ(wholeIn.count, halvesIn.count + seamStrays.count);
    EXPECT_NEAR(wholeIn.momentum, halvesIn.momentum + seamStrays.momentum,
                1e-12 * std::abs(wholeIn.momentum));
    EXPECT_NEAR(wholeIn.weight + wholeStrays.weight, halvesIn.weight + halvesStrays.weight, 1e-12);
}


// ---------------------------------------------------------------- floors and T12

TEST_F(OpenFace2D, aGhostStateWithNoPopulationDrawsAndDepositsNothing)
{
    // density below the floor, or not finite: drawableState gives nothing
    for (auto const& ghost : {maxwellianGhost(0.1 * openFaceDensityMin, {0.5, 0., 0.}, vth),
                              maxwellianGhost(std::nan(""), {0.5, 0., 0.}, vth)})
    {
        auto open = make(ghost);
        Arrays arrays{particleBox};
        Moments moments{layout};
        for (auto const stage : {Stage::StepStart, Stage::PredictedMoments, Stage::Refill,
                                 Stage::Moments, Stage::Leavers})
            apply(open, stage, arrays, moments, 0.5);
        EXPECT_EQ(0u, arrays.domain.size());
        EXPECT_EQ(0u, arrays.patchGhost.size());
        EXPECT_EQ(0., totalOf(moments.rho));
        EXPECT_FALSE(open.depthWarningIssued());
    }
}

TEST_F(OpenFace2D, aColdPopulationIsDrawnAsABeamAtItsBulkVelocity)
{
    // P = 0 (vth = 0): every particle has v = U exactly. The values are exact in binary, so the
    // ghost state is exactly the one set. The beam moves 0.05 cell along
    // x per step: about 5 entrants per row
    std::array<double, 3> const U{0.5, -0.25, 0.125};
    auto open = make(maxwellianGhost(density, U, {0., 0., 0.}));
    Arrays arrays{particleBox};
    Moments moments{layout};
    for (auto const stage :
         {Stage::StepStart, Stage::PredictedMoments, Stage::Refill, Stage::Moments, Stage::Leavers})
        apply(open, stage, arrays, moments, 0.5);

    ASSERT_GT(arrays.domain.size(), 0u);
    for (auto const& entrant : arrays.domain)
    {
        EXPECT_EQ(U, entrant.v);
    }
    for (auto const& stray : arrays.patchGhost)
    {
        EXPECT_EQ(U, stray.v);
    }
    EXPECT_GT(totalOf(moments.rho), 0.);
}

TEST_F(OpenFace2D, aStateTooHotForTheReservoirDepthIsWarnedOnce)
{
    // (|u_n| + 3 vth) dt / dx = (0.5 + 60) 0.01 / 0.1 = 6 cells, the reservoir is 1 cell deep
    auto hot = make(maxwellianGhost(density, {0.5, 0., 0.}, {20., 20., 20.}));
    auto mild = make(maxwellianGhost(density, {0.5, 0., 0.}, vth)); // (0.5 + 3) 0.1 = 0.35
    Arrays arrays{particleBox};
    Moments moments{layout};

    CerrCapture warnings;
    for (int k = 0; k < 3; ++k)
    {
        apply(hot, Stage::StepStart, arrays, moments, 0.5 + k * dt);
        apply(mild, Stage::StepStart, arrays, moments, 0.5 + k * dt);
    }
    EXPECT_TRUE(hot.depthWarningIssued());
    EXPECT_FALSE(mild.depthWarningIssued());
    EXPECT_EQ(1u, warnings.occurrencesOf("WARNING open boundary"));
}


// ======================================================================== T7, orders 1, 2, 3
// The face must work at every order: the particle ghost width (reservoir depth) is 1 cell at
// order 1 and 2 at orders 2 and 3, and the deposit stencil has order + 1 nodes.

template<typename Order>
struct OpenOrder2D : testing::Test
{
    static constexpr std::size_t order = Order::value;
    static constexpr PHARE::SimOpts sim{.dimension = 2, .interp_order = order};
    static constexpr PHARE::HybridFieldOptions<sim> fieldOptions{};
    using Layout         = GridLayout<PHARE::HybridOptions<fieldOptions>{}>;
    using ParticleArrayT = ParticleArray<2>;
    using OpenT          = ParticleBoundaryConditionOpen<ParticleArrayT, Field2D, Layout>;
    using Particles      = std::vector<Particle<2>>;
    using Stage          = ParticleBoundaryStage;

    static constexpr int w                = fieldOptions.particle_ghost_width;
    static constexpr int gw               = fieldOptions.field_ghost_width;
    static constexpr int nX               = 12, nY = 12;
    static constexpr std::uint32_t ppc    = 1000;
    static constexpr double n = 2., dx = 0.1, dt = 0.01;
    std::array<double, 3> const V{0.3, 0.1, 0.}, vth{1., 0.8, 0.6};

    Layout layout{{dx, dx}, {nX, nY}, {0.0, 0.0}};
    Box<int, 2> const particleBox = grow(layout.AMRBox(), w + 1);
    // the x faces' particle ghost boxes: w cells thick, cells in front of the y ghosts too
    Box<int, 2> const lowerGhostBox{{-w, -w}, {-1, nY - 1 + w}};
    Box<int, 2> const upperGhostBox{{nX, -w}, {nX + w - 1, nY - 1 + w}};
    Box<int, 2> const faceCells{{0, -w - 1}, {0, nY + w + 1}};

    ParticleArrayT domain{particleBox}, patchGhost{particleBox}, stock{particleBox};

    struct Moments
    {
        Moments(Layout const& layout)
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
    Moments predicted{layout}, real{layout};

    // one state per face (a state is keyed along the face only), both the plasma of the domain
    OpenT lowerFace{ParticleBoundaryInfo{"protons", ppc, 7},
                    uniformState<2>(maxwellianGhost(n, V, vth), faceCells), 0};
    OpenT upperFace{ParticleBoundaryInfo{"protons", ppc, 7},
                    uniformState<2>(maxwellianGhost(n, V, vth), faceCells), 0};

    void applyOnBothFaces(Stage const stage, Moments& moments, double const time)
    {
        typename OpenT::data_type data{domain, patchGhost, stock, *(&moments.rho), moments.F};
        lowerFace.apply(stage, data, BoundaryLocation::XLower, lowerGhostBox, layout, time, dt);
        upperFace.apply(stage, data, BoundaryLocation::XUpper, upperGhostBox, layout, time, dt);
    }

    //! the updater with E = B = 0: straight push, leavers dropped
    Particles pushed(Particles particles) const
    {
        ballisticAdvance(particles, layout.meshSize(), dt);
        std::erase_if(particles, [&](auto const& particle) {
            return !isIn(particle.iCell, layout.AMRBox());
        });
        return particles;
    }

    // mean of a primal field over the nodes of column i (AMR) far enough from the y ends: no
    // neighbour there, so no particle comes in along y
    double columnMean(auto const& field, int const i) const
    {
        double sum = 0.;
        int count  = 0;
        for (int j = w + 1; j <= nY - w - 1; ++j, ++count)
            sum += field(gw + i, gw + j);
        return sum / count;
    }
};

using Orders = testing::Types<std::integral_constant<std::size_t, 1>,
                              std::integral_constant<std::size_t, 2>,
                              std::integral_constant<std::size_t, 3>>;
TYPED_TEST_SUITE(OpenOrder2D, Orders);

TYPED_TEST(OpenOrder2D, aUniformPlasmaReadsTheSameUpToTheFaceNodesAfterAStep)
{
    using Stage        = typename TestFixture::Stage;
    using Deposit      = Interpolator<2, TestFixture::order>;
    double const start = 0.5, end = start + this->dt;

    typename TestFixture::Particles plasma;
    loadMaxwellianInBox(plasma, this->layout.AMRBox(), this->n, this->V, this->vth, this->ppc, 11,
                        fnv1a64("protons"), 0);
    for (auto const& particle : plasma)
        this->domain.push_back(particle);
    this->stock.push_back(Particle<2>{0.3, {-1, 2}, {0.5, 0.5}, {1., 0., 0.}});
    this->patchGhost.push_back(Particle<2>{0.4, {3, 2}, {0.5, 0.5}, {1., 0., 0.}});

    this->applyOnBothFaces(Stage::StepStart, this->predicted, start);

    // push of copies: the updater deposits the pushed domain, the arrays do not move
    auto const domainBefore     = contentOf(this->domain);
    auto const patchGhostBefore = contentOf(this->patchGhost);
    auto const stockBefore      = contentOf(this->stock);
    auto inside                 = this->pushed(plasma);
    Deposit{}(inside, this->predicted.rho, this->predicted.F, this->layout);
    this->applyOnBothFaces(Stage::PredictedMoments, this->predicted, end);
    EXPECT_EQ(domainBefore, contentOf(this->domain));
    EXPECT_EQ(patchGhostBefore, contentOf(this->patchGhost));
    EXPECT_EQ(stockBefore, contentOf(this->stock));

    // real push: the domain moves, the updater deposits it, then Refill and Moments
    this->domain.clear();
    for (auto const& particle : inside)
        this->domain.push_back(particle);
    Deposit{}(inside, this->real.rho, this->real.F, this->layout);
    this->applyOnBothFaces(Stage::Refill, this->real, end);
    this->applyOnBothFaces(Stage::Moments, this->real, end);

    for (int i = 0; i <= TestFixture::nX; ++i) // both face nodes included
    {
        SCOPED_TRACE("order " + std::to_string(TestFixture::order) + ", column " + std::to_string(i));
        EXPECT_NEAR(this->n, this->columnMean(this->real.rho, i), 0.04 * this->n);
        EXPECT_NEAR(this->n * this->V[0], this->columnMean(this->real.F[0], i), 0.08);
        EXPECT_NEAR(this->n * this->V[1], this->columnMean(this->real.F[1], i), 0.08);
    }

    // the predicted copies of the reservoir are what the real push brought in: same moments
    for (std::size_t k = 0; k < this->real.rho.size(); ++k)
    {
        EXPECT_NEAR(this->real.rho.data()[k], this->predicted.rho.data()[k], 1e-10);
        EXPECT_NEAR(this->real.F[0].data()[k], this->predicted.F[0].data()[k], 1e-10);
    }
}

TYPED_TEST(OpenOrder2D, theGhostLayerFillsEveryParticleGhostCellInFrontOfTheOwnCells)
{
    typename TestFixture::Moments moments{this->layout};
    typename TestFixture::OpenT::data_type data{this->domain, this->patchGhost, this->stock,
                                                *(&moments.rho), moments.F};
    this->lowerFace.apply(ParticleBoundaryStage::Moments, data, BoundaryLocation::XLower,
                          this->lowerGhostBox, this->layout, 0., /*dt=*/0.);
    EXPECT_NEAR(this->n * this->w * this->nY, totalOf(moments.rho), 1e-9);
}


// ======================================================================== 1D and 3D

TEST(OpenFace1D, theEntrantsCarryTheMaxwellianInwardFlux)
{
    using OpenT = ParticleBoundaryConditionOpen<ParticleArray<1>, Field1D, GridLayout1D>;
    double const n = 1., dx = 0.2, dt = 0.02, driftIn = -0.2;
    std::array<double, 3> const vth{0.7, 0.7, 0.7};
    std::uint32_t const ppc = 50;
    OpenT open{ParticleBoundaryInfo{"protons", ppc, 3},
               uniformState<1>(maxwellianGhost(n, {driftIn, 0., 0.}, vth), Box<int, 1>{{0}, {0}}),
               0};

    GridLayout1D layout{{dx}, {nCells}, {0.0}};
    ParticleArray<1> domain{grow(layout.AMRBox(), 2)}, patchGhost{grow(layout.AMRBox(), 2)},
        stock{grow(layout.AMRBox(), 2)};
    Grid1D rho{"rho", HybridQuantity::Scalar::rho, layout.allocSize(HybridQuantity::Scalar::rho)};
    UsableTensorField<1, 1> F{"F", layout, HybridQuantity::Vector::V};
    OpenT::data_type data{domain, patchGhost, stock, *(&rho), F};
    Box<int, 1> const ghostBox{{-1}, {-1}};

    int const steps = 500;
    Entrants total;
    for (int k = 0; k < steps; ++k)
    {
        domain.clear();
        double const time = k * dt;
        for (auto const stage : {ParticleBoundaryStage::StepStart, ParticleBoundaryStage::Refill,
                                 ParticleBoundaryStage::Moments, ParticleBoundaryStage::Leavers})
            open.apply(stage, data, BoundaryLocation::XLower, ghostBox, layout,
                       stage == ParticleBoundaryStage::StepStart ? time : time + dt, dt);
        total.add(domain, 1.);
    }
    EXPECT_EQ(0u, patchGhost.size()); // no neighbour along a 1D face
    double const expected
        = static_cast<double>(steps) * ppc * dt / dx * inwardNumberFlux(driftIn, vth[0]);
    EXPECT_NEAR(expected, static_cast<double>(total.count), 3. * std::sqrt(expected));
}

TEST(OpenFace3D, aStepBringsParticlesIntoTheOwnCellsAndTheGhostLayerFillsTheFace)
{
    using OpenT = ParticleBoundaryConditionOpen<ParticleArray<3>, Field3D, GridLayout3D>;
    double const n = 1.5, dx = 0.1, dt = 0.01;
    int const nY = static_cast<int>(nCellsY3D), nZ = static_cast<int>(nCellsZ3D);
    std::uint32_t const ppc = 20;
    OpenT open{ParticleBoundaryInfo{"protons", ppc, 5},
               uniformState<3>(maxwellianGhost(n, {0.5, 0.2, -0.1}, {1., 1., 1.}),
                               Box<int, 3>{{0, -2, -2}, {0, nY + 2, nZ + 2}}),
               0};

    GridLayout3D layout{{dx, dx, dx}, {nCellsX3D, nCellsY3D, nCellsZ3D}, {0.0, 0.0, 0.0}};
    auto const particleBox = grow(layout.AMRBox(), 2);
    ParticleArray<3> domain{particleBox}, patchGhost{particleBox}, stock{particleBox};
    Grid3D rho{"rho", HybridQuantity::Scalar::rho, layout.allocSize(HybridQuantity::Scalar::rho)};
    UsableTensorField<3, 1> F{"F", layout, HybridQuantity::Vector::V};
    rho.zero();
    OpenT::data_type data{domain, patchGhost, stock, *(&rho), F};
    Box<int, 3> const ghostBox{{-1, -1, -1}, {-1, nY, nZ}};

    open.apply(ParticleBoundaryStage::Moments, data, BoundaryLocation::XLower, ghostBox, layout, 0.,
               0.);
    EXPECT_NEAR(n * nY * nZ, totalOf(rho), 1e-9);

    for (auto const stage : {ParticleBoundaryStage::StepStart, ParticleBoundaryStage::PredictedMoments,
                             ParticleBoundaryStage::Refill, ParticleBoundaryStage::Moments,
                             ParticleBoundaryStage::Leavers})
        open.apply(stage, data, BoundaryLocation::XLower, ghostBox, layout, 0.5, dt);
    ASSERT_GT(domain.size(), 0u);
    for (auto const& particle : domain)
    {
        EXPECT_TRUE(isIn(particle.iCell, layout.AMRBox()));
    }
    for (auto const& stray : patchGhost)
    {
        EXPECT_FALSE(isIn(stray.iCell, layout.AMRBox()));
    }
}


// ======================================================================== A6: refined levels
// A refined level's patch touching the face can end, along the face, at a coarse-fine edge:
// nobody of its level draws there. The patch strategy gives the condition the same-level
// neighbours (ParticleBoundaryData::sameLevelNeighbours). The border sums are played by hand:
// the value of a node is the sum of what every patch holding it in its arrays deposited there.

namespace
{
//! a level-1 patch along the x-lower open face (x = 0), its ghost box overhanging along y by the
//! particle ghost width, and the same-level patches the messenger would give it
template<typename Layout>
struct FinePatch2D
{
    using OpenT = ParticleBoundaryConditionOpen<ParticleArray<2>, Field2D, Layout>;
    using Box_t = Box<int, 2>;

    static constexpr int w      = Layout::options.particle_ghost_width;
    static constexpr int gw     = Layout::options.field_ghost_width;
    static constexpr int level  = 1;
    static constexpr double dx  = 0.05;

    FinePatch2D(Box_t const& cells_, std::shared_ptr<OpenFaceState<2>> const& state,
                std::uint32_t const ppc, std::vector<Box_t> neighbours_)
        : cells{cells_}
        , layout{{dx, dx},
                 {static_cast<std::uint32_t>(cells_.shape()[0]),
                  static_cast<std::uint32_t>(cells_.shape()[1])},
                 {cells_.lower[0] * dx, cells_.lower[1] * dx},
                 cells_,
                 level}
        , ghostBox{{-w, cells_.lower[1] - w}, {-1, cells_.upper[1] + w}}
        , neighbours{std::move(neighbours_)}
        , domain{grow(cells_, w + 1)}
        , patchGhost{grow(cells_, w + 1)}
        , stock{grow(cells_, w + 1)}
        , rho{"rho", HybridQuantity::Scalar::rho, layout.allocSize(HybridQuantity::Scalar::rho), 0.}
        , F{"F", layout, HybridQuantity::Vector::V}
        , open{ParticleBoundaryInfo{"protons", ppc, 7}, state, 0}
    {
    }

    void apply(ParticleBoundaryStage const stage, double const time, double const dt)
    {
        typename OpenT::data_type data{domain, patchGhost, stock, *(&rho), F};
        data.sameLevelNeighbours = &neighbours;
        open.apply(stage, data, BoundaryLocation::XLower, ghostBox, layout, time, dt);
    }

    //! a step with an empty domain: what came in is in domain, the strays in patchGhost
    void step(double const time, double const dt)
    {
        domain.clear();
        patchGhost.clear();
        apply(ParticleBoundaryStage::StepStart, time, dt);
        apply(ParticleBoundaryStage::Refill, time + dt, dt);
        apply(ParticleBoundaryStage::Leavers, time + dt, dt);
    }

    //! a primal field of this patch at AMR node @p node; 0 where its arrays do not reach
    double at(auto const& field, std::array<int, 2> const& node) const
    {
        std::array<int, 2> local;
        for (std::size_t d = 0; d < 2; ++d)
        {
            local[d] = gw + node[d] - cells.lower[d];
            if (local[d] < 0 or local[d] >= static_cast<int>(field.shape()[d]))
                return 0.;
        }
        return field(local[0], local[1]);
    }

    Box_t cells;
    Layout layout;
    Box_t ghostBox;
    std::vector<Box_t> neighbours;
    ParticleArray<2> domain, patchGhost, stock;
    Grid2D rho;
    UsableTensorField<2, 1> F;
    OpenT open;
};

//! what the border sums give a node: the sum over the patches holding it
template<typename Patch>
double borderSummed(std::initializer_list<Patch*> const patches, auto&& fieldOf,
                    std::array<int, 2> const& node)
{
    double total = 0.;
    for (auto* patch : patches)
        total += patch->at(fieldOf(*patch), node);
    return total;
}

//! a uniform level-0 table along x-lower: level-1 lookups read the same state anywhere
std::shared_ptr<OpenFaceState<2>> uniformLevel0State(daughton::Moments const& ghost)
{
    return uniformState<2>(ghost, Box<int, 2>{{0, -4}, {0, 24}});
}
} // namespace


template<typename Order>
struct FineFaceOrder2D : testing::Test
{
    static constexpr std::size_t order = Order::value;
    static constexpr PHARE::SimOpts sim{.dimension = 2, .interp_order = order};
    static constexpr PHARE::HybridFieldOptions<sim> fieldOptions{};
    using Layout = GridLayout<PHARE::HybridOptions<fieldOptions>{}>;
    using Patch  = FinePatch2D<Layout>;
};
TYPED_TEST_SUITE(FineFaceOrder2D, Orders);

TYPED_TEST(FineFaceOrder2D, everyFaceNodeIsCompleteAtACoarseFineEdgeAndAtANeighbour)
{
    // P: cells y in [8, 15], a coarse-fine edge below (y < 8), Q above (y in [16, 23]). P holds
    // the level ghost particles of the coarse-fine cells beside it (split from level 0, which
    // stops at the face: SAMRAI fills nothing beyond it). At level creation (dt = 0) Moments
    // adds the ghost layer: the face node at y = 8 lacked its outer corner (a quarter) before
    // the plasma leaves through the face (V_x < 0): its ghost is the fit, the no-stream rule has
    // its own tests
    using Patch             = typename TestFixture::Patch;
    using Deposit           = Interpolator<2, TestFixture::order>;
    constexpr int w         = Patch::w;
    std::uint32_t const ppc = 2000;
    double const n          = 2.;
    std::array<double, 3> const V{-0.3, 0.1, 0.}, vth{1., 0.8, 0.6};
    auto const state = uniformLevel0State(maxwellianGhost(n, V, vth));

    Box<int, 2> const cellsP{{0, 8}, {7, 15}}, cellsQ{{0, 16}, {7, 23}};
    Patch P{cellsP, state, ppc, {cellsQ}};
    Patch Q{cellsQ, state, ppc, {cellsP}};

    // the plasma near the face (the nodes checked read cells x <= 2)
    loadMaxwellianInBox(P.domain, Box<int, 2>{{0, 8}, {3, 15}}, n, V, vth, ppc, 11,
                        fnv1a64("protons"), Patch::level);
    loadMaxwellianInBox(Q.domain, Box<int, 2>{{0, 16}, {3, 23}}, n, V, vth, ppc, 12,
                        fnv1a64("protons"), Patch::level);
    std::vector<Particle<2>> levelGhosts;
    loadMaxwellianInBox(levelGhosts, Box<int, 2>{{0, 8 - w}, {3, 7}}, n, V, vth, ppc, 13,
                        fnv1a64("protons"), Patch::level);
    Deposit{}(P.domain, P.rho, P.F, P.layout);
    Deposit{}(levelGhosts, P.rho, P.F, P.layout);
    Deposit{}(Q.domain, Q.rho, Q.F, Q.layout);

    P.apply(ParticleBoundaryStage::Moments, 0., 0.);
    Q.apply(ParticleBoundaryStage::Moments, 0., 0.);

    auto const rhoOf  = [](Patch& patch) -> auto& { return patch.rho; };
    auto const fluxOf = [](Patch& patch) -> auto& { return patch.F[0]; };
    for (int i : {0, 1})
        for (int j = cellsP.lower[1]; j <= cellsP.upper[1] + 1; ++j) // both end nodes
        {
            SCOPED_TRACE("order " + std::to_string(TestFixture::order) + ", node ("
                         + std::to_string(i) + ", " + std::to_string(j) + ")");
            EXPECT_NEAR(n, borderSummed({&P, &Q}, rhoOf, {i, j}), 0.06 * n);
            EXPECT_NEAR(n * V[0], borderSummed({&P, &Q}, fluxOf, {i, j}), 0.12);
        }
}


TEST(FineFace2D, theEntrantsIntoThePatchCarryTheFluxOfItsOwnFaceCells)
{
    // the reservoir is uniform along the face: what lands in P's cells, from its own front, from
    // the overhang at its coarse-fine edge and from Q's front (Q's strays), is on average the
    // inward flux through P's face cells, obliquely crossing particles included
    using Patch = FinePatch2D<GridLayout2D>;
    std::uint32_t const ppc = 100;
    double const n = 2., dt = 0.005, uIn = 0.5;
    std::array<double, 3> const vth{1., 0.8, 0.6};
    auto const state = uniformLevel0State(maxwellianGhost(n, {uIn, 1.5, 0.}, vth));
    Box<int, 2> const cellsP{{0, 8}, {9, 15}}, cellsQ{{0, 16}, {9, 23}};
    Patch P{cellsP, state, ppc, {cellsQ}};
    Patch Q{cellsQ, state, ppc, {cellsP}};

    int const steps = 400;
    Entrants intoP;
    for (int k = 0; k < steps; ++k)
    {
        double const time = 0.5 + k * dt;
        P.step(time, dt);
        Q.step(time, dt);
        for (auto const& particle : P.domain)
        {
            EXPECT_TRUE(isIn(particle.iCell, cellsP));
        }
        intoP.add(P.domain, 1.);
        for (auto const& stray : Q.patchGhost)
        {
            if (isIn(stray.iCell, cellsP))
            {
                intoP.add(std::array{stray}, 1.);
            }
        }
    }

    double const faceCellsSteps = static_cast<double>(cellsP.shape()[1] * steps);
    double const expectedCount
        = faceCellsSteps * ppc * dt / Patch::dx * inwardNumberFlux(uIn, vth[0]);
    double const expectedMomentum
        = faceCellsSteps * n * dt / Patch::dx * inwardMomentumFlux(uIn, vth[0]);
    EXPECT_NEAR(expectedCount, static_cast<double>(intoP.count), 3. * std::sqrt(expectedCount));
    EXPECT_NEAR(expectedMomentum, intoP.momentum, 3. * std::sqrt(intoP.momentumSquares));
    EXPECT_GT(P.open.entrantLosses().intoCoarseFineCells, 0u); // some leave P's front downward
    EXPECT_EQ(0u, P.open.entrantLosses().pastThePatch);
}


TEST(FineFace2D, anEntrantLandingInACoarseFineCellIsDroppedAndCounted)
{
    // a fast drift toward the coarse-fine edge below: many entrants from P's front land in the
    // level ghost cells y = 7 (|v_y| dt / dx < 1: none farther). No neighbour: what is neither
    // P's nor beyond the face is the coarser level's. The overhang's entrants that do not land in
    // P are not P's to count (another patch may have drawn them)
    using Patch = FinePatch2D<GridLayout2D>;
    std::uint32_t const ppc = 100;
    double const n = 2., dt = 0.005;
    auto const state = uniformLevel0State(maxwellianGhost(n, {1., -4., 0.}, {1., 1., 1.}));
    Box<int, 2> const cellsP{{0, 8}, {9, 15}};
    Patch P{cellsP, state, ppc, {}};

    P.apply(ParticleBoundaryStage::StepStart, 0.5, dt);
    P.apply(ParticleBoundaryStage::Refill, 0.5 + dt, dt);
    P.apply(ParticleBoundaryStage::Moments, 0.5 + dt, dt);
    P.apply(ParticleBoundaryStage::Leavers, 0.5 + dt, dt);

    EXPECT_GT(P.open.entrantLosses().intoCoarseFineCells, 0u);
    EXPECT_EQ(0u, P.open.entrantLosses().pastThePatch);
    EXPECT_EQ(0u, P.patchGhost.size()); // no neighbour: no stray
    Entrants own;
    own.add(P.domain, 1.);
    for (auto const& particle : P.domain)
    {
        EXPECT_TRUE(isIn(particle.iCell, cellsP));
    }
    // ghost layer: the 8 cells in front of P and the overhang at both coarse-fine ends (one cell
    // each at order 1), n per cell; then the entrants, the dropped ones not
    EXPECT_NEAR(n * (8 + 2) + own.weight, totalOf(P.rho), 1e-9);
}


TEST(FineFace2D, anOverhangCellBetweenTwoPatchesIsDrawnOnce)
{
    // P (y in [8, 15]) and R (y in [17, 24]) leave one coarse-fine cell between them along the
    // face, in the overhang of both: P, first in lexicographic order, draws its ghost layer. The
    // ghost layer then fills each cell of the union of their ghost boxes once: y in [7, 25], 19
    // cells (their reservoirs both draw it, each admitting only what lands in its own cells)
    using Patch = FinePatch2D<GridLayout2D>;
    double const n = 2.;
    auto const state = uniformLevel0State(maxwellianGhost(n, {0.3, 0., 0.}, {1., 1., 1.}));
    Box<int, 2> const cellsP{{0, 8}, {9, 15}}, cellsR{{0, 17}, {9, 24}};
    Patch P{cellsP, state, 2000, {cellsR}};
    Patch R{cellsR, state, 2000, {cellsP}};
    P.apply(ParticleBoundaryStage::Moments, 0., 0.);
    R.apply(ParticleBoundaryStage::Moments, 0., 0.);

    EXPECT_NEAR(n * 19, totalOf(P.rho) + totalOf(R.rho), 1e-9);
    EXPECT_NEAR(n * 10, totalOf(P.rho), 1e-9); // y in [7, 16]
    // the face nodes on both sides of the gap get their outer half, once (no domain here)
    auto const rhoOf = [](Patch& patch) -> auto& { return patch.rho; };
    for (int const j : {16, 17})
    {
        EXPECT_NEAR(0.5 * n, borderSummed({&P, &R}, rhoOf, {0, j}), 0.05 * n) << "node " << j;
    }
}


TEST(FineFace2D, entrantsFromAGapCellReachThePatchTheyLandIn)
{
    // the gap cell y = 16 between P and R: P draws its ghost layer, but both draw its reservoir
    // (same particles) and each admits what lands in its own cells. A drift along +y carries
    // many of them into R, farther than P could hand them over (P's particle ghost width ends at
    // y = 16): R's entrants still carry the full flux of its face cells
    using Patch = FinePatch2D<GridLayout2D>;
    std::uint32_t const ppc = 100;
    double const n = 2., dt = 0.005, uIn = 0.5;
    std::array<double, 3> const vth{1., 0.8, 0.6};
    auto const state = uniformLevel0State(maxwellianGhost(n, {uIn, 1.5, 0.}, vth));
    Box<int, 2> const cellsP{{0, 8}, {9, 15}}, cellsR{{0, 17}, {9, 24}};
    Patch P{cellsP, state, ppc, {cellsR}};
    Patch R{cellsR, state, ppc, {cellsP}};

    int const steps = 400;
    Entrants intoR;
    for (int k = 0; k < steps; ++k)
    {
        double const time = 0.5 + k * dt;
        P.step(time, dt);
        R.step(time, dt);
        intoR.add(R.domain, 1.);
        EXPECT_EQ(0u, P.patchGhost.size()); // R's cells are beyond P's reach: no stray
    }
    double const faceCellsSteps = static_cast<double>(cellsR.shape()[1] * steps);
    double const expectedCount
        = faceCellsSteps * ppc * dt / Patch::dx * inwardNumberFlux(uIn, vth[0]);
    EXPECT_NEAR(expectedCount, static_cast<double>(intoR.count), 3. * std::sqrt(expectedCount));
}


TEST(FineFace3D, twoPatchesMeetingAtACornerAlongTheFaceDrawTheSharedOverhangOnce)
{
    // A (y, z in [0, 3]) and B (y, z in [4, 7]) touch the x-lower face and meet at the corner
    // y = z = 4 along it. Their ghost boxes share 4 overhang cells: (3, 3) in front of A, (4, 4)
    // in front of B, (3, 4) and (4, 3) in front of nobody, drawn by A only. The union of the
    // ghost boxes has 36 + 36 - 4 = 68 cells: n each, once
    using OpenT  = ParticleBoundaryConditionOpen<ParticleArray<3>, Field3D, GridLayout3D>;
    using Box3   = Box<int, 3>;
    double const n = 1.5, dx = 0.05;
    std::uint32_t const ppc = 2000;
    auto const state = uniformState<3>(maxwellianGhost(n, {0.5, 0.2, -0.1}, {1., 1., 1.}),
                                       Box3{{0, -2, -2}, {0, 6, 6}});

    struct Patch3D
    {
        Patch3D(Box3 const& cells_, std::shared_ptr<OpenFaceState<3>> const& state_,
                std::uint32_t const ppc_, std::vector<Box3> neighbours_, double const dx_)
            : cells{cells_}
            , layout{{dx_, dx_, dx_},
                     {static_cast<std::uint32_t>(cells_.shape()[0]),
                      static_cast<std::uint32_t>(cells_.shape()[1]),
                      static_cast<std::uint32_t>(cells_.shape()[2])},
                     {cells_.lower[0] * dx_, cells_.lower[1] * dx_, cells_.lower[2] * dx_},
                     cells_,
                     /*level*/ 1}
            , ghostBox{{-1, cells_.lower[1] - 1, cells_.lower[2] - 1},
                       {-1, cells_.upper[1] + 1, cells_.upper[2] + 1}}
            , neighbours{std::move(neighbours_)}
            , domain{grow(cells_, 2)}
            , patchGhost{grow(cells_, 2)}
            , stock{grow(cells_, 2)}
            , rho{"rho", HybridQuantity::Scalar::rho,
                  layout.allocSize(HybridQuantity::Scalar::rho), 0.}
            , F{"F", layout, HybridQuantity::Vector::V}
            , open{ParticleBoundaryInfo{"protons", ppc_, 5}, state_, 0}
        {
        }
        void levelCreationMoments()
        {
            OpenT::data_type data{domain, patchGhost, stock, *(&rho), F};
            data.sameLevelNeighbours = &neighbours;
            open.apply(ParticleBoundaryStage::Moments, data, BoundaryLocation::XLower, ghostBox,
                       layout, 0., 0.);
        }
        //! the corner node (0, 4, 4), 0 where the arrays do not reach (order 1: 2 ghost nodes)
        double cornerNode() const
        {
            int const gw = GridLayout3D::options.field_ghost_width;
            return rho(gw + 0 - cells.lower[0], gw + 4 - cells.lower[1], gw + 4 - cells.lower[2]);
        }
        Box3 cells;
        GridLayout3D layout;
        Box3 ghostBox;
        std::vector<Box3> neighbours;
        ParticleArray<3> domain, patchGhost, stock;
        Grid3D rho;
        UsableTensorField<3, 1> F;
        OpenT open;
    };

    Box3 const cellsA{{0, 0, 0}, {3, 3, 3}}, cellsB{{0, 4, 4}, {3, 7, 7}};
    Patch3D A{cellsA, state, ppc, {cellsB}, dx};
    Patch3D B{cellsB, state, ppc, {cellsA}, dx};
    A.levelCreationMoments();
    B.levelCreationMoments();

    EXPECT_NEAR(n * 68, totalOf(A.rho) + totalOf(B.rho), 1e-8);
    // the corner node gets the outer half of its shape from the 4 ghost cells around it, once
    // (both patches hold it: the border sums add their parts)
    EXPECT_NEAR(0.5 * n, A.cornerNode() + B.cornerNode(), 0.05 * n);
}


TEST(FineFace2D, aThinPatchLosesWhatCrossesItAndSaysSoOnce)
{
    // a 1-cell-thick patch along the face; entrants move about 1.2 cells: many go through it.
    // Behind it: the coarser level (lost, counted, one warning), or a same-level neighbour (a
    // stray, handed over), as far as the particle ghost width reaches
    using Patch = FinePatch2D<GridLayout2D>;
    std::uint32_t const ppc = 100;
    double const n = 2., dt = 0.01;
    auto const state = uniformLevel0State(maxwellianGhost(n, {6., 0., 0.}, {1., 1., 1.}));
    Box<int, 2> const thin{{0, 8}, {0, 15}}, behind{{1, 8}, {9, 15}};

    for (bool const neighbourBehind : {false, true})
    {
        SCOPED_TRACE(neighbourBehind ? "a neighbour behind" : "the coarser level behind");
        Patch P{thin, state, ppc,
                neighbourBehind ? std::vector<Box<int, 2>>{behind} : std::vector<Box<int, 2>>{}};
        CerrCapture warnings;
        for (int k = 0; k < 3; ++k)
        {
            double const time = 0.5 + k * dt;
            P.domain.clear();
            P.patchGhost.clear();
            for (auto const stage : {ParticleBoundaryStage::StepStart,
                                     ParticleBoundaryStage::PredictedMoments,
                                     ParticleBoundaryStage::Refill, ParticleBoundaryStage::Moments,
                                     ParticleBoundaryStage::Leavers})
            {
                EXPECT_NO_THROW(P.apply(stage, stage == ParticleBoundaryStage::StepStart
                                                   ? time
                                                   : time + dt,
                                        dt));
            }
            for (auto const& particle : P.domain)
            {
                EXPECT_TRUE(isIn(particle.iCell, thin));
            }
            for (auto const& stray : P.patchGhost)
            {
                EXPECT_TRUE(neighbourBehind and isIn(stray.iCell, behind));
                EXPECT_EQ(1, stray.iCell[0]); // within the particle ghost width
            }
        }
        auto const& losses = P.open.entrantLosses();
        EXPECT_GT(losses.pastThePatch, 0u);
        EXPECT_EQ(1u, warnings.occurrencesOf("went past its patch"));
        if (neighbourBehind)
        {
            EXPECT_GT(P.patchGhost.size(), 0u);
        }
    }
}


// ======================================================================== refined levels: the
// state A refined level's patch fits the state of its own face cells from its own band (the plasma
// as it starts the step), the wave from the level-0 table; the coarse-fine overhang, and a face
// cell whose band has too few particles, take the table's level-0 state. Observed through the ghost
// layer of level creation (Moments, dt = 0): summed across the face, at order 1 a node y gets
// half of the ghost cells y - 1 and y of every layer, n_g each (ppc particles of weight n_g / ppc):
// a relative sigma of about 1 / sqrt(12 ppc), 0.7 % here.

namespace
{
using FinePatch = FinePatch2D<GridLayout2D>;

//! the sum over x of @p field at the AMR node row @p y of @p patch
double acrossTheFace(FinePatch const& patch, auto const& field, int const y)
{
    auto const localY = static_cast<std::uint32_t>(FinePatch::gw + y - patch.cells.lower[1]);
    double total      = 0.;
    for (std::uint32_t ix = 0; ix < field.shape()[0]; ++ix)
        total += field(ix, localY);
    return total;
}

//! what the ghost layer gives the node row @p y: w (n_g(y - 1) + n_g(y)) / 2, n_g = 0 where the
//! patch draws nothing
double expectedAcrossTheFace(FinePatch const& patch, auto const& ghostDensityOf, int const y)
{
    auto const drawn = [&](int const row) {
        bool const inTheGhostBox
            = row >= patch.ghostBox.lower[1] and row <= patch.ghostBox.upper[1];
        return inTheGhostBox ? ghostDensityOf(row) : 0.;
    };
    return FinePatch::w * 0.5 * (drawn(y - 1) + drawn(y));
}

struct FineFaceState2D : testing::Test
{
    static constexpr std::uint32_t ppc = 2000;
    static constexpr double n          = 1.;
    std::array<double, 3> const V{0.3, 0.1, 0.};
    std::array<double, 3> const vth{0.1, 0.1, 0.1};
    Box<int, 2> const cells{{0, 8}, {7, 15}};

    //! the band of the face (x = 0 to 2) of @p patch, row by row
    void loadBand(FinePatch& patch, auto const& densityOfRow, int const firstRow, int const lastRow,
                  int const thickness = faceSumBandDepth) const
    {
        for (int row = firstRow; row <= lastRow; ++row)
            loadMaxwellianInBox(patch.domain, Box<int, 2>{{0, row}, {thickness - 1, row}},
                                densityOfRow(row), V, vth, ppc, 20 + row, fnv1a64("protons"),
                                FinePatch::level);
    }

    static constexpr double relativeTolerance = 0.05;

    void expectGhostLayer(FinePatch const& patch, auto const& ghostDensityOf, int const firstNode,
                          int const lastNode) const
    {
        for (int y = firstNode; y <= lastNode; ++y)
        {
            double const expected = expectedAcrossTheFace(patch, ghostDensityOf, y);
            EXPECT_NEAR(expected, acrossTheFace(patch, patch.rho, y), relativeTolerance * expected)
                << "node " << y;
        }
    }
};
} // namespace


TEST_F(FineFaceState2D, aFineRowDenserThanItsCoarseCellKeepsItsOwnDensity)
{
    // the table is uniform n: the coarse cell holding the fine row 11 says n, its own band 3 n
    auto const state = uniformLevel0State(maxwellianGhost(n, V, vth));
    FinePatch P{cells, state, ppc, {}};
    auto const densityOfRow = [&](int const row) { return row == 11 ? 3. * n : n; };
    loadBand(P, densityOfRow, 8, 15);

    P.apply(ParticleBoundaryStage::Moments, 0., 0.);

    expectGhostLayer(P, densityOfRow, 9, 15);
    // the coarse cell's state would give w n at the nodes 11 and 12
    double const aroundThePeak = 2. * FinePatch::w * n;
    EXPECT_NEAR(aroundThePeak, acrossTheFace(P, P.rho, 11), relativeTolerance * aroundThePeak);
}


TEST_F(FineFaceState2D, theWaveIsTheOneOfTheLevel0CellThatContainsTheFineCell)
{
    // a = 0.1 in the level-0 cells up to 5 (fine rows up to 11), 0.2 above; cf = 0.5. The ghost
    // of a fine cell: n_g = (1 + a) n of its own fit; its U_x (0.3, into the box through this
    // lower face) is cut to t v_x = 0.2 * 0.1 before the wave (no stream in), then cf a toward
    // the box
    double const cf = 0.5;
    auto const aOf  = [](int const fineRow) { return (fineRow >> 1) <= 5 ? 0.1 : 0.2; };
    auto state      = std::make_shared<OpenFaceState<2>>(
        OpenFaceOptions{.stiffness = 0., .totalPressureRef = 0.}, xNormal);
    for (int coarseRow = -4; coarseRow <= 12; ++coarseRow)
        state->set(0, {0, coarseRow},
                   FaceCellGhost{.a           = aOf(2 * coarseRow),
                                 .cf          = cf,
                                 .populations = {maxwellianGhost(n, V, vth)}});
    FinePatch P{cells, state, ppc, {}};
    loadBand(P, [&](int) { return n; }, 8, 15);

    P.apply(ParticleBoundaryStage::Moments, 0., 0.);

    for (int y : {9, 10, 11, 13, 14, 15}) // both cells of the node in the same level-0 cell
    {
        double const a        = aOf(y);
        double const expected = FinePatch::w * (1. + a) * n;
        EXPECT_NEAR(expected, acrossTheFace(P, P.rho, y), relativeTolerance * expected)
            << "node " << y;
        double const cutU = openFaceInwardStreamTolerance * vth[0];
        EXPECT_NEAR(cutU + cf * a, acrossTheFace(P, P.F[0], y) / acrossTheFace(P, P.rho, y), 0.01)
            << "node " << y;
    }
}


TEST_F(FineFaceState2D, theCoarseFineOverhangTakesTheTableState)
{
    // the own band holds 2 n, the table n: the overhang rows (below 8, above 15) are the coarse
    // level's plasma
    auto const state = uniformLevel0State(maxwellianGhost(n, V, vth));
    FinePatch P{cells, state, ppc, {}};
    loadBand(P, [&](int) { return 2. * n; }, 8, 15);

    P.apply(ParticleBoundaryStage::Moments, 0., 0.);

    auto const ghostDensityOf = [&](int const row) {
        return row >= cells.lower[1] and row <= cells.upper[1] ? 2. * n : n;
    };
    expectGhostLayer(P, ghostDensityOf, cells.lower[1] - FinePatch::w + 1,
                     cells.upper[1] + FinePatch::w);
}


TEST_F(FineFaceState2D, aThinPatchFitsTheLayersItHolds)
{
    // layers x = 0, 1, 2 at 1, 2, 4 n: a patch 1 cell thick sees n, 2 cells thick 1.5 n (the
    // third layer is beyond it, even with particles left in its array there)
    auto const state = uniformLevel0State(maxwellianGhost(n, V, vth));
    for (auto const& [thickness, expected] : {std::pair{1, 1.}, std::pair{2, 1.5}})
    {
        SCOPED_TRACE("thickness " + std::to_string(thickness));
        Box<int, 2> const thin{{0, 8}, {thickness - 1, 15}};
        FinePatch P{thin, state, ppc, {}};
        for (int layer = 0; layer < faceSumBandDepth; ++layer)
            loadMaxwellianInBox(P.domain, Box<int, 2>{{layer, 8}, {layer, 15}},
                                std::array{1., 2., 4.}[static_cast<std::size_t>(layer)] * n, V, vth,
                                ppc, 30 + layer, fnv1a64("protons"), FinePatch::level);

        P.apply(ParticleBoundaryStage::Moments, 0., 0.);

        expectGhostLayer(
            P, [&](int const row) { return row >= 8 and row <= 15 ? expected * n : n; }, 9, 15);
    }
}


TEST_F(FineFaceState2D, aFaceCellWithAnEmptyBandTakesTheTableState)
{
    // rows 8 to 11 have no particle: their ghost is the table's n rather than nothing
    auto const state = uniformLevel0State(maxwellianGhost(n, V, vth));
    FinePatch P{cells, state, ppc, {}};
    loadBand(P, [&](int) { return 2. * n; }, 12, 15);

    P.apply(ParticleBoundaryStage::Moments, 0., 0.);

    expectGhostLayer(P, [&](int const row) { return row >= 12 and row <= 15 ? 2. * n : n; }, 9, 15);
}


TEST_F(FineFaceState2D, aPopulationTheWaveTakesUnderTheFloorTakesTheTableState)
{
    // the own band holds 1.05 openFaceDensityMin: drawable. The wave (a = -0.1) takes it to 0.945
    // of the floor: the ghost would draw nothing, the table's state is drawn instead
    double const cf  = 0.5;
    auto const state = std::make_shared<OpenFaceState<2>>(
        OpenFaceOptions{.stiffness = 0., .totalPressureRef = 0.}, xNormal);
    for (int coarseRow = -4; coarseRow <= 12; ++coarseRow)
        state->set(0, {0, coarseRow},
                   FaceCellGhost{.a = -0.1, .cf = cf, .populations = {maxwellianGhost(n, V, vth)}});
    FinePatch P{cells, state, ppc, {}};
    loadBand(P, [&](int) { return 1.05 * openFaceDensityMin; }, 8, 15);

    P.apply(ParticleBoundaryStage::Moments, 0., 0.);

    expectGhostLayer(P, [&](int) { return n; }, 9, 15);
}


TEST_F(FineFaceState2D, theStepDrawsFromThePlasmaAsItStartedTheStep)
{
    // the fit is taken at StepStart, before the push: what the domain holds at Moments (here 3 n,
    // as if the push had compressed it) does not change the ghost layer of the step
    auto const state = uniformLevel0State(maxwellianGhost(n, V, vth));
    FinePatch P{cells, state, ppc, {}};
    loadBand(P, [&](int) { return n; }, 8, 15);
    double const time = 0.5, dt = 0.01;
    P.apply(ParticleBoundaryStage::StepStart, time, dt);

    P.domain.clear();
    loadBand(P, [&](int) { return 3. * n; }, 8, 15);
    P.apply(ParticleBoundaryStage::Moments, time + dt, dt); // no Refill: no entrant to deposit

    expectGhostLayer(P, [&](int) { return n; }, 9, 15);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
