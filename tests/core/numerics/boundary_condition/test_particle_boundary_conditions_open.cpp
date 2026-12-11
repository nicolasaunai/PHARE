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
#include <iostream>
#include <memory>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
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

//! a face (normal x) whose every node of @p faceNodes holds @p ghost, with no wave (a = 0)
template<std::size_t dim>
std::shared_ptr<OpenFaceState<dim>> uniformState(daughton::Moments const& ghost,
                                                 Box<int, dim> const& faceNodes)
{
    OpenFaceOptions const options{
        .stiffness = 0., .totalPressureRef = 0., .maxAmplitude = 0.2, .fitMemory = 0.};
    auto state = std::make_shared<OpenFaceState<dim>>(options, xNormal);
    for_each_point(faceNodes, [&](auto const& node) {
        state->set(0, node.toArray(), FaceNodeGhost{.a = 0., .cf = 0., .populations = {ghost}});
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
    Box<int, 2> const faceNodes{{0, -2}, {0, nY + 2}};

    OpenT make(daughton::Moments const& ghost) const
    {
        return OpenT{ParticleBoundaryInfo{"protons", ppc, 7}, uniformState<2>(ghost, faceNodes),
                     0};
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
    EXPECT_TRUE(open.usesFaceSums());
}

TEST_F(OpenFace2D, refusesAPopulationWithoutParticlesPerCell)
{
    auto const state = uniformState<2>(maxwellianGhost(density, {0., 0., 0.}, vth), faceNodes);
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

    // rho: ghost layer (n per ghost cell) + entrants + strays, each once. The sums: the strays
    // only (the entrants are in the domain when the patch strategy fills them, the ghost layer
    // never goes there)
    EXPECT_NEAR(density * nY + own.weight + strays.weight, totalOf(moments.rho), 1e-9);
    EXPECT_NEAR(strays.weight, totalOf(sums.grids[0]), 1e-12);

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
    auto const state = uniformState<2>(maxwellianGhost(density, {0.5, 2., 0.}, vth), faceNodes);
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
    // cell's mean of its two face nodes is exactly the node state. The beam moves 0.05 cell along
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
    Box<int, 2> const faceNodes{{0, -w - 1}, {0, nY + w + 1}};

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
                    uniformState<2>(maxwellianGhost(n, V, vth), faceNodes), 0};
    OpenT upperFace{ParticleBoundaryInfo{"protons", ppc, 7},
                    uniformState<2>(maxwellianGhost(n, V, vth), faceNodes), 0};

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


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
