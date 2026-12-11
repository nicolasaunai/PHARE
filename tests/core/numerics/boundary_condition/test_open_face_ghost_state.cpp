// Tests of the ghost state of an open face (open_face_ghost_state.hpp) and of the per-face store
// (open_face_state.hpp). Every expected value is computed by hand in the test.
//
// The reference setup: one population of mass 1, n = 1, thermal pressure P / m = 1 along each
// axis, at rest along the normal (x); Pe = 1, Bt2 = 2, Bn2 = 0. By hand:
//     Pinn = 1, Pi = Pinn + Pe + Bt2 / 2 = 3, cf^2 = (3 Pinn + Pe + Bt2) / rho = 6.
// With totalPressureRef = 3.6 the stress is 0.6 below the reference: a = stiffness * 0.6 / 6.

#include "core/numerics/boundary_condition/open_face_ghost_state.hpp"
#include "core/numerics/boundary_condition/open_face_state.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

using namespace PHARE::core;
using daughton::Moments;
using daughton::pairIndex;

namespace
{
constexpr double tolerance = 1e-12;


Moments maxwellian(double const n, std::array<double, 3> const& U, double const thermalPressure)
{
    Moments moments;
    moments.n = n;
    moments.U = U;
    for (std::size_t direction = 0; direction < 3; ++direction)
        moments.P[pairIndex(direction, direction)] = thermalPressure;
    return moments;
}


PopulationFit referenceFit(double const normalVelocity = 0.)
{
    return {maxwellian(1., {normalVelocity, 0.3, -0.2}, 1.), 1.};
}


FaceNodeInput referenceInput(std::vector<PopulationFit> const& populations, Side const side,
                             double const Pe = 1., double const Bt2 = 2., double const Bn2 = 0.)
{
    return {
        .populations = populations, .Bt2 = Bt2, .Bn2 = Bn2, .Pe = Pe, .side = side, .normal = 0};
}


OpenFaceOptions options(double const stiffness, double const totalPressureRef = 3.6,
                        double const maxAmplitude = 0.2)
{
    return {.stiffness        = stiffness,
            .totalPressureRef = totalPressureRef,
            .maxAmplitude     = maxAmplitude,
            .fitMemory        = 0.};
}
} // namespace


TEST(OpenFaceGhostState, NoStiffnessGivesNoWaveAndTheGhostIsTheFit)
{
    std::vector<PopulationFit> const populations{referenceFit()};
    auto const ghost = ghostState(referenceInput(populations, Side::Upper), options(0.));

    EXPECT_EQ(ghost.a, 0.);
    ASSERT_EQ(ghost.populations.size(), 1u);
    auto const& fit = populations[0].moments;
    EXPECT_EQ(ghost.populations[0].n, fit.n);
    EXPECT_EQ(ghost.populations[0].U, fit.U);
    EXPECT_EQ(ghost.populations[0].P, fit.P);
}


TEST(OpenFaceGhostState, StressBelowTheReferenceScalesDensityAndPressure)
{
    std::vector<PopulationFit> const populations{referenceFit()};
    auto const ghost = ghostState(referenceInput(populations, Side::Upper), options(1.));

    double const a = 0.1; // 1 * (3.6 - 3) / (1 * 6)
    EXPECT_NEAR(ghost.a, a, tolerance);
    EXPECT_NEAR(ghost.cf, std::sqrt(6.), tolerance);

    auto const& fit = populations[0].moments;
    auto const& g   = ghost.populations[0];
    EXPECT_NEAR(g.n, (1 + a) * fit.n, tolerance);
    for (std::size_t k = 0; k < fit.P.size(); ++k)
        EXPECT_NEAR(g.P[k], (1 + a) * fit.P[k], tolerance);
}


TEST(OpenFaceGhostState, VelocityIsShiftedTowardTheBoxOnAnUpperFace)
{
    std::vector<PopulationFit> const populations{referenceFit()};
    auto const ghost = ghostState(referenceInput(populations, Side::Upper), options(1.));

    auto const& U = ghost.populations[0].U;
    EXPECT_NEAR(U[0], -0.1 * std::sqrt(6.), tolerance); // 0 - outward cf a: toward smaller x
    EXPECT_EQ(U[1], 0.3);
    EXPECT_EQ(U[2], -0.2);
}


TEST(OpenFaceGhostState, VelocityIsShiftedTowardTheBoxOnALowerFace)
{
    std::vector<PopulationFit> const populations{referenceFit()};
    auto const ghost = ghostState(referenceInput(populations, Side::Lower), options(1.));

    auto const& U = ghost.populations[0].U;
    EXPECT_NEAR(U[0], +0.1 * std::sqrt(6.), tolerance); // toward larger x
    EXPECT_EQ(U[1], 0.3);
    EXPECT_EQ(U[2], -0.2);
}


TEST(OpenFaceGhostState, StressAboveTheReferenceTakesDensityAway)
{
    std::vector<PopulationFit> const populations{referenceFit()};
    auto const ghost = ghostState(referenceInput(populations, Side::Upper), options(0.5, 2.7));

    double const a = -0.025; // 0.5 * (2.7 - 3) / 6
    EXPECT_NEAR(ghost.a, a, tolerance);
    EXPECT_NEAR(ghost.populations[0].n, 1 + a, tolerance);
    EXPECT_NEAR(ghost.populations[0].U[0], +0.025 * std::sqrt(6.), tolerance);
}


TEST(OpenFaceGhostState, TheNormalMagneticPressureIsPartOfTheReference)
{
    std::vector<PopulationFit> const populations{referenceFit()};
    // Bn2 / 2 = 0.3 is taken off the reference: 3.6 - 0.3 - 3 = 0.3, a = 0.3 / 6
    auto const ghost
        = ghostState(referenceInput(populations, Side::Upper, 1., 2., 0.6), options(1.));

    EXPECT_NEAR(ghost.a, 0.05, tolerance);
}


TEST(OpenFaceGhostState, NothingComesInWhenTheOutflowIsSuperFast)
{
    std::vector<PopulationFit> const populations{referenceFit(3.)}; // Mn = 3 / sqrt(6) > 1
    auto const ghost = ghostState(referenceInput(populations, Side::Upper), options(1.));

    EXPECT_EQ(ghost.a, 0.);
    EXPECT_EQ(ghost.populations[0].n, 1.);
    EXPECT_EQ(ghost.populations[0].U[0], 3.);
}


TEST(OpenFaceGhostState, TheAmplitudeIsReducedByTheMachNumber)
{
    // outflow u_n = 1 on an upper face: Mn^2 = 1 / 6, the wave is (1 - 1/6) of the Mn = 0 one
    std::vector<PopulationFit> const populations{referenceFit(1.)};
    auto const ghost = ghostState(referenceInput(populations, Side::Upper), options(1.));

    EXPECT_NEAR(ghost.a, 0.1 * 5. / 6., tolerance);
}


TEST(OpenFaceGhostState, TheAmplitudeIsClampedInBothDirections)
{
    std::vector<PopulationFit> const populations{referenceFit()};

    auto const tooHigh
        = ghostState(referenceInput(populations, Side::Upper), options(10.)); // raw a = 1
    EXPECT_EQ(tooHigh.a, 0.2);

    auto const tooLow
        = ghostState(referenceInput(populations, Side::Upper), options(10., 2.4)); // raw -1
    EXPECT_EQ(tooLow.a, -0.2);

    auto const tighter
        = ghostState(referenceInput(populations, Side::Upper), options(10., 3.6, 0.05));
    EXPECT_EQ(tighter.a, 0.05);
}


TEST(OpenFaceGhostState, AnUnusablePopulationHasAnEmptyGhostAndTheOtherOneIsFine)
{
    std::vector<PopulationFit> const populations{{maxwellian(0., {0., 0., 0.}, 1.), 1.},
                                                 referenceFit()};
    auto const ghost = ghostState(referenceInput(populations, Side::Upper), options(1.));

    ASSERT_EQ(ghost.populations.size(), 2u);
    EXPECT_EQ(ghost.populations[0].n, 0.);
    EXPECT_EQ(ghost.populations[0].U, (std::array<double, 3>{0., 0., 0.}));

    EXPECT_NEAR(ghost.a, 0.1, tolerance); // as if the second population were alone
    EXPECT_NEAR(ghost.populations[1].n, 1.1, tolerance);
}


TEST(OpenFaceGhostState, NoUsablePopulationGivesNoWave)
{
    std::vector<PopulationFit> const populations{{maxwellian(0., {0., 0., 0.}, 1.), 1.}};
    auto const ghost = ghostState(referenceInput(populations, Side::Upper), options(1.));

    EXPECT_EQ(ghost.a, 0.);
    ASSERT_EQ(ghost.populations.size(), 1u);
    EXPECT_EQ(ghost.populations[0].n, 0.);
}


TEST(OpenFaceGhostState, TwoPopulationsShareOneAmplitude)
{
    // A: m = 1, n = 1, P/m = 1.   B: m = 4, n = 0.25, P/m = 0.125 (same normal velocity)
    // rho = 1 + 1 = 2, Pinn = 1 + 4 * 0.125 = 1.5, Pe = 0.5, Bt2 = 1, Bn2 = 0.4
    // Pi = 1.5 + 0.5 + 0.5 = 2.5, cf^2 = (4.5 + 0.5 + 1) / 2 = 3
    // a = 3 * (2.8 - 0.2 - 2.5) / (2 * 3) = 0.05
    std::vector<PopulationFit> const populations{{maxwellian(1., {0., 0., 0.}, 1.), 1.},
                                                 {maxwellian(0.25, {0., 0.1, 0.}, 0.125), 4.}};
    auto const ghost
        = ghostState(referenceInput(populations, Side::Upper, 0.5, 1., 0.4), options(3., 2.8));

    double const a = 0.05;
    EXPECT_NEAR(ghost.a, a, tolerance);
    EXPECT_NEAR(ghost.cf, std::sqrt(3.), tolerance);
    EXPECT_NEAR(ghost.populations[0].n, 1.05, tolerance);
    EXPECT_NEAR(ghost.populations[1].n, 0.25 * 1.05, tolerance);
    for (auto const& population : ghost.populations)
        EXPECT_NEAR(population.U[0], -a * std::sqrt(3.), tolerance);
    EXPECT_NEAR(ghost.populations[1].P[pairIndex(0, 0)], 1.05 * 0.125, tolerance);
}


TEST(OpenFaceGhostState, TheRelativeDriftOfThePopulationsAddsToTheNormalPressure)
{
    // two populations of mass 1, n = 1, P/m = 1, normal velocities +0.5 and -0.5 (bulk 0):
    // Pinn = 2 * (1 + 1 * 0.25) = 2.5, rho = 2, Pe = 0, Bt2 = 0: Pi = 2.5, cf^2 = 7.5 / 2 = 3.75
    // a = 3 * (2.75 - 2.5) / (2 * 3.75) = 0.1
    std::vector<PopulationFit> const populations{{maxwellian(1., {0.5, 0., 0.}, 1.), 1.},
                                                 {maxwellian(1., {-0.5, 0., 0.}, 1.), 1.}};
    auto const ghost
        = ghostState(referenceInput(populations, Side::Upper, 0., 0., 0.), options(3., 2.75));

    EXPECT_NEAR(ghost.a, 0.1, tolerance);
    EXPECT_NEAR(ghost.cf, std::sqrt(3.75), tolerance);
}


TEST(OpenFaceGhostState, AColdPopulationKeepsItsDensityAndEntersTheBulk)
{
    // cold: m = 1, n = 1, P = 0; warm: the reference. rho = 2, Pinn = 0 + 1, Pi = 1 + 1 + 1 = 3,
    // cf^2 = (3 + 1 + 2) / 2 = 3, a = 1 * (3.6 - 3) / (2 * 3) = 0.1. Dropping the cold one, as
    // before, gave rho = 1, cf^2 = 6 and an empty ghost for it
    std::vector<PopulationFit> const populations{{maxwellian(1., {0., 0.4, 0.}, 0.), 1.},
                                                 referenceFit()};
    auto const ghost = ghostState(referenceInput(populations, Side::Upper), options(1.));

    EXPECT_NEAR(ghost.cf, std::sqrt(3.), tolerance);
    EXPECT_NEAR(ghost.a, 0.1, tolerance);
    auto const& cold = ghost.populations[0];
    EXPECT_NEAR(cold.n, 1.1, tolerance);
    EXPECT_NEAR(cold.U[0], -0.1 * std::sqrt(3.), tolerance);
    EXPECT_EQ(cold.U[1], 0.4);
    EXPECT_EQ(cold.P, (std::array<double, 6>{})); // it stays cold
}


TEST(OpenFaceGhostState, AnInflowDoesNotReduceTheAmplitude)
{
    // the plasma flows into the box at u_n = 1: Mn = max(0, outward u_n / cf) = 0, the wave comes
    // in whole (a = 0.1 as at rest; only a fast outflow keeps it out)
    std::vector<PopulationFit> const intoAnUpperFace{referenceFit(-1.)};
    std::vector<PopulationFit> const intoALowerFace{referenceFit(+1.)};

    EXPECT_NEAR(ghostState(referenceInput(intoAnUpperFace, Side::Upper), options(1.)).a, 0.1,
                tolerance);
    EXPECT_NEAR(ghostState(referenceInput(intoALowerFace, Side::Lower), options(1.)).a, 0.1,
                tolerance);
}


TEST(OpenFaceGhostState, NoStiffnessIsTheMirrorWhateverTheOtherInputs)
{
    // 0 times a normal stress that is not finite is not 0: a = 0 comes before the formula
    double const notFinite = std::numeric_limits<double>::quiet_NaN();
    std::vector<PopulationFit> const populations{referenceFit()};
    auto const Bn2NotFinite = referenceInput(populations, Side::Upper, 1., 2., notFinite);
    auto const PeNotFinite  = referenceInput(populations, Side::Upper, notFinite);

    for (auto const& input : {Bn2NotFinite, PeNotFinite})
    {
        auto const ghost = ghostState(input, options(0.));
        EXPECT_EQ(ghost.a, 0.);
        EXPECT_EQ(ghost.populations[0].n, 1.);
        EXPECT_EQ(ghost.populations[0].U, populations[0].moments.U);
    }
}


TEST(OpenFaceGhostState, TheNormalCanBeAnyAxis)
{
    // a y face (normal 1), P / m = 1 along x and z, 2 along y: Pinn = 2, Pi = 2 + 1 + 1 = 4,
    // cf^2 = (3 * 2 + 1 + 2) / 1 = 9, a = (4.9 - 4) / 9 = 0.1; U_y - outward cf a = -0.3
    Moments moments            = maxwellian(1., {0.3, 0., -0.2}, 1.);
    moments.P[pairIndex(1, 1)] = 2.;
    std::vector<PopulationFit> const populations{{moments, 1.}};
    FaceNodeInput const yFace{.populations = populations,
                              .Bt2         = 2.,
                              .Bn2         = 0.,
                              .Pe          = 1.,
                              .side        = Side::Upper,
                              .normal      = 1};
    auto const ghost = ghostState(yFace, options(1., 4.9));

    EXPECT_NEAR(ghost.cf, 3., tolerance);
    EXPECT_NEAR(ghost.a, 0.1, tolerance);
    EXPECT_NEAR(ghost.populations[0].U[1], -0.3, tolerance);
    EXPECT_EQ(ghost.populations[0].U[0], 0.3);
    EXPECT_NEAR(ghost.populations[0].P[pairIndex(1, 1)], 2.2, tolerance);
}


TEST(OpenFaceGhostState, AnOffDiagonalPressureIsScaledAndLeavesTheAmplitude)
{
    // P_xy = 0.3, a correlation of 0.3 (drawable as it is): a = 0.1 as for the reference, which
    // reads P_xx only, and P_xy is scaled by 1 + a like the rest of P
    auto fit                       = referenceFit();
    fit.moments.P[pairIndex(0, 1)] = 0.3;
    std::vector<PopulationFit> const populations{fit};
    auto const ghost = ghostState(referenceInput(populations, Side::Upper), options(1.));

    EXPECT_NEAR(ghost.a, 0.1, tolerance);
    EXPECT_NEAR(ghost.populations[0].P[pairIndex(0, 1)], 1.1 * 0.3, tolerance);
}


// ------------------------------------------------------------------------- drawableState

TEST(OpenFaceDrawableState, AThinOrBrokenPopulationHasNone)
{
    double const notFinite = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(drawableState(maxwellian(0.5 * openFaceDensityMin, {0., 0., 0.}, 1.)));
    EXPECT_FALSE(drawableState(maxwellian(notFinite, {0., 0., 0.}, 1.)));
    EXPECT_FALSE(drawableState(maxwellian(1., {notFinite, 0., 0.}, 1.)));
    EXPECT_FALSE(drawableState(maxwellian(1., {0., 0., 0.}, notFinite)));
}


TEST(OpenFaceDrawableState, AColdPopulationIsKeptAsItIs)
{
    auto const cold  = maxwellian(2., {0.5, -0.25, 0.}, 0.);
    auto const state = drawableState(cold);

    ASSERT_TRUE(state);
    EXPECT_EQ(state->n, cold.n);
    EXPECT_EQ(state->U, cold.U);
    EXPECT_EQ(state->P, cold.P);
}


TEST(OpenFaceDrawableState, ASingularCorrelationIsShrunkUntilItCanBeDrawn)
{
    // v_x = v_y for every particle (two particles, say): correlation 1, the Daughton test refuses
    auto singular               = maxwellian(1., {0.2, 0.1, 0.}, 1.);
    singular.P[pairIndex(0, 1)] = 1.;
    ASSERT_FALSE(daughton::usable(singular, openFaceDensityMin));

    auto const state = drawableState(singular);

    ASSERT_TRUE(state);
    EXPECT_TRUE(daughton::usable(*state, openFaceDensityMin));
    EXPECT_EQ(state->n, singular.n);
    EXPECT_EQ(state->U, singular.U);
    for (std::size_t axis = 0; axis < 3; ++axis)
        EXPECT_EQ(state->P[pairIndex(axis, axis)], 1.);
    EXPECT_GT(state->P[pairIndex(0, 1)], 0.5); // shrunk, not dropped
    EXPECT_LT(state->P[pairIndex(0, 1)], 1.);
}


TEST(OpenFaceDrawableState, ANegativeVarianceIsRoundingAndHasNoCorrelation)
{
    auto rounded               = maxwellian(1., {0., 0., 0.}, 1.);
    rounded.P[pairIndex(0, 0)] = -1e-17;
    rounded.P[pairIndex(0, 1)] = 1e-9;

    auto const state = drawableState(rounded);

    ASSERT_TRUE(state);
    EXPECT_EQ(state->P[pairIndex(0, 0)], 0.);
    EXPECT_EQ(state->P[pairIndex(0, 1)], 0.);
    EXPECT_EQ(state->P[pairIndex(1, 1)], 1.);
}


// ------------------------------------------------------------------------- ghostVelocity

TEST(OpenFaceGhostVelocity, AColdStateGivesItsBulkVelocityExactly)
{
    auto const cold = *drawableState(maxwellian(2., {0.5, -0.25, 0.125}, 0.));
    for (std::size_t normal = 0; normal < 3; ++normal)
        EXPECT_EQ(cold.U, ghostVelocity(cold, normal, {1.3, -0.7, 2.1}));
}


TEST(OpenFaceGhostVelocity, IsTheConditionalDrawOfTheDaughtonCondition)
{
    // a full covariance (correlations xy 0.3, xz -0.17, yz 0.12): v = U + L z with the normal first
    // is the Maxwellian conditioned along the normal, then the first tangent
    auto correlated               = maxwellian(2., {0.5, -0.25, 0.125}, 1.);
    correlated.P[pairIndex(0, 0)] = 2.;
    correlated.P[pairIndex(1, 1)] = 0.5;
    correlated.P[pairIndex(2, 2)] = 1.5;
    correlated.P[pairIndex(0, 1)] = 0.3;
    correlated.P[pairIndex(0, 2)] = -0.3;
    correlated.P[pairIndex(1, 2)] = 0.1;
    ASSERT_TRUE(daughton::usable(correlated, openFaceDensityMin));

    std::array<double, 3> const z{1.3, -0.7, 2.1};
    for (std::size_t normal = 0; normal < 3; ++normal)
    {
        auto const expected = daughton::maxwellianVelocity(correlated, normal, z[0], z[1], z[2]);
        auto const drawn    = ghostVelocity(correlated, normal, z);
        for (std::size_t axis = 0; axis < 3; ++axis)
            EXPECT_NEAR(expected[axis], drawn[axis], tolerance)
                << "normal " << normal << ", axis " << axis;
    }
}


// ------------------------------------------------------------------------- OpenFaceState

namespace
{
// a ghost with one population: density n, velocity along y uy, pressure over mass Pyy along y
// (1 along x and z), and amplitude a
FaceNodeGhost ghostOf(double const a, double const n, double const uy, double const Pyy)
{
    Moments moments            = maxwellian(n, {0., uy, 0.}, 1.);
    moments.P[pairIndex(1, 1)] = Pyy;
    return {.a = a, .cf = 1., .populations = {moments}};
}


// a face of normal x in 2D, nodes at j = 3, 4, 5 on level 0
OpenFaceState<2> faceWithThreeNodes()
{
    OpenFaceState<2> face{options(1.), 0};
    face.set(0, {0, 3}, ghostOf(0.1, 1., 0.5, 1.));
    face.set(0, {0, 4}, ghostOf(0.2, 3., -0.5, 3.));
    face.set(0, {0, 5}, ghostOf(-0.1, 1., 0., 1.));
    return face;
}
} // namespace


TEST(OpenFaceState, TheOptionsAreKept)
{
    OpenFaceState<2> const face{options(1.5, 3.6, 0.1), 0};

    EXPECT_EQ(face.options().stiffness, 1.5);
    EXPECT_EQ(face.options().totalPressureRef, 3.6);
    EXPECT_EQ(face.options().maxAmplitude, 0.1);
}


TEST(OpenFaceState, TheCellStateIsTheMeanOfItsFaceNodesInConservedForm)
{
    auto const face = faceWithThreeNodes();

    // the cell j = 3 has the nodes j = 3 and 4; the index along the normal does not matter
    // sums, node 3: n = 1, n U = 0.5, n U^2 + P = 0.25 + 1 = 1.25
    // sums, node 4: n = 3, n U = -1.5, n U^2 + P = 0.75 + 3 = 3.75
    // mean: 2, -0.5, 2.5  ->  U = -0.25, P_yy = 2.5 - (-0.5)(-0.25) = 2.375
    auto const cell = face.cellGhost(0, {-1, 3}, 0);

    EXPECT_NEAR(cell.n, 2., tolerance);
    EXPECT_NEAR(cell.U[1], -0.25, tolerance);
    EXPECT_NEAR(cell.U[0], 0., tolerance);
    EXPECT_NEAR(cell.P[pairIndex(1, 1)], 2.375, tolerance);
    EXPECT_NEAR(cell.P[pairIndex(0, 0)], 1., tolerance); // P_xx is 1 on both nodes
}


TEST(OpenFaceState, AUniformStateIsReturnedAsItIs)
{
    OpenFaceState<2> face{options(1.), 0};
    face.set(0, {0, 3}, ghostOf(0.1, 1.5, 0.4, 0.7));
    face.set(0, {0, 4}, ghostOf(0.1, 1.5, 0.4, 0.7));

    auto const cell = face.cellGhost(0, {0, 3}, 0);

    EXPECT_NEAR(cell.n, 1.5, tolerance);
    EXPECT_NEAR(cell.U[1], 0.4, tolerance);
    EXPECT_NEAR(cell.P[pairIndex(1, 1)], 0.7, tolerance);
}


// a face of normal x in 2D: the centering of a quantity along y (its x entry is ignored)
constexpr std::array<QtyCentering, 2> primalAlongY{QtyCentering::dual, QtyCentering::primal};
constexpr std::array<QtyCentering, 2> dualAlongY{QtyCentering::primal, QtyCentering::dual};


TEST(OpenFaceState, TheAmplitudeIsTheNodeValueWhenPrimalAlongTheFace)
{
    auto const face = faceWithThreeNodes();

    EXPECT_NEAR(face.amplitude(0, {0, 3}, primalAlongY), 0.1, tolerance);
    EXPECT_NEAR(face.amplitude(0, {0, 4}, primalAlongY), 0.2, tolerance);
    EXPECT_NEAR(face.amplitude(0, {9, 5}, primalAlongY), -0.1, tolerance);
}


TEST(OpenFaceState, TheAmplitudeIsTheMeanOfTheTwoNodesWhenDualAlongTheFace)
{
    auto const face = faceWithThreeNodes();

    EXPECT_NEAR(face.amplitude(0, {0, 3}, dualAlongY), 0.15, tolerance);  // nodes 3, 4
    EXPECT_NEAR(face.amplitude(0, {-2, 4}, dualAlongY), 0.05, tolerance); // nodes 4, 5
}


TEST(OpenFaceState, InThreeDimensionsTheAmplitudeIsAveragedAlongTheDualTangentsOnly)
{
    // a face of normal x, a(j, k) = 0.01 j + 0.1 k^2 on the nodes j = 2, 3 and k = 3, 4
    OpenFaceState<3> face{options(1.), 0};
    auto const amplitudeOf = [](int const j, int const k) { return 0.01 * j + 0.1 * k * k; };
    for (int j = 2; j <= 3; ++j)
        for (int k = 3; k <= 4; ++k)
        {
            FaceNodeGhost ghost;
            ghost.a = amplitudeOf(j, k);
            face.set(0, {0, j, k}, ghost);
        }

    using enum QtyCentering;
    std::array<int, 3> const position{7, 2, 3}; // the index along the normal is ignored
    EXPECT_NEAR(face.amplitude(0, position, {primal, primal, primal}), amplitudeOf(2, 3),
                tolerance);
    // By on an x face: primal along y, dual along z: the mean of 2 nodes along z, not of 4
    EXPECT_NEAR(face.amplitude(0, position, {dual, primal, dual}),
                0.5 * (amplitudeOf(2, 3) + amplitudeOf(2, 4)), tolerance);
    // Bz: dual along y, primal along z
    EXPECT_NEAR(face.amplitude(0, position, {dual, dual, primal}),
                0.5 * (amplitudeOf(2, 3) + amplitudeOf(3, 3)), tolerance);
    // dual along both tangents: the 4 nodes
    EXPECT_NEAR(
        face.amplitude(0, position, {primal, dual, dual}),
        0.25 * (amplitudeOf(2, 3) + amplitudeOf(2, 4) + amplitudeOf(3, 3) + amplitudeOf(3, 4)),
        tolerance);
}


TEST(OpenFaceState, BeyondTheNodesSetTheEndNodeIsContinued)
{
    auto const face = faceWithThreeNodes();

    EXPECT_EQ(face.amplitude(0, {0, 10}, primalAlongY), -0.1); // node 5
    EXPECT_EQ(face.amplitude(0, {0, -4}, primalAlongY), 0.1);  // node 3
    EXPECT_EQ(face.cellGhost(0, {0, 9}, 0).n, 1.);             // nodes 5, 5
    EXPECT_EQ(face.cellGhost(0, {0, 3}, 1).n, 0.);             // this face has one population only
}


TEST(OpenFaceState, AnEmptyTableHasNoAmplitudeAndACellReadingItThrows)
{
    OpenFaceState<2> face{options(1.), 0};
    // the amplitude: 0 on purpose (B is then the plain mirror)
    EXPECT_EQ(face.amplitude(0, {0, 3}, primalAlongY), 0.);
    // a cell: a fill before the first fit would inject nothing silently
    try
    {
        (void)face.cellGhost(1, {0, 3}, 0);
        ADD_FAILURE() << "a cell of an empty table must throw";
    }
    catch (std::runtime_error const& error)
    {
        EXPECT_NE(std::string{error.what()}.find("level 1"), std::string::npos) << error.what();
    }
}


TEST(OpenFaceState, ForgetEmptiesTheTableAndOnlyLevel0CanBeSet)
{
    auto face = faceWithThreeNodes();
    EXPECT_THROW(face.set(1, {0, 6}, ghostOf(0.3, 2., 0., 1.)), std::runtime_error);

    face.forget();

    EXPECT_EQ(face.amplitude(0, {0, 4}, primalAlongY), 0.);
    EXPECT_THROW((void)face.cellGhost(0, {0, 3}, 0), std::runtime_error);
}


TEST(OpenFaceState, WorksInOneDimension)
{
    OpenFaceState<1> face{options(1.), 0};
    face.set(0, {0}, ghostOf(0.1, 2., 0., 1.));

    // the only entry of the centering is the normal one: ignored, the node itself
    EXPECT_NEAR(face.amplitude(0, {5}, {QtyCentering::dual}), 0.1, tolerance);
    EXPECT_NEAR(face.cellGhost(0, {-1}, 0).n, 2., tolerance);
    EXPECT_NEAR(face.amplitude(2, {7}, {QtyCentering::primal}), 0.1, tolerance); // any level
}


// ------------------------------------------------------------------------- the face table

namespace
{
constexpr double notFinite = std::numeric_limits<double>::quiet_NaN();

// one population of mass 1 at rest with P / m = 1, B and Pe of the reference setup
FaceNodeRecord<2> recordAt(int const j, double const n, double const Pe = 1.)
{
    return {.node = {0, j},
            .slab = {daughton::maxwellianSums(n, {0., 0., 0.}, {1., 1., 1.})},
            .Bt2  = 2.,
            .Bn2  = 0.,
            .Pe   = Pe};
}

std::vector<FaceNodeRecord<2>> recordsFor(int const lower, int const upper, auto densityOf)
{
    std::vector<FaceNodeRecord<2>> records;
    for (int j = lower; j <= upper; ++j)
        records.push_back(recordAt(j, densityOf(j)));
    return records;
}

// an x face (normal 0) along y, nodes lower to upper
FaceExtent<2> alongY(int const lower, int const upper, bool const periodic)
{
    return {.lowerNode = {0, lower}, .upperNode = {0, upper}, .periodic = {false, periodic}};
}

std::vector<double> const oneMass{1.};

OpenFaceOptions withMemory(double const fitMemory)
{
    auto withIt      = options(0.);
    withIt.fitMemory = fitMemory;
    return withIt;
}

void expectSameTable(OpenFaceState<2> const& table, OpenFaceState<2> const& other, int const from,
                     int const to)
{
    for (int j = from; j <= to; ++j)
    {
        EXPECT_EQ(table.amplitude(0, {0, j}, primalAlongY),
                  other.amplitude(0, {0, j}, primalAlongY))
            << "node " << j;
        auto const cell      = table.cellGhost(0, {0, j}, 0);
        auto const otherCell = other.cellGhost(0, {0, j}, 0);
        EXPECT_EQ(cell.n, otherCell.n) << "cell " << j;
        EXPECT_EQ(cell.U, otherCell.U) << "cell " << j;
        EXPECT_EQ(cell.P, otherCell.P) << "cell " << j;
    }
}
} // namespace


TEST(OpenFaceTable, TheTableDoesNotDependOnTheOrderNorOnTheSplitOfTheRecords)
{
    // nodes 0 to 8, a density that varies (so does a); a second rebuild runs the time filter
    auto const densityOf   = [](int const j) { return 1. + 0.1 * j + 0.01 * j * j; };
    auto const denserOf    = [&](int const j) { return 1.2 * densityOf(j); };
    auto tableOptions      = withMemory(0.5);
    tableOptions.stiffness = 1.;

    // one rank, its records in order
    OpenFaceState<2> fromOne{tableOptions, BoundaryLocation::XUpper};
    fromOne.rebuild(recordsFor(0, 8, densityOf), oneMass, alongY(0, 8, false), 0.);
    fromOne.rebuild(recordsFor(0, 8, denserOf), oneMass, alongY(0, 8, false), 0.1);

    // two ranks sharing node 4, gathered the other way round, each list reversed
    auto const gathered = [](auto valueOf) {
        auto below = recordsFor(0, 4, valueOf);
        auto above = recordsFor(4, 8, valueOf);
        std::vector<FaceNodeRecord<2>> records(above.rbegin(), above.rend());
        records.insert(records.end(), below.rbegin(), below.rend());
        return records;
    };
    OpenFaceState<2> fromTwo{tableOptions, BoundaryLocation::XUpper};
    fromTwo.rebuild(gathered(densityOf), oneMass, alongY(0, 8, false), 0.);
    fromTwo.rebuild(gathered(denserOf), oneMass, alongY(0, 8, false), 0.1);

    ASSERT_NE(fromOne.amplitude(0, {0, 2}, primalAlongY),
              fromOne.amplitude(0, {0, 3}, primalAlongY));
    expectSameTable(fromOne, fromTwo, -2, 10);
}


TEST(OpenFaceTable, AUniformPlasmaGivesTheUniformStateUpToAndBeyondBothKindsOfEnds)
{
    // the end nodes of a non-periodic face gather half their hat along it: their records hold
    // half the sums, which the table makes up for
    double const n          = 1.5;
    auto const uniformGhost = ghostState(
        FaceNodeInput{.populations = std::vector<PopulationFit>{{maxwellian(n, {}, n), 1.}},
                      .Bt2         = 2.,
                      .Bn2         = 0.,
                      .Pe          = 1.,
                      .side        = Side::Lower,
                      .normal      = 0},
        options(1.));

    OpenFaceState<2> physicalEnds{options(1.), BoundaryLocation::XLower};
    physicalEnds.rebuild(
        recordsFor(0, 8, [&](int const j) { return j == 0 or j == 8 ? n / 2 : n; }), oneMass,
        alongY(0, 8, false), 0.);
    OpenFaceState<2> periodic{options(1.), BoundaryLocation::XLower};
    periodic.rebuild(recordsFor(0, 7, [&](int) { return n; }), oneMass, alongY(0, 8, true), 0.);

    for (auto const* table : {&physicalEnds, &periodic})
        for (int j = -3; j <= 11; ++j)
        {
            EXPECT_NEAR(uniformGhost.a, table->amplitude(0, {0, j}, primalAlongY), tolerance)
                << "node " << j;
            auto const cell = table->cellGhost(0, {0, j}, 0);
            EXPECT_NEAR(uniformGhost.populations[0].n, cell.n, tolerance) << "cell " << j;
            EXPECT_NEAR(uniformGhost.populations[0].U[0], cell.U[0], tolerance) << "cell " << j;
        }
}


TEST(OpenFaceTable, TheSmoothingWrapsAlongAPeriodicTangent)
{
    // n = 2 on node 0, 1 elsewhere. Smoothed: node 0 = 1.5, nodes 1 and 7 = 1.25 (periodic: 8
    // nodes, node 8 is node 0, given too here), the others 1. stiffness 0: the ghost is the fit
    auto const spikeAt0 = [](int const j) { return j == 0 or j == 8 ? 2. : 1.; };
    OpenFaceState<2> periodic{options(0.), BoundaryLocation::XLower};
    periodic.rebuild(recordsFor(0, 8, spikeAt0), oneMass, alongY(0, 8, true), 0.);

    EXPECT_NEAR(periodic.cellGhost(0, {0, 6}, 0).n, 0.5 * (1. + 1.25), tolerance);
    EXPECT_NEAR(periodic.cellGhost(0, {0, 7}, 0).n, 0.5 * (1.25 + 1.5), tolerance);
    EXPECT_NEAR(periodic.cellGhost(0, {0, 0}, 0).n, 0.5 * (1.5 + 1.25), tolerance);
    // beyond the periodic ends: the nodes wrap
    EXPECT_NEAR(periodic.cellGhost(0, {0, -1}, 0).n, 0.5 * (1.25 + 1.5), tolerance);
    EXPECT_NEAR(periodic.cellGhost(0, {0, 16}, 0).n, 0.5 * (1.5 + 1.25), tolerance);

    // not periodic: node 7 does not see node 0 (the end node 8, half a hat: n = 1 once doubled)
    auto const halfAt8 = [&](int const j) { return j == 8 ? 0.5 : spikeAt0(j); };
    OpenFaceState<2> physical{options(0.), BoundaryLocation::XLower};
    physical.rebuild(recordsFor(0, 8, halfAt8), oneMass, alongY(0, 8, false), 0.);
    EXPECT_NEAR(physical.cellGhost(0, {0, 7}, 0).n, 1., tolerance);
}


TEST(OpenFaceTable, RecordsMissingANodeOrBeyondTheFaceOrWithoutTheSideAreRefused)
{
    auto const unit = [](int) { return 1.; };
    OpenFaceState<2> table{options(0.), BoundaryLocation::XLower};
    EXPECT_THROW(table.rebuild(recordsFor(0, 7, unit), oneMass, alongY(0, 8, false), 0.),
                 std::runtime_error);
    EXPECT_THROW(table.rebuild(recordsFor(0, 9, unit), oneMass, alongY(0, 8, false), 0.),
                 std::runtime_error);
    EXPECT_THROW(
        table.rebuild(recordsFor(0, 8, unit), std::vector<double>{1., 1.}, alongY(0, 8, false), 0.),
        std::runtime_error);

    OpenFaceState<2> noSide{options(0.), 0};
    EXPECT_THROW(noSide.rebuild(recordsFor(0, 8, unit), oneMass, alongY(0, 8, false), 0.),
                 std::runtime_error);
}


TEST(OpenFaceTable, WithoutElectronPressureThereIsNoWave)
{
    OpenFaceState<2> table{options(1., 10.), BoundaryLocation::XLower}; // far from the reference
    auto records = recordsFor(0, 4, [](int) { return 1.; });
    for (auto& record : records)
        record.Pe = notFinite;
    table.rebuild(records, oneMass, alongY(0, 4, true), 0.);

    EXPECT_EQ(table.amplitude(0, {0, 2}, primalAlongY), 0.);
}


// ------------------------------------------------------------------------- the time filter

namespace
{
// the density of a uniform periodic table after a first fit at @p first and @p steps fits at
// @p then, @p dt apart
double filteredDensity(OpenFaceOptions const& options, double const first, double const then,
                       int const steps, double const dt)
{
    OpenFaceState<2> table{options, BoundaryLocation::XLower};
    table.rebuild(recordsFor(0, 3, [&](int) { return first; }), oneMass, alongY(0, 4, true), 0.);
    for (int step = 0; step < steps; ++step)
        table.rebuild(recordsFor(0, 3, [&](int) { return then; }), oneMass, alongY(0, 4, true), dt);
    return table.cellGhost(0, {0, 1}, 0).n;
}
} // namespace


TEST(OpenFaceTable, AConstantInputStaysThroughTheTimeFilter)
{
    EXPECT_NEAR(1.5, filteredDensity(withMemory(1.), 1.5, 1.5, 5, 0.2), tolerance);
}


TEST(OpenFaceTable, AStepInputIsApproachedAsOneMinusExpOfMinusTOverTau)
{
    // from 1 to 2 at t = 0, tau = 1: n(t) = 2 - exp(-t), whatever the step
    double const tau = 1.;
    for (double const t : {0.5, 1.})
    {
        double const expected = 2. - std::exp(-t / tau);
        EXPECT_NEAR(expected,
                    filteredDensity(withMemory(tau), 1., 2., static_cast<int>(t / 0.1 + 0.5), 0.1),
                    tolerance)
            << "t " << t;
        EXPECT_NEAR(
            expected,
            filteredDensity(withMemory(tau), 1., 2., static_cast<int>(t / 0.25 + 0.5), 0.25),
            tolerance)
            << "t " << t;
    }
}


TEST(OpenFaceTable, NoMemoryOrNoTimeStepMeansNoFilter)
{
    EXPECT_EQ(2., filteredDensity(withMemory(0.), 1., 2., 1, 0.1));
    EXPECT_EQ(2., filteredDensity(withMemory(1.), 1., 2., 1, 0.));
}


// ------------------------------------------------------------------------- refined levels

namespace
{
// nodes j = 0 to 5 of an x face, a(j) = 0.1 + 0.01 j^2, n(j) = 1 + 0.2 j, U_y(j) = 0.1 j
double amplitudeAt0(int const j)
{
    return 0.1 + 0.01 * j * j;
}

OpenFaceState<2> faceWithSixNodes()
{
    OpenFaceState<2> face{options(1.), 0};
    for (int j = 0; j <= 5; ++j)
        face.set(0, {0, j}, ghostOf(amplitudeAt0(j), 1. + 0.2 * j, 0.1 * j, 1.));
    return face;
}
} // namespace


TEST(OpenFaceTable, OnLevel1TheEvenNodesAreTheLevel0NodesAndTheOddOnesTheirMean)
{
    auto const face = faceWithSixNodes();
    for (int i = 0; i <= 5; ++i)
        EXPECT_EQ(amplitudeAt0(i), face.amplitude(1, {7, 2 * i}, primalAlongY)) << "node " << i;
    for (int i = 0; i < 5; ++i)
        EXPECT_NEAR(0.5 * (amplitudeAt0(i) + amplitudeAt0(i + 1)),
                    face.amplitude(1, {7, 2 * i + 1}, primalAlongY), tolerance)
            << "node " << 2 * i + 1;
    // level 2: a quarter of the way
    EXPECT_NEAR(0.75 * amplitudeAt0(1) + 0.25 * amplitudeAt0(2),
                face.amplitude(2, {0, 5}, primalAlongY), tolerance);
}


TEST(OpenFaceTable, ADualPositionOnLevel1IsTheMeanOfTheTwoLevel1Nodes)
{
    // position 3 on level 1: between the level-1 nodes 3 (mean of level-0 nodes 1, 2) and 4
    auto const face    = faceWithSixNodes();
    double const node3 = 0.5 * (amplitudeAt0(1) + amplitudeAt0(2));
    double const node4 = amplitudeAt0(2);
    EXPECT_NEAR(0.5 * (node3 + node4), face.amplitude(1, {0, 3}, dualAlongY), tolerance);
}


TEST(OpenFaceTable, ACellOnLevel1IsInterpolatedInConservedForm)
{
    // the level-1 cell 2 has the level-1 nodes 2 (level-0 node 1) and 3 (half 1, half 2)
    auto const face   = faceWithSixNodes();
    auto const sumsOf = [](int const j) {
        return daughton::toSums(ghostOf(0., 1. + 0.2 * j, 0.1 * j, 1.).populations[0]);
    };
    auto const expected
        = daughton::toMoments(0.5 * (sumsOf(1) + (0.5 * sumsOf(1) + 0.5 * sumsOf(2))));
    auto const cell = face.cellGhost(1, {0, 2}, 0);

    EXPECT_NEAR(expected.n, cell.n, tolerance);
    EXPECT_NEAR(expected.U[1], cell.U[1], tolerance);
    EXPECT_NEAR(expected.P[pairIndex(1, 1)], cell.P[pairIndex(1, 1)], tolerance);
}


TEST(OpenFaceTable, OnLevel1BeyondAPhysicalEndTheEndNodeIsContinued)
{
    auto const face = faceWithSixNodes();
    EXPECT_EQ(amplitudeAt0(0), face.amplitude(1, {0, -3}, primalAlongY));
    EXPECT_EQ(amplitudeAt0(5), face.amplitude(1, {0, 13}, primalAlongY));
}


TEST(OpenFaceTable, OnLevel1BeyondAPeriodicEndTheTableWraps)
{
    // 8 nodes (node 8 is node 0); a density that varies, so does a
    OpenFaceState<2> periodic{options(1.), BoundaryLocation::XLower};
    periodic.rebuild(recordsFor(0, 7, [](int const j) { return 1. + 0.1 * j; }), oneMass,
                     alongY(0, 8, true), 0.);
    auto const at0 = [&](int const j) { return periodic.amplitude(0, {0, j}, primalAlongY); };

    ASSERT_NE(at0(0), at0(7));
    EXPECT_NEAR(0.5 * (at0(0) + at0(1)), periodic.amplitude(1, {0, 17}, primalAlongY), tolerance);
    EXPECT_NEAR(0.5 * (at0(7) + at0(0)), periodic.amplitude(1, {0, -1}, primalAlongY), tolerance);
}


TEST(OpenFaceTable, InThreeDimensionsALevel1NodeIsBilinear)
{
    OpenFaceState<3> face{options(1.), 0};
    auto const amplitudeOf = [](int const j, int const k) { return 0.01 * j + 0.1 * k * k; };
    for (int j = 2; j <= 3; ++j)
        for (int k = 3; k <= 4; ++k)
        {
            FaceNodeGhost ghost;
            ghost.a = amplitudeOf(j, k);
            face.set(0, {0, j, k}, ghost);
        }

    using enum QtyCentering;
    double const mean
        = 0.25 * (amplitudeOf(2, 3) + amplitudeOf(2, 4) + amplitudeOf(3, 3) + amplitudeOf(3, 4));
    EXPECT_NEAR(mean, face.amplitude(1, {0, 5, 7}, {primal, primal, primal}), tolerance);
}


// ------------------------------------------------------------------------- packing for MPI

TEST(OpenFaceTable, RecordsArePackedAndUnpackedAsTheyWere)
{
    std::vector<FaceNodeRecord<2>> records{
        {.node = {4, 2},
         .slab = {daughton::maxwellianSums(1.5, {0.1, -0.2, 0.3}, {1., 0.8, 0.6}),
                  daughton::maxwellianSums(0.5, {0., 0., 0.}, {0.3, 0.3, 0.3})},
         .Bt2  = 1.25,
         .Bn2  = 0.5,
         .Pe   = 0.4},
        {.node = {4, -3},
         .slab = {daughton::Sums{}, daughton::maxwellianSums(2., {1., 0., 0.}, {1., 1., 1.})},
         .Bt2  = 0.,
         .Bn2  = 2.,
         .Pe   = notFinite}};

    auto const flat = packed(records);
    ASSERT_EQ(flat.size(), 2u * (2u + 10u * 2u + 3u));
    auto const unpacked = unpackedFaceNodeRecords<2>(flat, 2);

    ASSERT_EQ(records.size(), unpacked.size());
    for (std::size_t r = 0; r < records.size(); ++r)
    {
        EXPECT_EQ(records[r].node, unpacked[r].node);
        for (std::size_t population = 0; population < 2; ++population)
        {
            EXPECT_EQ(records[r].slab[population].s0, unpacked[r].slab[population].s0);
            EXPECT_EQ(records[r].slab[population].s1, unpacked[r].slab[population].s1);
            EXPECT_EQ(records[r].slab[population].s2, unpacked[r].slab[population].s2);
        }
        EXPECT_EQ(records[r].Bt2, unpacked[r].Bt2);
        EXPECT_EQ(records[r].Bn2, unpacked[r].Bn2);
    }
    EXPECT_EQ(records[0].Pe, unpacked[0].Pe);
    EXPECT_TRUE(std::isnan(unpacked[1].Pe));

    EXPECT_THROW((void)unpackedFaceNodeRecords<2>(std::span{flat}.first(flat.size() - 1), 2),
                 std::runtime_error);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
