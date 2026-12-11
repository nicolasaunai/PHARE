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

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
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


// ------------------------------------------------------------------------- the wave reference W
//
//     w = Pi - rho cf un,  W_target = w + (r / k) (P_tot,ref - Bn^2 / 2 - Pi)
//     a = k (W - w) / (rho cf^2)

TEST(OpenFaceGhostState, WithItsTargetAsReferenceTheAmplitudeIsTheOneWithout)
{
    // the reference setup at rest, r = 1: W_target = 3 + 2 * (3.6 - 3) = 4.2
    std::vector<PopulationFit> const atRest{referenceFit()};
    EXPECT_NEAR(*waveReferenceTarget(referenceInput(atRest, Side::Upper), options(1.)), 4.2,
                tolerance);

    struct Case
    {
        std::vector<PopulationFit> populations;
        double Pe, Bt2, Bn2;
        OpenFaceOptions faceOptions;
    };
    std::vector<PopulationFit> const twoPopulations{{maxwellian(1., {0., 0., 0.}, 1.), 1.},
                                                    {maxwellian(0.25, {0., 0.1, 0.}, 0.125), 4.}};
    std::vector<Case> const cases{
        {atRest, 1., 2., 0., options(1.)},               // a = 0.1
        {{referenceFit(1.)}, 1., 2., 0., options(1.)},   // reduced by the Mach number
        {atRest, 1., 2., 0., options(10.)},              // clamped
        {atRest, 1., 2., 0., options(0.)},               // no stiffness: 0
        {twoPopulations, 0.5, 1., 0.4, options(3., 2.8)} // a = 0.05
    };
    for (auto const& [populations, Pe, Bt2, Bn2, faceOptions] : cases)
    {
        auto const input = referenceInput(populations, Side::Upper, Pe, Bt2, Bn2);
        auto const W     = waveReferenceTarget(input, faceOptions);
        ASSERT_TRUE(W);
        EXPECT_NEAR(ghostState(input, faceOptions).a, ghostState(input, faceOptions, W).a,
                    tolerance);
    }
}


TEST(OpenFaceGhostState, AgainstAFrozenReferenceACleanOutgoingWaveGivesNoWave)
{
    // r = 0: W = w = Pi = 3 before the pulse. The pulse: Pe from 1 to 1.1, Pi = 3.1, cf^2 = 6.1,
    // and the outward velocity un = (Pi - 3) / (rho cf) of an outgoing fast wave (dPi = rho cf
    // dun), which keeps w = 3
    std::vector<PopulationFit> const before{referenceFit()};
    auto const W = waveReferenceTarget(referenceInput(before, Side::Upper), options(0.));
    ASSERT_TRUE(W);
    EXPECT_NEAR(*W, 3., tolerance);

    std::vector<PopulationFit> const outgoing{referenceFit((3.1 - 3.) / std::sqrt(6.1))};
    auto const ghost = ghostState(referenceInput(outgoing, Side::Upper, 1.1), options(0.), W);
    EXPECT_NEAR(ghost.a, 0., tolerance);
}


TEST(OpenFaceGhostState, AgainstAFrozenReferenceAFreeEndPushesBack)
{
    // a free end: the stress unchanged (dPi = 0), the outward velocity up by 2 u_inc. The plasma
    // flows in at 0.5 before and 0.3 after (u_inc = 0.1): Mn = 0, no Mach factor, and
    // a = k (W - w) / (rho cf^2) = k rho cf 2 u_inc / (rho cf^2) = 2 k u_inc / cf
    double const uInc = 0.1;
    std::vector<PopulationFit> const before{referenceFit(-0.5)};
    std::vector<PopulationFit> const freeEnd{referenceFit(-0.5 + 2. * uInc)};
    auto const W = waveReferenceTarget(referenceInput(before, Side::Upper), options(0.));
    ASSERT_TRUE(W);
    auto const ghost = ghostState(referenceInput(freeEnd, Side::Upper), options(0.), W);

    double const cf = std::sqrt(6.);
    double const a  = 2. * openFaceWaveGain * uInc / cf;
    EXPECT_GT(a, 0.);
    EXPECT_NEAR(ghost.a, a, tolerance);
    EXPECT_NEAR(ghost.populations[0].n, 1. + a, tolerance);           // denser
    EXPECT_NEAR(ghost.populations[0].U[0], -0.3 - cf * a, tolerance); // slower outward
}


TEST(OpenFaceGhostState, WithoutStiffnessAReferenceGivesKTimesItsGapToTheInvariant)
{
    // at rest w = Pi = 3; W = 3.6: a = k (3.6 - 3) / (rho cf^2) = 0.5 * 0.6 / 6
    std::vector<PopulationFit> const populations{referenceFit()};
    EXPECT_NEAR(ghostState(referenceInput(populations, Side::Upper), options(0.), 3.6).a, 0.05,
                tolerance);

    // w not finite (Bt2 = +inf: cf = +inf, rho cf un = inf * 0): no wave, and no target for W
    double const infinite         = std::numeric_limits<double>::infinity();
    auto const notFiniteInvariant = referenceInput(populations, Side::Upper, 1., infinite);
    EXPECT_EQ(ghostState(notFiniteInvariant, options(0.), 3.6).a, 0.);
    EXPECT_FALSE(waveReferenceTarget(notFiniteInvariant, options(0.)));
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
    // the amplitude: 0, no wave in a table never built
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

// the records of nodes 0 to 8 as two ranks sharing node 4 give them, gathered the other way
// round, each list reversed
std::vector<FaceNodeRecord<2>> gatheredByTwoRanks(auto densityOf)
{
    auto below = recordsFor(0, 4, densityOf);
    auto above = recordsFor(4, 8, densityOf);
    std::vector<FaceNodeRecord<2>> records(above.rbegin(), above.rend());
    records.insert(records.end(), below.rbegin(), below.rend());
    return records;
}
} // namespace


TEST(OpenFaceTable, TheTableDoesNotDependOnTheOrderNorOnTheSplitOfTheRecords)
{
    // nodes 0 to 8, a density that varies (so does a, then smoothed along the face); a second
    // rebuild runs the time filter
    auto const densityOf   = [](int const j) { return 1. + 0.1 * j + 0.01 * j * j; };
    auto const denserOf    = [&](int const j) { return 1.2 * densityOf(j); };
    auto tableOptions      = withMemory(0.5);
    tableOptions.stiffness = 1.;

    // one rank, its records in order
    OpenFaceState<2> fromOne{tableOptions, BoundaryLocation::XUpper};
    fromOne.rebuild(recordsFor(0, 8, densityOf), oneMass, alongY(0, 8, false), 0.);
    fromOne.rebuild(recordsFor(0, 8, denserOf), oneMass, alongY(0, 8, false), 0.1);

    OpenFaceState<2> fromTwo{tableOptions, BoundaryLocation::XUpper};
    fromTwo.rebuild(gatheredByTwoRanks(densityOf), oneMass, alongY(0, 8, false), 0.);
    fromTwo.rebuild(gatheredByTwoRanks(denserOf), oneMass, alongY(0, 8, false), 0.1);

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


TEST(OpenFaceTable, AStatePeakedAlongTheFaceIsNotFlattened)
{
    // n = 3 on one node, 1 on the others; stiffness 0, no memory: each node's ghost is its own fit
    // and a cell the mean of its two nodes. Smoothing the fit along the face would lower the peak
    // (3 -> 2 here): a sheet a few cells thick crossing the face would be drained by its ghost
    auto const fittedAlongAPeriodicFace
        = [](int const j) { return (j % 8 + 8) % 8 == 0 ? 3. : 1.; };
    OpenFaceState<2> periodic{options(0.), BoundaryLocation::XLower};
    periodic.rebuild(recordsFor(0, 7, fittedAlongAPeriodicFace), oneMass, alongY(0, 8, true), 0.);
    for (int j = -2; j <= 9; ++j)
        EXPECT_NEAR(0.5 * (fittedAlongAPeriodicFace(j) + fittedAlongAPeriodicFace(j + 1)),
                    periodic.cellGhost(0, {0, j}, 0).n, tolerance)
            << "cell " << j;

    // not periodic: the end nodes hold half a hat (n / 2, doubled by the table), and beyond an
    // end the end node is continued
    auto const fittedAlongAPhysicalFace = [](int const j) { return j == 4 ? 3. : 1.; };

    auto const recorded = [&](int const j) {
        bool const atAnEnd = j == 0 or j == 8;
        return atAnEnd ? 0.5 * fittedAlongAPhysicalFace(j) : fittedAlongAPhysicalFace(j);
    };
    OpenFaceState<2> physical{options(0.), BoundaryLocation::XLower};
    physical.rebuild(recordsFor(0, 8, recorded), oneMass, alongY(0, 8, false), 0.);
    for (int j = -2; j <= 9; ++j)
        EXPECT_NEAR(0.5
                        * (fittedAlongAPhysicalFace(std::clamp(j, 0, 8))
                           + fittedAlongAPhysicalFace(std::clamp(j + 1, 0, 8))),
                    physical.cellGhost(0, {0, j}, 0).n, tolerance)
            << "cell " << j;
}


namespace
{
// n = 1 and P_e = 1 at every node but the loud one, P_e = loudPe: with r = 1, P_tot,ref = 3,
// a = 0 elsewhere (Pi = 3) and loudA there (Pi = 3.6, rho cf^2 = 6.6), before the smoothing
constexpr double loudPe = 1.6;
constexpr double loudA  = (3. - 3.6) / 6.6;

OpenFaceOptions loudOptions()
{
    return options(1., 3.);
}

// nodes lower to upper of an x face; physicalEnds: the end nodes hold half a hat (n / 2)
std::vector<FaceNodeRecord<2>> loudAt(int const loudNode, int const lower, int const upper,
                                      bool const physicalEnds)
{
    std::vector<FaceNodeRecord<2>> records;
    for (int j = lower; j <= upper; ++j)
    {
        bool const halfAHat = physicalEnds and (j == lower or j == upper);
        records.push_back(recordAt(j, halfAHat ? 0.5 : 1., j == loudNode ? loudPe : 1.));
    }
    return records;
}

// n = 1 at every node: n_g = 1 + a, its smoothed a; a cell is the mean of its two nodes
void expectSmoothedAmplitudes(OpenFaceState<2> const& table, auto const& smoothedAOf,
                              int const lastNode)
{
    for (int j = 0; j <= lastNode; ++j)
        EXPECT_NEAR(smoothedAOf(j), table.amplitude(0, {0, j}, primalAlongY), tolerance)
            << "node " << j;
    for (int j = 0; j < lastNode; ++j)
        EXPECT_NEAR(0.5 * ((1. + smoothedAOf(j)) + (1. + smoothedAOf(j + 1))),
                    table.cellGhost(0, {0, j}, 0).n, tolerance)
            << "cell " << j;
}
} // namespace


TEST(OpenFaceTable, TheAmplitudeIsSmoothedAlongTheFaceWrappingOrRepeatingTheEndNode)
{
    // a from node 0 only. Periodic (8 nodes, node 8 is node 0): 1/4, 1/2, 1/4 of it on the nodes
    // 7, 0, 1. Physical end: node 0 is its own neighbour beyond the end, 3/4 there, 1/4 on node 1
    OpenFaceState<2> periodic{loudOptions(), BoundaryLocation::XLower};
    periodic.rebuild(loudAt(0, 0, 7, false), oneMass, alongY(0, 8, true), 0.);
    auto const aroundNode0 = [](int const j) {
        if (j == 0 or j == 8)
            return 0.5 * loudA;
        return j == 1 or j == 7 ? 0.25 * loudA : 0.;
    };
    expectSmoothedAmplitudes(periodic, aroundNode0, 8);

    OpenFaceState<2> physical{loudOptions(), BoundaryLocation::XLower};
    physical.rebuild(loudAt(0, 0, 8, true), oneMass, alongY(0, 8, false), 0.);
    auto const besideAPhysicalEnd = [](int const j) {
        if (j == 0)
            return 0.75 * loudA;
        return j == 1 ? 0.25 * loudA : 0.;
    };
    expectSmoothedAmplitudes(physical, besideAPhysicalEnd, 8);
}


TEST(OpenFaceTable, ANodeWithoutElectronPressureNeitherGivesNorReceivesAnAmplitude)
{
    // the loud node 0 and, beside it, node 1 with P_e not known: node 1 keeps a = 0 exactly and
    // its own fit, and gives 0 to node 0 (1/2 of its a, 1/4 of 0 from node 7) and to node 2
    auto records  = loudAt(0, 0, 7, false);
    records[1].Pe = notFinite;
    OpenFaceState<2> table{loudOptions(), BoundaryLocation::XLower};
    table.rebuild(records, oneMass, alongY(0, 8, true), 0.);

    EXPECT_EQ(0., table.amplitude(0, {0, 1}, primalAlongY));
    EXPECT_NEAR(0.5 * loudA, table.amplitude(0, {0, 0}, primalAlongY), tolerance);
    EXPECT_NEAR(0.25 * loudA, table.amplitude(0, {0, 7}, primalAlongY), tolerance);
    EXPECT_NEAR(0., table.amplitude(0, {0, 2}, primalAlongY), tolerance);
    // cell 1: nodes 1 and 2, both n = 1 with a = 0; cell 0: node 0 with half of loudA, node 1
    EXPECT_NEAR(1., table.cellGhost(0, {0, 1}, 0).n, tolerance);
    EXPECT_NEAR(0.5 * ((1. + 0.5 * loudA) + 1.), table.cellGhost(0, {0, 0}, 0).n, tolerance);
}


TEST(OpenFaceTable, InThreeDimensionsTheSmoothingsAlongBothTangentsCompose)
{
    // an x face, y periodic (nodes 0 to 3, node 4 is node 0), z not (nodes 0 to 3, half a hat at
    // both ends), the loud node at (y, z) = (0, 0): a = weightAlongY(y) weightAlongZ(z) loudA
    std::vector<FaceNodeRecord<3>> records;
    for (int y = 0; y <= 3; ++y)
        for (int z = 0; z <= 3; ++z)
        {
            bool const halfAHat = z == 0 or z == 3;
            bool const loud     = y == 0 and z == 0;
            records.push_back({.node = {0, y, z},
                               .slab = {daughton::maxwellianSums(halfAHat ? 0.5 : 1., {0., 0., 0.},
                                                                 {1., 1., 1.})},
                               .Bt2  = 2.,
                               .Bn2  = 0.,
                               .Pe   = loud ? loudPe : 1.});
        }
    FaceExtent<3> const face{
        .lowerNode = {0, 0, 0}, .upperNode = {0, 4, 3}, .periodic = {false, true, false}};
    OpenFaceState<3> table{loudOptions(), BoundaryLocation::XLower};
    table.rebuild(records, oneMass, face, 0.);
    // the records in the reverse order: the same table, to the bit
    OpenFaceState<3> reversed{loudOptions(), BoundaryLocation::XLower};
    reversed.rebuild(std::vector<FaceNodeRecord<3>>(records.rbegin(), records.rend()), oneMass,
                     face, 0.);

    auto const weightAlongY = [](int const y) {
        int const wrapped = y % 4;
        return wrapped == 0 ? 0.5 : (wrapped == 1 or wrapped == 3) ? 0.25 : 0.;
    };
    auto const weightAlongZ = [](int const z) { return z == 0 ? 0.75 : z == 1 ? 0.25 : 0.; };
    auto const smoothedAOf
        = [&](int const y, int const z) { return weightAlongY(y) * weightAlongZ(z) * loudA; };

    using enum QtyCentering;
    std::array<QtyCentering, 3> const onANode{primal, primal, primal};
    for (int y = 0; y <= 3; ++y)
        for (int z = 0; z <= 3; ++z)
        {
            double const a = table.amplitude(0, {0, y, z}, onANode);
            EXPECT_NEAR(smoothedAOf(y, z), a, tolerance) << "node " << y << ", " << z;
            EXPECT_EQ(a, reversed.amplitude(0, {0, y, z}, onANode)) << "node " << y << ", " << z;
        }

    // a cell: the mean of its 4 nodes, each n_g = 1 + a (n = 1)
    for (int y = 0; y <= 3; ++y)
        for (int z = 0; z <= 2; ++z)
        {
            double const expected
                = 0.25
                  * ((1. + smoothedAOf(y, z)) + (1. + smoothedAOf(y + 1, z))
                     + (1. + smoothedAOf(y, z + 1)) + (1. + smoothedAOf(y + 1, z + 1)));
            double const n = table.cellGhost(0, {0, y, z}, 0).n;
            EXPECT_NEAR(expected, n, tolerance) << "cell " << y << ", " << z;
            EXPECT_EQ(n, reversed.cellGhost(0, {0, y, z}, 0).n) << "cell " << y << ", " << z;
        }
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


// ------------------------------------------------------------------------- the wave reference

namespace
{
// a uniform periodic face at rest of 4 nodes (recordAt: P / m = n, Bt2 = 2): Pi = n + 2 = w,
// rho cf^2 = 3 n + 3; n = 1: Pi = 3, rho cf^2 = 6; n = 1.2: Pi = 3.2, rho cf^2 = 6.6.
// With r = 1 and P_tot,ref = 3.6: W_target = w + (r / k) (3.6 - Pi) = 5.2 - n
OpenFaceOptions withWaveMemory(double const stiffness, double const waveMemory)
{
    auto withIt       = options(stiffness);
    withIt.waveMemory = waveMemory;
    return withIt;
}

void rebuildUniform(OpenFaceState<2>& table, double const n, double const dt, double const Pe = 1.)
{
    auto records = recordsFor(0, 3, [&](int) { return n; });
    for (auto& record : records)
        record.Pe = Pe;
    table.rebuild(records, oneMass, alongY(0, 4, true), dt);
}

double uniformAmplitude(OpenFaceState<2> const& table)
{
    return table.amplitude(0, {0, 1}, primalAlongY);
}
} // namespace


TEST(OpenFaceTable, NoWaveMemoryOrNoTimeStepHoldsTheTotalPressureAtOnce)
{
    // n from 1 to 1.2: a = r (3.6 - 3.2) / 6.6, the first fit forgotten
    for (auto const& [waveMemory, dt] : {std::pair{0., 0.1}, std::pair{1., 0.}})
    {
        OpenFaceState<2> table{withWaveMemory(1., waveMemory), BoundaryLocation::XLower};
        rebuildUniform(table, 1., 0.);
        rebuildUniform(table, 1.2, dt);
        EXPECT_NEAR(0.4 / 6.6, uniformAmplitude(table), tolerance)
            << "waveMemory " << waveMemory << ", dt " << dt;
    }
}


TEST(OpenFaceTable, TheWaveReferenceRelaxesAsExpOfMinusTOverTau)
{
    // n from 1 to 1.2 at t = 0, r = 1, tau = 1: W_target from 4.2 to 4, W(t) = 4 + 0.2 exp(-t),
    // a(t) = k (W(t) - 3.2) / 6.6 = (0.4 + 0.1 exp(-t)) / 6.6, whatever the step
    double const tau = 1.;
    for (double const dt : {0.1, 0.25})
    {
        OpenFaceState<2> table{withWaveMemory(1., tau), BoundaryLocation::XLower};
        rebuildUniform(table, 1., 0.);
        for (int step = 1; step <= 4; ++step)
        {
            rebuildUniform(table, 1.2, dt);
            double const t = step * dt;
            EXPECT_NEAR((0.4 + 0.1 * std::exp(-t / tau)) / 6.6, uniformAmplitude(table), tolerance)
                << "dt " << dt << ", t " << t;
        }
    }
}


TEST(OpenFaceTable, OnceTheWaveReferenceHasConvergedTheAmplitudeIsTheOneWithoutMemory)
{
    // tau = 0.5, 40 steps of 1: exp(-80) of the gap is left, a = r (3.6 - 3.2) / 6.6
    OpenFaceState<2> table{withWaveMemory(1., 0.5), BoundaryLocation::XLower};
    rebuildUniform(table, 1., 0.);
    for (int step = 0; step < 40; ++step)
        rebuildUniform(table, 1.2, 1.);
    EXPECT_NEAR(0.4 / 6.6, uniformAmplitude(table), tolerance);
}


TEST(OpenFaceTable, AFrozenWaveReferenceKeepsTheStateBeforeTheChange)
{
    // r = 0, tau = infinity: W stays w = 3 of n = 1; at n = 1.2, w = 3.2:
    // a = k (3 - 3.2) / 6.6 = -1 / 66 at every step
    OpenFaceState<2> table{withWaveMemory(0., std::numeric_limits<double>::infinity()),
                           BoundaryLocation::XLower};
    rebuildUniform(table, 1., 0.);
    for (int step = 0; step < 3; ++step)
    {
        rebuildUniform(table, 1.2, 0.5);
        EXPECT_NEAR(-1. / 66., uniformAmplitude(table), tolerance) << "step " << step;
    }
}


TEST(OpenFaceTable, WithoutElectronPressureTheWaveReferenceIsKept)
{
    // r = 0, tau = 1: W = 3 at n = 1. Then n = 1.2 with P_e not known: no wave, and W is not moved
    // by the 0 the input holds in place of P_e. Then P_e known, 0.5 later: one relaxation only,
    // W = 3.2 - 0.2 exp(-0.5), a = k (W - 3.2) / 6.6
    OpenFaceState<2> table{withWaveMemory(0., 1.), BoundaryLocation::XLower};
    rebuildUniform(table, 1., 0.);
    rebuildUniform(table, 1.2, 0.5, notFinite);
    EXPECT_EQ(0., uniformAmplitude(table));
    rebuildUniform(table, 1.2, 0.5);
    EXPECT_NEAR(-0.1 * std::exp(-0.5) / 6.6, uniformAmplitude(table), tolerance);
}


TEST(OpenFaceTable, ForgetForgetsTheWaveReference)
{
    // without forget a = (0.4 + 0.1 exp(-0.1)) / 6.6; after it, n = 1.2 is met for the first time
    OpenFaceState<2> table{withWaveMemory(1., 1.), BoundaryLocation::XLower};
    rebuildUniform(table, 1., 0.);
    table.forget();
    rebuildUniform(table, 1.2, 0.1);
    EXPECT_NEAR(0.4 / 6.6, uniformAmplitude(table), tolerance);
}


TEST(OpenFaceTable, TheWaveReferenceDoesNotDependOnTheOrderNorOnTheSplitOfTheRecords)
{
    // nodes 0 to 8, a density that varies along the face and in time: W differs per node
    auto const densityOf   = [](int const j) { return 1. + 0.1 * j + 0.01 * j * j; };
    auto const denserOf    = [&](int const j) { return 1.2 * densityOf(j); };
    auto tableOptions      = withWaveMemory(1., 0.3);
    tableOptions.fitMemory = 0.5;
    auto const face        = alongY(0, 8, false);

    OpenFaceState<2> fromOne{tableOptions, BoundaryLocation::XUpper};
    fromOne.rebuild(recordsFor(0, 8, densityOf), oneMass, face, 0.);
    fromOne.rebuild(recordsFor(0, 8, denserOf), oneMass, face, 0.1);
    fromOne.rebuild(recordsFor(0, 8, densityOf), oneMass, face, 0.2);

    OpenFaceState<2> fromTwo{tableOptions, BoundaryLocation::XUpper};
    fromTwo.rebuild(gatheredByTwoRanks(densityOf), oneMass, face, 0.);
    fromTwo.rebuild(gatheredByTwoRanks(denserOf), oneMass, face, 0.1);
    fromTwo.rebuild(gatheredByTwoRanks(densityOf), oneMass, face, 0.2);

    // the memory is at work: without it the amplitude differs
    auto noWaveMemory       = tableOptions;
    noWaveMemory.waveMemory = 0.;
    OpenFaceState<2> withoutIt{noWaveMemory, BoundaryLocation::XUpper};
    withoutIt.rebuild(recordsFor(0, 8, densityOf), oneMass, face, 0.);
    withoutIt.rebuild(recordsFor(0, 8, denserOf), oneMass, face, 0.1);
    withoutIt.rebuild(recordsFor(0, 8, densityOf), oneMass, face, 0.2);
    ASSERT_GT(std::abs(fromOne.amplitude(0, {0, 4}, primalAlongY)
                       - withoutIt.amplitude(0, {0, 4}, primalAlongY)),
              1e-6);

    expectSameTable(fromOne, fromTwo, -2, 10);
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
