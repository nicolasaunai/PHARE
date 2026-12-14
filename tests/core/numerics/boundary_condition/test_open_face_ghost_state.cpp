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


FaceCellInput referenceInput(std::vector<PopulationFit> const& populations, Side const side,
                             double const Pe = 1., double const Bt2 = 2., double const Bn2 = 0.)
{
    return {
        .populations = populations, .Bt2 = Bt2, .Bn2 = Bn2, .Pe = Pe, .side = side, .normal = 0};
}


OpenFaceOptions options(double const stiffness, double const totalPressureRef = 3.6,
                        double const maxAmplitude = 0.2)
{
    return {
        .stiffness = stiffness, .totalPressureRef = totalPressureRef, .maxAmplitude = maxAmplitude};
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
    FaceCellInput const yFace{.populations = populations,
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


// ------------------------------------------------------------------------- no stream in
//
// Before the wave, the ghost's bulk velocity along the outward normal is max(U_n, -t v_n), with
// t = openFaceInwardStreamTolerance and v_n = sqrt(P_nn / n): the outside of an open face sends
// no stream in. n, P and the tangential velocity are kept; w, a and W come from the fitted state,
// inward velocity included.

namespace
{
// a fit with P_nn / n = 0.8 / 1.5, U_n = outward * outwardU; its limit t v_n = 0.146
Moments fittedMoving(double const outwardU, Side const side, std::size_t const normal)
{
    double const outward = side == Side::Upper ? 1. : -1.;
    Moments fitted       = maxwellian(1.5, {0.2, -0.1, 0.3}, 0.8);
    fitted.U[normal]     = outward * outwardU;
    return fitted;
}

double inwardSpeedLimitOf(Moments const& fitted, std::size_t const normal)
{
    return openFaceInwardStreamTolerance
           * std::sqrt(fitted.P[pairIndex(normal, normal)] / fitted.n);
}

// the drawable state with the wave added, nothing else: as before the no-stream rule, to the bit
Moments withTheWaveOnly(Moments expected, FaceCellWave const& wave, Side const side,
                        std::size_t const normal)
{
    double const outward = side == Side::Upper ? 1. : -1.;
    expected.n *= 1. + wave.a;
    for (auto& pressureComponent : expected.P)
        pressureComponent *= 1. + wave.a;
    expected.U[normal] -= outward * wave.cf * wave.a;
    return expected;
}

void expectSameMoments(Moments const& expected, Moments const& actual)
{
    EXPECT_EQ(expected.n, actual.n);
    EXPECT_EQ(expected.U, actual.U);
    EXPECT_EQ(expected.P, actual.P);
}
} // namespace

TEST(OpenFaceGhostState, AStateMovingOutwardOrSlowlyInwardIsDrawnAsItIs)
{
    // outward at 0.7, inward at 0.1 (below the limit 0.146), inward exactly at the limit: the
    // ghost is the drawable state with the wave added, to the bit
    FaceCellWave const wave{.a = 0.1, .cf = 2.};
    for (auto const side : {Side::Lower, Side::Upper})
        for (std::size_t normal = 0; normal < 3; ++normal)
        {
            double const atTheLimit = -inwardSpeedLimitOf(fittedMoving(0., side, normal), normal);
            for (double const outwardU : {0.7, -0.1, atTheLimit})
            {
                SCOPED_TRACE("normal " + std::to_string(normal) + ", outward U "
                             + std::to_string(outwardU));
                auto const fitted = fittedMoving(outwardU, side, normal);
                auto const ghost  = populationGhostWith(fitted, wave, side, normal);
                ASSERT_TRUE(ghost);
                expectSameMoments(withTheWaveOnly(fitted, wave, side, normal), *ghost);
            }
        }
}


TEST(OpenFaceGhostState, AFasterInwardStreamIsCutToTheTolerance)
{
    // inward at 0.7 > 0.146: the ghost's U_n is -outward 0.146, then - outward cf a with a wave;
    // n, P (the temperature) and the tangential velocity are those of the fit, as for any state
    for (double const a : {0., 0.1})
        for (auto const side : {Side::Lower, Side::Upper})
            for (std::size_t normal = 0; normal < 3; ++normal)
            {
                SCOPED_TRACE("a " + std::to_string(a) + ", normal " + std::to_string(normal));
                double const outward = side == Side::Upper ? 1. : -1.;
                double const cf      = 2.;
                auto const fitted    = fittedMoving(-0.7, side, normal);
                auto const ghost
                    = populationGhostWith(fitted, FaceCellWave{.a = a, .cf = cf}, side, normal);
                ASSERT_TRUE(ghost);

                double const limit = inwardSpeedLimitOf(fitted, normal);
                EXPECT_NEAR(-outward * limit - outward * cf * a, ghost->U[normal], tolerance);
                for (std::size_t direction = 0; direction < 3; ++direction)
                {
                    if (direction != normal)
                    {
                        EXPECT_EQ(fitted.U[direction], ghost->U[direction]);
                    }
                }
                EXPECT_NEAR((1. + a) * fitted.n, ghost->n, tolerance);
                for (std::size_t component = 0; component < fitted.P.size(); ++component)
                    EXPECT_NEAR((1. + a) * fitted.P[component], ghost->P[component], tolerance);
            }
}


TEST(OpenFaceGhostState, WithoutTemperatureAlongTheNormalAnyInwardStreamIsCut)
{
    // a cold population (P = 0) and an empty one (n = 0): no thermal speed, so no tolerance: the
    // inward U_n is cut to 0, as a hard cut would. The empty one never reaches a ghost
    // (drawableState refuses it): the cut itself must not divide by its n
    for (auto const side : {Side::Lower, Side::Upper})
    {
        double const outward = side == Side::Upper ? 1. : -1.;
        Moments cold         = maxwellian(1., {0., 0.4, 0.}, 0.);
        cold.U[0]            = -outward * 0.3;
        auto const ghost     = populationGhostWith(cold, FaceCellWave{}, side, 0);
        ASSERT_TRUE(ghost);
        EXPECT_EQ(0., ghost->U[0]);
        EXPECT_EQ(0.4, ghost->U[1]);

        Moments empty  = maxwellian(0., {0., 0., 0.}, 1.);
        empty.U[0]     = -outward * 0.3;
        auto const cut = open_face_detail::withoutStreamTowardsTheBox(empty, side, 0);
        EXPECT_EQ(0., cut.U[0]);
    }
}


TEST(OpenFaceGhostState, OfTwoPopulationsOnlyTheOneStreamingInwardIsCut)
{
    // upper face: the first population leaves at 0.2 along x, the second comes in at 0.4 with
    // P_nn / n = 1: cut to 0.2 (t = 0.2). They share one wave, after the cut
    std::vector<PopulationFit> const populations{{maxwellian(1., {0.2, 0., 0.}, 1.), 1.},
                                                 {maxwellian(1., {-0.4, 0.3, 0.}, 1.), 1.}};
    auto const input = referenceInput(populations, Side::Upper);
    auto const ghost = ghostState(input, options(1.));

    double const cfa = ghost.cf * ghost.a;
    EXPECT_NEAR(0.2 - cfa, ghost.populations[0].U[0], tolerance);
    EXPECT_NEAR(-openFaceInwardStreamTolerance - cfa, ghost.populations[1].U[0], tolerance);
    EXPECT_EQ(0.3, ghost.populations[1].U[1]);
}


TEST(OpenFaceGhostState, TheAmplitudeAndTheWaveReferenceUseTheInwardVelocity)
{
    // inward at 1 on an upper face: Mn = 0, a = 0.1 as at rest (AnInflowDoesNotReduceTheAmplitude);
    // w = Pi - rho cf un = 3 + sqrt(6), W_target = w + 2 (3.6 - 3) = 4.2 + sqrt(6): the fitted
    // velocity, not the ghost's cut one (0.2)
    std::vector<PopulationFit> const inward{referenceFit(-1.)};
    auto const input = referenceInput(inward, Side::Upper);
    EXPECT_NEAR(0.1, ghostState(input, options(1.)).a, tolerance);
    EXPECT_NEAR(4.2 + std::sqrt(6.), *waveReferenceTarget(input, options(1.)), tolerance);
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
        EXPECT_NEAR(ghostState(input, faceOptions).a, ghostState(input, faceOptions, *W).a,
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
    auto const ghost = ghostState(referenceInput(outgoing, Side::Upper, 1.1), options(0.), *W);
    EXPECT_NEAR(ghost.a, 0., tolerance);
}


TEST(OpenFaceGhostState, AgainstAFrozenReferenceAFreeEndPushesBack)
{
    // a free end: the stress unchanged (dPi = 0), the outward velocity up by 2 u_inc. The plasma
    // flows in at 0.5 before and 0.3 after (u_inc = 0.1): Mn = 0, no Mach factor, and
    // a = k (W - w) / (rho cf^2) = k rho cf 2 u_inc / (rho cf^2) = 2 k u_inc / cf, from the
    // fitted (inward) velocity. The ghost does not copy the inward stream (0.3, P_nn / n = 1):
    // cut to t = 0.2, then pushed into the box by the wave (-0.3 - cf a before the no-stream rule)
    double const uInc = 0.1;
    std::vector<PopulationFit> const before{referenceFit(-0.5)};
    std::vector<PopulationFit> const freeEnd{referenceFit(-0.5 + 2. * uInc)};
    auto const W = waveReferenceTarget(referenceInput(before, Side::Upper), options(0.));
    ASSERT_TRUE(W);
    auto const ghost = ghostState(referenceInput(freeEnd, Side::Upper), options(0.), *W);

    double const cf = std::sqrt(6.);
    double const a  = 2. * openFaceWaveGain * uInc / cf;
    EXPECT_GT(a, 0.);
    EXPECT_NEAR(ghost.a, a, tolerance);
    EXPECT_NEAR(ghost.populations[0].n, 1. + a, tolerance);           // denser
    EXPECT_NEAR(ghost.populations[0].U[0], -openFaceInwardStreamTolerance - cf * a,
                tolerance); // pushed in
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


// ------------------------------------------------------------------------- the reference inside
//
//     W = Pi_inside - rho cf un_inside (rho cf of the face cell),  a = k (W - w) / (rho cf^2)

TEST(OpenFaceInsideReference, APlasmaInsideAlikeTheOneAtTheFaceGivesNoWave)
{
    std::vector<PopulationFit> const atRest{referenceFit()};
    auto const wave = faceCellWaveAgainstInside(referenceInput(atRest, Side::Upper),
                                                NormalState{.Pi = 3., .un = 0.}, options(0.));
    EXPECT_NEAR(wave.a, 0., tolerance);
    EXPECT_NEAR(wave.cf, std::sqrt(6.), tolerance);
}


TEST(OpenFaceInsideReference, AFastWaveOnItsWayOutGivesNoWave)
{
    // the pulse has reached the face and not the inside (or the reverse): Pe from 1 to 1.1,
    // Pi = 3.1, cf^2 = 6.1, un = (Pi - 3) / (rho cf), which keeps w = 3 = the W of the plasma at
    // rest
    std::vector<PopulationFit> const atRest{referenceFit()};
    std::vector<PopulationFit> const inThePulse{referenceFit((3.1 - 3.) / std::sqrt(6.1))};
    NormalState const plasmaAtRest{.Pi = 3., .un = 0.};
    NormalState const plasmaInThePulse{.Pi = 3.1, .un = (3.1 - 3.) / std::sqrt(6.)};

    auto const pulseAtTheFace = faceCellWaveAgainstInside(
        referenceInput(inThePulse, Side::Upper, 1.1), plasmaAtRest, options(0.));
    EXPECT_NEAR(pulseAtTheFace.a, 0., tolerance);

    // seen from the face at rest, the pulse inside is written with the face's rho cf = sqrt(6)
    auto const pulseInside = faceCellWaveAgainstInside(referenceInput(atRest, Side::Upper),
                                                       plasmaInThePulse, options(0.));
    EXPECT_NEAR(pulseInside.a, 0., tolerance);
}


TEST(OpenFaceInsideReference, TheWaveIsKTimesTheGapBetweenTheTwoInvariants)
{
    // the face at rest: w = 3, rho cf = sqrt(6), rho cf^2 = 6
    std::vector<PopulationFit> const atRest{referenceFit()};
    auto const input = referenceInput(atRest, Side::Upper);

    // a higher stress inside: a = k (3.6 - 3) / 6
    EXPECT_NEAR(faceCellWaveAgainstInside(input, {.Pi = 3.6, .un = 0.}, options(0.)).a, 0.05,
                tolerance);
    // the inside moves outward at 0.1 (the face is being left behind): W = 3 - sqrt(6) 0.1
    EXPECT_NEAR(faceCellWaveAgainstInside(input, {.Pi = 3., .un = 0.1}, options(0.)).a,
                -openFaceWaveGain * 0.1 / std::sqrt(6.), tolerance);
    // on a lower face the outward velocity of the face cell is -U_x
    std::vector<PopulationFit> const movingAlongX{referenceFit(0.1)};
    EXPECT_NEAR(faceCellWaveAgainstInside(referenceInput(movingAlongX, Side::Lower),
                                          {.Pi = 3., .un = 0.}, options(0.))
                    .a,
                -openFaceWaveGain * 0.1 / std::sqrt(6.), tolerance);
}


TEST(OpenFaceInsideReference, TheWaveIsClampedReducedByTheMachNumberAndNoneWithoutPlasma)
{
    std::vector<PopulationFit> const atRest{referenceFit()};
    EXPECT_NEAR(faceCellWaveAgainstInside(referenceInput(atRest, Side::Upper),
                                          {.Pi = 30., .un = 0.}, options(0.))
                    .a,
                0.2, tolerance);

    // un = 1: Mn^2 = 1 / 6, w = 3 - sqrt(6); the inside alike but with Pi = 3.6
    std::vector<PopulationFit> const leaving{referenceFit(1.)};
    EXPECT_NEAR(faceCellWaveAgainstInside(referenceInput(leaving, Side::Upper),
                                          {.Pi = 3.6, .un = 1.}, options(0.))
                    .a,
                0.05 * (1. - 1. / 6.), tolerance);

    std::vector<PopulationFit> const noPlasma{{maxwellian(0., {0., 0., 0.}, 0.), 1.}};
    auto const none = faceCellWaveAgainstInside(referenceInput(noPlasma, Side::Upper),
                                                {.Pi = 3.6, .un = 0.}, options(0.));
    EXPECT_EQ(none.a, 0.);
    EXPECT_EQ(none.cf, 0.);
}


TEST(OpenFaceInsideReference, TheInsideIsReadAsLongAgoAsTheFlowNeedsToBringItToTheFace)
{
    // cf = sqrt(6); the band 4 inside
    double const distance = 4.;
    double const slowest  = openFaceCarryingMach * std::sqrt(6.);

    // un = 1 > 0.3 cf: the flow carries the plasma to the face in 4
    std::vector<PopulationFit> const leaving{referenceFit(1.)};
    EXPECT_NEAR(insideReferenceDelay(referenceInput(leaving, Side::Upper), options(0.), distance),
                4., tolerance);

    // at rest, or moving toward the box: as if it moved at 0.3 cf, the longest delay
    for (double const un : {0., 0.1, -1.})
    {
        std::vector<PopulationFit> const slow{referenceFit(un)};
        auto const input = referenceInput(slow, Side::Upper);
        EXPECT_NEAR(insideReferenceDelay(input, options(0.), distance), distance / slowest,
                    tolerance)
            << "un " << un;
        EXPECT_NEAR(longestInsideReferenceDelay(input, options(0.), distance), distance / slowest,
                    tolerance);
    }

    // a distance that is not known: the same instant; no plasma: no delay
    EXPECT_EQ(insideReferenceDelay(referenceInput(leaving, Side::Upper), options(0.), 0.), 0.);
    std::vector<PopulationFit> const noPlasma{{maxwellian(0., {0., 0., 0.}, 0.), 1.}};
    EXPECT_EQ(insideReferenceDelay(referenceInput(noPlasma, Side::Upper), options(0.), distance),
              0.);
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
FaceCellGhost ghostOf(double const a, double const n, double const uy, double const Pyy)
{
    Moments moments            = maxwellian(n, {0., uy, 0.}, 1.);
    moments.P[pairIndex(1, 1)] = Pyy;
    return {.a = a, .cf = 1., .populations = {moments}};
}


// a face of normal x in 2D, cells j = 3, 4, 5 on level 0
OpenFaceState<2> faceWithThreeCells()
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


TEST(OpenFaceState, ACellReadsItsOwnStateAsItIs)
{
    // no mean with its neighbours: a peak along the face stays a peak. The index along the
    // normal does not matter
    auto const face = faceWithThreeCells();

    expectSameMoments(ghostOf(0.2, 3., -0.5, 3.).populations[0], face.cellGhost(0, {-1, 4}, 0));
    EXPECT_EQ(0.2, face.amplitudeOfCell({7, 4}));
}


TEST(OpenFaceState, BeyondTheCellsSetTheEndCellIsContinued)
{
    auto const face = faceWithThreeCells();

    EXPECT_EQ(-0.1, face.amplitudeOfCell({0, 10})); // cell 5
    EXPECT_EQ(0.1, face.amplitudeOfCell({0, -4}));  // cell 3
    expectSameMoments(ghostOf(-0.1, 1., 0., 1.).populations[0], face.cellGhost(0, {-1, 9}, 0));
    EXPECT_EQ(face.cellGhost(0, {0, 3}, 1).n, 0.); // this face has one population only
}


TEST(OpenFaceState, AnEmptyTableThrowsWhenACellReadsIt)
{
    OpenFaceState<2> face{options(1.), 0};
    // a fill before the first fit would inject nothing silently
    try
    {
        (void)face.cellGhost(1, {0, 3}, 0);
        ADD_FAILURE() << "a cell of an empty table must throw";
    }
    catch (std::runtime_error const& error)
    {
        EXPECT_NE(std::string{error.what()}.find("level 1"), std::string::npos) << error.what();
    }
    EXPECT_THROW((void)face.amplitudeOfCell({0, 3}), std::runtime_error);
}


TEST(OpenFaceState, ForgetEmptiesTheTableAndOnlyLevel0CanBeSet)
{
    auto face = faceWithThreeCells();
    EXPECT_THROW(face.set(1, {0, 6}, ghostOf(0.3, 2., 0., 1.)), std::runtime_error);

    face.forget();

    EXPECT_THROW((void)face.cellGhost(0, {0, 3}, 0), std::runtime_error);
}


TEST(OpenFaceState, WorksInOneDimension)
{
    // the face is a single cell: the index along the normal is ignored, on any level
    OpenFaceState<1> face{options(1.), 0};
    face.set(0, {0}, ghostOf(0.1, 2., 0., 1.));

    EXPECT_EQ(0.1, face.amplitudeOfCell({5}));
    EXPECT_EQ(2., face.cellGhost(0, {-1}, 0).n);
    EXPECT_EQ(2., face.cellGhost(2, {-7}, 0).n);
}


// ------------------------------------------------------------------------- the face table

namespace
{
constexpr double notFinite = std::numeric_limits<double>::quiet_NaN();

// the band of the face cell j of a lower x face (the cells x = 0, 1, 2), each cell holding one
// population of mass 1 at rest, of density n, P / m = n; the face cell has B and P_e of the
// reference setup
std::vector<BandCellRecord<2>> bandOf(int const j, double const n, double const Pe = 1.)
{
    std::vector<BandCellRecord<2>> band;
    for (int depth = 0; depth < faceSumBandDepth; ++depth)
        band.push_back({.cell = {depth, j},
                        .sums = {daughton::maxwellianSums(n, {0., 0., 0.}, {1., 1., 1.})}});
    auto& faceCell = band.front();
    faceCell.B     = {0., 1., 1.}; // Bt2 = 2, Bn2 = 0 along x
    faceCell.Pe    = Pe;
    return band;
}

std::vector<BandCellRecord<2>> recordsFor(int const lower, int const upper, auto densityOf)
{
    std::vector<BandCellRecord<2>> records;
    for (int j = lower; j <= upper; ++j)
    {
        auto const band = bandOf(j, densityOf(j));
        records.insert(records.end(), band.begin(), band.end());
    }
    return records;
}

// the record of the face cell j itself (the first layer of its band)
BandCellRecord<2>& faceRecordOf(std::vector<BandCellRecord<2>>& records, int const j)
{
    return *std::ranges::find(records, std::array{0, j}, &BandCellRecord<2>::cell);
}

// a lower x face (normal 0) along y, face cells lower to upper
FaceExtent<2> alongY(int const lower, int const upper, bool const periodic)
{
    return {.lowerCell = {0, lower}, .upperCell = {0, upper}, .periodic = {false, periodic}};
}

std::vector<double> const oneMass{1.};

void expectSameTable(OpenFaceState<2> const& table, OpenFaceState<2> const& other, int const from,
                     int const to)
{
    for (int j = from; j <= to; ++j)
    {
        EXPECT_EQ(table.amplitudeOfCell({0, j}), other.amplitudeOfCell({0, j})) << "cell " << j;
        auto const cell      = table.cellGhost(0, {0, j}, 0);
        auto const otherCell = other.cellGhost(0, {0, j}, 0);
        EXPECT_EQ(cell.n, otherCell.n) << "cell " << j;
        EXPECT_EQ(cell.U, otherCell.U) << "cell " << j;
        EXPECT_EQ(cell.P, otherCell.P) << "cell " << j;
    }
}

// the records of cells 0 to 7 as three patches give them: rows 0-3 split along the normal (the
// patch at the face 2 cells thick, the third layer behind it), rows 4-7 whole; gathered in the
// reverse order, each list reversed
std::vector<BandCellRecord<2>> gatheredFromThreePatches(auto densityOf)
{
    std::vector<BandCellRecord<2>> thin, behind, above;
    for (auto const& record : recordsFor(0, 7, densityOf))
    {
        auto& patch = record.cell[1] >= 4 ? above : record.cell[0] < 2 ? thin : behind;
        patch.push_back(record);
    }
    std::vector<BandCellRecord<2>> records(above.rbegin(), above.rend());
    records.insert(records.end(), behind.rbegin(), behind.rend());
    records.insert(records.end(), thin.rbegin(), thin.rend());
    return records;
}
} // namespace


TEST(OpenFaceTable, TheTableDoesNotDependOnTheOrderNorOnTheSplitOfTheRecords)
{
    // cells 0 to 7, a density that varies (so does a, then smoothed along the face); a second
    // rebuild follows the first
    auto const densityOf    = [](int const j) { return 1. + 0.1 * j + 0.01 * j * j; };
    auto const denserOf     = [&](int const j) { return 1.2 * densityOf(j); };
    auto const tableOptions = options(1.);

    // one patch, its records in order
    OpenFaceState<2> fromOne{tableOptions, BoundaryLocation::XLower};
    fromOne.rebuild(recordsFor(0, 7, densityOf), oneMass, alongY(0, 7, false), 0.);
    fromOne.rebuild(recordsFor(0, 7, denserOf), oneMass, alongY(0, 7, false), 0.1);

    OpenFaceState<2> fromThree{tableOptions, BoundaryLocation::XLower};
    fromThree.rebuild(gatheredFromThreePatches(densityOf), oneMass, alongY(0, 7, false), 0.);
    fromThree.rebuild(gatheredFromThreePatches(denserOf), oneMass, alongY(0, 7, false), 0.1);

    ASSERT_NE(fromOne.amplitudeOfCell({0, 2}), fromOne.amplitudeOfCell({0, 3}));
    expectSameTable(fromOne, fromThree, -2, 9);
}


TEST(OpenFaceTable, AUniformPlasmaGivesTheUniformStateUpToAndBeyondBothKindsOfEnds)
{
    double const n          = 1.5;
    auto const uniformGhost = ghostState(
        FaceCellInput{.populations = std::vector<PopulationFit>{{maxwellian(n, {}, n), 1.}},
                      .Bt2         = 2.,
                      .Bn2         = 0.,
                      .Pe          = 1.,
                      .side        = Side::Lower,
                      .normal      = 0},
        options(1.));

    OpenFaceState<2> physicalEnds{options(1.), BoundaryLocation::XLower};
    physicalEnds.rebuild(recordsFor(0, 7, [&](int) { return n; }), oneMass, alongY(0, 7, false),
                         0.);
    OpenFaceState<2> periodic{options(1.), BoundaryLocation::XLower};
    periodic.rebuild(recordsFor(0, 7, [&](int) { return n; }), oneMass, alongY(0, 7, true), 0.);

    for (auto const* table : {&physicalEnds, &periodic})
        for (int j = -3; j <= 10; ++j)
        {
            EXPECT_NEAR(uniformGhost.a, table->amplitudeOfCell({0, j}), tolerance) << "cell " << j;
            auto const cell = table->cellGhost(0, {0, j}, 0);
            EXPECT_NEAR(uniformGhost.populations[0].n, cell.n, tolerance) << "cell " << j;
            EXPECT_NEAR(uniformGhost.populations[0].U[0], cell.U[0], tolerance) << "cell " << j;
        }
}


TEST(OpenFaceTable, AStatePeakedAlongTheFaceIsNotFlattened)
{
    // n = 3 in one cell, 1 in the others; stiffness 0, no memory: each cell's ghost is its own
    // fit. Smoothing the fit along the face, or a cell taking the mean of two nodes, would lower
    // the peak: a sheet a few cells thick crossing the face would be drained by its ghost
    auto const fittedAlongAPeriodicFace
        = [](int const j) { return (j % 8 + 8) % 8 == 0 ? 3. : 1.; };
    OpenFaceState<2> periodic{options(0.), BoundaryLocation::XLower};
    periodic.rebuild(recordsFor(0, 7, fittedAlongAPeriodicFace), oneMass, alongY(0, 7, true), 0.);
    for (int j = -2; j <= 9; ++j)
        EXPECT_NEAR(fittedAlongAPeriodicFace(j), periodic.cellGhost(0, {0, j}, 0).n, tolerance)
            << "cell " << j;

    // not periodic: beyond an end, the end cell
    auto const fittedAlongAPhysicalFace = [](int const j) { return j == 4 ? 3. : 1.; };
    OpenFaceState<2> physical{options(0.), BoundaryLocation::XLower};
    physical.rebuild(recordsFor(0, 7, fittedAlongAPhysicalFace), oneMass, alongY(0, 7, false), 0.);
    for (int j = -2; j <= 9; ++j)
        EXPECT_NEAR(fittedAlongAPhysicalFace(std::clamp(j, 0, 7)),
                    physical.cellGhost(0, {0, j}, 0).n, tolerance)
            << "cell " << j;
}


namespace
{
// n = 1 and P_e = 1 in every cell but the loud one, P_e = loudPe: with r = 1, P_tot,ref = 3,
// a = 0 elsewhere (Pi = 3) and loudA there (Pi = 3.6, rho cf^2 = 6.6), before the smoothing
constexpr double loudPe = 1.6;
constexpr double loudA  = (3. - 3.6) / 6.6;

OpenFaceOptions loudOptions()
{
    return options(1., 3.);
}

// face cells lower to upper of a lower x face
std::vector<BandCellRecord<2>> loudAt(int const loudCell, int const lower, int const upper)
{
    auto records                       = recordsFor(lower, upper, [](int) { return 1.; });
    faceRecordOf(records, loudCell).Pe = loudPe;
    return records;
}

// n = 1 in every cell: n_g = 1 + a, its smoothed a
void expectSmoothedAmplitudes(OpenFaceState<2> const& table, auto const& smoothedAOf,
                              int const lastCell)
{
    for (int j = 0; j <= lastCell; ++j)
    {
        EXPECT_NEAR(smoothedAOf(j), table.amplitudeOfCell({0, j}), tolerance) << "cell " << j;
        EXPECT_NEAR(1. + smoothedAOf(j), table.cellGhost(0, {0, j}, 0).n, tolerance)
            << "cell " << j;
    }
}
} // namespace


TEST(OpenFaceTable, TheAmplitudeIsSmoothedAlongTheFaceWrappingOrRepeatingTheEndCell)
{
    // a from cell 0 only. Periodic (8 cells): 1/4, 1/2, 1/4 of it on the cells 7, 0, 1. Physical
    // end: cell 0 is its own neighbour beyond the end, 3/4 there, 1/4 on cell 1
    OpenFaceState<2> periodic{loudOptions(), BoundaryLocation::XLower};
    periodic.rebuild(loudAt(0, 0, 7), oneMass, alongY(0, 7, true), 0.);
    auto const aroundCell0 = [](int const j) {
        if (j == 0)
            return 0.5 * loudA;
        return j == 1 or j == 7 ? 0.25 * loudA : 0.;
    };
    expectSmoothedAmplitudes(periodic, aroundCell0, 7);

    OpenFaceState<2> physical{loudOptions(), BoundaryLocation::XLower};
    physical.rebuild(loudAt(0, 0, 7), oneMass, alongY(0, 7, false), 0.);
    auto const besideAPhysicalEnd = [](int const j) {
        if (j == 0)
            return 0.75 * loudA;
        return j == 1 ? 0.25 * loudA : 0.;
    };
    expectSmoothedAmplitudes(physical, besideAPhysicalEnd, 7);
}


TEST(OpenFaceTable, ACellWithoutElectronPressureNeitherGivesNorReceivesAnAmplitude)
{
    // the loud cell 0 and, beside it, cell 1 with P_e not known: cell 1 keeps a = 0 exactly and
    // its own fit, and gives 0 to cell 0 (1/2 of its a, 1/4 of 0 from cell 7) and to cell 2
    auto records                = loudAt(0, 0, 7);
    faceRecordOf(records, 1).Pe = notFinite;
    OpenFaceState<2> table{loudOptions(), BoundaryLocation::XLower};
    table.rebuild(records, oneMass, alongY(0, 7, true), 0.);

    EXPECT_EQ(0., table.amplitudeOfCell({0, 1}));
    EXPECT_NEAR(0.5 * loudA, table.amplitudeOfCell({0, 0}), tolerance);
    EXPECT_NEAR(0.25 * loudA, table.amplitudeOfCell({0, 7}), tolerance);
    EXPECT_NEAR(0., table.amplitudeOfCell({0, 2}), tolerance);
    EXPECT_NEAR(1., table.cellGhost(0, {0, 1}, 0).n, tolerance);
    EXPECT_NEAR(1. + 0.5 * loudA, table.cellGhost(0, {0, 0}, 0).n, tolerance);
}


TEST(OpenFaceTable, InThreeDimensionsTheSmoothingsAlongBothTangentsCompose)
{
    // an x face, y periodic (cells 0 to 3), z not (cells 0 to 3), the loud cell at (y, z) =
    // (0, 0): a = weightAlongY(y) weightAlongZ(z) loudA
    std::vector<BandCellRecord<3>> records;
    for (int y = 0; y <= 3; ++y)
        for (int z = 0; z <= 3; ++z)
            for (int depth = 0; depth < faceSumBandDepth; ++depth)
            {
                BandCellRecord<3> record{
                    .cell = {depth, y, z},
                    .sums = {daughton::maxwellianSums(1., {0., 0., 0.}, {1., 1., 1.})}};
                if (depth == 0)
                {
                    bool const loud = y == 0 and z == 0;
                    record.B        = {0., 1., 1.}; // Bt2 = 2, Bn2 = 0
                    record.Pe       = loud ? loudPe : 1.;
                }
                records.push_back(record);
            }
    FaceExtent<3> const face{
        .lowerCell = {0, 0, 0}, .upperCell = {0, 3, 3}, .periodic = {false, true, false}};
    OpenFaceState<3> table{loudOptions(), BoundaryLocation::XLower};
    table.rebuild(records, oneMass, face, 0.);
    // the records in the reverse order: the same table, to the bit
    OpenFaceState<3> reversed{loudOptions(), BoundaryLocation::XLower};
    reversed.rebuild(std::vector<BandCellRecord<3>>(records.rbegin(), records.rend()), oneMass,
                     face, 0.);

    auto const weightAlongY = [](int const y) {
        int const wrapped = y % 4;
        return wrapped == 0 ? 0.5 : (wrapped == 1 or wrapped == 3) ? 0.25 : 0.;
    };
    auto const weightAlongZ = [](int const z) { return z == 0 ? 0.75 : z == 1 ? 0.25 : 0.; };
    auto const smoothedAOf
        = [&](int const y, int const z) { return weightAlongY(y) * weightAlongZ(z) * loudA; };

    for (int y = 0; y <= 3; ++y)
        for (int z = 0; z <= 3; ++z)
        {
            double const a = table.amplitudeOfCell({0, y, z});
            EXPECT_NEAR(smoothedAOf(y, z), a, tolerance) << "cell " << y << ", " << z;
            EXPECT_EQ(a, reversed.amplitudeOfCell({0, y, z})) << "cell " << y << ", " << z;
            double const n = table.cellGhost(0, {0, y, z}, 0).n;
            EXPECT_NEAR(1. + smoothedAOf(y, z), n, tolerance) << "cell " << y << ", " << z;
            EXPECT_EQ(n, reversed.cellGhost(0, {0, y, z}, 0).n) << "cell " << y << ", " << z;
        }
}


TEST(OpenFaceTable, RecordsMissingACellOrOutsideTheBandOrWithoutTheSideAreRefused)
{
    auto const unit = [](int) { return 1.; };
    auto const face = alongY(0, 7, false);
    OpenFaceState<2> table{options(0.), BoundaryLocation::XLower};

    // a face cell missing, a face cell beyond the face
    EXPECT_THROW(table.rebuild(recordsFor(0, 6, unit), oneMass, face, 0.), std::runtime_error);
    EXPECT_THROW(table.rebuild(recordsFor(0, 8, unit), oneMass, face, 0.), std::runtime_error);

    // the deepest cell of a band missing, a cell deeper than the band
    auto withoutADeepCell = recordsFor(0, 7, unit);
    std::erase_if(withoutADeepCell, [](auto const& record) {
        return record.cell == std::array{faceSumBandDepth - 1, 3};
    });
    EXPECT_THROW(table.rebuild(withoutADeepCell, oneMass, face, 0.), std::runtime_error);
    auto tooDeep = recordsFor(0, 7, unit);
    tooDeep.push_back(BandCellRecord<2>{.cell = {faceSumBandDepth, 3}, .sums = {daughton::Sums{}}});
    EXPECT_THROW(table.rebuild(tooDeep, oneMass, face, 0.), std::runtime_error);

    // one sum per population
    EXPECT_THROW(table.rebuild(recordsFor(0, 7, unit), std::vector<double>{1., 1.}, face, 0.),
                 std::runtime_error);

    OpenFaceState<2> noSide{options(0.), 0};
    EXPECT_THROW(noSide.rebuild(recordsFor(0, 7, unit), oneMass, face, 0.), std::runtime_error);
}


TEST(OpenFaceTable, ACellHeldByOverlappingPatchesAddsTheirRecordsInAnyOrder)
{
    // two level-0 patches may overlap: each records the cells of the band it holds, and the one
    // that does not own a cell holds no particle there (its record has zero sums). The table is
    // that of the owner alone, to the bit, whatever the order of the records
    auto const densityOf = [](int const j) { return 1. + 0.1 * j; };
    auto const face      = alongY(0, 7, false);
    OpenFaceState<2> ownersOnly{options(1.), BoundaryLocation::XLower};
    ownersOnly.rebuild(recordsFor(0, 7, densityOf), oneMass, face, 0.);

    auto overlapping = recordsFor(0, 7, densityOf);
    for (int depth = 0; depth < faceSumBandDepth; ++depth)
    {
        auto notOwned = bandOf(3, 1.)[static_cast<std::size_t>(depth)];
        notOwned.sums = {daughton::Sums{}};
        overlapping.push_back(notOwned);
    }
    for (bool const reversed : {false, true})
    {
        SCOPED_TRACE(reversed ? "reversed" : "in order");
        auto records = overlapping;
        if (reversed)
            std::ranges::reverse(records);
        OpenFaceState<2> withOverlap{options(1.), BoundaryLocation::XLower};
        withOverlap.rebuild(records, oneMass, face, 0.);
        expectSameTable(ownersOnly, withOverlap, -2, 9);
    }
}


TEST(OpenFaceTable, WithoutElectronPressureThereIsNoWave)
{
    OpenFaceState<2> table{options(1., 10.), BoundaryLocation::XLower}; // far from the reference
    auto records = recordsFor(0, 3, [](int) { return 1.; });
    for (auto& record : records)
        record.Pe = notFinite;
    table.rebuild(records, oneMass, alongY(0, 3, true), 0.);

    EXPECT_EQ(table.amplitudeOfCell({0, 2}), 0.);
}


// ------------------------------------------------------------------------- no memory of the fit

TEST(OpenFaceTable, TheFittedStateFollowsTheInsideAtOnce)
{
    // no time filter: a reservoir that lags the inside is unstable when B crosses the face, the
    // slow part is carried by W
    OpenFaceState<2> table{options(0.), BoundaryLocation::XLower};
    table.rebuild(recordsFor(0, 3, [](int) { return 1.; }), oneMass, alongY(0, 3, true), 0.);
    table.rebuild(recordsFor(0, 3, [](int) { return 2.; }), oneMass, alongY(0, 3, true), 0.1);
    EXPECT_NEAR(2., table.cellGhost(0, {0, 1}, 0).n, tolerance);
}


// ------------------------------------------------------------------------- the wave reference

namespace
{
// a uniform periodic face at rest of 4 cells (bandOf: P / m = n, Bt2 = 2): Pi = n + 2 = w,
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
    for (int j = 0; j <= 3; ++j)
        faceRecordOf(records, j).Pe = Pe;
    table.rebuild(records, oneMass, alongY(0, 3, true), dt);
}

double uniformAmplitude(OpenFaceState<2> const& table)
{
    return table.amplitudeOfCell({0, 1});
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
    // cells 0 to 7, a density that varies along the face and in time: W differs per cell
    auto const densityOf   = [](int const j) { return 1. + 0.1 * j + 0.01 * j * j; };
    auto const denserOf    = [&](int const j) { return 1.2 * densityOf(j); };
    auto const tableOptions = withWaveMemory(1., 0.3);
    auto const face         = alongY(0, 7, false);

    OpenFaceState<2> fromOne{tableOptions, BoundaryLocation::XLower};
    fromOne.rebuild(recordsFor(0, 7, densityOf), oneMass, face, 0.);
    fromOne.rebuild(recordsFor(0, 7, denserOf), oneMass, face, 0.1);
    fromOne.rebuild(recordsFor(0, 7, densityOf), oneMass, face, 0.2);

    OpenFaceState<2> fromThree{tableOptions, BoundaryLocation::XLower};
    fromThree.rebuild(gatheredFromThreePatches(densityOf), oneMass, face, 0.);
    fromThree.rebuild(gatheredFromThreePatches(denserOf), oneMass, face, 0.1);
    fromThree.rebuild(gatheredFromThreePatches(densityOf), oneMass, face, 0.2);

    // the memory is at work: without it the amplitude differs
    auto noWaveMemory       = tableOptions;
    noWaveMemory.waveMemory = 0.;
    OpenFaceState<2> withoutIt{noWaveMemory, BoundaryLocation::XLower};
    withoutIt.rebuild(recordsFor(0, 7, densityOf), oneMass, face, 0.);
    withoutIt.rebuild(recordsFor(0, 7, denserOf), oneMass, face, 0.1);
    withoutIt.rebuild(recordsFor(0, 7, densityOf), oneMass, face, 0.2);
    ASSERT_GT(std::abs(fromOne.amplitudeOfCell({0, 4}) - withoutIt.amplitudeOfCell({0, 4})), 1e-6);

    expectSameTable(fromOne, fromThree, -2, 9);
}


// ------------------------------------------------------------------------- refined levels

namespace
{
// cells j = 0 to 5 of an x face, a(j) = 0.1 + 0.01 j^2, n(j) = 1 + 0.2 j, U_y(j) = 0.1 j
OpenFaceState<2> faceWithSixCells()
{
    OpenFaceState<2> face{options(1.), 0};
    for (int j = 0; j <= 5; ++j)
        face.set(0, {0, j}, ghostOf(0.1 + 0.01 * j * j, 1. + 0.2 * j, 0.1 * j, 1.));
    return face;
}
} // namespace


TEST(OpenFaceTable, AFineCellReadsTheLevel0CellThatContainsIt)
{
    // refinement ratio 2: the level-1 cells 2 i and 2 i + 1 are in the level-0 cell i, the
    // level-2 cells 4 i to 4 i + 3 too: the state is piecewise constant along the face
    auto const face = faceWithSixCells();
    for (int i = 0; i <= 5; ++i)
    {
        auto const coarse = face.cellGhost(0, {0, i}, 0);
        for (int fine = 2 * i; fine <= 2 * i + 1; ++fine)
            expectSameMoments(coarse, face.cellGhost(1, {7, fine}, 0));
        for (int fine = 4 * i; fine <= 4 * i + 3; ++fine)
            expectSameMoments(coarse, face.cellGhost(2, {-3, fine}, 0));
    }
}


TEST(OpenFaceTable, BeyondAPhysicalEndAFineCellReadsTheEndCell)
{
    auto const face  = faceWithSixCells();
    auto const first = face.cellGhost(0, {0, 0}, 0);
    auto const last  = face.cellGhost(0, {0, 5}, 0);
    expectSameMoments(first, face.cellGhost(1, {0, -1}, 0)); // in the level-0 cell -1
    expectSameMoments(first, face.cellGhost(2, {0, -9}, 0));
    expectSameMoments(last, face.cellGhost(1, {0, 13}, 0)); // in the level-0 cell 6
    expectSameMoments(last, face.cellGhost(2, {0, 25}, 0));
}


TEST(OpenFaceTable, BeyondAPeriodicEndAFineCellWraps)
{
    // 8 cells; a density that varies, so does the state
    OpenFaceState<2> periodic{options(1.), BoundaryLocation::XLower};
    periodic.rebuild(recordsFor(0, 7, [](int const j) { return 1. + 0.1 * j; }), oneMass,
                     alongY(0, 7, true), 0.);
    auto const cell0 = periodic.cellGhost(0, {0, 0}, 0);
    auto const cell7 = periodic.cellGhost(0, {0, 7}, 0);

    ASSERT_NE(cell0.n, cell7.n);
    expectSameMoments(cell0, periodic.cellGhost(1, {0, 17}, 0)); // in the level-0 cell 8
    expectSameMoments(cell7, periodic.cellGhost(1, {0, -1}, 0)); // in the level-0 cell -1
    expectSameMoments(cell0, periodic.cellGhost(2, {0, 33}, 0));
}


TEST(OpenFaceTable, InThreeDimensionsAFineCellReadsTheLevel0CellAlongBothTangents)
{
    OpenFaceState<3> face{options(1.), 0};
    auto const densityOf = [](int const j, int const k) { return 1. + j + 10. * k; };
    for (int j = 2; j <= 3; ++j)
        for (int k = 3; k <= 4; ++k)
            face.set(0, {0, j, k}, ghostOf(0.1, densityOf(j, k), 0., 1.));

    EXPECT_EQ(densityOf(2, 3), face.cellGhost(1, {0, 5, 7}, 0).n);
    EXPECT_EQ(densityOf(3, 4), face.cellGhost(1, {0, 6, 9}, 0).n);
    EXPECT_EQ(densityOf(3, 3), face.cellGhost(2, {0, 15, 12}, 0).n);
}


// ------------------------------------------------------------------------- the inside band

namespace
{
constexpr int insideOffset = 4;

OpenFaceOptions readingInside()
{
    auto reading             = options(0.);
    reading.insideBandOffset = insideOffset;
    return reading;
}

// the cells of the face cell j a face that reads its reference insideOffset cells inside needs:
// the band of the fit (x = 0, 1, 2) of density nFace, the inside band (x = 4, 5, 6) of density
// nInside, as bandOf; B and P_e of the reference setup on the first cell of each
std::vector<BandCellRecord<2>> bothBandsOf(int const j, double const nFace, double const nInside)
{
    std::vector<BandCellRecord<2>> bands;
    auto const add = [&](int const firstLayer, double const n) {
        for (int layer = firstLayer; layer < firstLayer + faceSumBandDepth; ++layer)
            bands.push_back({.cell = {layer, j},
                             .sums = {daughton::maxwellianSums(n, {0., 0., 0.}, {1., 1., 1.})}});
        auto& firstCell = bands[bands.size() - faceSumBandDepth];
        firstCell.B     = {0., 1., 1.};
        firstCell.Pe    = 1.;
    };
    add(0, nFace);
    add(insideOffset, nInside);
    return bands;
}

std::vector<BandCellRecord<2>> bothBandsOfFourCells(double const nFace, double const nInside)
{
    std::vector<BandCellRecord<2>> records;
    for (int j = 0; j <= 3; ++j)
    {
        auto const bands = bothBandsOf(j, nFace, nInside);
        records.insert(records.end(), bands.begin(), bands.end());
    }
    return records;
}

// the extent of the uniform periodic face of rebuildUniform, with the cell size a face that
// reads its references inside needs
FaceExtent<2> fourCellsOfSize(double const cellSize)
{
    auto extent                = alongY(0, 3, true);
    extent.cellSizeAlongNormal = cellSize;
    return extent;
}

// that face, with an inside band
void rebuildWithInside(OpenFaceState<2>& table, double const nFace, double const nInside,
                       double const dt, double const cellSize = 1.)
{
    table.rebuild(bothBandsOfFourCells(nFace, nInside), oneMass, fourCellsOfSize(cellSize), dt);
}

// the amplitude of that face at its first fit: its inside band has no past, it is read as it is
double amplitudeAtFirstFit(double const nFace, double const nInside)
{
    OpenFaceState<2> table{readingInside(), BoundaryLocation::XLower};
    rebuildWithInside(table, nFace, nInside, 0.);
    return uniformAmplitude(table);
}
} // namespace


TEST(OpenFaceTable, AFaceThatReadsInsideNeedsTheRecordsOfItsInsideBand)
{
    EXPECT_FALSE(insideBandLayers(options(0.)));
    EXPECT_EQ(measuredBandDepth(insideBandLayers(options(0.))), faceSumBandDepth);
    EXPECT_EQ(measuredBandDepth(insideBandLayers(readingInside())),
              insideOffset + faceSumBandDepth);

    OpenFaceState<2> table{readingInside(), BoundaryLocation::XLower};
    EXPECT_THROW(rebuildUniform(table, 1., 0.), std::runtime_error);

    auto missingOneInsideCell = bothBandsOfFourCells(1., 1.);
    std::erase_if(missingOneInsideCell,
                  [](auto const& record) { return record.cell == std::array{5, 2}; });
    EXPECT_THROW(table.rebuild(missingOneInsideCell, oneMass, fourCellsOfSize(1.), 0.),
                 std::runtime_error);

    // the delay comes from the cell size: an extent without it is refused
    EXPECT_THROW(table.rebuild(bothBandsOfFourCells(1., 1.), oneMass, alongY(0, 3, true), 0.),
                 std::runtime_error);

    // a record of the layer between the two bands is accepted, and not read
    auto withTheLayerBetween = bothBandsOfFourCells(1., 1.);
    withTheLayerBetween.push_back(
        {.cell = {3, 1}, .sums = {daughton::maxwellianSums(7., {0., 0., 0.}, {1., 1., 1.})}});
    EXPECT_NO_THROW(table.rebuild(withTheLayerBetween, oneMass, fourCellsOfSize(1.), 0.));
    EXPECT_NEAR(uniformAmplitude(table), 0., tolerance);
}


TEST(OpenFaceTable, TheWaveBringsTheFaceToTheInvariantOfItsInsideBand)
{
    // at rest w = Pi = n + 2 and rho cf^2 = 3 n + 3 (rebuildUniform)
    EXPECT_NEAR(amplitudeAtFirstFit(1., 1.), 0., tolerance);
    EXPECT_NEAR(amplitudeAtFirstFit(1., 1.2), 0.1 / 6., tolerance);   // a = k (3.2 - 3) / 6
    EXPECT_NEAR(amplitudeAtFirstFit(1.2, 1.), -0.1 / 6.6, tolerance); // a = k (3 - 3.2) / 6.6

    OpenFaceState<2> table{readingInside(), BoundaryLocation::XLower};
    rebuildWithInside(table, 1., 1.2, 0.);
    EXPECT_NEAR(table.cellGhost(0, {0, 1}, 0).n, 1. + 0.1 / 6., tolerance);
}


TEST(OpenFaceTable, WithoutElectronPressureInOneOfTheTwoBandsThereIsNoWave)
{
    for (int const firstLayerWithoutPe : {0, insideOffset})
    {
        auto records = bothBandsOfFourCells(1., 1.2);
        for (auto& record : records)
            if (record.cell[0] == firstLayerWithoutPe)
                record.Pe = notFinite;
        OpenFaceState<2> table{readingInside(), BoundaryLocation::XLower};
        table.rebuild(records, oneMass, fourCellsOfSize(1.), 0.);
        EXPECT_EQ(uniformAmplitude(table), 0.) << "layer " << firstLayerWithoutPe;
    }
}


TEST(OpenFaceTable, TheInsideBandIsReadAsItWasWhenThePlasmaNowAtTheFaceWasThere)
{
    // the face at rest (n = 1, cf = sqrt(6)): the inside band is read with the longest delay,
    // (insideOffset cellSize) / (0.3 cf) = 1 for this cell size
    double const cellSize               = openFaceCarryingMach * std::sqrt(6.) / insideOffset;
    double const dt                     = 0.6;
    double const againstTheDenserInside = 0.1 / 6.; // a = k (3.2 - 3) / 6

    OpenFaceState<2> table{readingInside(), BoundaryLocation::XLower};
    rebuildWithInside(table, 1., 1.2, 0., cellSize); // t = 0, the first state kept
    EXPECT_NEAR(uniformAmplitude(table), againstTheDenserInside, tolerance);

    // from now on the inside is as the face. t = 0.6 and 1.2: the state of t - 1 is the one
    // of t = 0, the oldest kept and then the last one kept before t = 0.2
    for (int step = 0; step < 2; ++step)
    {
        rebuildWithInside(table, 1., 1., dt, cellSize);
        EXPECT_NEAR(uniformAmplitude(table), againstTheDenserInside, tolerance) << step;
    }
    // t = 1.8: the state of t = 0.8 is the one kept at t = 0.6
    rebuildWithInside(table, 1., 1., dt, cellSize);
    EXPECT_NEAR(uniformAmplitude(table), 0., tolerance);
}


TEST(OpenFaceTable, BeforeTheInsideBandHasAPastItsOldestKnownPlasmaIsTheReference)
{
    // the first fit comes before P_e is computed (no normal stress known in either band), the
    // second with it: the reference is then that plasma, not the one of the first fit, although
    // it is not as old as the delay (1)
    double const cellSize = openFaceCarryingMach * std::sqrt(6.) / insideOffset;
    auto withoutPe        = bothBandsOfFourCells(1., 1.2);
    for (auto& record : withoutPe)
        record.Pe = notFinite;

    OpenFaceState<2> table{readingInside(), BoundaryLocation::XLower};
    table.rebuild(withoutPe, oneMass, fourCellsOfSize(cellSize), 0.);
    EXPECT_EQ(uniformAmplitude(table), 0.);
    rebuildWithInside(table, 1., 1.2, 0.1, cellSize);
    EXPECT_NEAR(uniformAmplitude(table), 0.1 / 6., tolerance);
}


TEST(OpenFaceTable, ForgetForgetsTheInsideBandOfThePast)
{
    double const cellSize = openFaceCarryingMach * std::sqrt(6.) / insideOffset; // delay 1
    OpenFaceState<2> table{readingInside(), BoundaryLocation::XLower};
    rebuildWithInside(table, 1., 1.2, 0., cellSize);
    table.forget();
    rebuildWithInside(table, 1., 1., 0.6, cellSize); // the only state kept is this one
    EXPECT_NEAR(uniformAmplitude(table), 0., tolerance);
}


TEST(OpenFaceTable, AFaceThatReadsInsideHoldsTheAlfvenWaveAtThePlasmaOfItsInsideBand)
{
    // without wave memory nor inside band: no reference at all
    OpenFaceState<2> noReference{options(0.), BoundaryLocation::XLower};
    rebuildUniform(noReference, 1., 0.);
    EXPECT_FALSE(noReference.alfvenReferenceOfCell(0, {0, 1}));
    EXPECT_FALSE(options(0.).holdsTheIncomingAlfvenWave());
    EXPECT_TRUE(readingInside().holdsTheIncomingAlfvenWave());
    EXPECT_TRUE(withWaveMemory(0., 1.).holdsTheIncomingAlfvenWave());

    // B of the inside band differs from the one at the face: the reference is the inside one,
    // with the bulk velocity of the inside band (at rest)
    auto records = bothBandsOfFourCells(1., 1.2);
    for (auto& record : records)
        if (record.cell[0] == insideOffset)
            record.B = {0.5, 1., -1.};
    OpenFaceState<2> table{readingInside(), BoundaryLocation::XLower};
    table.rebuild(records, oneMass, fourCellsOfSize(1.), 0.);

    auto const reference = table.alfvenReferenceOfCell(0, {0, 1});
    ASSERT_TRUE(reference);
    EXPECT_EQ(reference->B, (std::array{0.5, 1., -1.}));
    for (double const component : reference->U)
        EXPECT_NEAR(component, 0., tolerance);
}


// ------------------------------------------------------------------------- packing for MPI

TEST(OpenFaceTable, RecordsArePackedAndUnpackedAsTheyWere)
{
    std::vector<BandCellRecord<2>> records{
        {.cell = {0, 2},
         .sums = {daughton::maxwellianSums(1.5, {0.1, -0.2, 0.3}, {1., 0.8, 0.6}),
                  daughton::maxwellianSums(0.5, {0., 0., 0.}, {0.3, 0.3, 0.3})},
         .B    = {0.5, 1., -0.5},
         .Pe   = 0.4},
        {.cell = {2, -3}, // deeper than the face cell: no B, no P_e
         .sums = {daughton::Sums{}, daughton::maxwellianSums(2., {1., 0., 0.}, {1., 1., 1.})}}};

    auto const flat = packedBandCellRecords(records);
    ASSERT_EQ(flat.size(), 2u * (2u + 10u * 2u + 4u));
    auto const unpacked = unpackedBandCellRecords<2>(flat, 2);

    ASSERT_EQ(records.size(), unpacked.size());
    for (std::size_t r = 0; r < records.size(); ++r)
    {
        EXPECT_EQ(records[r].cell, unpacked[r].cell);
        for (std::size_t population = 0; population < 2; ++population)
        {
            EXPECT_EQ(records[r].sums[population].s0, unpacked[r].sums[population].s0);
            EXPECT_EQ(records[r].sums[population].s1, unpacked[r].sums[population].s1);
            EXPECT_EQ(records[r].sums[population].s2, unpacked[r].sums[population].s2);
        }
    }
    EXPECT_EQ(records[0].B, unpacked[0].B);
    EXPECT_EQ(records[0].Pe, unpacked[0].Pe);
    EXPECT_TRUE(std::ranges::all_of(unpacked[1].B,
                                    [](double const component) { return std::isnan(component); }));
    EXPECT_TRUE(std::isnan(unpacked[1].Pe));

    EXPECT_THROW((void)unpackedBandCellRecords<2>(std::span{flat}.first(flat.size() - 1), 2),
                 std::runtime_error);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
