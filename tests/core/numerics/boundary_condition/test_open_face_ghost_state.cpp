// Tests of the ghost state of an open face (open_face_ghost_state.hpp) and of the per-face store
// (open_face_state.hpp). Every expected value is computed by hand in the test.
//
// The reference setup: one population of mass 1, n = 1, thermal pressure P / m = 1 along each
// axis, at rest along the normal (x); Pe = 1, Bt2 = 2. By hand:
//     Pinn = 1, Pi = Pinn + Pe + Bt2 / 2 = 3, cf^2 = (3 Pinn + Pe + Bt2) / rho = 6, w = Pi = 3.
// Against an inside band at rest with Pi = 4.2 (stifferInside): a = k (4.2 - 3) / 6 = 0.1.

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
#include <vector>

using namespace PHARE::core;
using daughton::Moments;
using daughton::pairIndex;

namespace
{
constexpr double tolerance = 1e-12;

//! the inside band of the faces of these tests starts this many cells inside
constexpr int insideOffset = 4;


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
                             double const Pe = 1., double const Bt2 = 2.)
{
    return {.populations = populations, .Bt2 = Bt2, .Pe = Pe, .side = side, .normal = 0};
}


OpenFaceOptions options(double const maxAmplitude = 0.2)
{
    return {.maxAmplitude = maxAmplitude, .insideBandOffset = insideOffset};
}


// the inside band of the reference setup at rest, its normal stress 1.2 above the face's
NormalState const stifferInside{.Pi = 4.2, .un = 0.};


// the ghost state of a face cell against the plasma @p inside: what the face table builds for
// it, before the amplitude is smoothed along the face
FaceCellGhost ghostAgainst(FaceCellInput const& input, NormalState const& inside,
                           OpenFaceOptions const& faceOptions = options())
{
    return ghostStateWith(input, faceCellWave(input, inside, faceOptions));
}
} // namespace


TEST(OpenFaceGhostState, AnInsideAlikeTheFaceCellGivesNoWaveAndTheGhostIsTheFit)
{
    std::vector<PopulationFit> const populations{referenceFit()};
    auto const ghost
        = ghostAgainst(referenceInput(populations, Side::Upper), NormalState{.Pi = 3., .un = 0.});

    EXPECT_EQ(ghost.a, 0.);
    EXPECT_NEAR(ghost.cf, std::sqrt(6.), tolerance);
    ASSERT_EQ(ghost.populations.size(), 1u);
    auto const& fit = populations[0].moments;
    EXPECT_EQ(ghost.populations[0].n, fit.n);
    EXPECT_EQ(ghost.populations[0].U, fit.U);
    EXPECT_EQ(ghost.populations[0].P, fit.P);
}


TEST(OpenFaceGhostState, AStifferInsideScalesDensityAndPressure)
{
    std::vector<PopulationFit> const populations{referenceFit()};
    auto const ghost = ghostAgainst(referenceInput(populations, Side::Upper), stifferInside);

    double const a = 0.1; // k (4.2 - 3) / 6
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
    auto const ghost = ghostAgainst(referenceInput(populations, Side::Upper), stifferInside);

    auto const& U = ghost.populations[0].U;
    EXPECT_NEAR(U[0], -0.1 * std::sqrt(6.), tolerance); // 0 - outward cf a: toward smaller x
    EXPECT_EQ(U[1], 0.3);
    EXPECT_EQ(U[2], -0.2);
}


TEST(OpenFaceGhostState, VelocityIsShiftedTowardTheBoxOnALowerFace)
{
    std::vector<PopulationFit> const populations{referenceFit()};
    auto const ghost = ghostAgainst(referenceInput(populations, Side::Lower), stifferInside);

    auto const& U = ghost.populations[0].U;
    EXPECT_NEAR(U[0], +0.1 * std::sqrt(6.), tolerance); // toward larger x
    EXPECT_EQ(U[1], 0.3);
    EXPECT_EQ(U[2], -0.2);
}


TEST(OpenFaceGhostState, ASofterInsideTakesDensityAway)
{
    std::vector<PopulationFit> const populations{referenceFit()};
    auto const ghost
        = ghostAgainst(referenceInput(populations, Side::Upper), NormalState{.Pi = 2.7, .un = 0.});

    double const a = -0.025; // k (2.7 - 3) / 6
    EXPECT_NEAR(ghost.a, a, tolerance);
    EXPECT_NEAR(ghost.populations[0].n, 1 + a, tolerance);
    EXPECT_NEAR(ghost.populations[0].U[0], +0.025 * std::sqrt(6.), tolerance);
}


TEST(OpenFaceGhostState, NothingComesInWhenTheOutflowIsSuperFast)
{
    // Mn = 3 / sqrt(6) > 1; the inside leaves as fast, 1.2 stiffer
    std::vector<PopulationFit> const populations{referenceFit(3.)};
    auto const ghost
        = ghostAgainst(referenceInput(populations, Side::Upper), NormalState{.Pi = 4.2, .un = 3.});

    EXPECT_EQ(ghost.a, 0.);
    EXPECT_EQ(ghost.populations[0].n, 1.);
    EXPECT_EQ(ghost.populations[0].U[0], 3.);
}


TEST(OpenFaceGhostState, TheAmplitudeIsReducedByTheMachNumber)
{
    // outflow u_n = 1 on an upper face: Mn^2 = 1 / 6, the wave is (1 - 1/6) of the Mn = 0 one
    std::vector<PopulationFit> const populations{referenceFit(1.)};
    auto const ghost
        = ghostAgainst(referenceInput(populations, Side::Upper), NormalState{.Pi = 4.2, .un = 1.});

    EXPECT_NEAR(ghost.a, 0.1 * 5. / 6., tolerance);
}


TEST(OpenFaceGhostState, TheAmplitudeIsClampedInBothDirections)
{
    std::vector<PopulationFit> const populations{referenceFit()};
    auto const input = referenceInput(populations, Side::Upper);

    auto const tooHigh = ghostAgainst(input, NormalState{.Pi = 30., .un = 0.}); // raw a = 2.25
    EXPECT_EQ(tooHigh.a, 0.2);

    auto const tooLow = ghostAgainst(input, NormalState{.Pi = -30., .un = 0.}); // raw a = -2.75
    EXPECT_EQ(tooLow.a, -0.2);

    auto const tighter = ghostAgainst(input, stifferInside, options(0.05)); // raw a = 0.1
    EXPECT_EQ(tighter.a, 0.05);
}


TEST(OpenFaceGhostState, AnUnusablePopulationHasAnEmptyGhostAndTheOtherOneIsFine)
{
    std::vector<PopulationFit> const populations{{maxwellian(0., {0., 0., 0.}, 1.), 1.},
                                                 referenceFit()};
    auto const ghost = ghostAgainst(referenceInput(populations, Side::Upper), stifferInside);

    ASSERT_EQ(ghost.populations.size(), 2u);
    EXPECT_EQ(ghost.populations[0].n, 0.);
    EXPECT_EQ(ghost.populations[0].U, (std::array<double, 3>{0., 0., 0.}));

    EXPECT_NEAR(ghost.a, 0.1, tolerance); // as if the second population were alone
    EXPECT_NEAR(ghost.populations[1].n, 1.1, tolerance);
}


TEST(OpenFaceGhostState, NoUsablePopulationGivesNoWave)
{
    std::vector<PopulationFit> const populations{{maxwellian(0., {0., 0., 0.}, 1.), 1.}};
    auto const ghost = ghostAgainst(referenceInput(populations, Side::Upper), stifferInside);

    EXPECT_EQ(ghost.a, 0.);
    ASSERT_EQ(ghost.populations.size(), 1u);
    EXPECT_EQ(ghost.populations[0].n, 0.);
}


TEST(OpenFaceGhostState, TwoPopulationsShareOneAmplitude)
{
    // A: m = 1, n = 1, P/m = 1.   B: m = 4, n = 0.25, P/m = 0.125 (same normal velocity)
    // rho = 1 + 1 = 2, Pinn = 1 + 4 * 0.125 = 1.5, Pe = 0.5, Bt2 = 1
    // Pi = 1.5 + 0.5 + 0.5 = 2.5, cf^2 = (4.5 + 0.5 + 1) / 2 = 3, rho cf^2 = 6
    // against an inside at rest with Pi = 3.1: a = k (3.1 - 2.5) / 6 = 0.05
    std::vector<PopulationFit> const populations{{maxwellian(1., {0., 0., 0.}, 1.), 1.},
                                                 {maxwellian(0.25, {0., 0.1, 0.}, 0.125), 4.}};
    auto const ghost = ghostAgainst(referenceInput(populations, Side::Upper, 0.5, 1.),
                                    NormalState{.Pi = 3.1, .un = 0.});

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
    // against an inside at rest with Pi = 4: a = k (4 - 2.5) / (2 * 3.75) = 0.1
    std::vector<PopulationFit> const populations{{maxwellian(1., {0.5, 0., 0.}, 1.), 1.},
                                                 {maxwellian(1., {-0.5, 0., 0.}, 1.), 1.}};
    auto const ghost = ghostAgainst(referenceInput(populations, Side::Upper, 0., 0.),
                                    NormalState{.Pi = 4., .un = 0.});

    EXPECT_NEAR(ghost.a, 0.1, tolerance);
    EXPECT_NEAR(ghost.cf, std::sqrt(3.75), tolerance);
}


TEST(OpenFaceGhostState, AColdPopulationKeepsItsDensityAndEntersTheBulk)
{
    // cold: m = 1, n = 1, P = 0; warm: the reference. rho = 2, Pinn = 0 + 1, Pi = 1 + 1 + 1 = 3,
    // cf^2 = (3 + 1 + 2) / 2 = 3, a = k (4.2 - 3) / (2 * 3) = 0.1. Dropping the cold one would
    // give rho = 1, cf^2 = 6 and an empty ghost for it
    std::vector<PopulationFit> const populations{{maxwellian(1., {0., 0.4, 0.}, 0.), 1.},
                                                 referenceFit()};
    auto const ghost = ghostAgainst(referenceInput(populations, Side::Upper), stifferInside);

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
    // the plasma flows into the box at u_n = 1, inside as at the face: Mn = max(0, outward u_n /
    // cf) = 0, the wave comes in whole (a = 0.1 as at rest; only a fast outflow keeps it out).
    // w = Pi - rho cf un = 3 + sqrt(6) from the fitted velocity, not the ghost's cut one (0.2)
    std::vector<PopulationFit> const intoAnUpperFace{referenceFit(-1.)};
    std::vector<PopulationFit> const intoALowerFace{referenceFit(+1.)};
    NormalState const flowingIn{.Pi = 4.2, .un = -1.};

    EXPECT_NEAR(ghostAgainst(referenceInput(intoAnUpperFace, Side::Upper), flowingIn).a, 0.1,
                tolerance);
    EXPECT_NEAR(ghostAgainst(referenceInput(intoALowerFace, Side::Lower), flowingIn).a, 0.1,
                tolerance);
}


TEST(OpenFaceGhostState, AValueThatIsNotFiniteGivesNoWave)
{
    // P_e not finite: no fast speed. Bt2 = +inf: cf = +inf, w = Pi - rho cf un = inf - inf * 0.
    // The inside not finite: no W to measure the wave against, the cell keeps its cf
    double const notFinite = std::numeric_limits<double>::quiet_NaN();
    double const infinite  = std::numeric_limits<double>::infinity();
    std::vector<PopulationFit> const populations{referenceFit()};
    auto const atTheFace = referenceInput(populations, Side::Upper);

    for (auto const& input : {referenceInput(populations, Side::Upper, notFinite),
                              referenceInput(populations, Side::Upper, 1., infinite)})
        EXPECT_EQ(faceCellWave(input, stifferInside, options()).a, 0.);

    auto const insideNotFinite
        = faceCellWave(atTheFace, NormalState{.Pi = notFinite, .un = 0.}, options());
    EXPECT_EQ(insideNotFinite.a, 0.);
    EXPECT_NEAR(insideNotFinite.cf, std::sqrt(6.), tolerance);
}


TEST(OpenFaceGhostState, TheNormalCanBeAnyAxis)
{
    // a y face (normal 1), P / m = 1 along x and z, 2 along y: Pinn = 2, Pi = 2 + 1 + 1 = 4,
    // cf^2 = (3 * 2 + 1 + 2) / 1 = 9; against an inside with Pi = 5.8: a = k (5.8 - 4) / 9 = 0.1;
    // U_y - outward cf a = -0.3
    Moments moments            = maxwellian(1., {0.3, 0., -0.2}, 1.);
    moments.P[pairIndex(1, 1)] = 2.;
    std::vector<PopulationFit> const populations{{moments, 1.}};
    FaceCellInput const yFace{
        .populations = populations, .Bt2 = 2., .Pe = 1., .side = Side::Upper, .normal = 1};
    auto const ghost = ghostAgainst(yFace, NormalState{.Pi = 5.8, .un = 0.});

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
    auto const ghost = ghostAgainst(referenceInput(populations, Side::Upper), stifferInside);

    EXPECT_NEAR(ghost.a, 0.1, tolerance);
    EXPECT_NEAR(ghost.populations[0].P[pairIndex(0, 1)], 1.1 * 0.3, tolerance);
}


// ------------------------------------------------------------------------- no stream in
//
// Before the wave, the ghost's bulk velocity along the outward normal is max(U_n, -t v_n), with
// t = openFaceInwardStreamTolerance and v_n = sqrt(P_nn / n): the outside of an open face sends
// no stream in. n, P and the tangential velocity are kept; w and a come from the fitted state,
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
    auto const ghost = ghostAgainst(input, stifferInside);

    double const cfa = ghost.cf * ghost.a;
    EXPECT_NEAR(0.2 - cfa, ghost.populations[0].U[0], tolerance);
    EXPECT_NEAR(-openFaceInwardStreamTolerance - cfa, ghost.populations[1].U[0], tolerance);
    EXPECT_EQ(0.3, ghost.populations[1].U[1]);
}


// ------------------------------------------------------------------------- the reference inside
//
//     W = Pi_inside - rho cf un_inside (rho cf of the face cell),  a = k (W - w) / (rho cf^2)

TEST(OpenFaceInsideReference, AFastWaveOnItsWayOutGivesNoWave)
{
    // the pulse has reached the face and not the inside (or the reverse): Pe from 1 to 1.1,
    // Pi = 3.1, cf^2 = 6.1, un = (Pi - 3) / (rho cf), which keeps w = 3 = the W of the plasma at
    // rest
    std::vector<PopulationFit> const atRest{referenceFit()};
    std::vector<PopulationFit> const inThePulse{referenceFit((3.1 - 3.) / std::sqrt(6.1))};
    NormalState const plasmaAtRest{.Pi = 3., .un = 0.};
    NormalState const plasmaInThePulse{.Pi = 3.1, .un = (3.1 - 3.) / std::sqrt(6.)};

    auto const pulseAtTheFace
        = faceCellWave(referenceInput(inThePulse, Side::Upper, 1.1), plasmaAtRest, options());
    EXPECT_NEAR(pulseAtTheFace.a, 0., tolerance);

    // seen from the face at rest, the pulse inside is written with the face's rho cf = sqrt(6)
    auto const pulseInside
        = faceCellWave(referenceInput(atRest, Side::Upper), plasmaInThePulse, options());
    EXPECT_NEAR(pulseInside.a, 0., tolerance);
}


TEST(OpenFaceInsideReference, AFreeEndPushesBack)
{
    // a free end: the stress unchanged (dPi = 0), the outward velocity up by 2 u_inc. The plasma
    // flows in at 0.5 inside and 0.3 at the face (u_inc = 0.1): Mn = 0, no Mach factor, and
    // a = k (W - w) / (rho cf^2) = k rho cf 2 u_inc / (rho cf^2) = 2 k u_inc / cf, from the
    // fitted (inward) velocity. The ghost does not copy the inward stream (0.3, P_nn / n = 1):
    // cut to t = 0.2, then pushed into the box by the wave
    double const uInc = 0.1;
    NormalState const inside{.Pi = 3., .un = -0.5};
    std::vector<PopulationFit> const freeEnd{referenceFit(-0.5 + 2. * uInc)};
    auto const ghost = ghostAgainst(referenceInput(freeEnd, Side::Upper), inside);

    double const cf = std::sqrt(6.);
    double const a  = 2. * openFaceWaveGain * uInc / cf;
    EXPECT_GT(a, 0.);
    EXPECT_NEAR(ghost.a, a, tolerance);
    EXPECT_NEAR(ghost.populations[0].n, 1. + a, tolerance); // denser
    EXPECT_NEAR(ghost.populations[0].U[0], -openFaceInwardStreamTolerance - cf * a,
                tolerance); // pushed in
}


TEST(OpenFaceInsideReference, TheWaveIsKTimesTheGapBetweenTheTwoInvariants)
{
    // the face at rest: w = 3, rho cf = sqrt(6), rho cf^2 = 6
    std::vector<PopulationFit> const atRest{referenceFit()};
    auto const input = referenceInput(atRest, Side::Upper);

    // a higher stress inside: a = k (3.6 - 3) / 6
    EXPECT_NEAR(faceCellWave(input, {.Pi = 3.6, .un = 0.}, options()).a, 0.05, tolerance);
    // the inside moves outward at 0.1 (the face is being left behind): W = 3 - sqrt(6) 0.1
    EXPECT_NEAR(faceCellWave(input, {.Pi = 3., .un = 0.1}, options()).a,
                -openFaceWaveGain * 0.1 / std::sqrt(6.), tolerance);
    // on a lower face the outward velocity of the face cell is -U_x
    std::vector<PopulationFit> const movingAlongX{referenceFit(0.1)};
    EXPECT_NEAR(
        faceCellWave(referenceInput(movingAlongX, Side::Lower), {.Pi = 3., .un = 0.}, options()).a,
        -openFaceWaveGain * 0.1 / std::sqrt(6.), tolerance);
}


TEST(OpenFaceInsideReference, TheWaveIsClampedReducedByTheMachNumberAndNoneWithoutPlasma)
{
    std::vector<PopulationFit> const atRest{referenceFit()};
    EXPECT_NEAR(
        faceCellWave(referenceInput(atRest, Side::Upper), {.Pi = 30., .un = 0.}, options()).a, 0.2,
        tolerance);

    // un = 1: Mn^2 = 1 / 6, w = 3 - sqrt(6); the inside alike but with Pi = 3.6
    std::vector<PopulationFit> const leaving{referenceFit(1.)};
    EXPECT_NEAR(
        faceCellWave(referenceInput(leaving, Side::Upper), {.Pi = 3.6, .un = 1.}, options()).a,
        0.05 * (1. - 1. / 6.), tolerance);

    std::vector<PopulationFit> const noPlasma{{maxwellian(0., {0., 0., 0.}, 0.), 1.}};
    auto const none
        = faceCellWave(referenceInput(noPlasma, Side::Upper), {.Pi = 3.6, .un = 0.}, options());
    EXPECT_EQ(none.a, 0.);
    EXPECT_EQ(none.cf, 0.);
}


TEST(OpenFaceInsideReference, ACellWithoutAWaveKeepsItsFastSpeed)
{
    std::vector<PopulationFit> const atRest{referenceFit()};
    auto const withoutWave = faceCellWithoutWave(referenceInput(atRest, Side::Upper));
    EXPECT_EQ(withoutWave.a, 0.);
    EXPECT_NEAR(withoutWave.cf, std::sqrt(6.), tolerance);

    std::vector<PopulationFit> const noPlasma{{maxwellian(0., {0., 0., 0.}, 0.), 1.}};
    EXPECT_EQ(faceCellWithoutWave(referenceInput(noPlasma, Side::Upper)).cf, 0.);
}


TEST(OpenFaceInsideReference, TheInsideIsReadAsLongAgoAsTheFlowNeedsToBringItToTheFace)
{
    // cf = sqrt(6); the band 4 inside
    double const distance = 4.;
    double const slowest  = openFaceCarryingMach * std::sqrt(6.);

    // un = 1 > 0.3 cf: the flow carries the plasma to the face in 4
    std::vector<PopulationFit> const leaving{referenceFit(1.)};
    EXPECT_NEAR(insideReferenceDelay(referenceInput(leaving, Side::Upper), distance), 4.,
                tolerance);

    // at rest, or moving toward the box: as if it moved at 0.3 cf, the longest delay
    for (double const un : {0., 0.1, -1.})
    {
        std::vector<PopulationFit> const slow{referenceFit(un)};
        auto const input = referenceInput(slow, Side::Upper);
        EXPECT_NEAR(insideReferenceDelay(input, distance), distance / slowest, tolerance)
            << "un " << un;
        EXPECT_NEAR(longestInsideReferenceDelay(input, distance), distance / slowest, tolerance);
    }

    // a distance that is not known: the same instant; no plasma: no delay
    EXPECT_EQ(insideReferenceDelay(referenceInput(leaving, Side::Upper), 0.), 0.);
    std::vector<PopulationFit> const noPlasma{{maxwellian(0., {0., 0., 0.}, 0.), 1.}};
    EXPECT_EQ(insideReferenceDelay(referenceInput(noPlasma, Side::Upper), distance), 0.);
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
    OpenFaceState<2> face{options(), 0};
    face.set(0, {0, 3}, ghostOf(0.1, 1., 0.5, 1.));
    face.set(0, {0, 4}, ghostOf(0.2, 3., -0.5, 3.));
    face.set(0, {0, 5}, ghostOf(-0.1, 1., 0., 1.));
    return face;
}
} // namespace


TEST(OpenFaceState, TheOptionsAreKept)
{
    OpenFaceState<2> const face{OpenFaceOptions{.maxAmplitude = 0.1, .insideBandOffset = 5}, 0};

    EXPECT_EQ(face.options().maxAmplitude, 0.1);
    EXPECT_EQ(face.options().insideBandOffset, 5);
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
    OpenFaceState<2> face{options(), 0};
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
    OpenFaceState<1> face{options(), 0};
    face.set(0, {0}, ghostOf(0.1, 2., 0., 1.));

    EXPECT_EQ(0.1, face.amplitudeOfCell({5}));
    EXPECT_EQ(2., face.cellGhost(0, {-1}, 0).n);
    EXPECT_EQ(2., face.cellGhost(2, {-7}, 0).n);
}


// ------------------------------------------------------------------------- the face table

namespace
{
constexpr double notFinite = std::numeric_limits<double>::quiet_NaN();

// one band of the face cell j of a lower x face: its faceSumBandDepth cells from the layer
// firstLayer, each holding one population of mass 1 at rest, of density n, P / m = n; its first
// cell has B of the reference setup (Bt2 = 2) and P_e = 1
void addBandOf(std::vector<BandCellRecord<2>>& records, int const j, int const firstLayer,
               double const n)
{
    for (int layer = firstLayer; layer < firstLayer + faceSumBandDepth; ++layer)
        records.push_back({.cell = {layer, j},
                           .sums = {daughton::maxwellianSums(n, {0., 0., 0.}, {1., 1., 1.})}});
    auto& firstCell = records[records.size() - faceSumBandDepth];
    firstCell.B     = {0., 1., 1.}; // Bt2 = 2, Bn2 = 0 along x
    firstCell.Pe    = 1.;
}

// the two bands of the face cell j: the band of the fit (x = 0, 1, 2) of density nFace and the
// inside band (x = insideOffset to insideOffset + 2) of density nInside. At rest the incoming
// invariant of a band is its normal stress n + 2, and rho cf^2 = 3 n + 3 at the face: the face
// cell's a is k (nInside - nFace) / (3 nFace + 3)
std::vector<BandCellRecord<2>> bothBandsOf(int const j, double const nFace, double const nInside)
{
    std::vector<BandCellRecord<2>> bands;
    addBandOf(bands, j, 0, nFace);
    addBandOf(bands, j, insideOffset, nInside);
    return bands;
}

// the face cells lower to upper
std::vector<BandCellRecord<2>> recordsFor(int const lower, int const upper, auto faceDensityOf,
                                          auto insideDensityOf)
{
    std::vector<BandCellRecord<2>> records;
    for (int j = lower; j <= upper; ++j)
    {
        auto const bands = bothBandsOf(j, faceDensityOf(j), insideDensityOf(j));
        records.insert(records.end(), bands.begin(), bands.end());
    }
    return records;
}

// the same density in both bands: no wave
std::vector<BandCellRecord<2>> recordsFor(int const lower, int const upper, auto densityOf)
{
    return recordsFor(lower, upper, densityOf, densityOf);
}

// the record of the face cell j itself (the first layer of its band)
BandCellRecord<2>& faceRecordOf(std::vector<BandCellRecord<2>>& records, int const j)
{
    return *std::ranges::find(records, std::array{0, j}, &BandCellRecord<2>::cell);
}

// a lower x face (normal 0) along y, face cells lower to upper, level-0 cells of size 1
FaceExtent<2> alongY(int const lower, int const upper, bool const periodic)
{
    return {.lowerCell           = {0, lower},
            .upperCell           = {0, upper},
            .periodic            = {false, periodic},
            .cellSizeAlongNormal = 1.};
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

// @p records (of the face cells 0 to 7) as three patches give them: rows 0-3 split along the
// normal (the patch at the face 2 cells thick, the cells behind it), rows 4-7 whole; gathered in
// the reverse order, each list reversed
std::vector<BandCellRecord<2>>
gatheredFromThreePatches(std::vector<BandCellRecord<2>> const& records)
{
    std::vector<BandCellRecord<2>> thin, behind, above;
    for (auto const& record : records)
    {
        auto& patch = record.cell[1] >= 4 ? above : record.cell[0] < 2 ? thin : behind;
        patch.push_back(record);
    }
    std::vector<BandCellRecord<2>> gathered(above.rbegin(), above.rend());
    gathered.insert(gathered.end(), behind.rbegin(), behind.rend());
    gathered.insert(gathered.end(), thin.rbegin(), thin.rend());
    return gathered;
}

double uniformAmplitude(OpenFaceState<2> const& table)
{
    return table.amplitudeOfCell({0, 1});
}
} // namespace


TEST(OpenFaceTable, TheTableDoesNotDependOnTheOrderNorOnTheSplitOfTheRecords)
{
    // cells 0 to 7, a density that varies, a denser inside (so does a, then smoothed along the
    // face); a second rebuild follows the first, against the inside band of the first, read in
    // the history
    auto const densityOf = [](int const j) { return 1. + 0.1 * j + 0.01 * j * j; };
    auto const denserOf  = [&](int const j) { return 1.2 * densityOf(j); };
    auto const first     = recordsFor(0, 7, densityOf, denserOf);
    auto const next      = recordsFor(0, 7, densityOf);
    auto const face      = alongY(0, 7, false);

    // one patch, its records in order
    OpenFaceState<2> fromOne{options(), BoundaryLocation::XLower};
    fromOne.rebuild(first, oneMass, face, 0.);
    fromOne.rebuild(next, oneMass, face, 0.1);

    OpenFaceState<2> fromThree{options(), BoundaryLocation::XLower};
    fromThree.rebuild(gatheredFromThreePatches(first), oneMass, face, 0.);
    fromThree.rebuild(gatheredFromThreePatches(next), oneMass, face, 0.1);

    ASSERT_NE(fromOne.amplitudeOfCell({0, 2}), fromOne.amplitudeOfCell({0, 3}));
    expectSameTable(fromOne, fromThree, -2, 9);
}


TEST(OpenFaceTable, AUniformPlasmaGivesTheUniformStateUpToAndBeyondBothKindsOfEnds)
{
    // a denser inside: Pi = nInside + 2 there
    double const n       = 1.5;
    double const nInside = 1.8;
    std::vector<PopulationFit> const uniform{{maxwellian(n, {}, n), 1.}};
    FaceCellInput const atTheFace{
        .populations = uniform, .Bt2 = 2., .Pe = 1., .side = Side::Lower, .normal = 0};
    auto const uniformGhost = ghostAgainst(atTheFace, NormalState{.Pi = nInside + 2., .un = 0.});
    ASSERT_NE(uniformGhost.a, 0.);

    auto const records = recordsFor(0, 7, [&](int) { return n; }, [&](int) { return nInside; });
    OpenFaceState<2> physicalEnds{options(), BoundaryLocation::XLower};
    physicalEnds.rebuild(records, oneMass, alongY(0, 7, false), 0.);
    OpenFaceState<2> periodic{options(), BoundaryLocation::XLower};
    periodic.rebuild(records, oneMass, alongY(0, 7, true), 0.);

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
    // n = 3 in one cell, 1 in the others, the inside alike: no wave, each cell's ghost is its own
    // fit. Smoothing the fit along the face, or a cell taking the mean of two nodes, would lower
    // the peak: a sheet a few cells thick crossing the face would be drained by its ghost
    auto const fittedAlongAPeriodicFace
        = [](int const j) { return (j % 8 + 8) % 8 == 0 ? 3. : 1.; };
    OpenFaceState<2> periodic{options(), BoundaryLocation::XLower};
    periodic.rebuild(recordsFor(0, 7, fittedAlongAPeriodicFace), oneMass, alongY(0, 7, true), 0.);
    for (int j = -2; j <= 9; ++j)
        EXPECT_NEAR(fittedAlongAPeriodicFace(j), periodic.cellGhost(0, {0, j}, 0).n, tolerance)
            << "cell " << j;

    // not periodic: beyond an end, the end cell
    auto const fittedAlongAPhysicalFace = [](int const j) { return j == 4 ? 3. : 1.; };
    OpenFaceState<2> physical{options(), BoundaryLocation::XLower};
    physical.rebuild(recordsFor(0, 7, fittedAlongAPhysicalFace), oneMass, alongY(0, 7, false), 0.);
    for (int j = -2; j <= 9; ++j)
        EXPECT_NEAR(fittedAlongAPhysicalFace(std::clamp(j, 0, 7)),
                    physical.cellGhost(0, {0, j}, 0).n, tolerance)
            << "cell " << j;
}


namespace
{
// n = 1 and P_e = 1 in every cell of both bands but the loud face cell, P_e = loudPe: a = 0
// elsewhere (Pi = 3 at the face and inside) and loudA there (Pi = 3.6, rho cf^2 = 6.6 at the
// face; 3 inside), before the smoothing
constexpr double loudPe = 1.6;
constexpr double loudA  = openFaceWaveGain * (3. - 3.6) / 6.6;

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
    OpenFaceState<2> periodic{options(), BoundaryLocation::XLower};
    periodic.rebuild(loudAt(0, 0, 7), oneMass, alongY(0, 7, true), 0.);
    auto const aroundCell0 = [](int const j) {
        if (j == 0)
            return 0.5 * loudA;
        return j == 1 or j == 7 ? 0.25 * loudA : 0.;
    };
    expectSmoothedAmplitudes(periodic, aroundCell0, 7);

    OpenFaceState<2> physical{options(), BoundaryLocation::XLower};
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
    OpenFaceState<2> table{options(), BoundaryLocation::XLower};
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
    // an x face, y periodic (cells 0 to 3), z not (cells 0 to 3), the loud face cell at (y, z) =
    // (0, 0): a = weightAlongY(y) weightAlongZ(z) loudA
    std::vector<BandCellRecord<3>> records;
    for (int y = 0; y <= 3; ++y)
        for (int z = 0; z <= 3; ++z)
            for (int const firstLayer : {0, insideOffset})
                for (int depth = firstLayer; depth < firstLayer + faceSumBandDepth; ++depth)
                {
                    BandCellRecord<3> record{
                        .cell = {depth, y, z},
                        .sums = {daughton::maxwellianSums(1., {0., 0., 0.}, {1., 1., 1.})}};
                    if (depth == firstLayer)
                    {
                        bool const loud = depth == 0 and y == 0 and z == 0;
                        record.B        = {0., 1., 1.}; // Bt2 = 2, Bn2 = 0
                        record.Pe       = loud ? loudPe : 1.;
                    }
                    records.push_back(record);
                }
    FaceExtent<3> const face{.lowerCell           = {0, 0, 0},
                             .upperCell           = {0, 3, 3},
                             .periodic            = {false, true, false},
                             .cellSizeAlongNormal = 1.};
    OpenFaceState<3> table{options(), BoundaryLocation::XLower};
    table.rebuild(records, oneMass, face, 0.);
    // the records in the reverse order: the same table, to the bit
    OpenFaceState<3> reversed{options(), BoundaryLocation::XLower};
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


TEST(OpenFaceTable, RecordsMissingACellOrOutsideTheBandsOrWithoutTheSideAreRefused)
{
    auto const unit = [](int) { return 1.; };
    auto const face = alongY(0, 7, false);
    OpenFaceState<2> table{options(), BoundaryLocation::XLower};

    // a face cell missing, a face cell beyond the face
    EXPECT_THROW(table.rebuild(recordsFor(0, 6, unit), oneMass, face, 0.), std::runtime_error);
    EXPECT_THROW(table.rebuild(recordsFor(0, 8, unit), oneMass, face, 0.), std::runtime_error);

    // the deepest cell of the band of the fit missing, a cell deeper than the inside band
    auto withoutADeepCell = recordsFor(0, 7, unit);
    std::erase_if(withoutADeepCell, [](auto const& record) {
        return record.cell == std::array{faceSumBandDepth - 1, 3};
    });
    EXPECT_THROW(table.rebuild(withoutADeepCell, oneMass, face, 0.), std::runtime_error);
    auto tooDeep = recordsFor(0, 7, unit);
    tooDeep.push_back(BandCellRecord<2>{.cell = {insideOffset + faceSumBandDepth, 3},
                                        .sums = {daughton::Sums{}}});
    EXPECT_THROW(table.rebuild(tooDeep, oneMass, face, 0.), std::runtime_error);

    // one sum per population
    EXPECT_THROW(table.rebuild(recordsFor(0, 7, unit), std::vector<double>{1., 1.}, face, 0.),
                 std::runtime_error);

    OpenFaceState<2> noSide{options(), 0};
    EXPECT_THROW(noSide.rebuild(recordsFor(0, 7, unit), oneMass, face, 0.), std::runtime_error);
}


TEST(OpenFaceTable, ACellHeldByOverlappingPatchesAddsTheirRecordsInAnyOrder)
{
    // two level-0 patches may overlap: each records the cells of the bands it holds, and the one
    // that does not own a cell holds no particle there (its record has zero sums). The table is
    // that of the owner alone, to the bit, whatever the order of the records
    auto const densityOf = [](int const j) { return 1. + 0.1 * j; };
    auto const denserOf  = [&](int const j) { return 1.1 * densityOf(j); };
    auto const face      = alongY(0, 7, false);
    OpenFaceState<2> ownersOnly{options(), BoundaryLocation::XLower};
    ownersOnly.rebuild(recordsFor(0, 7, densityOf, denserOf), oneMass, face, 0.);

    auto overlapping = recordsFor(0, 7, densityOf, denserOf);
    for (auto notOwned : bothBandsOf(3, 1., 1.))
    {
        notOwned.sums = {daughton::Sums{}};
        overlapping.push_back(notOwned);
    }
    for (bool const reversed : {false, true})
    {
        SCOPED_TRACE(reversed ? "reversed" : "in order");
        auto records = overlapping;
        if (reversed)
            std::ranges::reverse(records);
        OpenFaceState<2> withOverlap{options(), BoundaryLocation::XLower};
        withOverlap.rebuild(records, oneMass, face, 0.);
        expectSameTable(ownersOnly, withOverlap, -2, 9);
    }
}


// ------------------------------------------------------------------------- no memory of the fit

TEST(OpenFaceTable, TheFittedStateFollowsTheInsideAtOnce)
{
    // no time filter on the fit: a reservoir that lags the inside is unstable when B crosses the
    // face. n from 1 to 2: the ghost is the new fit, with its wave
    OpenFaceState<2> table{options(), BoundaryLocation::XLower};
    table.rebuild(recordsFor(0, 3, [](int) { return 1.; }), oneMass, alongY(0, 3, true), 0.);
    table.rebuild(recordsFor(0, 3, [](int) { return 2.; }), oneMass, alongY(0, 3, true), 0.1);
    EXPECT_NEAR(2. * (1. + uniformAmplitude(table)), table.cellGhost(0, {0, 1}, 0).n, tolerance);
}


// ------------------------------------------------------------------------- refined levels

namespace
{
// cells j = 0 to 5 of an x face, a(j) = 0.1 + 0.01 j^2, n(j) = 1 + 0.2 j, U_y(j) = 0.1 j
OpenFaceState<2> faceWithSixCells()
{
    OpenFaceState<2> face{options(), 0};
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
    OpenFaceState<2> periodic{options(), BoundaryLocation::XLower};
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
    OpenFaceState<3> face{options(), 0};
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
std::vector<BandCellRecord<2>> bothBandsOfFourCells(double const nFace, double const nInside)
{
    return recordsFor(0, 3, [&](int) { return nFace; }, [&](int) { return nInside; });
}

// a uniform periodic face of 4 cells, its level-0 cells of size @p cellSize
FaceExtent<2> fourCellsOfSize(double const cellSize)
{
    auto extent                = alongY(0, 3, true);
    extent.cellSizeAlongNormal = cellSize;
    return extent;
}

void rebuildWithInside(OpenFaceState<2>& table, double const nFace, double const nInside,
                       double const dt, double const cellSize = 1.)
{
    table.rebuild(bothBandsOfFourCells(nFace, nInside), oneMass, fourCellsOfSize(cellSize), dt);
}

// the amplitude of that face at its first fit: its inside band has no past, it is read as it is
double amplitudeAtFirstFit(double const nFace, double const nInside)
{
    OpenFaceState<2> table{options(), BoundaryLocation::XLower};
    rebuildWithInside(table, nFace, nInside, 0.);
    return uniformAmplitude(table);
}
} // namespace


TEST(OpenFaceTable, TheRecordsOfTheInsideBandAndTheCellSizeAreNeeded)
{
    EXPECT_EQ(measuredBandDepth(insideBandLayers(options())), insideOffset + faceSumBandDepth);
    EXPECT_EQ(measuredBandDepth(std::nullopt), faceSumBandDepth); // a band only fitted

    OpenFaceState<2> table{options(), BoundaryLocation::XLower};
    auto withoutTheInsideBand = bothBandsOfFourCells(1., 1.);
    std::erase_if(withoutTheInsideBand,
                  [](auto const& record) { return record.cell[0] >= insideOffset; });
    EXPECT_THROW(table.rebuild(withoutTheInsideBand, oneMass, fourCellsOfSize(1.), 0.),
                 std::runtime_error);

    auto missingOneInsideCell = bothBandsOfFourCells(1., 1.);
    std::erase_if(missingOneInsideCell,
                  [](auto const& record) { return record.cell == std::array{5, 2}; });
    EXPECT_THROW(table.rebuild(missingOneInsideCell, oneMass, fourCellsOfSize(1.), 0.),
                 std::runtime_error);

    // the delay comes from the cell size: an extent without it is refused
    auto withoutCellSize                = fourCellsOfSize(1.);
    withoutCellSize.cellSizeAlongNormal = std::nullopt;
    EXPECT_THROW(table.rebuild(bothBandsOfFourCells(1., 1.), oneMass, withoutCellSize, 0.),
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
    // at rest w = Pi = n + 2 and rho cf^2 = 3 n + 3 (bothBandsOf)
    EXPECT_NEAR(amplitudeAtFirstFit(1., 1.), 0., tolerance);
    EXPECT_NEAR(amplitudeAtFirstFit(1., 1.2), 0.1 / 6., tolerance);   // a = k (3.2 - 3) / 6
    EXPECT_NEAR(amplitudeAtFirstFit(1.2, 1.), -0.1 / 6.6, tolerance); // a = k (3 - 3.2) / 6.6

    OpenFaceState<2> table{options(), BoundaryLocation::XLower};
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
        OpenFaceState<2> table{options(), BoundaryLocation::XLower};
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

    OpenFaceState<2> table{options(), BoundaryLocation::XLower};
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

    OpenFaceState<2> table{options(), BoundaryLocation::XLower};
    table.rebuild(withoutPe, oneMass, fourCellsOfSize(cellSize), 0.);
    EXPECT_EQ(uniformAmplitude(table), 0.);
    rebuildWithInside(table, 1., 1.2, 0.1, cellSize);
    EXPECT_NEAR(uniformAmplitude(table), 0.1 / 6., tolerance);
}


TEST(OpenFaceTable, ForgetForgetsTheInsideBandOfThePast)
{
    double const cellSize = openFaceCarryingMach * std::sqrt(6.) / insideOffset; // delay 1
    OpenFaceState<2> table{options(), BoundaryLocation::XLower};
    rebuildWithInside(table, 1., 1.2, 0., cellSize);
    table.forget();
    rebuildWithInside(table, 1., 1., 0.6, cellSize); // the only state kept is this one
    EXPECT_NEAR(uniformAmplitude(table), 0., tolerance);
}


TEST(OpenFaceTable, TheAlfvenWaveIsHeldAtThePlasmaOfTheInsideBand)
{
    // B of the inside band differs from the one at the face: the reference is the inside one,
    // with the bulk velocity of the inside band (at rest)
    auto records = bothBandsOfFourCells(1., 1.2);
    for (auto& record : records)
        if (record.cell[0] == insideOffset)
            record.B = {0.5, 1., -1.};
    OpenFaceState<2> table{options(), BoundaryLocation::XLower};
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
