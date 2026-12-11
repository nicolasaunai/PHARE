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


FaceNodeInput referenceInput(std::vector<PopulationFit> const& populations, int const outward,
                             double const Pe = 1., double const Bt2 = 2., double const Bn2 = 0.)
{
    return {.populations = populations,
            .Bt2         = Bt2,
            .Bn2         = Bn2,
            .Pe          = Pe,
            .outward     = outward,
            .normal      = 0};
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
    auto const ghost = ghostState(referenceInput(populations, +1), options(0.));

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
    auto const ghost = ghostState(referenceInput(populations, +1), options(1.));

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
    auto const ghost = ghostState(referenceInput(populations, +1), options(1.));

    auto const& U = ghost.populations[0].U;
    EXPECT_NEAR(U[0], -0.1 * std::sqrt(6.), tolerance); // 0 - outward cf a: toward smaller x
    EXPECT_EQ(U[1], 0.3);
    EXPECT_EQ(U[2], -0.2);
}


TEST(OpenFaceGhostState, VelocityIsShiftedTowardTheBoxOnALowerFace)
{
    std::vector<PopulationFit> const populations{referenceFit()};
    auto const ghost = ghostState(referenceInput(populations, -1), options(1.));

    auto const& U = ghost.populations[0].U;
    EXPECT_NEAR(U[0], +0.1 * std::sqrt(6.), tolerance); // toward larger x
    EXPECT_EQ(U[1], 0.3);
    EXPECT_EQ(U[2], -0.2);
}


TEST(OpenFaceGhostState, StressAboveTheReferenceTakesDensityAway)
{
    std::vector<PopulationFit> const populations{referenceFit()};
    auto const ghost = ghostState(referenceInput(populations, +1), options(0.5, 2.7));

    double const a = -0.025; // 0.5 * (2.7 - 3) / 6
    EXPECT_NEAR(ghost.a, a, tolerance);
    EXPECT_NEAR(ghost.populations[0].n, 1 + a, tolerance);
    EXPECT_NEAR(ghost.populations[0].U[0], +0.025 * std::sqrt(6.), tolerance);
}


TEST(OpenFaceGhostState, TheNormalMagneticPressureIsPartOfTheReference)
{
    std::vector<PopulationFit> const populations{referenceFit()};
    // Bn2 / 2 = 0.3 is taken off the reference: 3.6 - 0.3 - 3 = 0.3, a = 0.3 / 6
    auto const ghost = ghostState(referenceInput(populations, +1, 1., 2., 0.6), options(1.));

    EXPECT_NEAR(ghost.a, 0.05, tolerance);
}


TEST(OpenFaceGhostState, NothingComesInWhenTheOutflowIsSuperFast)
{
    std::vector<PopulationFit> const populations{referenceFit(3.)}; // Mn = 3 / sqrt(6) > 1
    auto const ghost = ghostState(referenceInput(populations, +1), options(1.));

    EXPECT_EQ(ghost.a, 0.);
    EXPECT_EQ(ghost.populations[0].n, 1.);
    EXPECT_EQ(ghost.populations[0].U[0], 3.);
}


TEST(OpenFaceGhostState, TheAmplitudeIsReducedByTheMachNumber)
{
    // outflow u_n = 1 on an upper face: Mn^2 = 1 / 6, the wave is (1 - 1/6) of the Mn = 0 one
    std::vector<PopulationFit> const populations{referenceFit(1.)};
    auto const ghost = ghostState(referenceInput(populations, +1), options(1.));

    EXPECT_NEAR(ghost.a, 0.1 * 5. / 6., tolerance);
}


TEST(OpenFaceGhostState, TheAmplitudeIsClampedInBothDirections)
{
    std::vector<PopulationFit> const populations{referenceFit()};

    auto const tooHigh = ghostState(referenceInput(populations, +1), options(10.)); // raw a = 1
    EXPECT_EQ(tooHigh.a, 0.2);

    auto const tooLow = ghostState(referenceInput(populations, +1), options(10., 2.4)); // raw -1
    EXPECT_EQ(tooLow.a, -0.2);

    auto const tighter = ghostState(referenceInput(populations, +1), options(10., 3.6, 0.05));
    EXPECT_EQ(tighter.a, 0.05);
}


TEST(OpenFaceGhostState, AnUnusablePopulationHasAnEmptyGhostAndTheOtherOneIsFine)
{
    std::vector<PopulationFit> const populations{{maxwellian(0., {0., 0., 0.}, 1.), 1.},
                                                 referenceFit()};
    auto const ghost = ghostState(referenceInput(populations, +1), options(1.));

    ASSERT_EQ(ghost.populations.size(), 2u);
    EXPECT_EQ(ghost.populations[0].n, 0.);
    EXPECT_EQ(ghost.populations[0].U, (std::array<double, 3>{0., 0., 0.}));

    EXPECT_NEAR(ghost.a, 0.1, tolerance); // as if the second population were alone
    EXPECT_NEAR(ghost.populations[1].n, 1.1, tolerance);
}


TEST(OpenFaceGhostState, NoUsablePopulationGivesNoWave)
{
    std::vector<PopulationFit> const populations{{maxwellian(0., {0., 0., 0.}, 1.), 1.}};
    auto const ghost = ghostState(referenceInput(populations, +1), options(1.));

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
    auto const ghost = ghostState(referenceInput(populations, +1, 0.5, 1., 0.4), options(3., 2.8));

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
    auto const ghost = ghostState(referenceInput(populations, +1, 0., 0., 0.), options(3., 2.75));

    EXPECT_NEAR(ghost.a, 0.1, tolerance);
    EXPECT_NEAR(ghost.cf, std::sqrt(3.75), tolerance);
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


TEST(OpenFaceState, TheAmplitudeIsTheNodeValueWhenPrimalAlongTheFace)
{
    auto const face = faceWithThreeNodes();

    EXPECT_NEAR(face.amplitude(0, {0, 3}, QtyCentering::primal), 0.1, tolerance);
    EXPECT_NEAR(face.amplitude(0, {0, 4}, QtyCentering::primal), 0.2, tolerance);
    EXPECT_NEAR(face.amplitude(0, {9, 5}, QtyCentering::primal), -0.1, tolerance);
}


TEST(OpenFaceState, TheAmplitudeIsTheMeanOfTheTwoNodesWhenDualAlongTheFace)
{
    auto const face = faceWithThreeNodes();

    EXPECT_NEAR(face.amplitude(0, {0, 3}, QtyCentering::dual), 0.15, tolerance);  // nodes 3, 4
    EXPECT_NEAR(face.amplitude(0, {-2, 4}, QtyCentering::dual), 0.05, tolerance); // nodes 4, 5
}


TEST(OpenFaceState, AnUnknownNodeHasNoAmplitudeAndAnEmptyGhost)
{
    auto const face = faceWithThreeNodes();

    EXPECT_EQ(face.amplitude(0, {0, 10}, QtyCentering::primal), 0.);
    EXPECT_EQ(face.amplitude(0, {0, 10}, QtyCentering::dual), 0.);
    EXPECT_EQ(face.cellGhost(0, {0, 10}, 0).n, 0.);
    EXPECT_EQ(face.cellGhost(1, {0, 3}, 0).n, 0.); // known on level 0 only
    EXPECT_EQ(face.cellGhost(0, {0, 3}, 1).n, 0.); // this face has one population only
}


TEST(OpenFaceState, ClearForgetsOnlyThatLevel)
{
    auto face = faceWithThreeNodes();
    face.set(1, {0, 6}, ghostOf(0.3, 2., 0., 1.));

    face.clear(0);

    EXPECT_EQ(face.amplitude(0, {0, 4}, QtyCentering::primal), 0.);
    EXPECT_EQ(face.cellGhost(0, {0, 3}, 0).n, 0.);
    EXPECT_NEAR(face.amplitude(1, {0, 6}, QtyCentering::primal), 0.3, tolerance);
}


TEST(OpenFaceState, WorksInOneDimension)
{
    OpenFaceState<1> face{options(1.), 0};
    face.set(0, {0}, ghostOf(0.1, 2., 0., 1.));

    EXPECT_NEAR(face.amplitude(0, {5}, QtyCentering::dual), 0.1, tolerance);
    EXPECT_NEAR(face.cellGhost(0, {-1}, 0).n, 2., tolerance);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
