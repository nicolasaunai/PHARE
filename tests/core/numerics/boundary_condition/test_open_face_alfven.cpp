// Tests of the incoming Alfvén wave of an open face (open_face_alfven.hpp,
// open_face_alfven_on_patch.hpp): the rule at one node, its references in the face table, and the
// rule applied on the face nodes of a patch.

#include "core/numerics/boundary_condition/open_face_alfven.hpp"
#include "core/numerics/boundary_condition/open_face_alfven_on_patch.hpp"
#include "core/numerics/boundary_condition/open_face_state.hpp"

#include "hybrid_bc_test_fixtures.hpp"

#include "gtest/gtest.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <utility>
#include <optional>
#include <string>
#include <vector>

using namespace PHARE::core;

namespace
{
constexpr double tolerance = 1e-12;
constexpr double delta     = openFaceAlfvenObliquity;
using Vector3              = std::array<double, 3>;

double outwardSignOf(Side const side)
{
    return side == Side::Upper ? 1. : -1.;
}

//! a node of mass density rho, charge density Ne, centre-of-mass velocity u, charge flux
//! chargeFlux (several species: not Ne u) and field B
FaceNodePlasma plasmaWith(double const rho, double const Ne, Vector3 const& u,
                          Vector3 const& chargeFlux, Vector3 const& B)
{
    return {.rho = rho, .Ne = Ne, .u = u, .chargeFlux = chargeFlux, .B = B};
}

//! a B of normal component Bn along @p normal, tangential components @p Bt (normal entry ignored)
Vector3 fieldWith(std::size_t const normal, double const Bn, Vector3 Bt)
{
    Bt[normal] = Bn;
    return Bt;
}

//! two species of different q / m drifting along the face: their charge flux is not Ne u
Vector3 const twoSpeciesChargeFlux{0.3, -0.7, 0.11};
} // namespace


// ------------------------------------------------------------------------- the rule at a node

TEST(OpenFaceAlfven, AnOutgoingWaveOfTheCentreOfMassIsLeftAsItIs)
{
    // u_t = Uref_t - s (B_t - Bref_t) / sqrt(rho): the incoming invariant is at its reference,
    // whatever the charge flux of the species
    double const rho = 2., Ne = 1.5;
    for (auto const side : {Side::Lower, Side::Upper})
        for (std::size_t normal = 0; normal < 3; ++normal)
            for (double const Bn : {0.8, -0.8})
            {
                SCOPED_TRACE("normal " + std::to_string(normal) + ", Bn " + std::to_string(Bn));
                AlfvenReference const reference{.U = {0.1, -0.2, 0.3},
                                                .B = fieldWith(normal, Bn, {0.4, 0.5, -0.6})};
                Vector3 B = reference.B;
                for (std::size_t component = 0; component < 3; ++component)
                    if (component != normal)
                        B[component] += 0.3; // the outgoing wave
                double const s = Bn * outwardSignOf(side) > 0. ? 1. : -1.;
                Vector3 u{};
                for (std::size_t component = 0; component < 3; ++component)
                    if (component != normal)
                        u[component]
                            = reference.U[component]
                              - s * (B[component] - reference.B[component]) / std::sqrt(rho);
                auto const node = plasmaWith(rho, Ne, u, twoSpeciesChargeFlux, B);

                auto const heldChargeFlux
                    = chargeFluxHoldingTheAlfvenReference(node, reference, side, normal);
                for (std::size_t component = 0; component < 3; ++component)
                    EXPECT_NEAR(node.chargeFlux[component], heldChargeFlux[component], tolerance);
                EXPECT_EQ(node.chargeFlux[normal], heldChargeFlux[normal]);
            }
}


TEST(OpenFaceAlfven, AnIncomingWaveMovesTheChargeFluxByNeTimesTheVelocityGap)
{
    // Bref along the normal (P = I_t, no fade), B = Bref: V*_t = Uref_t. The centre of mass is
    // off by d along the face: every species moves by -d, the charge flux by -Ne d
    double const rho = 1.2, Ne = 0.9, d = 0.05;
    for (auto const side : {Side::Lower, Side::Upper})
        for (std::size_t normal = 0; normal < 3; ++normal)
            for (double const Bn : {1., -1.})
            {
                SCOPED_TRACE("normal " + std::to_string(normal) + ", Bn " + std::to_string(Bn));
                auto const B = fieldWith(normal, Bn, {0., 0., 0.});
                AlfvenReference const reference{.U = {0.2, -0.1, 0.3}, .B = B};
                Vector3 u{};
                for (std::size_t component = 0; component < 3; ++component)
                    if (component != normal)
                        u[component] = reference.U[component] + d;
                auto const node = plasmaWith(rho, Ne, u, twoSpeciesChargeFlux, B);

                auto const heldChargeFlux
                    = chargeFluxHoldingTheAlfvenReference(node, reference, side, normal);
                for (std::size_t component = 0; component < 3; ++component)
                {
                    if (component != normal)
                    {
                        EXPECT_NEAR(twoSpeciesChargeFlux[component] - Ne * d,
                                    heldChargeFlux[component], tolerance);
                    }
                }
                EXPECT_EQ(node.chargeFlux[normal], heldChargeFlux[normal]);
            }
}


TEST(OpenFaceAlfven, TheGeometryComesFromTheReferenceFieldWhileBtCarriesALargeWave)
{
    // Bref = x: P = I_t and s = sign(1 outwardSign), even with B_t = 5 y in the node and B_n
    // flipped there. u = Uref = 0, so the gap along y is -s 5 / sqrt(rho)
    double const rho = 4., Ne = 1.;
    AlfvenReference const reference{.U = {0., 0., 0.}, .B = {1., 0., 0.}};
    for (auto const side : {Side::Lower, Side::Upper})
    {
        double const s            = outwardSignOf(side);
        auto const node           = plasmaWith(rho, Ne, {0., 0., 0.}, {0., 0., 0.}, {-1., 5., 0.});
        auto const heldChargeFlux = chargeFluxHoldingTheAlfvenReference(node, reference, side, 0);
        EXPECT_NEAR(-Ne * s * 5. / std::sqrt(rho), heldChargeFlux[1], tolerance);
        EXPECT_NEAR(0., heldChargeFlux[2], tolerance);
    }
}


TEST(OpenFaceAlfven, TheShareFadesWhereTheReferenceFieldBarelyCrossesTheFace)
{
    // x face; the centre of mass off by d along z = n x Bref_t (P keeps it whole)
    double const Ne = 1., d = 0.04;
    auto const heldAlongZ = [&](Vector3 const& Bref) {
        AlfvenReference const reference{.U = {0., 0., 0.}, .B = Bref};
        auto const node = plasmaWith(1., Ne, {0., 0., d}, {0., 0., Ne * d}, Bref);
        return chargeFluxHoldingTheAlfvenReference(node, reference, Side::Upper, 0)[2];
    };
    EXPECT_EQ(Ne * d, heldAlongZ({0., 1., 0.})); // along the face: untouched
    // B_t = 10 B_n: Bn^2 / (Bn^2 + delta^2 100 Bn^2) = 1 / 2 of the correction
    EXPECT_NEAR(Ne * d - 0.5 * Ne * d, heldAlongZ({1., 10., 0.}), tolerance);
}


TEST(OpenFaceAlfven, TheOutflowLetsInMax0OneMinusMSquaredOfTheWave)
{
    // Bref = x (P = I_t, no fade), vA = |Bref_n| / sqrt(rho) = 1; V*_t = 0, u_t = (0.1, -0.1)
    double const rho = 1., Ne = 1.;
    AlfvenReference const reference{.U = {0., 0., 0.}, .B = {1., 0., 0.}};
    for (auto const side : {Side::Lower, Side::Upper})
    {
        double const outwardSign = outwardSignOf(side);
        struct Case
        {
            double outwardUn, share;
        };
        // super-Alfvénic outflow: nothing; inflow: all of it; M = 0.5: 0.75 of it
        for (auto const [outwardUn, share] : {Case{2., 0.}, Case{-0.7, 1.}, Case{0.5, 0.75}})
        {
            SCOPED_TRACE("outward u_n " + std::to_string(outwardUn));
            Vector3 const u{outwardSign * outwardUn, 0.1, -0.1};
            auto const node = plasmaWith(rho, Ne, u, u, {1., 0., 0.});
            auto const heldChargeFlux
                = chargeFluxHoldingTheAlfvenReference(node, reference, side, 0);
            EXPECT_NEAR(0.1 * (1. - share), heldChargeFlux[1], tolerance);
            EXPECT_NEAR(-0.1 * (1. - share), heldChargeFlux[2], tolerance);
            EXPECT_EQ(node.chargeFlux[0], heldChargeFlux[0]);
        }
    }
}


TEST(OpenFaceAlfven, WithAnObliqueFieldTheRuleLeavesTheInPlaneComponentNearlyAlone)
{
    // x face, Bref = B = (1, 1, 0): Bref_t along y, n x Bref_t along z; V*_t = 0, u_y and u_z both
    // off by d. The fade: Bn^2 / (Bn^2 + delta^2 Bt^2) = 1 / (1 + delta^2). Along z the whole
    // gap times that; along y P keeps only delta^2 / (1 + delta^2) of it
    double const d = 0.04;
    Vector3 const B{1., 1., 0.};
    AlfvenReference const reference{.U = {0., 0., 0.}, .B = B};
    Vector3 const u{0., d, d};
    auto const node = plasmaWith(1., 1., u, u, B);

    auto const heldChargeFlux
        = chargeFluxHoldingTheAlfvenReference(node, reference, Side::Upper, 0);
    double const share         = 1. / (1. + delta * delta);
    double const inPlaneWeight = delta * delta / (1. + delta * delta);
    EXPECT_NEAR(d - share * inPlaneWeight * d, heldChargeFlux[1], tolerance);
    EXPECT_NEAR(d - share * d, heldChargeFlux[2], tolerance);
    EXPECT_EQ(node.chargeFlux[0], heldChargeFlux[0]);
}


TEST(OpenFaceAlfven, ANodeWithoutPlasmaOrWithAValueNotFiniteIsUntouched)
{
    double const notFinite = std::numeric_limits<double>::quiet_NaN();
    AlfvenReference const reference{.U = {0., 0., 0.}, .B = {1., 0., 0.}};
    Vector3 const chargeFlux{0., 0.2, -0.3};
    auto const touched = [&](FaceNodePlasma const& node, AlfvenReference const& nodeReference) {
        return chargeFluxHoldingTheAlfvenReference(node, nodeReference, Side::Lower, 0)
               != node.chargeFlux;
    };
    auto const healthy = plasmaWith(1., 1., {0., 0.2, -0.3}, chargeFlux, {1., 0.1, 0.});
    ASSERT_TRUE(touched(healthy, reference));

    auto noPlasma   = healthy;
    noPlasma.rho    = 0.;
    auto uNotFinite = healthy;
    uNotFinite.u[1] = notFinite;
    auto BNotFinite = healthy;
    BNotFinite.B[2] = notFinite;
    for (auto const& node : {noPlasma, uNotFinite, BNotFinite})
        EXPECT_FALSE(touched(node, reference));

    auto referenceNotFinite = reference;
    referenceNotFinite.U[2] = notFinite;
    EXPECT_FALSE(touched(healthy, referenceNotFinite));
    AlfvenReference const noField{.U = {0., 0., 0.}, .B = {0., 0., 0.}};
    EXPECT_FALSE(touched(healthy, noField));
}


TEST(OpenFaceAlfven, AReferenceFieldWhoseSquaresUnderflowGivesNoCorrectionAndNoNaN)
{
    // Bref_n = 1e-161: Bref_n^2 ~ 1e-322 > 0, but delta^2 Bref_n^2 underflows to 0, the
    // denominator of P with it. Bref_n = 1e-170: Bref_n^2 underflows, the field does not cross
    for (Vector3 const& Bref : {Vector3{1e-161, 0., 0.}, Vector3{1e-170, 1e-155, 0.}})
    {
        AlfvenReference const reference{.U = {0., 0., 0.}, .B = Bref};
        Vector3 const u{0., 0.2, -0.3};
        auto const node = plasmaWith(1., 1., u, u, Bref);
        auto const heldChargeFlux
            = chargeFluxHoldingTheAlfvenReference(node, reference, Side::Lower, 0);
        EXPECT_EQ(node.chargeFlux, heldChargeFlux);
    }
}


// ------------------------------------------------------------------------- the references

namespace
{
// a uniform lower x face of 4 periodic cells: one population of density n, bulk velocity U,
// P / m = 1; B in every face cell, P_e = 1
std::vector<BandCellRecord<2>> uniformRecords(std::array<double, 3> const& U,
                                              std::array<double, 3> const& B)
{
    std::vector<BandCellRecord<2>> records;
    for (int j = 0; j <= 3; ++j)
        for (int depth = 0; depth < faceSumBandDepth; ++depth)
        {
            BandCellRecord<2> record{.cell = {depth, j},
                                     .sums = {daughton::maxwellianSums(1., U, {1., 1., 1.})}};
            if (depth == 0)
            {
                record.B  = B;
                record.Pe = 1.;
            }
            records.push_back(record);
        }
    return records;
}

FaceExtent<2> const periodicFace{
    .lowerCell = {0, 0}, .upperCell = {0, 3}, .periodic = {false, true}};
std::vector<double> const oneMass{1.};

OpenFaceOptions withWaveMemory(double const waveMemory)
{
    return {.stiffness = 0., .totalPressureRef = 0., .waveMemory = waveMemory};
}
} // namespace


TEST(OpenFaceAlfvenReference, IsTheFirstStateMetThenRelaxesLikeW)
{
    // tau = 1: the first fit gives U0, B0; then U1, B1 every 0.25: ref(t) = 1 - (1 - 0) exp(-t)
    // between the two, componentwise
    double const tau = 1., dt = 0.25;
    std::array<double, 3> const U0{0., 0., 0.}, U1{0.2, -0.4, 0.1};
    std::array<double, 3> const B0{1., 0., 0.}, B1{1., 0.5, -0.5};
    OpenFaceState<2> table{withWaveMemory(tau), BoundaryLocation::XLower};
    table.rebuild(uniformRecords(U0, B0), oneMass, periodicFace, 0.);
    auto const first = table.alfvenReferenceOfCell(0, {0, 2});
    ASSERT_TRUE(first);
    for (std::size_t component = 0; component < 3; ++component)
    {
        EXPECT_NEAR(U0[component], first->U[component], tolerance);
        EXPECT_EQ(B0[component], first->B[component]);
    }

    for (int step = 1; step <= 3; ++step)
    {
        table.rebuild(uniformRecords(U1, B1), oneMass, periodicFace, dt);
        double const gone    = 1. - std::exp(-step * dt / tau);
        auto const reference = table.alfvenReferenceOfCell(0, {0, 2});
        ASSERT_TRUE(reference);
        for (std::size_t component = 0; component < 3; ++component)
        {
            EXPECT_NEAR(U0[component] + gone * (U1[component] - U0[component]),
                        reference->U[component], tolerance)
                << "step " << step;
            EXPECT_NEAR(B0[component] + gone * (B1[component] - B0[component]),
                        reference->B[component], tolerance)
                << "step " << step;
        }
    }
}


TEST(OpenFaceAlfvenReference, IsKeptWhereBIsNotMeasured)
{
    OpenFaceState<2> table{withWaveMemory(1.), BoundaryLocation::XLower};
    table.rebuild(uniformRecords({0.1, 0., 0.}, {1., 0.2, 0.}), oneMass, periodicFace, 0.);
    double const notMeasured = std::numeric_limits<double>::quiet_NaN();
    table.rebuild(uniformRecords({0.5, 0., 0.}, {notMeasured, notMeasured, notMeasured}), oneMass,
                  periodicFace, 0.5);
    auto const reference = table.alfvenReferenceOfCell(0, {0, 1});
    ASSERT_TRUE(reference);
    EXPECT_NEAR(0.1, reference->U[0], tolerance);
    EXPECT_EQ(0.2, reference->B[1]);
}


TEST(OpenFaceAlfvenReference, IsAbsentWithoutWaveMemory)
{
    OpenFaceState<2> table{withWaveMemory(0.), BoundaryLocation::XLower};
    table.rebuild(uniformRecords({0.1, 0., 0.}, {1., 0.2, 0.}), oneMass, periodicFace, 0.);
    EXPECT_FALSE(table.alfvenReferenceOfCell(0, {0, 1}));
    EXPECT_FALSE(table.alfvenReferenceOfCell(2, {0, 7})); // any level
}


// ------------------------------------------------------------------------- on a patch

namespace
{
struct AlfvenPatch2D
{
    using VecField = UsableTensorField<2, 1>;

    static constexpr double dx = 0.1;
    static constexpr int nX = 6, nY = 8;
    Box<int, 2> const cells{{0, 0}, {nX - 1, nY - 1}};
    GridLayout2D layout{{dx, dx},
                        {static_cast<std::uint32_t>(nX), static_cast<std::uint32_t>(nY)},
                        {0., 0.},
                        cells};
    VecField B{"B", layout, HybridQuantity::Vector::B};
    VecField bulkVelocity{"bulkVelocity", layout, HybridQuantity::Vector::V};
    VecField chargeFlux{"chargeFlux", layout, HybridQuantity::Vector::V};
    Grid2D massDensity{"rho", HybridQuantity::Scalar::rho,
                       layout.allocSize(HybridQuantity::Scalar::rho), 1.};
    Grid2D chargeDensity{"Ne", HybridQuantity::Scalar::rho,
                         layout.allocSize(HybridQuantity::Scalar::rho), 1.};

    //! B = B0 x, plus dBy on every cell x <= 0 (the last cell and its mirror ghosts); the plasma
    //! at rest
    AlfvenPatch2D(double const B0, double const dBy)
    {
        std::fill_n(B[0].data(), B[0].size(), B0);
        auto const xStart = layout.physicalStartIndex(QtyCentering::dual, Direction::X);
        for (std::uint32_t ix = 0; ix <= xStart; ++ix)
            for (std::uint32_t iy = 0; iy < B[1].shape()[1]; ++iy)
                B[1](ix, iy) = dBy;
    }

    void holdTheWaveOf(OpenFaceState<2> const& table)
    {
        IonMomentsOnPatch<Grid2D, VecField> const ionMoments{.massDensity   = massDensity,
                                                             .chargeDensity = chargeDensity,
                                                             .bulkVelocity  = bulkVelocity,
                                                             .chargeFlux    = chargeFlux};
        holdIncomingAlfvenWaveOnFaceNodes(table, BoundaryLocation::XLower, layout, B, ionMoments);
    }

    double chargeFluxAt(std::size_t const component, std::array<int, 2> const& node) const
    {
        auto const centering = GridLayout2D::centering(HybridQuantity::Scalar::rho);
        return chargeFlux[component](localIndexOf(layout, centering, node));
    }
};

//! the table of an x-lower face at rest, B = B0 x: the level-0 cells @p firstRow to @p lastRow
//! (the table's extent, not periodic), a reference (U = 0, B = B0 x) from @p firstReferenceRow
std::shared_ptr<OpenFaceState<2>> tableOf(int const firstRow, int const lastRow,
                                          int const firstReferenceRow, double const B0,
                                          double const waveMemory = 1.)
{
    auto table = std::make_shared<OpenFaceState<2>>(withWaveMemory(waveMemory), 0);
    for (int row = firstRow; row <= lastRow; ++row)
    {
        std::optional<AlfvenReference> reference;
        if (row >= firstReferenceRow)
            reference = AlfvenReference{.U = {0., 0., 0.}, .B = {B0, 0., 0.}};
        table->set(0, {0, row}, FaceCellGhost{}, reference);
    }
    return table;
}
} // namespace


TEST(OpenFaceAlfvenOnPatch, TheFaceNodesHoldTheWaveAndTheInsideNodesAreUntouched)
{
    // rho = Ne = 1, u = 0, B = x + dBy y on the last cell; Bref = x: s = sign(1 * -1) = -1,
    // P = I_t, no fade: V*_y = dBy, chargeFlux_y = Ne dBy
    double const dBy = 0.01;
    AlfvenPatch2D patch{1., dBy};
    patch.holdTheWaveOf(*tableOf(-2, 10, -2, 1.)); // the face goes on beyond the patch

    for (int y = 0; y <= AlfvenPatch2D::nY; ++y)
    {
        EXPECT_NEAR(dBy, patch.chargeFluxAt(1, {0, y}), tolerance) << "node " << y;
        EXPECT_EQ(0., patch.chargeFluxAt(0, {0, y})) << "node " << y; // normal: untouched
        EXPECT_EQ(0., patch.chargeFluxAt(2, {0, y})) << "node " << y;
        for (int x = 1; x <= AlfvenPatch2D::nX; ++x)
            EXPECT_EQ(0., patch.chargeFluxAt(1, {x, y})) << "node " << x << ", " << y;
    }
}


TEST(OpenFaceAlfvenOnPatch, ANodeWithoutAReferenceAndAFaceWithoutWaveMemoryAreUntouched)
{
    double const dBy = 0.01;
    {
        // references from the level-0 cell 4: the node 4 has one (cells 3 and 4), the node 3 not
        AlfvenPatch2D patch{1., dBy};
        patch.holdTheWaveOf(*tableOf(-2, 10, 4, 1.));
        EXPECT_EQ(0., patch.chargeFluxAt(1, {0, 3}));
        EXPECT_NE(0., patch.chargeFluxAt(1, {0, 4}));
    }
    {
        AlfvenPatch2D patch{1., dBy};
        patch.holdTheWaveOf(*tableOf(-2, 10, -2, 1., 0.));
        for (int y = 0; y <= AlfvenPatch2D::nY; ++y)
            EXPECT_EQ(0., patch.chargeFluxAt(1, {0, y})) << "node " << y;
    }
}


TEST(OpenFaceAlfvenOnPatch, ANodeOnAnEdgeOfTheBoxIsUntouched)
{
    // the face ends with the patch (cells 0 to 7, not periodic): the nodes 0 and 8 also lie on
    // the y faces, whose normal is this face's tangent
    double const dBy = 0.01;
    AlfvenPatch2D patch{1., dBy};
    patch.holdTheWaveOf(*tableOf(0, AlfvenPatch2D::nY - 1, 0, 1.));
    EXPECT_EQ(0., patch.chargeFluxAt(1, {0, 0}));
    EXPECT_EQ(0., patch.chargeFluxAt(1, {0, AlfvenPatch2D::nY}));
    for (int y = 1; y < AlfvenPatch2D::nY; ++y)
        EXPECT_NEAR(dBy, patch.chargeFluxAt(1, {0, y}), tolerance) << "node " << y;
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
