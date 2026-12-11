// Tests of the two field conditions of an open face of the hybrid model:
//  - the B condition (divergence-free transverse Neumann) with an OpenFaceState: the transverse
//    mirror is scaled by (1 + a), a being the amplitude of the state at the ghost point;
//  - the E condition: tangential components take the face node value, the normal one is mirrored.
// Every expected value is computed by hand from the layout.

#include "gtest/gtest.h"

#include "core/numerics/boundary_condition/field_boundary_condition_divergence_free_transverse_neumann.hpp"
#include "core/numerics/boundary_condition/field_boundary_condition_open_face_e.hpp"
#include "core/numerics/boundary_condition/open_face_state.hpp"
#include "tests/core/numerics/boundary_condition/hybrid_bc_test_fixtures.hpp"

#include <array>
#include <cstddef>
#include <memory>

using namespace PHARE::core;

namespace
{
using BCondition = FieldBoundaryConditionDivergenceFreeTransverseNeumann<VecField2D, GridLayout2D>;
using ECondition = FieldBoundaryConditionOpenFaceE<VecField2D, GridLayout2D>;


//! amplitude on the face node at AMR index t along the face: irregular, so that a wrong node shows
double nodeAmplitude(int const t)
{
    return 0.02 * static_cast<double>((t * t) % 7);
}

double uniformAmplitude(int const) { return 0.1; }


void fillLinear(UsableTensorField<2, 1>& vecField)
{
    constexpr std::array<std::array<double, 3>, 3> coefficients{
        {{0.3, 0.7, 1.0}, {-0.2, 0.4, 2.0}, {0.5, -0.6, 3.0}}};
    for (std::size_t comp = 0; comp < 3; ++comp)
    {
        auto& field      = vecField[comp];
        auto const shape = field.shape();
        for (std::uint32_t ix = 0; ix < shape[0]; ++ix)
            for (std::uint32_t iy = 0; iy < shape[1]; ++iy)
                field(ix, iy) = coefficients[comp][0] * static_cast<double>(ix)
                                + coefficients[comp][1] * static_cast<double>(iy)
                                + coefficients[comp][2];
    }
}
} // namespace


// A layout that is not at the origin of its level: the amplitude must be read at the AMR index.
// The face table is on level 0: a layout of level L reads it at the level-0 position t / 2^L.
template<int levelNumber>
struct OpenFaceBField2D : testing::Test
{
    static constexpr int level              = levelNumber;
    static constexpr int nodesPerLevel0Node = 1 << levelNumber;
    Box<int, 2> const amrBox{Point<int, 2>{20, 30}, Point<int, 2>{29, 37}};
    GridLayout2D layout{{0.1, 0.1}, {nCellsX2D, nCellsY2D}, {0.0, 0.0}, amrBox, level};

    static constexpr auto vecQty = HybridQuantity::Vector::B;
    UsableTensorField<2, 1> B{"B", layout, vecQty};

    OpenFaceBField2D() { fillLinear(B); }


    //! a table with the amplitude @p amplitudeOf(t) on the level-0 face node t along the face of
    //! normal @p normal (margin: a dual point reads the node t + 1)
    std::shared_ptr<OpenFaceState<2>> faceState(std::size_t const normal, auto amplitudeOf) const
    {
        auto state = std::make_shared<OpenFaceState<2>>(
            OpenFaceOptions{.stiffness = 0., .totalPressureRef = 0.}, normal);

        std::size_t const tangent = 1 - normal;
        int const margin          = static_cast<int>(ghostWidth) + 2;
        for (int t = amrBox.lower[tangent] / nodesPerLevel0Node - margin;
             t <= amrBox.upper[tangent] / nodesPerLevel0Node + margin; ++t)
        {
            std::array<int, 2> node{0, 0};
            node[tangent] = t;
            FaceNodeGhost ghost;
            ghost.a = amplitudeOf(t);
            state->set(0, node, ghost);
        }
        return state;
    }

    //! a at the face node t of the layout's level (t > 0 here): linear between the two level-0
    //! nodes around it
    static double onTheLayoutLevel(auto amplitudeOf, int const t)
    {
        int const below  = t / nodesPerLevel0Node;
        int const offset = t - below * nodesPerLevel0Node;
        if (offset == 0)
            return amplitudeOf(below);
        double const fraction = static_cast<double>(offset) / nodesPerLevel0Node;
        return (1. - fraction) * amplitudeOf(below) + fraction * amplitudeOf(below + 1);
    }


    void checkGhostCellsDivergenceFree(Box<std::uint32_t, 2> const& ghostBox)
    {
        auto& Bx = B[0];
        auto& By = B[1];
        for_each_point(ghostBox, [&](auto const& cell) {
            double const div
                = (Bx(cell.shift(0, 1)) - Bx(cell)) + (By(cell.shift(1, 1)) - By(cell));
            EXPECT_NEAR(div, 0.0, 1e-12) << "cell=(" << cell[0] << "," << cell[1] << ")";
        });
    }


    void applyAndCheckScaledMirror(BoundaryLocation const location,
                                   Box<std::uint32_t, 2> const& ghostBox, auto amplitudeOf)
    {
        Direction const direction = getDirection(location);
        Side const side           = getSide(location);
        std::size_t const normal  = static_cast<std::size_t>(direction);
        std::size_t const tangent = 1 - normal;

        BCondition condition{faceState(normal, amplitudeOf)};
        condition.apply(B, location, ghostBox, layout, 0.0);

        for (std::size_t comp = 0; comp < 3; ++comp)
        {
            if (comp == normal)
                continue;

            auto& field            = B[comp];
            auto const quantity    = HybridQuantity::componentsQuantities(vecQty)[comp];
            auto const centerings  = layout.centering(quantity);
            auto const alongNormal = centerings[normal];
            auto const alongFace   = centerings[tangent];

            for_each_point(layout.toFieldBox(ghostBox, quantity), [&](auto const& index) {
                auto const mirror = layout.boundaryMirrored(direction, side, alongNormal, index);
                int const t       = static_cast<int>(index[tangent]) + amrBox.lower[tangent]
                              - static_cast<int>(ghostWidth);
                double const a = alongFace == QtyCentering::primal
                                     ? onTheLayoutLevel(amplitudeOf, t)
                                     : 0.5
                                           * (onTheLayoutLevel(amplitudeOf, t)
                                              + onTheLayoutLevel(amplitudeOf, t + 1));
                EXPECT_DOUBLE_EQ(field(index), (1.0 + a) * field(mirror))
                    << "comp=" << comp << " index=(" << index[0] << "," << index[1] << ")";
            });
        }
        checkGhostCellsDivergenceFree(ghostBox);
    }
};


using OpenFaceBFieldBC2D         = OpenFaceBField2D<0>;
using OpenFaceBFieldBC2DOnLevel1 = OpenFaceBField2D<1>;


TEST_F(OpenFaceBFieldBC2D, UniformAmplitudeScalesTheMirrorAtXFaces)
{
    applyAndCheckScaledMirror(BoundaryLocation::XLower, xLowerGhostCellBox2D(), uniformAmplitude);
    applyAndCheckScaledMirror(BoundaryLocation::XUpper, xUpperGhostCellBox2D(), uniformAmplitude);
}

TEST_F(OpenFaceBFieldBC2D, UniformAmplitudeScalesTheMirrorAtYFaces)
{
    applyAndCheckScaledMirror(BoundaryLocation::YLower, yLowerGhostCellBox2D(), uniformAmplitude);
    applyAndCheckScaledMirror(BoundaryLocation::YUpper, yUpperGhostCellBox2D(), uniformAmplitude);
}

TEST_F(OpenFaceBFieldBC2D, AmplitudeIsReadAtTheTangentialPositionOfEachGhostAtXFaces)
{
    applyAndCheckScaledMirror(BoundaryLocation::XLower, xLowerGhostCellBox2D(), nodeAmplitude);
    applyAndCheckScaledMirror(BoundaryLocation::XUpper, xUpperGhostCellBox2D(), nodeAmplitude);
}

TEST_F(OpenFaceBFieldBC2D, AmplitudeIsReadAtTheTangentialPositionOfEachGhostAtYFaces)
{
    applyAndCheckScaledMirror(BoundaryLocation::YLower, yLowerGhostCellBox2D(), nodeAmplitude);
    applyAndCheckScaledMirror(BoundaryLocation::YUpper, yUpperGhostCellBox2D(), nodeAmplitude);
}


// A8: on level 1 the B condition reads the level-0 table, interpolated along the face
TEST_F(OpenFaceBFieldBC2DOnLevel1, TheAmplitudeIsInterpolatedFromTheLevel0TableAtXFaces)
{
    applyAndCheckScaledMirror(BoundaryLocation::XLower, xLowerGhostCellBox2D(), nodeAmplitude);
    applyAndCheckScaledMirror(BoundaryLocation::XUpper, xUpperGhostCellBox2D(), nodeAmplitude);
}

TEST_F(OpenFaceBFieldBC2DOnLevel1, TheAmplitudeIsInterpolatedFromTheLevel0TableAtYFaces)
{
    applyAndCheckScaledMirror(BoundaryLocation::YLower, yLowerGhostCellBox2D(), nodeAmplitude);
    applyAndCheckScaledMirror(BoundaryLocation::YUpper, yUpperGhostCellBox2D(), nodeAmplitude);
}


// no state, and a state with a = 0, both give the plain mirror (the result of the condition
// before it knew about open faces)
TEST_F(OpenFaceBFieldBC2D, WithoutStateTheGhostsAreTheMirror)
{
    UsableTensorField<2, 1> noStateB{"noStateB", layout, vecQty};
    UsableTensorField<2, 1> zeroAmplitudeB{"zeroAmplitudeB", layout, vecQty};
    fillLinear(noStateB);
    fillLinear(zeroAmplitudeB);

    BCondition plain;
    BCondition noState{std::shared_ptr<OpenFaceState<2>>{}};
    BCondition zeroAmplitude{faceState(0, [](int) { return 0.; })};

    auto const ghostBox = xLowerGhostCellBox2D();
    plain.apply(B, BoundaryLocation::XLower, ghostBox, layout, 0.0);
    noState.apply(noStateB, BoundaryLocation::XLower, ghostBox, layout, 0.0);
    zeroAmplitude.apply(zeroAmplitudeB, BoundaryLocation::XLower, ghostBox, layout, 0.0);

    for (std::size_t comp = 0; comp < 3; ++comp)
    {
        auto const shape = B[comp].shape();
        for (std::uint32_t ix = 0; ix < shape[0]; ++ix)
            for (std::uint32_t iy = 0; iy < shape[1]; ++iy)
            {
                EXPECT_EQ(B[comp](ix, iy), noStateB[comp](ix, iy))
                    << "comp=" << comp << " (" << ix << "," << iy << ")";
                EXPECT_EQ(B[comp](ix, iy), zeroAmplitudeB[comp](ix, iy))
                    << "comp=" << comp << " (" << ix << "," << iy << ")";
            }
    }

    auto const quantity = HybridQuantity::componentsQuantities(vecQty)[1];
    for_each_point(layout.toFieldBox(ghostBox, quantity), [&](auto const& index) {
        auto const mirror = layout.boundaryMirrored(Direction::X, Side::Lower,
                                                    layout.centering(quantity)[0], index);
        EXPECT_DOUBLE_EQ(B[1](index), B[1](mirror));
    });
}


struct OpenFaceEFieldBC2D : testing::Test
{
    GridLayout2D layout{{0.1, 0.1}, {nCellsX2D, nCellsY2D}, {0.0, 0.0}};

    static constexpr auto vecQty = HybridQuantity::Vector::E;
    UsableTensorField<2, 1> E{"E", layout, vecQty};
    UsableTensorField<2, 1> before{"E_before", layout, vecQty};

    OpenFaceEFieldBC2D()
    {
        fillLinear(E);
        fillLinear(before);
    }


    void applyAndCheck(BoundaryLocation const location, Box<std::uint32_t, 2> const& ghostBox)
    {
        Direction const direction = getDirection(location);
        Side const side           = getSide(location);
        std::size_t const normal  = static_cast<std::size_t>(direction);
        std::size_t const tangent = 1 - normal;

        ECondition condition;
        condition.apply(E, location, ghostBox, layout, 0.0);

        for (std::size_t comp = 0; comp < 3; ++comp)
        {
            auto& field            = E[comp];
            auto const quantity    = HybridQuantity::componentsQuantities(vecQty)[comp];
            auto const alongNormal = layout.centering(quantity)[normal];

            if (alongNormal == QtyCentering::primal)
            {
                std::uint32_t const faceNode
                    = side == Side::Lower ? layout.physicalStartIndex(quantity, direction)
                                          : layout.physicalEndIndex(quantity, direction);

                for_each_point(layout.toFieldBox(ghostBox, quantity), [&](auto const& index) {
                    Point<std::uint32_t, 2> faceIndex = index;
                    faceIndex[normal]                 = faceNode;
                    EXPECT_DOUBLE_EQ(field(index), before[comp](faceIndex))
                        << "comp=" << comp << " index=(" << index[0] << "," << index[1] << ")";

                    // the mirror would give another number: the field varies along the normal
                    auto const mirror
                        = layout.boundaryMirrored(direction, side, alongNormal, index);
                    if (index[normal] != faceNode)
                    {
                        EXPECT_NE(field(index), before[comp](mirror))
                            << "comp=" << comp << " index=(" << index[0] << "," << index[1] << ")";
                    }
                });

                // the face node is not modified
                for (std::uint32_t t = 0; t < field.shape()[tangent]; ++t)
                {
                    Point<std::uint32_t, 2> faceIndex{0u, 0u};
                    faceIndex[normal]  = faceNode;
                    faceIndex[tangent] = t;
                    EXPECT_EQ(field(faceIndex), before[comp](faceIndex))
                        << "comp=" << comp << " tangent index=" << t;
                }
            }
            else
            {
                for_each_point(layout.toFieldBox(ghostBox, quantity), [&](auto const& index) {
                    auto const mirror
                        = layout.boundaryMirrored(direction, side, alongNormal, index);
                    EXPECT_DOUBLE_EQ(field(index), before[comp](mirror))
                        << "comp=" << comp << " index=(" << index[0] << "," << index[1] << ")";
                });
            }
        }
    }
};


TEST_F(OpenFaceEFieldBC2D, TangentialComponentsTakeTheFaceValueAtXFaces)
{
    applyAndCheck(BoundaryLocation::XLower, xLowerGhostCellBox2D());
    applyAndCheck(BoundaryLocation::XUpper, xUpperGhostCellBox2D());
}

TEST_F(OpenFaceEFieldBC2D, TangentialComponentsTakeTheFaceValueAtYFaces)
{
    applyAndCheck(BoundaryLocation::YLower, yLowerGhostCellBox2D());
    applyAndCheck(BoundaryLocation::YUpper, yUpperGhostCellBox2D());
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
