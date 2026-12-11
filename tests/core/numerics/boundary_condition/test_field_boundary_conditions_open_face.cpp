// Tests of the E condition of an open face of the hybrid model: tangential components take the
// face node value, the normal one is mirrored. (Its B condition is the plain divergence-free
// transverse Neumann mirror: test-field-bc-div_free_transverse_neumann and the factory test.)
// Every expected value is computed by hand from the layout.

#include "gtest/gtest.h"

#include "core/numerics/boundary_condition/field_boundary_condition_open_face_e.hpp"
#include "tests/core/numerics/boundary_condition/hybrid_bc_test_fixtures.hpp"

#include <array>
#include <cstddef>

using namespace PHARE::core;

namespace
{
using ECondition = FieldBoundaryConditionOpenFaceE<VecField2D, GridLayout2D>;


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
