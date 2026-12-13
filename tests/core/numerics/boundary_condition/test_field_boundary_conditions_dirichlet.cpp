#include "gtest/gtest.h"

#include "core/numerics/boundary_condition/field_boundary_condition_dirichlet.hpp"
#include "tests/core/numerics/boundary_condition/hybrid_bc_test_fixtures.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <vector>

using namespace PHARE::core;


TEST_F(FieldBC1D, DirichletSetsLowerGhostByLinearExtrapolation)
{
    double const value = 3.0;
    FieldBoundaryConditionDirichlet<Field1D, GridLayout1D> bc{value,
                                                              DirichletExtrapolation::Linear};
    bc.apply(field, BoundaryLocation::XLower, lowerGhostCellBox(), layout, 0.0);

    double expected = 2.0 * value - interiorValue;
    for (std::uint32_t g = 0; g < ghostWidth; ++g)
        EXPECT_DOUBLE_EQ(field(g), expected);
}

TEST_F(FieldBC1D, DirichletSetsUpperGhostByLinearExtrapolation)
{
    double const value = 3.0;
    FieldBoundaryConditionDirichlet<Field1D, GridLayout1D> bc{value,
                                                              DirichletExtrapolation::Linear};
    bc.apply(field, BoundaryLocation::XUpper, upperGhostCellBox(), layout, 0.0);

    double expected       = 2.0 * value - interiorValue;
    std::uint32_t allocSz = grid.shape()[0];
    for (std::uint32_t g = 0; g < ghostWidth; ++g)
        EXPECT_DOUBLE_EQ(field(allocSz - 1 - g), expected);
}

TEST_F(FieldBC1D, DirichletSetsGhostsToValueWithConstantExtrapolation)
{
    double const value = 3.0;
    FieldBoundaryConditionDirichlet<Field1D, GridLayout1D> bc{value,
                                                              DirichletExtrapolation::Constant};
    bc.apply(field, BoundaryLocation::XLower, lowerGhostCellBox(), layout, 0.0);
    bc.apply(field, BoundaryLocation::XUpper, upperGhostCellBox(), layout, 0.0);

    std::uint32_t allocSz = grid.shape()[0];
    for (std::uint32_t g = 0; g < ghostWidth; ++g)
    {
        EXPECT_DOUBLE_EQ(field(g), value);
        EXPECT_DOUBLE_EQ(field(allocSz - 1 - g), value);
    }
}


TEST_F(FieldBC2D, DirichletAtYBoundariesWithConstantExtrapolation)
{
    double const value = 3.0;
    FieldBoundaryConditionDirichlet<Field2D, GridLayout2D> bc{value,
                                                              DirichletExtrapolation::Constant};
    bc.apply(field, BoundaryLocation::YLower, yLowerGhostCellBox2D(), layout, 0.0);
    bc.apply(field, BoundaryLocation::YUpper, yUpperGhostCellBox2D(), layout, 0.0);

    std::uint32_t const allocY = grid.shape()[1];
    std::uint32_t sx           = layout.physicalStartIndex(qty, Direction::X);
    std::uint32_t ex           = layout.physicalEndIndex(qty, Direction::X);
    for (std::uint32_t g = 0; g < ghostWidth; ++g)
        for (std::uint32_t ix = sx; ix <= ex; ++ix)
        {
            EXPECT_DOUBLE_EQ(field(ix, g), value) << "lower g=" << g << " ix=" << ix;
            EXPECT_DOUBLE_EQ(field(ix, allocY - 1 - g), value) << "upper g=" << g;
        }
}


TEST_F(FieldBC2D, DirichletAtXBoundaries)
{
    double const value    = 3.0;
    double const expected = 2.0 * value - interiorValue;
    FieldBoundaryConditionDirichlet<Field2D, GridLayout2D> bc{value,
                                                              DirichletExtrapolation::Linear};
    bc.apply(field, BoundaryLocation::XLower, xLowerGhostCellBox2D(), layout, 0.0);
    bc.apply(field, BoundaryLocation::XUpper, xUpperGhostCellBox2D(), layout, 0.0);

    std::uint32_t const allocX = grid.shape()[0];
    std::uint32_t sy           = layout.physicalStartIndex(qty, Direction::Y);
    std::uint32_t ey           = layout.physicalEndIndex(qty, Direction::Y);
    for (std::uint32_t g = 0; g < ghostWidth; ++g)
        for (std::uint32_t iy = sy; iy <= ey; ++iy)
        {
            EXPECT_DOUBLE_EQ(field(g, iy), expected) << "lower g=" << g << " iy=" << iy;
            EXPECT_DOUBLE_EQ(field(allocX - 1 - g, iy), expected) << "upper g=" << g;
        }
}

TEST_F(FieldBC2D, DirichletAtYBoundaries)
{
    double const value    = 3.0;
    double const expected = 2.0 * value - interiorValue;
    FieldBoundaryConditionDirichlet<Field2D, GridLayout2D> bc{value,
                                                              DirichletExtrapolation::Linear};
    bc.apply(field, BoundaryLocation::YLower, yLowerGhostCellBox2D(), layout, 0.0);
    bc.apply(field, BoundaryLocation::YUpper, yUpperGhostCellBox2D(), layout, 0.0);

    std::uint32_t const allocY = grid.shape()[1];
    std::uint32_t sx           = layout.physicalStartIndex(qty, Direction::X);
    std::uint32_t ex           = layout.physicalEndIndex(qty, Direction::X);
    for (std::uint32_t g = 0; g < ghostWidth; ++g)
        for (std::uint32_t ix = sx; ix <= ex; ++ix)
        {
            EXPECT_DOUBLE_EQ(field(ix, g), expected) << "lower g=" << g << " ix=" << ix;
            EXPECT_DOUBLE_EQ(field(ix, allocY - 1 - g), expected) << "upper g=" << g;
        }
}


TEST_F(FieldBC3D, DirichletAtZBoundaries)
{
    double const value    = 3.0;
    double const expected = 2.0 * value - interiorValue;
    FieldBoundaryConditionDirichlet<Field3D, GridLayout3D> bc{value,
                                                              DirichletExtrapolation::Linear};
    bc.apply(field, BoundaryLocation::ZLower, zLowerGhostCellBox3D(), layout, 0.0);
    bc.apply(field, BoundaryLocation::ZUpper, zUpperGhostCellBox3D(), layout, 0.0);

    std::uint32_t const allocZ = grid.shape()[2];
    std::uint32_t sx           = layout.physicalStartIndex(qty, Direction::X);
    std::uint32_t ex           = layout.physicalEndIndex(qty, Direction::X);
    std::uint32_t sy           = layout.physicalStartIndex(qty, Direction::Y);
    std::uint32_t ey           = layout.physicalEndIndex(qty, Direction::Y);
    for (std::uint32_t g = 0; g < ghostWidth; ++g)
        for (std::uint32_t ix = sx; ix <= ex; ++ix)
            for (std::uint32_t iy = sy; iy <= ey; ++iy)
            {
                EXPECT_DOUBLE_EQ(field(ix, iy, g), expected) << "lower g=" << g;
                EXPECT_DOUBLE_EQ(field(ix, iy, allocZ - 1 - g), expected) << "upper g=" << g;
            }
}


// A driven face: the imposed value is factor(t) x the value, t being the time the condition is
// applied at (each solver stage fills its ghosts at its own time).
TEST(DirichletWithARamp, imposesTheRampedValueOfTheTimeItIsAppliedAt)
{
    GridLayout1D layout{{0.1}, {nCells}, {0.0}};
    UsableTensorField<1, 1> E{"E", layout, HybridQuantity::Vector::E};
    std::array<double, 3> const value{1.0, -2.0, 0.5};
    double const duration = 4.0;
    FieldBoundaryConditionDirichlet<VecField1D, GridLayout1D> bc{
        value, DirichletExtrapolation::Constant, Ramp{.duration = duration}};

    struct At
    {
        double time;
        double factor; // sin^2(pi t / (2 duration)), by hand
    };
    for (auto const at :
         {At{0.25 * duration, (1. - std::sqrt(2.) / 2.) / 2.}, At{2. * duration, 1.}, At{0., 0.}})
    {
        bc.apply(E.super(), BoundaryLocation::XLower, lowerGhostCellBox(), layout, at.time);
        for (std::size_t c = 0; c < 3; ++c)
        {
            auto const qty   = HybridQuantity::componentsQuantities(HybridQuantity::Vector::E)[c];
            auto const start = layout.physicalStartIndex(qty, Direction::X);
            for (std::uint32_t i = 0; i < start; ++i)
                EXPECT_NEAR(at.factor * value[c], E[c](i), 1e-14)
                    << "t = " << at.time << ", component " << c << ", ghost node " << i;
        }
    }
}


// A face whose plasma varies: the imposed value is a function of the position and the time,
// read at each ghost node, at the time the condition is applied at.
namespace
{
// f(x, t) = 2 x + t, as pyphare gives a user function: one value per point
std::shared_ptr<Span<double>> twiceXPlusTime(Span<double const> const& x, double const t)
{
    std::vector<double> values(x.size());
    std::transform(x.begin(), x.end(), values.begin(),
                   [&](double const xi) { return 2. * xi + t; });
    return std::make_shared<VectorSpan<double>>(std::move(values));
}
} // namespace

TEST(DirichletWithAProfile, imposesTheValueOfEachGhostNodeAtTheTimeItIsAppliedAt)
{
    double const dx = 0.1;
    GridLayout1D layout{{dx}, {nCells}, {0.0}};
    UsableTensorField<1, 1> E{"E", layout, HybridQuantity::Vector::E};
    // E_x varies, E_y is a number, E_z varies: a profile per component
    std::array<FaceProfile<1>, 3> const value{FaceProfile<1>::fromUserFunction(twiceXPlusTime),
                                              FaceProfile<1>{-2.0},
                                              FaceProfile<1>::fromUserFunction(twiceXPlusTime)};
    FieldBoundaryConditionDirichlet<VecField1D, GridLayout1D> bc{value,
                                                                 DirichletExtrapolation::Constant};

    for (double const time : {0., 1.5})
    {
        bc.apply(E.super(), BoundaryLocation::XLower, lowerGhostCellBox(), layout, time);
        for (std::size_t c = 0; c < 3; ++c)
        {
            auto const qty   = HybridQuantity::componentsQuantities(HybridQuantity::Vector::E)[c];
            auto const start = layout.physicalStartIndex(qty, Direction::X);
            // E_x sits half a cell after its index, E_y and E_z on it; the face is at x = 0
            bool const isDual     = layout.centering(qty)[0] == QtyCentering::dual;
            double const halfCell = isDual ? 0.5 : 0.;
            for (std::uint32_t i = 0; i < start; ++i)
            {
                double const x        = (static_cast<double>(i) - start + halfCell) * dx;
                double const expected = c == 1 ? -2.0 : 2. * x + time;
                EXPECT_NEAR(expected, E[c](i), 1e-14)
                    << "t = " << time << ", component " << c << ", ghost node " << i;
            }
        }
    }
}

TEST(DirichletWithAProfile, isRampedAsANumberIs)
{
    GridLayout1D layout{{0.1}, {nCells}, {0.0}};
    UsableTensorField<1, 1> E{"E", layout, HybridQuantity::Vector::E};
    double const duration = 4.0, time = 0.25 * duration;
    double const factor = (1. - std::sqrt(2.) / 2.) / 2.; // sin^2(pi / 8)
    std::array<FaceProfile<1>, 3> const value{FaceProfile<1>{0.}, FaceProfile<1>{0.},
                                              FaceProfile<1>::fromUserFunction(twiceXPlusTime)};
    FieldBoundaryConditionDirichlet<VecField1D, GridLayout1D> bc{
        value, DirichletExtrapolation::Constant, Ramp{.duration = duration}};

    bc.apply(E.super(), BoundaryLocation::XLower, lowerGhostCellBox(), layout, time);

    // E_z sits on its index: the last ghost node is one cell before the face
    auto const start = layout.physicalStartIndex(HybridQuantity::Scalar::Ez, Direction::X);
    EXPECT_NEAR(factor * (2. * (-0.1) + time), E[2](start - 1), 1e-14);
}

// 2D, upper face, away from the origin: the value of each ghost node is read at its own x and
// y. rho sits on the nodes: node (ix, iy) is at ((ix - startX) dx, (iy - startY) dy).
TEST_F(FieldBC2D, DirichletWithAProfileReadsBothCoordinatesAtTheUpperFace)
{
    auto const hundredXPlusYPlusTime
        = [](Span<double const> const& x, Span<double const> const& y,
             double const t) -> std::shared_ptr<Span<double>> {
        std::vector<double> values(x.size());
        for (std::size_t point = 0; point < values.size(); ++point)
            values[point] = 100. * x[point] + y[point] + t;
        return std::make_shared<VectorSpan<double>>(std::move(values));
    };
    FieldBoundaryConditionDirichlet<Field2D, GridLayout2D> bc{
        FaceProfile<2>::fromUserFunction(hundredXPlusYPlusTime), DirichletExtrapolation::Constant};
    double const dx = 0.1, dy = 0.1, time = 0.25;

    bc.apply(field, BoundaryLocation::XUpper, xUpperGhostCellBox2D(), layout, time);

    std::uint32_t const allocX = grid.shape()[0];
    std::uint32_t const startX = layout.physicalStartIndex(qty, Direction::X);
    std::uint32_t const endX   = layout.physicalEndIndex(qty, Direction::X);
    std::uint32_t const startY = layout.physicalStartIndex(qty, Direction::Y);
    std::uint32_t const endY   = layout.physicalEndIndex(qty, Direction::Y);
    for (std::uint32_t ix = endX + 1; ix < allocX; ++ix)
        for (std::uint32_t iy = startY; iy <= endY; ++iy)
        {
            double const x = (static_cast<double>(ix) - startX) * dx;
            double const y = (static_cast<double>(iy) - startY) * dy;
            EXPECT_NEAR(100. * x + y + time, field(ix, iy), 1e-12) << "ix=" << ix << " iy=" << iy;
        }
}

// the value on the boundary itself would be needed, and a profile is read at the ghost nodes
TEST(DirichletWithAProfile, refusesTheLinearExtrapolation)
{
    using Dirichlet    = FieldBoundaryConditionDirichlet<Field1D, GridLayout1D>;
    auto const profile = FaceProfile<1>::fromUserFunction(twiceXPlusTime);

    EXPECT_THROW((Dirichlet{profile, DirichletExtrapolation::Linear}), std::runtime_error);
    EXPECT_NO_THROW((Dirichlet{profile, DirichletExtrapolation::Constant}));
    EXPECT_NO_THROW((Dirichlet{FaceProfile<1>{3.}, DirichletExtrapolation::Linear}));
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
