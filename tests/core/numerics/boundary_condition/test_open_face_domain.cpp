// Tests of the open faces seen from the level-0 domain (open_face_domain.hpp): the extent of a
// face's table. Which patches hold the band, and what they record: test_open_face_fit.cpp.

#include "core/numerics/boundary_condition/open_face_domain.hpp"

#include "gtest/gtest.h"

#include <array>

using namespace PHARE::core;

namespace
{
Box<int, 2> const domain{{0, 0}, {9, 7}};
} // namespace


TEST(OpenFaceDomain, theExtentRunsOverTheFaceCellsOfTheDomain)
{
    std::array<bool, 2> const periodicY{false, true};
    double const cellSizeAlongX = 0.2;
    auto const lowerX = faceExtentOf(domain, BoundaryLocation::XLower, periodicY, cellSizeAlongX);
    EXPECT_EQ((std::array<int, 2>{0, 0}), lowerX.lowerCell);
    EXPECT_EQ((std::array<int, 2>{0, 7}), lowerX.upperCell);
    EXPECT_EQ(periodicY, lowerX.periodic);
    EXPECT_EQ(cellSizeAlongX, lowerX.cellSizeAlongNormal);

    // along the normal, the layer of cells just inside the face
    auto const upperY
        = faceExtentOf(domain, BoundaryLocation::YUpper, std::array{false, false}, 0.5);
    EXPECT_EQ((std::array<int, 2>{0, 7}), upperY.lowerCell);
    EXPECT_EQ((std::array<int, 2>{9, 7}), upperY.upperCell);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
