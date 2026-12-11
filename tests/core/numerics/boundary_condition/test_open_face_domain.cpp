// Tests of the open faces seen from the level-0 domain (open_face_domain.hpp): the extent of a
// face's table, the bands the fit deposits, and which patches deposit (also a patch that does
// not touch the face).

#include "core/data/ions/particle_initializers/maxwellian_particle_initializer.hpp"
#include "core/data/particles/particle_array.hpp"
#include "core/numerics/boundary_condition/daughton_face_sums.hpp"
#include "core/numerics/boundary_condition/open_face_domain.hpp"
#include "core/utilities/random.hpp"

#include "hybrid_bc_test_fixtures.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <tuple>
#include <vector>

using namespace PHARE::core;

namespace
{
Box<int, 2> const domain{{0, 0}, {9, 7}};

//! the 10 sum fields of one population on one patch, zeroed
struct SumFields
{
    explicit SumFields(GridLayout2D const& layout)
    {
        grids.reserve(daughton::nbrSums);
        for (std::size_t k = 0; k < daughton::nbrSums; ++k)
            grids.emplace_back("sum" + std::to_string(k), HybridQuantity::Scalar::rho,
                               layout.allocSize(HybridQuantity::Scalar::rho), 0.);
        for (std::size_t k = 0; k < daughton::nbrSums; ++k)
            pointers[k] = &grids[k];
    }
    std::vector<Grid2D> grids;
    std::array<Field2D*, daughton::nbrSums> pointers{};
};

GridLayout2D layoutOf(Box<int, 2> const& cells)
{
    double const dx = 0.1;
    return GridLayout2D{{dx, dx},
                        {static_cast<std::uint32_t>(cells.shape()[0]),
                         static_cast<std::uint32_t>(cells.shape()[1])},
                        {dx * cells.lower[0], dx * cells.lower[1]},
                        cells};
}
} // namespace


TEST(OpenFaceDomain, theExtentRunsOverTheFaceNodesOfTheDomain)
{
    std::array<bool, 2> const periodicY{false, true};
    auto const lowerX = faceExtentOf(domain, BoundaryLocation::XLower, periodicY);
    EXPECT_EQ((std::array<int, 2>{0, 0}), lowerX.lowerNode);
    EXPECT_EQ((std::array<int, 2>{0, 8}), lowerX.upperNode);
    EXPECT_EQ(periodicY, lowerX.periodic);

    auto const upperY = faceExtentOf(domain, BoundaryLocation::YUpper, std::array{false, false});
    EXPECT_EQ((std::array<int, 2>{0, 8}), upperY.lowerNode);
    EXPECT_EQ((std::array<int, 2>{10, 8}), upperY.upperNode);
}

TEST(OpenFaceDomain, theBandsAreTheThreeDomainCellsNextToEachOpenFace)
{
    auto const bands = faceSumBandsOf(domain, {BoundaryLocation::XLower, BoundaryLocation::YUpper});
    ASSERT_EQ(2u, bands.size());
    EXPECT_EQ((Box<int, 2>{{0, 0}, {2, 7}}), bands[0]);
    EXPECT_EQ((Box<int, 2>{{0, 5}, {9, 7}}), bands[1]);
}

TEST(OpenFaceDomain, aPatchBehindAThinPatchStillDepositsInTheBand)
{
    auto const bands = faceSumBandsOf(domain, {BoundaryLocation::XLower});
    Box<int, 2> const thin{{0, 0}, {1, 7}};   // touches the face, 2 cells thick
    Box<int, 2> const behind{{2, 0}, {9, 7}}; // does not touch it, holds cell 2 of the band
    Box<int, 2> const farther{{3, 0}, {9, 7}};
    EXPECT_TRUE(intersectsAny(thin, bands));
    EXPECT_TRUE(intersectsAny(behind, bands));
    EXPECT_FALSE(intersectsAny(farther, bands));
}

TEST(OpenFaceDomain, node2IsCompleteWhenTheFacePatchIsTwoCellsThick)
{
    // each patch deposits its own domain particles in the band; the border sum then adds the
    // two deposits at the node they share (node 2, the thin patch's upper edge)
    double const density = 2.;
    Box<int, 2> const thin{{0, 0}, {1, 7}};
    Box<int, 2> const behind{{2, 0}, {9, 7}};
    auto const bands = faceSumBandsOf(domain, {BoundaryLocation::XLower});

    auto const thinLayout   = layoutOf(thin);
    auto const behindLayout = layoutOf(behind);
    SumFields thinSums{thinLayout}, behindSums{behindLayout};
    for (auto const& [cells, layout, sums] :
         {std::tuple{thin, &thinLayout, &thinSums}, std::tuple{behind, &behindLayout, &behindSums}})
    {
        ParticleArray<2> particles{grow(cells, 1)};
        loadMaxwellianInBox(particles, cells, density, {0.3, 0., 0.}, {1., 1., 1.}, 1000, 3,
                            fnv1a64("protons"), 0);
        daughton::depositSums(particles, sums->pointers, *layout,
                              [&](auto const& cell) { return isIn(Point{cell}, bands); });
    }

    for (int j = 1; j < 8; ++j)
    {
        double const atNode2 = daughton::readSums(thinSums.pointers, thinLayout, {2, j}).s0
                               + daughton::readSums(behindSums.pointers, behindLayout, {2, j}).s0;
        EXPECT_NEAR(density, atNode2, 0.05 * density) << "row " << j;
        // the thin patch alone has half of it: what the fit read before (or refused)
        EXPECT_NEAR(0.5 * density, daughton::readSums(thinSums.pointers, thinLayout, {2, j}).s0,
                    0.05 * density)
            << "row " << j;
    }
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
