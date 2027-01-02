#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/ndarray/ndarray_vector.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "core/numerics/interpolator/field_at_point.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/point/point.hpp"

#include "gtest/gtest.h"
#include "inner_boundary_test_fixtures.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>

/*
 * The linear interpolation at x needs a node on each side of x. The nodes of a field go from
 * the first to the last of its ghost box, so a point is interpolable when it lies between them:
 * half a cell inside the ghost box for cell-centred (dual) values, up to its edges for primal ones.
 */

namespace
{
using namespace PHARE::core;

using TestLayout    = IBTestGridLayout2D;
using LinearAtPoint = FieldAtPoint<2, 1>;
using Centerings    = std::array<QtyCentering, 2>;

constexpr int nbrCells  = 8;
constexpr int nbrGhosts = TestLayout::options.field_ghost_width;
constexpr double dx     = 0.5;
constexpr double inside = 2.3 * dx; // y of every point, far from the ghost box edges

constexpr Centerings cellCentred{QtyCentering::dual, QtyCentering::dual};
constexpr Centerings primalInX{QtyCentering::primal, QtyCentering::dual};

TestLayout patchStartingAt(int const firstCell)
{
    auto constexpr size = static_cast<std::uint32_t>(nbrCells);
    return {{dx, dx},
            {size, size},
            {firstCell * dx, 0.},
            Box<int, 2>{{firstCell, 0}, {firstCell + nbrCells - 1, nbrCells - 1}}};
}

bool interpolableAt(TestLayout const& patch, double const xInCells, Centerings const& centerings)
{
    return LinearAtPoint::pointIsInterpolable(patch, Point<double, 2>{xInCells * dx, inside},
                                              centerings);
}
} // namespace


TEST(FieldAtPoint, cellCentredFieldIsInterpolableBetweenItsFirstAndLastGhostNodes)
{
    auto const patch       = patchStartingAt(0);
    double const firstNode = -nbrGhosts + 0.5;
    double const lastNode  = nbrCells + nbrGhosts - 0.5;

    EXPECT_FALSE(interpolableAt(patch, firstNode - 0.01, cellCentred));
    EXPECT_TRUE(interpolableAt(patch, firstNode + 0.01, cellCentred));
    EXPECT_TRUE(interpolableAt(patch, lastNode - 0.01, cellCentred));
    EXPECT_FALSE(interpolableAt(patch, lastNode + 0.01, cellCentred));
}


TEST(FieldAtPoint, primalFieldIsInterpolableUpToTheEdgesOfTheGhostBox)
{
    auto const patch       = patchStartingAt(0);
    double const firstNode = -nbrGhosts;
    double const lastNode  = nbrCells + nbrGhosts;

    EXPECT_FALSE(interpolableAt(patch, firstNode - 0.01, primalInX));
    EXPECT_TRUE(interpolableAt(patch, firstNode + 0.01, primalInX));
    EXPECT_TRUE(interpolableAt(patch, lastNode - 0.01, primalInX));
    EXPECT_FALSE(interpolableAt(patch, lastNode + 0.01, primalInX));
}


TEST(FieldAtPoint, interpolatesALinearFieldExactlyWhereverItIsInterpolable)
{
    auto const patch  = patchStartingAt(0);
    auto const linear = [](double const xInCells) { return 1. + 3. * xInCells; };

    NdArrayVector<2, double> field{patch.allocSize(MHDQuantity::Scalar::rho)};
    for (auto i = 0u; i < field.shape()[0]; ++i)
        for (auto j = 0u; j < field.shape()[1]; ++j)
            field(i, j) = linear(static_cast<int>(i) - nbrGhosts + 0.5);

    LinearAtPoint interpolate;
    for (double xInCells = -nbrGhosts + 0.55; xInCells < nbrCells + nbrGhosts - 0.5;
         xInCells += 0.1)
    {
        ASSERT_TRUE(interpolableAt(patch, xInCells, cellCentred));
        double const value = interpolate.template operator()<MHDQuantity::Scalar::rho>(
            patch, field, Point<double, 2>{xInCells * dx, inside});
        EXPECT_NEAR(value, linear(xInCells), 1e-12);
    }
}


/*
 * A ghost cell of a body, of centre g, takes its value from its mirror point m, in any patch that
 * has the cell in its ghost box and can interpolate at m. If there is none, the conditions that
 * need the mirror point leave an old value. Take m > g, n = nbrGhosts, and two patches that meet
 * at x = b:
 *   the patch before b interpolates at m if        m < b + n - 1/2
 *   the first cell the patch after b lacks is at   g = b - n - 1/2
 * When neither gives the value, m - g >= 2n: a closer mirror always gives it.
 */
TEST(FieldAtPoint, aMirrorWithinTwiceTheGhostWidthIsInterpolableByAPatchHoldingTheGhost)
{
    std::vector<TestLayout> const patches{patchStartingAt(-nbrCells), patchStartingAt(0),
                                          patchStartingAt(nbrCells)};

    for (int ghostCell = 0; ghostCell < nbrCells; ++ghostCell)
        for (double distance = 0.05; distance < 2 * nbrGhosts; distance += 0.1)
            for (double const mirror : {ghostCell + 0.5 - distance, ghostCell + 0.5 + distance})
            {
                auto const givesItsValue = [&](TestLayout const& patch) {
                    auto const& box       = patch.AMRBox();
                    bool const holdsGhost = ghostCell >= box.lower[0] - nbrGhosts
                                            and ghostCell <= box.upper[0] + nbrGhosts;
                    return holdsGhost and interpolableAt(patch, mirror, cellCentred);
                };
                EXPECT_TRUE(std::ranges::any_of(patches, givesItsValue))
                    << "ghost cell " << ghostCell << ", mirror at " << mirror;
            }
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
