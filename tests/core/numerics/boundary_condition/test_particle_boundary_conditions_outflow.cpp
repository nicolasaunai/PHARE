// Tests of the outflow particle boundary condition: the face nodes are completed after a deposit.
//
// A 2D patch whose four faces are outflow faces, filled with a uniform plasma in its cells only
// (nothing beyond the faces, as at an outflow face). After the deposit, the nodes whose shape
// crosses a face hold only the inside part of it. The condition divides them by that part, so
// every node of the patch must read the plasma density, for interpolation orders 1, 2 and 3.

#include "core/data/particles/particle_array.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition_outflow.hpp"
#include "core/numerics/interpolator/interpolator.hpp"

#include "hybrid_bc_test_fixtures.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cstddef>
#include <cstdint>

using namespace PHARE::core;

namespace
{
template<std::size_t order>
inline constexpr PHARE::SimOpts outflowSimOptions{.dimension = 2, .interp_order = order};
template<std::size_t order>
inline constexpr PHARE::HybridFieldOptions<outflowSimOptions<order>> outflowFieldOptions{};
template<std::size_t order>
using OutflowLayout = GridLayout<PHARE::HybridOptions<outflowFieldOptions<order>>{}>;

template<std::size_t order_>
struct Order
{
    static constexpr std::size_t order = order_;
};

constexpr double density                = 2.;
constexpr std::array<double, 3> bulkVel = {0.7, -0.3, 0.2};
constexpr std::uint32_t perSide         = 20; // particles per cell along each axis
} // namespace


template<typename OrderT>
struct OutflowFaceNodes : testing::Test
{
    static constexpr std::size_t order = OrderT::order;
    using LayoutT                      = OutflowLayout<order>;
    using OutflowT       = ParticleBoundaryConditionOutflow<ParticleArray<2>, Field2D, LayoutT>;
    using data_type      = OutflowT::data_type;

    // 1e-12: order 1 is exact with particles at the middle of equal parts of a cell. Orders 2
    // and 3: the particles sample the shape, a small error is left
    static constexpr double tol = order == 1 ? 1e-12 : 1e-3;

    LayoutT layout{{0.1, 0.1}, {nCellsX2D, nCellsY2D}, {0.0, 0.0}};
    Box<int, 2> const domainBox = layout.AMRBox();

    ParticleArray<2> domain{grow(domainBox, 1)}, patchGhost{grow(domainBox, 1)},
        stock{grow(domainBox, 1)};
    Grid2D rho{"rho", HybridQuantity::Scalar::rho, layout.allocSize(HybridQuantity::Scalar::rho)};
    UsableTensorField<2, 1> F{"F", layout, HybridQuantity::Vector::V};

    OutflowT outflow;

    OutflowFaceNodes()
    {
        rho.zero();
        for (std::size_t c = 0; c < 3; ++c)
            F[c].zero();

        // uniform plasma in the cells of the patch only
        double const weight = density / (perSide * perSide);
        for (int i = domainBox.lower[0]; i <= domainBox.upper[0]; ++i)
            for (int j = domainBox.lower[1]; j <= domainBox.upper[1]; ++j)
                for (std::uint32_t a = 0; a < perSide; ++a)
                    for (std::uint32_t b = 0; b < perSide; ++b)
                        domain.push_back(Particle<2>{weight,
                                                     {i, j},
                                                     {(a + 0.5) / perSide, (b + 0.5) / perSide},
                                                     bulkVel});

        Interpolator<2, order> interpolate;
        interpolate(domain, rho, F, layout);
    }

    void apply(BoundaryLocation const location, Box<int, 2> const& box,
               ParticleBoundaryStage const stage = ParticleBoundaryStage::Moments)
    {
        LevelGhostOwnership<2> const ghostOwnership{grow(domainBox, 1), {}}; // not read
        data_type data{domain, patchGhost, stock, *(&rho), F, ghostOwnership};
        outflow.apply(stage, data, location, box, layout, 0.);
    }

    // the face boxes and the corner boxes of the patch, ghost width 1, as SAMRAI gives them
    // (a face box also covers the cells in front of the neighbours along the face)
    void applyAllFacesAndCorners(ParticleBoundaryStage const stage = ParticleBoundaryStage::Moments)
    {
        auto const lo = domainBox.lower, up = domainBox.upper;
        apply(BoundaryLocation::XLower, {{lo[0] - 1, lo[1] - 1}, {lo[0] - 1, up[1] + 1}}, stage);
        apply(BoundaryLocation::XUpper, {{up[0] + 1, lo[1] - 1}, {up[0] + 1, up[1] + 1}}, stage);
        apply(BoundaryLocation::YLower, {{lo[0] - 1, lo[1] - 1}, {up[0] + 1, lo[1] - 1}}, stage);
        apply(BoundaryLocation::YUpper, {{lo[0] - 1, up[1] + 1}, {up[0] + 1, up[1] + 1}}, stage);
        for (auto const& corner : cornerBoxes())
            apply(BoundaryLocation::XLower, corner, stage); // master location: any
    }

    std::array<Box<int, 2>, 4> cornerBoxes() const
    {
        auto const lo = domainBox.lower, up = domainBox.upper;
        return {Box<int, 2>{{lo[0] - 1, lo[1] - 1}, {lo[0] - 1, lo[1] - 1}},
                Box<int, 2>{{up[0] + 1, lo[1] - 1}, {up[0] + 1, lo[1] - 1}},
                Box<int, 2>{{lo[0] - 1, up[1] + 1}, {lo[0] - 1, up[1] + 1}},
                Box<int, 2>{{up[0] + 1, up[1] + 1}, {up[0] + 1, up[1] + 1}}};
    }

    // local index of the k-th physical node from the lower (or upper) face along d
    std::uint32_t node(std::size_t d, std::size_t k, bool lower = true) const
    {
        auto const dir = static_cast<Direction>(d);
        return lower ? layout.physicalStartIndex(QtyCentering::primal, dir) + k
                     : layout.physicalEndIndex(QtyCentering::primal, dir) - k;
    }

    template<typename Fn>
    void forEachPhysicalNode(Fn&& fn) const
    {
        for (auto i = node(0, 0); i <= node(0, 0, false); ++i)
            for (auto j = node(1, 0); j <= node(1, 0, false); ++j)
                fn(i, j);
    }
};

using Orders = testing::Types<Order<1>, Order<2>, Order<3>>;
TYPED_TEST_SUITE(OutflowFaceNodes, Orders);


TYPED_TEST(OutflowFaceNodes, theDepositAloneLeavesTheFaceNodesShort)
{
    // the face node has half its shape inside, the corner node a quarter
    auto const y = this->node(1, 3); // far from the y faces
    EXPECT_NEAR(density / 2., this->rho(this->node(0, 0), y), this->tol * density);
    EXPECT_NEAR(density / 4., this->rho(this->node(0, 0), this->node(1, 0)), this->tol * density);
    if constexpr (TestFixture::order == 2)
    {
        EXPECT_NEAR(density * 47. / 48., this->rho(this->node(0, 1), y), this->tol * density);
    }
    if constexpr (TestFixture::order == 3)
    {
        EXPECT_NEAR(density * 23. / 24., this->rho(this->node(0, 1), y), this->tol * density);
    }
}


TYPED_TEST(OutflowFaceNodes, everyNodeReadsTheDensityAndTheFluxAfterTheFourFaces)
{
    this->applyAllFacesAndCorners();

    this->forEachPhysicalNode([&](auto i, auto j) {
        EXPECT_NEAR(density, this->rho(i, j), this->tol * density) << "node " << i << "," << j;
        for (std::size_t c = 0; c < 3; ++c)
            EXPECT_NEAR(density * bulkVel[c], this->F[c](i, j), this->tol * density)
                << "F" << c << " node " << i << "," << j;
    });
}


TYPED_TEST(OutflowFaceNodes, predictedMomentsCompletesTheSameWay)
{
    this->applyAllFacesAndCorners(ParticleBoundaryStage::PredictedMoments);

    this->forEachPhysicalNode([&](auto i, auto j) {
        EXPECT_NEAR(density, this->rho(i, j), this->tol * density) << "node " << i << "," << j;
    });
}


TYPED_TEST(OutflowFaceNodes, cornerBoxesAndOtherStagesChangeNothing)
{
    auto const before = this->rho;

    for (auto const& corner : this->cornerBoxes())
        this->apply(BoundaryLocation::XLower, corner);

    auto const lo = this->domainBox.lower, up = this->domainBox.upper;
    Box<int, 2> const xLowerFace{{lo[0] - 1, lo[1] - 1}, {lo[0] - 1, up[1] + 1}};
    for (auto const stage : {ParticleBoundaryStage::Init, ParticleBoundaryStage::PredictedRefill,
                             ParticleBoundaryStage::Refill, ParticleBoundaryStage::Leavers})
        this->apply(BoundaryLocation::XLower, xLowerFace, stage);

    this->forEachPhysicalNode(
        [&](auto i, auto j) { EXPECT_EQ(before(i, j), this->rho(i, j)) << i << "," << j; });
    EXPECT_EQ(this->domain.size(), nCellsX2D * nCellsY2D * perSide * perSide);
}


TYPED_TEST(OutflowFaceNodes, oneFaceScalesOnlyItsOwnNodes)
{
    auto const before = this->rho;
    auto const lo = this->domainBox.lower, up = this->domainBox.upper;
    this->apply(BoundaryLocation::XUpper, {{up[0] + 1, lo[1] - 1}, {up[0] + 1, up[1] + 1}});

    auto const y = this->node(1, 3);
    EXPECT_NEAR(density, this->rho(this->node(0, 0, false), y), this->tol * density);
    // the x-lower face node is untouched: still half
    EXPECT_EQ(before(this->node(0, 0), y), this->rho(this->node(0, 0), y));
    // a node far from the face is untouched
    EXPECT_EQ(before(this->node(0, 4), y), this->rho(this->node(0, 4), y));
}


TEST(OutflowInsideFraction, isTheInsidePartOfTheBSplineShape)
{
    using O1 = ParticleBoundaryConditionOutflow<ParticleArray<2>, Field2D, OutflowLayout<1>>;
    using O2 = ParticleBoundaryConditionOutflow<ParticleArray<2>, Field2D, OutflowLayout<2>>;
    using O3 = ParticleBoundaryConditionOutflow<ParticleArray<2>, Field2D, OutflowLayout<3>>;

    EXPECT_EQ(0.5, O1::insideFraction(0));
    EXPECT_EQ(1.0, O1::insideFraction(1));
    EXPECT_EQ(0.5, O2::insideFraction(0));
    EXPECT_EQ(47. / 48., O2::insideFraction(1));
    EXPECT_EQ(1.0, O2::insideFraction(2));
    EXPECT_EQ(0.5, O3::insideFraction(0));
    EXPECT_EQ(23. / 24., O3::insideFraction(1));
    EXPECT_EQ(1.0, O3::insideFraction(2));
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
