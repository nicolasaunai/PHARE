// Two patches that share a face must hold the same bits on its nodes. With FMA instructions this
// takes more than the same inputs: gcc chooses which products of a sum it fuses, and may choose
// otherwise in the vectorized loop, in its remainder, and in the loop of a patch no damping layer
// reaches (fixed_fma.hpp). Hence its own instruction set (CMakeLists.txt), and patches of many sizes.
#include "tests/core/numerics/ohm/noisy_patch.hpp"

#include "gtest/gtest.h"

#include <string>
#include <vector>

using namespace PHARE::core;
using namespace PHARE::core::test;


template<typename DimAndOrder>
struct OhmSharedNodesTest : public ::testing::Test
{
    static constexpr std::size_t dim    = typename DimAndOrder::first_type{}();
    static constexpr std::size_t interp = typename DimAndOrder::second_type{}();
    static constexpr int nbrCells       = 30;
    static constexpr int nbrPatches     = 40;

    using Patch = NoisyPatch<dim, interp>;

    Patch large{{Point{ConstArray<int, dim>(0)}, Point{ConstArray<int, dim>(nbrCells - 1)}}};
    std::vector<Box<int, dim>> const patches = drawPatches();

    // on the lower x face: it reaches some of the patches only
    std::vector<DampingLayer> const layer{{0, true, 0., 1.5, 0.4, 0.02}};
    std::optional<Planet<dim>> const planet = Planet<dim>{
        Point<double, dim>{ConstArray<double, dim>(3.7)}, 1.8, PlanetInterior{0.9, 5.}};

    static std::vector<Box<int, dim>> drawPatches()
    {
        std::mt19937_64 generator{1611};
        std::vector<Box<int, dim>> boxes;
        for (int i = 0; i < nbrPatches; ++i)
        {
            Box<int, dim> cells;
            for (std::size_t iDir = 0; iDir < dim; ++iDir)
            {
                auto const size   = std::uniform_int_distribution{5, 17}(generator);
                cells.lower[iDir] = std::uniform_int_distribution{0, nbrCells - size}(generator);
                cells.upper[iDir] = cells.lower[iDir] + size - 1;
            }
            boxes.push_back(cells);
        }
        return boxes;
    }

    // each patch holds the bits of the large one, so two of them hold the same on their shared
    // nodes
    void expectSameBitsOnEveryPatch(OhmInfo const& info)
    {
        for (auto const& hallDensity : {densityFloor, hallLimiter})
        {
            large.computeE(info, hallDensity, planet);
            for (auto const& cells : patches)
            {
                Patch patch{cells, large};
                patch.computeE(info, hallDensity, planet);
                for (std::size_t c = 0; c < 3; ++c)
                    EXPECT_EQ(nbrOtherValues(patch, c), 0u) << patch.E[c].name() << " on " << cells;
            }
        }
    }

    std::size_t nbrOtherValues(Patch const& patch, std::size_t const c) const
    {
        std::size_t nbr = 0;
        for_each_point(patch.layout.domainBoxFor(patch.E[c]), [&](auto const& node) {
            auto const nodeOfLarge = large.layout.AMRToLocal(patch.layout.localToAMR(node));
            nbr += patch.E[c](node) != large.E[c](nodeOfLarge);
        });
        return nbr;
    }
};

using DimsAndOrders
    = testing::Types<std::pair<DimConst<2>, InterpConst<1>>, std::pair<DimConst<2>, InterpConst<2>>,
                     std::pair<DimConst<3>, InterpConst<1>>,
                     std::pair<DimConst<3>, InterpConst<2>>>;
TYPED_TEST_SUITE(OhmSharedNodesTest, DimsAndOrders, );


TYPED_TEST(OhmSharedNodesTest, holdTheSameBitsWithoutResistiveTerm)
{
    this->expectSameBitsOnEveryPatch({0., 0., HyperMode::constant});
}

TYPED_TEST(OhmSharedNodesTest, holdTheSameBitsWithResistivity)
{
    this->expectSameBitsOnEveryPatch({0.3, 0., HyperMode::constant});
    this->expectSameBitsOnEveryPatch({0.3, 0., HyperMode::constant, this->layer});
}

TYPED_TEST(OhmSharedNodesTest, holdTheSameBitsWithHyperResistivity)
{
    for (auto const mode : {HyperMode::constant, HyperMode::spatial})
        for (auto const eta : {0., 0.3})
        {
            this->expectSameBitsOnEveryPatch({eta, 0.013, mode});
            this->expectSameBitsOnEveryPatch({eta, 0.013, mode, this->layer});
        }
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
