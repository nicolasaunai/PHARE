#include "tests/core/numerics/ohm/noisy_patch.hpp"

#include "core/numerics/ohm/ideal_term.hpp"
#include "core/utilities/fixed_fma.hpp"

#include "gtest/gtest.h"

using namespace PHARE::core;
using namespace PHARE::core::test;


// E_x = -P_{Bz->Ex}(Bz Ve_y) + P_{By->Ex}(By Ve_z) and cyclic, each product made again at each E
// point: what IdealTerm has to give, to the last bit
template<std::size_t dim>
struct DirectIdealTerm
{
    using Patch        = NoisyPatch<dim>;
    using GridLayout_t = Patch::GridLayout_t;
    using Scalar       = HybridQuantity::Scalar;
    using Index        = MeshIndex<dim>;

    static constexpr auto Bs = HybridQuantity::B();
    static constexpr auto Es = HybridQuantity::E();

    Patch const& patch;
    HallDensity const& hallDensity;
    std::optional<Planet<dim>> const& planet;

    template<std::size_t eAxis>
    double on(Index const& eNode) const
    {
        constexpr auto next = (eAxis + 1) % 3, afterNext = (eAxis + 2) % 3;
        return -BtimesVeOnE<afterNext, next, eAxis>(eNode)
               + BtimesVeOnE<next, afterNext, eAxis>(eNode);
    }

    template<std::size_t bAxis, std::size_t velocityAxis, std::size_t eAxis>
    double BtimesVeOnE(Index const& eNode) const
    {
        auto const BtimesVe = [&](Index const& bNode) {
            return isAveragedByThePlanet<bAxis>(bNode)
                       ? 0.
                       : patch.B[bAxis](bNode) / commonDensity<bAxis>(bNode)
                             * electronFlux<bAxis, velocityAxis>(bNode);
        };
        return GridLayout_t::template project<Bs[bAxis], Es[eAxis]>(BtimesVe, eNode);
    }

    template<std::size_t bAxis>
    double nHall(Index const& bNode) const
    {
        auto const onB = [&]<std::size_t axis>() {
            return GridLayout_t::template project<Bs[axis], Bs[bAxis]>(patch.B[axis], bNode);
        };
        auto const normOfB = [&] {
            auto const Bx = onB.template operator()<0>();
            auto const By = onB.template operator()<1>();
            auto const Bz = onB.template operator()<2>();
            return std::sqrt(addProduct(addProduct(Bx * Bx, By, By), Bz, Bz));
        };
        return hallDensity(density<bAxis>(bNode), normOfB);
    }

    template<std::size_t bAxis>
    double density(Index const& bNode) const
    {
        return GridLayout_t::template project<Scalar::rho, Bs[bAxis]>(patch.n, bNode);
    }

    // n, or nHall where there is no ion
    template<std::size_t bAxis>
    double commonDensity(Index const& bNode) const
    {
        auto const n = density<bAxis>(bNode);
        return n == 0. ? nHall<bAxis>(bNode) : n;
    }

    template<std::size_t bAxis, std::size_t velocityAxis>
    double electronFlux(Index const& bNode) const
    {
        auto const hallFraction = commonDensity<bAxis>(bNode) / nHall<bAxis>(bNode);
        auto const flux         = [&](Index const& eNode) {
            return addProduct(patch.Ji[velocityAxis](eNode), -hallFraction,
                                      patch.J[velocityAxis](eNode));
        };
        return GridLayout_t::template project<Es[velocityAxis], Bs[bAxis]>(flux, bNode);
    }

    // Bz is in the middle of a face with Ex on its two sides along y, and Ey along x
    template<std::size_t bAxis>
    bool isAveragedByThePlanet(Index const& bNode) const
    {
        constexpr auto next = (bAxis + 1) % 3, afterNext = (bAxis + 2) % 3;
        return hasEpointInPlanet(next, bNode, afterNext)
               or hasEpointInPlanet(afterNext, bNode, next);
    }

    bool hasEpointInPlanet(std::size_t eAxis, Index eNode, std::size_t sideAxis) const
    {
        auto const inPlanet = [&] {
            return planet
                   and planet->contains(patch.layout.fieldNodeCoordinates(
                       patch.E[eAxis], patch.layout.localToAMR(eNode.template as<int>())));
        };
        if (inPlanet())
            return true;
        if (sideAxis >= dim)
            return false;
        ++eNode[sideAxis];
        return inPlanet();
    }
};


template<typename Dim>
struct IdealTermTest : public ::testing::Test
{
    static constexpr std::size_t dim = Dim{}();
    static constexpr int nbrCells    = dim == 3 ? 12 : 24;

    NoisyPatch<dim> patch{
        {Point{ConstArray<int, dim>(0)}, Point{ConstArray<int, dim>(nbrCells - 1)}}};

    void expectSameAsTheDirectFormula(HallDensity const& hallDensity,
                                      std::optional<Planet<dim>> const& planet = std::nullopt)
    {
        IdealTerm<typename NoisyPatch<dim>::GridLayout_t> const idealTerm{
            patch.layout,    hallDensity,      PlanetOhm{planet, patch.layout},
            patch.n,         patch.Ji.super(), patch.B.super(),
            patch.J.super(), patch.E.super()};
        DirectIdealTerm<dim> const direct{patch, hallDensity, planet};

        for_N<3>([&](auto axis) {
            constexpr auto eAxis = axis();
            for_each_point(patch.layout.domainBoxFor(patch.E[eAxis]), [&](auto const& node) {
                auto const eNode = node.template as<std::size_t>();
                EXPECT_EQ(idealTerm.template on<static_cast<Component>(eAxis)>(eNode),
                          direct.template on<eAxis>(eNode))
                    << patch.E[eAxis].name() << " at " << node;
            });
        });
    }
};

using Dimensions = testing::Types<DimConst<1>, DimConst<2>, DimConst<3>>;
TYPED_TEST_SUITE(IdealTermTest, Dimensions, );


TYPED_TEST(IdealTermTest, isTheDirectFormulaToTheLastBit)
{
    this->expectSameAsTheDirectFormula(densityFloor);
}

TYPED_TEST(IdealTermTest, isTheDirectFormulaToTheLastBitWithTheHallLimiter)
{
    this->expectSameAsTheDirectFormula(hallLimiter);
}

TYPED_TEST(IdealTermTest, isTheDirectFormulaToTheLastBitAroundAPlanet)
{
    static constexpr auto dim = TestFixture::dim;
    Planet<dim> const planet{Point<double, dim>{ConstArray<double, dim>(1.4)}, 0.9,
                             PlanetInterior{0.4, 5.}};
    this->expectSameAsTheDirectFormula(hallLimiter, planet);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
