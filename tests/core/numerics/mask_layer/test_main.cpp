// Mask layer of a hybrid inflow face: B_t <- B0_t + F (B_t - B0_t) near the face, normal B
// untouched (core/numerics/mask_layer/mask_layer.hpp).

#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "core/numerics/mask_layer/mask_layer.hpp"

#include "tests/core/data/vecfield/test_vecfield_fixtures.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cmath>
#include <stdexcept>

using namespace PHARE::core;

namespace
{
template<std::size_t dim>
using Layout_t = PHARE::core::PHARE_Types<PHARE::SimOpts{dim, 1}>::Hybrid::GridLayout_t;

// 1D: dx 0.1, 50 cells, [0, 5]; 2D: dx 0.1 x 0.2, 50 x 40 cells, [0, 5] x [0, 8]
template<std::size_t dim>
Layout_t<dim> makeLayout()
{
    if constexpr (dim == 1)
        return {{{0.1}}, {{50}}, {0.}};
    else
        return {{{0.1, 0.2}}, {{50, 40}}, {0., 0.}};
}

constexpr std::array<double, 3> B0{1.0, 0.2, -0.3};

MaskLayer lowerX(double strength = 0.01)
{
    return {0, true, 0.0, 1.0, strength, B0}; // face x = 0, 10 cells thick
}

MaskLayer upperX(double strength = 0.01)
{
    return {0, false, 5.0, 1.0, strength, B0}; // face x = 5
}

// B1 of component c at x: a wave plus a constant, never 0 in the box
double b1(std::size_t c, double x)
{
    return 0.1 * (1. + static_cast<double>(c)) + 0.05 * std::sin(3. * x);
}

template<std::size_t dim>
struct Fixture
{
    Layout_t<dim> layout = makeLayout<dim>();
    UsableVecField<dim> B{"B", layout, HybridQuantity::Vector::B};
    UsableVecField<dim> Bref{"Bref", layout, HybridQuantity::Vector::B};

    Fixture()
    {
        for (auto const c : {Component::X, Component::Y, Component::Z})
        {
            auto const ic = static_cast<std::size_t>(c);
            for (auto* f : {&B, &Bref})
            {
                auto& Bc = (*f)(c);
                layout.evalOnGhostBox(Bc, [&](auto const&... ijk) {
                    auto const x = layout.fieldNodeCoordinates(
                        Bc, layout.localToAMR(Point{ijk...}.as_signed()));
                    Bc(ijk...) = B0[ic] + b1(ic, x[0]);
                });
            }
        }
    }

    // checks every domain node of every component against the expected factor F(x)
    template<typename FactorOf>
    void expectMasked(FactorOf&& factorOf, std::size_t normal = 0)
    {
        for (auto const c : {Component::X, Component::Y, Component::Z})
        {
            auto const ic = static_cast<std::size_t>(c);
            auto& Bc      = B(c);
            auto& Rc      = Bref(c);
            layout.evalOnBox(Bc, [&](auto const&... ijk) {
                auto const x = layout.fieldNodeCoordinates(
                    Bc, layout.localToAMR(Point{ijk...}.as_signed()));
                auto const F        = ic == normal ? 1.0 : factorOf(x);
                auto const expected = B0[ic] + F * (Rc(ijk...) - B0[ic]);
                EXPECT_NEAR(expected, Bc(ijk...), 1e-14) << "component " << ic << " x " << x[0];
            });
        }
    }
};
} // namespace


TEST(MaskLayer, factorIsOneBeyondTheInnerEdgeAndOneMinusStrengthAtTheFace)
{
    auto const lo = lowerX(0.01);
    EXPECT_DOUBLE_EQ(0.99, lo.factor(0.0));
    EXPECT_DOUBLE_EQ(0.99, lo.factor(-0.3)); // beyond the face: the face value
    EXPECT_DOUBLE_EQ(1.0 - 0.01 * 0.25, lo.factor(0.5));
    EXPECT_DOUBLE_EQ(1.0, lo.factor(1.0));
    EXPECT_DOUBLE_EQ(1.0, lo.factor(3.0));

    auto const up = upperX(0.01);
    EXPECT_DOUBLE_EQ(0.99, up.factor(5.0));
    EXPECT_DOUBLE_EQ(1.0 - 0.01 * 0.25, up.factor(4.5));
    EXPECT_DOUBLE_EQ(1.0, up.factor(4.0));

    // the ramp starts flat at the inner edge (little reflection there)
    auto const h = 1e-4;
    EXPECT_NEAR(1.0, lo.factor(1.0 - h), 1e-9);
}


TEST(MaskLayer, masksTangentialB1OnlyInTheLayer1D)
{
    Fixture<1> f;
    MaskLayers{{lowerX(0.04)}}(f.layout, f.B);
    f.expectMasked([&](auto const& x) { return lowerX(0.04).factor(x[0]); });
}


TEST(MaskLayer, upperFaceIsTheMirror1D)
{
    Fixture<1> f;
    MaskLayers{{upperX(0.04)}}(f.layout, f.B);
    f.expectMasked([&](auto const& x) { return upperX(0.04).factor(x[0]); });
}


TEST(MaskLayer, bothFacesMultiplyTheirFactors2D)
{
    Fixture<2> f;
    MaskLayers{{lowerX(0.3), upperX(0.5)}}(f.layout, f.B);
    f.expectMasked(
        [&](auto const& x) { return lowerX(0.3).factor(x[0]) * upperX(0.5).factor(x[0]); });
}


TEST(MaskLayer, theWindIsLeftAlone)
{
    // B = B0 everywhere: nothing to mask, B is unchanged bit for bit
    Fixture<2> f;
    for (auto const c : {Component::X, Component::Y, Component::Z})
    {
        auto& Bc = f.B(c);
        f.layout.evalOnGhostBox(Bc, [&](auto const&... ijk) {
            Bc(ijk...) = B0[static_cast<std::size_t>(c)];
        });
    }
    MaskLayers{{lowerX(1.0)}}(f.layout, f.B);
    for (auto const c : {Component::X, Component::Y, Component::Z})
    {
        auto& Bc = f.B(c);
        f.layout.evalOnGhostBox(Bc, [&](auto const&... ijk) {
            EXPECT_EQ(B0[static_cast<std::size_t>(c)], Bc(ijk...));
        });
    }
}


TEST(MaskLayer, aLayerAlongYMasksXAndZ2D)
{
    Fixture<2> f;
    MaskLayer const lowerY{1, true, 0.0, 2.0, 0.1, B0};
    MaskLayers{{lowerY}}(f.layout, f.B);
    f.expectMasked([&](auto const& x) { return lowerY.factor(x[1]); }, /*normal=*/1);
}


TEST(MaskLayer, repeatedStepsFadeTheWaveAtTheFace)
{
    // after N steps B1 at a node is (F)^N times its first value: the packet fades
    Fixture<1> f;
    MaskLayers const masks{{lowerX(0.01)}};
    for (int i = 0; i < 300; ++i)
        masks(f.layout, f.B);
    f.expectMasked([&](auto const& x) { return std::pow(lowerX(0.01).factor(x[0]), 300); });
}


TEST(MaskLayer, aPatchFarFromTheLayerIsUntouched)
{
    // a patch at AMR cells [100, 149] (x in [10, 15]): the layer [0, 1) does not reach it
    Layout_t<1> layout{{{0.1}}, {{50}}, {10.}, Box<int, 1>{{100}, {149}}};
    UsableVecField<1> B{"B", layout, HybridQuantity::Vector::B};
    auto& By = B(Component::Y);
    layout.evalOnGhostBox(By, [&](auto const&... ijk) { By(ijk...) = 7.0; });
    MaskLayers{{lowerX(1.0)}}(layout, B);
    layout.evalOnGhostBox(By, [&](auto const&... ijk) { EXPECT_EQ(7.0, By(ijk...)); });
}


TEST(MaskLayer, aLayerAlongADirectionTheRunDoesNotHaveIsRefused)
{
    Fixture<1> f;
    MaskLayer const alongY{1, true, 0.0, 1.0, 0.1, B0};
    EXPECT_THROW((MaskLayers{{alongY}}(f.layout, f.B)), std::runtime_error);
}


TEST(MaskLayer, readFromTheDict)
{
    PHARE::initializer::PHAREDict algo;
    EXPECT_TRUE(MaskLayers::FROM(algo).empty());

    algo["mask_layers"]["count"]          = std::size_t{1};
    auto& l                               = algo["mask_layers"]["0"];
    l["direction"]                        = 0;
    l["lower"]                            = false;
    l["face"]                             = 5.0;
    l["thickness"]                        = 1.0;
    l["strength"]                         = 0.02;
    l["B0"]["x"]                          = 1.0;
    l["B0"]["y"]                          = 0.2;
    l["B0"]["z"]                          = -0.3;
    auto const masks                      = MaskLayers::FROM(algo);
    ASSERT_EQ(1u, masks.layers.size());
    auto const& m = masks.layers[0];
    EXPECT_EQ(0u, m.direction);
    EXPECT_FALSE(m.lower);
    EXPECT_EQ(5.0, m.face);
    EXPECT_EQ(1.0, m.thickness);
    EXPECT_EQ(0.02, m.strength);
    EXPECT_EQ(B0, m.B0);

    l["strength"] = 0.0;
    EXPECT_THROW(MaskLayers::FROM(algo), std::runtime_error);
    l["strength"] = 1.5;
    EXPECT_THROW(MaskLayers::FROM(algo), std::runtime_error);
    l["strength"]  = 0.02;
    l["thickness"] = 0.0;
    EXPECT_THROW(MaskLayers::FROM(algo), std::runtime_error);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
