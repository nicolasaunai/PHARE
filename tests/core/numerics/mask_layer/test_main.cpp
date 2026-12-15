// Mask layer of a hybrid inflow face: B_t <- B0_t + F (B_t - B0_t) near the face, normal B
// untouched (core/numerics/mask_layer/mask_layer.hpp).

#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "core/numerics/mask_layer/mask_layer.hpp"

#include "tests/core/data/vecfield/test_vecfield_fixtures.hpp"
#include "tests/core/data/ion_population/test_ion_population_fixtures.hpp"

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

template<std::size_t dim = 1>
MaskLayer<dim> lowerX(double strength = 0.01)
{
    return {0, true, 0.0, 1.0, strength, uniformProfiles<dim>(B0)}; // face x = 0, 10 cells thick
}

template<std::size_t dim = 1>
MaskLayer<dim> upperX(double strength = 0.01)
{
    return {0, false, 5.0, 1.0, strength, uniformProfiles<dim>(B0)}; // face x = 5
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
                auto const x
                    = layout.fieldNodeCoordinates(Bc, layout.localToAMR(Point{ijk...}.as_signed()));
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
    MaskLayers<1>{{lowerX(0.04)}}(f.layout, f.B);
    f.expectMasked([&](auto const& x) { return lowerX(0.04).factor(x[0]); });
}


TEST(MaskLayer, upperFaceIsTheMirror1D)
{
    Fixture<1> f;
    MaskLayers<1>{{upperX(0.04)}}(f.layout, f.B);
    f.expectMasked([&](auto const& x) { return upperX(0.04).factor(x[0]); });
}


TEST(MaskLayer, bothFacesMultiplyTheirFactors2D)
{
    Fixture<2> f;
    MaskLayers<2>{{lowerX<2>(0.3), upperX<2>(0.5)}}(f.layout, f.B);
    f.expectMasked(
        [&](auto const& x) { return lowerX<2>(0.3).factor(x[0]) * upperX<2>(0.5).factor(x[0]); });
}


TEST(MaskLayer, theWindIsLeftAlone)
{
    // B = B0 everywhere: nothing to mask, B is unchanged bit for bit
    Fixture<2> f;
    for (auto const c : {Component::X, Component::Y, Component::Z})
    {
        auto& Bc = f.B(c);
        f.layout.evalOnGhostBox(
            Bc, [&](auto const&... ijk) { Bc(ijk...) = B0[static_cast<std::size_t>(c)]; });
    }
    MaskLayers<2>{{lowerX<2>(1.0)}}(f.layout, f.B);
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
    MaskLayer<2> const lowerY{1, true, 0.0, 2.0, 0.1, uniformProfiles<2>(B0)};
    MaskLayers<2>{{lowerY}}(f.layout, f.B);
    f.expectMasked([&](auto const& x) { return lowerY.factor(x[1]); }, /*normal=*/1);
}


TEST(MaskLayer, repeatedStepsFadeTheWaveAtTheFace)
{
    // after N steps B1 at a node is (F)^N times its first value: the packet fades
    Fixture<1> f;
    MaskLayers<1> const masks{{lowerX(0.01)}};
    for (int i = 0; i < 300; ++i)
        masks(f.layout, f.B);
    f.expectMasked([&](auto const& x) { return std::pow(lowerX(0.01).factor(x[0]), 300); });
}


TEST(MaskLayer, twoHalfStepsMaskLikeOneFullStep)
{
    // a level-1 step is half a level-0 step: F^(1/2) twice must equal F once
    Fixture<1> f;
    MaskLayers<1> masks{{lowerX(0.04)}};
    masks.timeStep = 0.01;
    EXPECT_DOUBLE_EQ(0.5, masks.steps(0.005));
    masks(f.layout, f.B, masks.steps(0.005));
    masks(f.layout, f.B, masks.steps(0.005));
    f.expectMasked([&](auto const& x) { return lowerX(0.04).factor(x[0]); });
}


TEST(MaskLayer, aPatchFarFromTheLayerIsUntouched)
{
    // a patch at AMR cells [100, 149] (x in [10, 15]): the layer [0, 1) does not reach it
    Layout_t<1> layout{{{0.1}}, {{50}}, {10.}, Box<int, 1>{{100}, {149}}};
    UsableVecField<1> B{"B", layout, HybridQuantity::Vector::B};
    auto& By = B(Component::Y);
    layout.evalOnGhostBox(By, [&](auto const&... ijk) { By(ijk...) = 7.0; });
    MaskLayers<1>{{lowerX(1.0)}}(layout, B);
    layout.evalOnGhostBox(By, [&](auto const&... ijk) { EXPECT_EQ(7.0, By(ijk...)); });
}


TEST(MaskLayer, aLayerAlongADirectionTheRunDoesNotHaveIsRefused)
{
    Fixture<1> f;
    MaskLayer<1> const alongY{1, true, 0.0, 1.0, 0.1, uniformProfiles<1>(B0)};
    EXPECT_THROW((MaskLayers<1>{{alongY}}(f.layout, f.B)), std::runtime_error);
}


TEST(MaskLayer, readFromTheDict)
{
    PHARE::initializer::PHAREDict algo;
    EXPECT_TRUE(MaskLayers<1>::FROM(algo).empty());

    algo["mask_layers"]["count"] = std::size_t{1};
    auto& l                      = algo["mask_layers"]["0"];
    l["direction"]               = 0;
    l["lower"]                   = false;
    l["face"]                    = 5.0;
    l["thickness"]               = 1.0;
    l["strength"]                = 0.02;
    l["B0"]["x"]                 = 1.0;
    l["B0"]["y"]                 = 0.2;
    l["B0"]["z"]                 = -0.3;
    auto const masks             = MaskLayers<1>::FROM(algo);
    ASSERT_EQ(1u, masks.layers.size());
    auto const& m = masks.layers[0];
    EXPECT_EQ(0u, m.direction);
    EXPECT_FALSE(m.lower);
    EXPECT_EQ(5.0, m.face);
    EXPECT_EQ(1.0, m.thickness);
    EXPECT_EQ(0.02, m.strength);
    EXPECT_EQ(B0, uniformValues(m.B0));
    EXPECT_EQ(1.0, masks.steps(0.3)); // no time_step: F once per call
    algo["mask_layers"]["time_step"] = 0.01;
    EXPECT_DOUBLE_EQ(0.5, MaskLayers<1>::FROM(algo).steps(0.005));

    l["strength"] = 0.0;
    EXPECT_THROW(MaskLayers<1>::FROM(algo), std::runtime_error);
    l["strength"] = 1.5;
    EXPECT_THROW(MaskLayers<1>::FROM(algo), std::runtime_error);
    l["strength"]  = 0.02;
    l["thickness"] = 0.0;
    EXPECT_THROW(MaskLayers<1>::FROM(algo), std::runtime_error);
}



// ---- the ion mask: v <- v - (1 - F)(V - V0), w <- w (n0 + F (n - n0)) / n ----
namespace
{
using Ions1D = UsableIons_t<ParticleArray<1>, 1>;

// uniform moments n = 2, V = (1, 0.3, 0) for every population; wind n0 = 1, V0 = (0.5, 0, 0)
constexpr double nIons = 2.0;
constexpr std::array<double, 3> Vions{1.0, 0.3, 0.0};
constexpr std::array<double, 3> V0wind{0.5, 0.0, 0.0};

void uniformMoments(Layout_t<1> const& layout, Ions1D& ions, double const n = nIons,
                    std::array<double, 3> const& V = Vions)
{
    for (auto& pop : ions)
    {
        layout.evalOnGhostBox(pop.particleDensity(),
                              [&](auto const&... ijk) { pop.particleDensity()(ijk...) = n; });
        for (auto const c : {Component::X, Component::Y, Component::Z})
        {
            auto& Fc = pop.flux()(c);
            layout.evalOnGhostBox(
                Fc, [&](auto const&... ijk) { Fc(ijk...) = n * V[static_cast<std::size_t>(c)]; });
        }
    }
}

// particles at x = 0.05, 0.55 (in the layer, 1 thick) and 2.05 (beyond it)
void threeParticles(Ions1D& ions)
{
    for (auto& pop : ions)
        for (int const cell : {0, 5, 20})
            pop.domainParticles().push_back(Particle<1>{0.5, {cell}, {0.5}, {1.2, 0.1, -0.2}});
}

MaskLayer<1> lowerXWithWind(std::string const& population)
{
    auto layer = lowerX(0.01);
    layer.winds.push_back({population, FaceProfile<1>{1.0}, uniformProfiles<1>(V0wind)});
    return layer;
}
} // namespace


TEST(MaskLayer, theIonsOfTheWindPopulationAreMaskedInTheLayerOnly)
{
    auto const layout = makeLayout<1>();
    Ions1D ions{layout, "protons"};
    uniformMoments(layout, ions);
    threeParticles(ions);
    MaskLayers<1> const masks{{lowerXWithWind("protons")}};
    EXPECT_TRUE(masks.masksIons());
    masks.maskIons(layout, ions);

    auto const& layer = masks.layers[0];
    for (auto const& pop : ions)
        for (auto const& p : pop.domainParticles())
        {
            double const x = (p.iCell[0] + p.delta[0]) * 0.1;
            double const F = layer.factor(x);
            std::array<double, 3> const v0{1.2, 0.1, -0.2};
            for (std::size_t c = 0; c < 3; ++c)
                EXPECT_NEAR(v0[c] - (1. - F) * (Vions[c] - V0wind[c]), p.v[c], 1e-14) << x;
            EXPECT_NEAR(0.5 * (1. + F * (nIons - 1.)) / nIons, p.weight, 1e-14) << x;
            if (x > 1.)
            {
                EXPECT_EQ(1.0, F);
                EXPECT_EQ(0.5, p.weight);
            }
            else
                EXPECT_LT(F, 1.0);
        }
}

TEST(MaskLayer, theIonMaskLeavesTheWindAlone)
{
    // n = n0 and V = V0: nothing to damp, the particles are unchanged (thermal spread kept)
    auto const layout = makeLayout<1>();
    Ions1D ions{layout, "protons"};
    uniformMoments(layout, ions, 1.0, V0wind);
    threeParticles(ions);
    MaskLayers<1>{{lowerXWithWind("protons")}}.maskIons(layout, ions);
    for (auto const& pop : ions)
        for (auto const& p : pop.domainParticles())
        {
            EXPECT_NEAR(0.5, p.weight, 1e-15);
            EXPECT_NEAR(1.2, p.v[0], 1e-15);
            EXPECT_NEAR(0.1, p.v[1], 1e-15);
            EXPECT_NEAR(-0.2, p.v[2], 1e-15);
        }
}

TEST(MaskLayer, onlyTheWindPopulationsAreMasked)
{
    // a population the face does not inject ("alpha") is left alone (one population per
    // UsableIons: its population vector is not safe with several)
    auto const layout = makeLayout<1>();
    Ions1D ions{layout, "alpha"};
    uniformMoments(layout, ions);
    threeParticles(ions);
    MaskLayers<1> const masks{{lowerXWithWind("protons")}};
    masks.maskIons(layout, ions);
    for (auto const& pop : ions)
        for (auto const& p : pop.domainParticles())
        {
            EXPECT_EQ(0.5, p.weight);
            EXPECT_EQ(1.2, p.v[0]);
        }
}

TEST(MaskLayer, aLayerWithoutWindLeavesTheIonsAlone)
{
    auto const layout = makeLayout<1>();
    Ions1D ions{layout, "protons"};
    uniformMoments(layout, ions);
    threeParticles(ions);
    MaskLayers<1> const masks{{lowerX(0.01)}};
    EXPECT_FALSE(masks.masksIons());
    masks.maskIons(layout, ions);
    for (auto const& pop : ions)
        for (auto const& p : pop.domainParticles())
            EXPECT_EQ(0.5, p.weight);
}

int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}


// ---- B0 and the wind given as functions f(x, t): read at the masked point and time ----
namespace
{
// f(x, t) = a + b x + c t, as pyphare gives a user function: one value per point
template<int a10, int b10, int c10>
std::shared_ptr<Span<double>> linear(Span<double const> const& x, double const t)
{
    std::vector<double> values(x.size());
    for (std::size_t i = 0; i < x.size(); ++i)
        values[i] = 0.1 * (a10 + b10 * x[i] + c10 * t);
    return std::make_shared<VectorSpan<double>>(std::move(values));
}
} // namespace

TEST(MaskLayer, aFunctionB0IsReadAtEachMaskedNodeAtTheGivenTime)
{
    Fixture<1> f;
    auto layer        = lowerX(0.04);
    layer.B0[1]       = FaceProfile<1>::fromUserFunction(linear<2, 5, 10>); // 0.2 + 0.5 x + t
    double const time = 0.7;
    MaskLayers<1>{{layer}}(f.layout, f.B, 1., time);

    auto const& By  = f.B(Component::Y);
    auto const& Ref = f.Bref(Component::Y);
    f.layout.evalOnBox(By, [&](auto const&... ijk) {
        auto const x
            = f.layout.fieldNodeCoordinates(By, f.layout.localToAMR(Point{ijk...}.as_signed()));
        double const b0       = 0.2 + 0.5 * x[0] + time;
        double const F        = layer.factor(x[0]);
        double const expected = F < 1. ? b0 + F * (Ref(ijk...) - b0) : Ref(ijk...);
        EXPECT_NEAR(expected, By(ijk...), 1e-14) << "x " << x[0];
    });
}

TEST(MaskLayer, aFunctionWindIsReadAtEachMaskedParticleAtTheGivenTime)
{
    auto const layout = makeLayout<1>();
    Ions1D ions{layout, "protons"};
    uniformMoments(layout, ions);
    threeParticles(ions);
    auto layer = lowerX(0.01);
    // n0 = 1 + 0.1 t, V0x = 0.5 + 0.1 x
    layer.winds.push_back({"protons", FaceProfile<1>::fromUserFunction(linear<10, 0, 1>),
                           std::array{FaceProfile<1>::fromUserFunction(linear<5, 1, 0>),
                                      FaceProfile<1>{0.}, FaceProfile<1>{0.}}});
    double const time = 2.0;
    MaskLayers<1>{{layer}}.maskIons(layout, ions, 1., time);

    for (auto const& pop : ions)
        for (auto const& p : pop.domainParticles())
        {
            double const x  = (p.iCell[0] + p.delta[0]) * 0.1;
            double const F  = layer.factor(x);
            double const n0 = 1. + 0.1 * time;
            std::array<double, 3> const V0{0.5 + 0.1 * x, 0., 0.};
            std::array<double, 3> const v0{1.2, 0.1, -0.2};
            for (std::size_t c = 0; c < 3; ++c)
                EXPECT_NEAR(v0[c] - (1. - F) * (Vions[c] - V0[c]), p.v[c], 1e-14) << x;
            EXPECT_NEAR(0.5 * (n0 + F * (nIons - n0)) / nIons, p.weight, 1e-14) << x;
        }
}

TEST(MaskLayer, functionsAreReadFromTheDict)
{
    PHARE::initializer::PHAREDict algo;
    algo["mask_layers"]["count"] = std::size_t{1};
    auto& l                      = algo["mask_layers"]["0"];
    l["direction"]               = 0;
    l["lower"]                   = true;
    l["face"]                    = 0.0;
    l["thickness"]               = 1.0;
    l["strength"]                = 0.02;
    l["B0"]["x"]                 = 1.0;
    l["B0"]["y"]                 = PHARE::initializer::SpaceTimeFunction<1>{linear<2, 5, 10>};
    l["B0"]["z"]                 = -0.3;
    auto const masks             = MaskLayers<1>::FROM(algo);
    auto const& B0f              = masks.layers[0].B0;
    EXPECT_TRUE(B0f[0].isUniform());
    EXPECT_FALSE(B0f[1].isUniform());
    FaceProfile<1>::points_type const at{std::vector<double>{0.4}};
    EXPECT_NEAR(0.2 + 0.5 * 0.4 + 1.5, B0f[1].at(at, 1.5)[0], 1e-14);
}
