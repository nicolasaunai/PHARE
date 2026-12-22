#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "core/data/electrons/hall_limiter.hpp"
#include "core/numerics/faraday/faraday.hpp"
#include "core/numerics/ion_friction/ion_friction.hpp"
#include "core/numerics/ohm/ohm.hpp"
#include "core/numerics/ohm/planet_ohm.hpp"
#include "core/numerics/pressure_term/pressure_term.hpp"

#include "tests/core/data/vecfield/test_vecfield_fixtures.hpp"

#include "gtest/gtest.h"

#include <cmath>
#include <map>
#include <optional>

using namespace PHARE::core;


// a patch cut by a planet, noise in every field. The mesh size is a power of 2: some E points are
// exactly on the two surfaces
template<typename Dim>
struct PlanetOhmTest : public ::testing::Test
{
    static constexpr std::size_t dim = Dim{}();

    using GridLayout_t = PHARE_Types<PHARE::SimOpts{dim, 1}>::Hybrid::GridLayout_t;
    using Grid_t       = Grid<NdArrayVector<dim>, HybridQuantity::Scalar>;
    using VecField_t   = UsableVecField<dim>;
    using View_t       = VecField_t::Super;
    using Hall_t       = LimitedHallTerm<View_t, GridLayout_t>;
    using Index_t      = std::array<std::uint32_t, dim>;

    static constexpr double dx                = 0.25;
    static constexpr double center            = 2.;
    static constexpr double radius            = 1.25;
    static constexpr double coreRadius        = 0.5;
    static constexpr double mantleResistivity = 7.;
    static constexpr double Te                = 0.3;

    GridLayout_t const layout{ConstArray<double, dim>(dx), ConstArray<std::uint32_t, dim>(16),
                              ConstArray<double, dim>(0.)};

    Grid_t n{"n", HybridQuantity::Scalar::rho, layout.allocSize(HybridQuantity::Scalar::rho)};
    VecField_t Ve{"Ve", layout, HybridQuantity::Vector::V};
    VecField_t B{"B", layout, HybridQuantity::Vector::B};
    VecField_t J{"J", layout, HybridQuantity::Vector::J};
    VecField_t pressureTerm{"pressureTerm", layout, HybridQuantity::Vector::E};
    VecField_t E{"E", layout, HybridQuantity::Vector::E};

    VecField_t hallOnNodes{"hallOnNodes", layout, HybridQuantity::Vector::V};
    Hall_t hall{/*C=*/0.1, ElectronDensityFloor{0.05}};

    enum class Region { outside, mantle, core };

    PlanetOhmTest()
    {
        hallOnNodes.set_on(hall.getRunTimeResourcesViewList()[0]);
        for (auto* field : {&Ve, &B, &J})
            for (auto& component : *field)
                addNoise(component);
        setDensity([](auto const&) { return 1.; });
    }

    static Planet<dim> planet(std::optional<double> const core, double const eta)
    {
        return {Point<double, dim>{ConstArray<double, dim>(center)}, radius,
                PlanetInterior{core, eta}};
    }

    double noise()
    {
        auto const hash = std::sin(12.9898 * ++nbrDraws_) * 43758.5453;
        return hash - std::floor(hash) - 0.5;
    }

    void addNoise(auto& field)
    {
        layout.evalOnGhostBox(field, [&](auto const&... ijk) { field(ijk...) += noise(); });
    }

    // mean(distance to the centre) with noise, no ion where the mean is 0
    void setDensity(auto const& mean)
    {
        layout.evalOnGhostBox(n, [&](auto const&... ijk) {
            auto const meanHere = mean(distance(n, {ijk...}));
            n(ijk...)           = meanHere > 0. ? meanHere + noise() : 0.;
        });
        IsothermalPressureTerm<GridLayout_t>{Te}(layout, n, pressureTerm.super());
    }

    double distance(auto const& field, Index_t const& index) const
    {
        auto const centering = GridLayout_t::centering(field.physicalQuantity());
        auto squared         = 0.;
        for (std::size_t d = 0; d < dim; ++d)
        {
            auto const cells = static_cast<double>(index[d])
                               - GridLayout_t::options.field_ghost_width
                               + (centering[d] == QtyCentering::dual ? 0.5 : 0.);
            squared += (cells * dx - center) * (cells * dx - center);
        }
        return std::sqrt(squared);
    }

    Region regionOf(auto const& field, Index_t const& index) const
    {
        auto const r = distance(field, index);
        return r <= coreRadius ? Region::core : r <= radius ? Region::mantle : Region::outside;
    }

    // as OhmLevelTransformer
    void computeE(std::optional<Planet<dim>> const& body)
    {
        PlanetOhm const planetOhm{body, layout};
        hall.compute(layout, *n, J.super(), B.super());

        VecField_t VeOut{"VeOut", layout, HybridQuantity::Vector::V}; // as Electrons::stopWhere
        VeOut.copyData(Ve.super());
        auto const isStopped = [&](auto const&... node) {
            return planetOhm.feedsElectricFieldInside(E.super(), node...);
        };
        layout.evalOnBox(VeOut[0], [&](auto const&... node) {
            if (isStopped(node...))
                for (auto& component : VeOut)
                    component(node...) = 0.;
        });
        hall.removeWhere(layout, isStopped);

        Ohm<GridLayout_t>{OhmInfo{0.3, 0.01, HyperMode::constant}, layout}(
            n, VeOut.super(), pressureTerm.super(), B.super(), J.super(), E.super());
        hall.addTo(E.super(), layout);
        planetOhm(pressureTerm.super(), J.super(), E.super());
    }

    // fn(iComponent, index, ijk...) on the domain points of E
    void forEachEPoint(auto const& fn) const
    {
        for (std::size_t c = 0; c < 3; ++c)
            layout.evalOnBox(E[c], [&](auto const&... ijk) { fn(c, Index_t{ijk...}, ijk...); });
    }

    // largest |curl E| on the domain
    double largestCurl()
    {
        VecField_t noB{"noB", layout, HybridQuantity::Vector::B};
        VecField_t minusCurlE{"minusCurlE", layout, HybridQuantity::Vector::B};
        Faraday<GridLayout_t>{layout}(noB.super(), E.super(), minusCurlE.super(), 1.);
        auto largest = 0.;
        for (auto const& component : minusCurlE)
            layout.evalOnBox(component, [&](auto const&... ijk) {
                largest = std::max(largest, std::abs(component(ijk...)));
            });
        return largest;
    }

private:
    int nbrDraws_ = 0;
};

using Dimensions = ::testing::Types<DimConst<2>, DimConst<3>>;
TYPED_TEST_SUITE(PlanetOhmTest, Dimensions, );


TYPED_TEST(PlanetOhmTest, isTheMantleFrictionAndThePressureTermInsideAndOhmsLawOutside)
{
    using Region = TestFixture::Region;

    this->computeE(std::nullopt);
    auto withoutPlanet
        = UsableVecField<TestFixture::dim>{"E", this->layout, HybridQuantity::Vector::E};
    withoutPlanet.copyData(this->E.super());
    this->computeE(this->planet(this->coreRadius, this->mantleResistivity));

    std::map<Region, std::size_t> nbrPoints;
    std::size_t nbrChangedOutside = 0;
    this->forEachEPoint([&](auto const c, auto const& index, auto const&... ijk) {
        auto const E      = this->E[c](ijk...);
        auto const region = this->regionOf(this->E[c], index);
        ++nbrPoints[region];
        if (region == Region::core)
            EXPECT_EQ(E, 0.);
        else if (region == Region::mantle)
            EXPECT_DOUBLE_EQ(E, this->pressureTerm[c](ijk...)
                                    + this->mantleResistivity * this->J[c](ijk...));
        else if (this->distance(this->E[c], index) > this->radius + this->dx)
            EXPECT_EQ(E, withoutPlanet[c](ijk...));
        else
            nbrChangedOutside += E != withoutPlanet[c](ijk...);
    });

    EXPECT_GT(nbrPoints[Region::core], 5u);
    EXPECT_GT(nbrPoints[Region::mantle], 50u);
    EXPECT_GT(nbrPoints[Region::outside], 500u);
    EXPECT_GT(nbrChangedOutside, 0u); // the -Ve x B of the first layer
}


// the ions next to the surface feel the pressure term of the points inside, no friction
TYPED_TEST(PlanetOhmTest, givesTheIonsAFieldWithoutFrictionInside)
{
    using Region = TestFixture::Region;

    std::optional const planet{this->planet(this->coreRadius, this->mantleResistivity)};
    this->computeE(planet);

    PlanetOhm const planetOhm{planet, this->layout};
    auto const etaAt = [&](auto const& Ec, auto const&... ijk) {
        return planetOhm.isInPlanet(Ec, ijk...) ? planetOhm.resistivityAt(Ec, ijk...) : 0.;
    };
    auto pushE = UsableVecField<TestFixture::dim>{"Es", this->layout, HybridQuantity::Vector::E};
    IonFriction<typename TestFixture::GridLayout_t, decltype(etaAt)>{this->layout, etaAt}.minusEtaJ(
        this->J.super(), this->E.super(), pushE.super());

    this->forEachEPoint([&](auto const c, auto const& index, auto const&... ijk) {
        auto const region = this->regionOf(this->E[c], index);
        if (region == Region::core)
            EXPECT_EQ(pushE[c](ijk...), 0.);
        else if (region == Region::mantle)
            EXPECT_NEAR(pushE[c](ijk...), this->pressureTerm[c](ijk...), 1e-14);
        else
            EXPECT_EQ(pushE[c](ijk...), this->E[c](ijk...));
    });
}


// B is 0 near the faces of the patch, so that every E point of a node with a Hall term is summed
TYPED_TEST(PlanetOhmTest, takesNoEnergyFromTheHallTermAtTheSurface)
{
    for (auto& component : this->B)
        this->layout.evalOnGhostBox(component, [&](auto const&... ijk) {
            if (this->distance(component, {ijk...}) > this->radius + 0.4)
                component(ijk...) = 0.;
        });

    std::fill(this->n.begin(), this->n.end(), 1.); // no pressure term
    IsothermalPressureTerm<typename TestFixture::GridLayout_t>{0.}(this->layout, this->n,
                                                                   this->pressureTerm.super());
    PlanetOhm const planetOhm{std::optional{this->planet(this->radius, 0.)}, this->layout};
    this->hall.compute(this->layout, *this->n, this->J.super(), this->B.super());
    this->hall.removeWhere(this->layout, [&](auto const&... node) {
        return planetOhm.feedsElectricFieldInside(this->E.super(), node...);
    });
    this->hall.addTo(this->E.super(), this->layout);

    double power = 0., scale = 0.;
    this->forEachEPoint([&](auto const c, auto const& index, auto const&... ijk) {
        auto const JE = this->J[c](ijk...) * this->E[c](ijk...);
        power += JE;
        scale += std::abs(JE);
        if (this->distance(this->E[c], index) <= this->radius)
        {
            EXPECT_EQ(this->E[c](ijk...), 0.);
        }
    });
    EXPECT_GT(scale, 1.);
    EXPECT_NEAR(power, 0., 1e-13 * scale);
}


// B1 cannot grow from the noise of the density at the edge of the empty planet
TYPED_TEST(PlanetOhmTest, keepsThePressureTermCurlFree)
{
    this->setDensity([&](double const r) { return r > this->radius ? 1. : 0.; });
    for (auto* field : {&this->Ve, &this->B, &this->J})
        for (auto& component : *field)
            std::fill(component.begin(), component.end(), 0.);

    auto largestE = 0.;
    // the core starts where the pressure term is already 0
    for (auto const& core : {std::optional<double>{}, std::optional{this->coreRadius}})
    {
        this->computeE(this->planet(core, this->mantleResistivity));
        for (auto const& component : this->E)
            largestE = std::max(largestE, *std::max_element(component.begin(), component.end()));
        EXPECT_GT(largestE, 1.);
        EXPECT_LT(this->largestCurl(), 1e-13 * largestE / this->dx);
    }
}


TYPED_TEST(PlanetOhmTest, actsOnNoPatchWithoutInteriorOrOutOfReach)
{
    using GridLayout_t           = TestFixture::GridLayout_t;
    constexpr auto dim           = TestFixture::dim;
    auto const& center           = Point<double, dim>{ConstArray<double, dim>(this->center)};
    std::optional const absorber = Planet<dim>{center, this->radius};
    std::optional const farAway
        = Planet<dim>{Point<double, dim>{ConstArray<double, dim>(9.)}, 2., PlanetInterior{1., 1.}};

    EXPECT_FALSE(PlanetOhm<GridLayout_t>(std::nullopt, this->layout).actsOnPatch());
    EXPECT_FALSE(PlanetOhm<GridLayout_t>(absorber, this->layout).actsOnPatch());
    EXPECT_FALSE(PlanetOhm<GridLayout_t>(farAway, this->layout).actsOnPatch());
    EXPECT_TRUE(PlanetOhm<GridLayout_t>(this->planet(1., 1.), this->layout).actsOnPatch());
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
