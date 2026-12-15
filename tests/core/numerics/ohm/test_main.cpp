
#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "core/numerics/ohm/ohm.hpp"
#include "core/numerics/pressure_term/pressure_term.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"

#include "tests/core/data/vecfield/test_vecfield_fixtures.hpp"


#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <variant>

using namespace PHARE::core;


template<int dim, int interp>
class NDlayout
{
    NDlayout() {}

    using nDL = PHARE::core::PHARE_Types<PHARE::SimOpts{dim, interp}>::Hybrid::GridLayout_t;

public:
    static nDL create()
    {
        if constexpr (dim == 1)
        {
            return {{{0.1}}, {{50}}, {0.}};
        }
        else if constexpr (dim == 2)
        {
            return {{{0.1, 0.2}}, {{50, 40}}, {0., 0.}};
        }
        else if constexpr (dim == 3)
        {
            return {{{0.1, 0.2, 0.3}}, {{50, 40, 30}}, {0., 0., 0.}};
        }
    }
};




PHARE::initializer::PHAREDict createDict()
{
    PHARE::initializer::PHAREDict dict;

    dict["resistivity"]       = 1.0;
    dict["hyper_resistivity"] = 0.01;

    return dict;
}



template<typename TypeInfo /*= std::pair<DimConst<1>, InterpConst<1>>*/>
struct OhmTest : public ::testing::Test
{
    static constexpr auto dim    = typename TypeInfo::first_type{}();
    static constexpr auto interp = typename TypeInfo::second_type{}();

    using GridYee = PHARE::core::PHARE_Types<PHARE::SimOpts{dim, interp}>::Hybrid::GridLayout_t;
    using UsableVecFieldND = UsableVecField<dim>;
    using Grid_t           = Grid<NdArrayVector<dim>, HybridQuantity::Scalar>;
    using Ohm_t            = Ohm<GridYee>;

    GridYee layout = NDlayout<dim, interp>::create();

    // electron temperature of the isothermal pressure term, as in test_ohm.py
    static constexpr double Te = 0.09;

    Grid_t n;
    UsableVecFieldND V, B, J, Enew, pressureTerm;

    OhmInfo ohm_info;

    OhmTest()
        : n{"n", HybridQuantity::Scalar::rho, layout.allocSize(HybridQuantity::Scalar::rho)}
        , V{"V", layout, HybridQuantity::Vector::V}
        , B{"B", layout, HybridQuantity::Vector::B}
        , J{"J", layout, HybridQuantity::Vector::J}
        , Enew{"Enew", layout, HybridQuantity::Vector::E}
        , pressureTerm{"pressureTerm", layout, HybridQuantity::Vector::E}
        , ohm_info{OhmInfo::FROM(createDict())}
    {
        auto const& [Bx, By, Bz]          = B();
        auto const& [Jx, Jy, Jz]          = J();
        auto const& [Vx, Vy, Vz]          = V();
        auto const& [Exnew, Eynew, Eznew] = Enew();

        if constexpr (dim == 1)
        {
            auto gsi_p_X = this->layout.ghostStartIndex(QtyCentering::primal, Direction::X);
            auto gei_p_X = this->layout.ghostEndIndex(QtyCentering::primal, Direction::X);
            auto gsi_d_X = this->layout.ghostStartIndex(QtyCentering::dual, Direction::X);
            auto gei_d_X = this->layout.ghostEndIndex(QtyCentering::dual, Direction::X);

            for (auto ix = gsi_p_X; ix <= gei_p_X; ++ix)
            {
                auto point = this->layout.fieldNodeCoordinates(
                    n, this->layout.localToAMR(Point{ix}.as_signed()));

                n(ix)  = std::cosh(0.5 * point[0]);
                Vx(ix) = std::sinh(0.2 * point[0]);
                Vy(ix) = std::sinh(0.3 * point[0]);
                Vz(ix) = std::sinh(0.4 * point[0]);
                Bx(ix) = std::cosh(0.2 * point[0]);
                Jy(ix) = std::tanh(0.3 * point[0]);
                Jz(ix) = std::tanh(0.4 * point[0]);
            }

            for (auto ix = gsi_d_X; ix <= gei_d_X; ++ix)
            {
                auto point = this->layout.fieldNodeCoordinates(
                    Bz, this->layout.localToAMR(Point{ix}.as_signed()));

                By(ix) = std::cosh(0.3 * point[0]);
                Bz(ix) = std::cosh(0.4 * point[0]);
                Jx(ix) = std::tanh(0.2 * point[0]);
            }
        }

        if constexpr (dim == 2)
        {
            auto gsi_p_X = this->layout.ghostStartIndex(QtyCentering::primal, Direction::X);
            auto gei_p_X = this->layout.ghostEndIndex(QtyCentering::primal, Direction::X);
            auto gsi_p_Y = this->layout.ghostStartIndex(QtyCentering::primal, Direction::Y);
            auto gei_p_Y = this->layout.ghostEndIndex(QtyCentering::primal, Direction::Y);
            auto gsi_d_X = this->layout.ghostStartIndex(QtyCentering::dual, Direction::X);
            auto gei_d_X = this->layout.ghostEndIndex(QtyCentering::dual, Direction::X);
            auto gsi_d_Y = this->layout.ghostStartIndex(QtyCentering::dual, Direction::Y);
            auto gei_d_Y = this->layout.ghostEndIndex(QtyCentering::dual, Direction::Y);

            for (auto ix = gsi_p_X; ix <= gei_p_X; ++ix)
            {
                for (auto iy = gsi_p_Y; iy <= gei_p_Y; ++iy)
                {
                    auto point = this->layout.fieldNodeCoordinates(
                        n, this->layout.localToAMR(Point{ix, iy}.as_signed()));

                    n(ix, iy)  = std::cosh(0.5 * point[0]) * std::cosh(0.5 * point[1]);
                    Vx(ix, iy) = std::sinh(0.2 * point[0]) * std::sinh(0.2 * point[1]);
                    Vy(ix, iy) = std::sinh(0.3 * point[0]) * std::sinh(0.3 * point[1]);
                    Vz(ix, iy) = std::sinh(0.4 * point[0]) * std::sinh(0.4 * point[1]);
                    Jz(ix, iy) = std::tanh(0.4 * point[0]) * std::tanh(0.4 * point[1]);
                }
                for (auto iy = gsi_d_Y; iy <= gei_d_Y; ++iy)
                {
                    auto point = this->layout.fieldNodeCoordinates(
                        Bx, this->layout.localToAMR(Point{ix, iy}.as_signed()));

                    Bx(ix, iy) = std::cosh(0.2 * point[0]) * std::cosh(0.2 * point[1]);
                    Jy(ix, iy) = std::tanh(0.3 * point[0]) * std::tanh(0.3 * point[1]);
                }
            }
            for (auto ix = gsi_d_X; ix <= gei_d_X; ++ix)
            {
                for (auto iy = gsi_p_Y; iy <= gei_p_Y; ++iy)
                {
                    auto point = this->layout.fieldNodeCoordinates(
                        Jx, this->layout.localToAMR(Point{ix, iy}.as_signed()));

                    By(ix, iy) = std::cosh(0.3 * point[0]) * std::cosh(0.3 * point[1]);
                    Jx(ix, iy) = std::tanh(0.2 * point[0]) * std::tanh(0.2 * point[1]);
                }
                for (auto iy = gsi_d_Y; iy <= gei_d_Y; ++iy)
                {
                    auto point = this->layout.fieldNodeCoordinates(
                        Bz, this->layout.localToAMR(Point{ix, iy}.as_signed()));

                    Bz(ix, iy) = std::cosh(0.4 * point[0]) * std::cosh(0.4 * point[1]);
                }
            }
        }

        if constexpr (dim == 3)
        {
            auto gsi_p_X = this->layout.ghostStartIndex(QtyCentering::primal, Direction::X);
            auto gei_p_X = this->layout.ghostEndIndex(QtyCentering::primal, Direction::X);
            auto gsi_p_Y = this->layout.ghostStartIndex(QtyCentering::primal, Direction::Y);
            auto gei_p_Y = this->layout.ghostEndIndex(QtyCentering::primal, Direction::Y);
            auto gsi_p_Z = this->layout.ghostStartIndex(QtyCentering::primal, Direction::Z);
            auto gei_p_Z = this->layout.ghostEndIndex(QtyCentering::primal, Direction::Z);
            auto gsi_d_X = this->layout.ghostStartIndex(QtyCentering::dual, Direction::X);
            auto gei_d_X = this->layout.ghostEndIndex(QtyCentering::dual, Direction::X);
            auto gsi_d_Y = this->layout.ghostStartIndex(QtyCentering::dual, Direction::Y);
            auto gei_d_Y = this->layout.ghostEndIndex(QtyCentering::dual, Direction::Y);
            auto gsi_d_Z = this->layout.ghostStartIndex(QtyCentering::dual, Direction::Z);
            auto gei_d_Z = this->layout.ghostEndIndex(QtyCentering::dual, Direction::Z);

            for (auto ix = gsi_p_X; ix <= gei_p_X; ++ix)
            {
                for (auto iy = gsi_p_Y; iy <= gei_p_Y; ++iy)
                {
                    for (auto iz = gsi_p_Z; iz <= gei_p_Z; ++iz)
                    {
                        auto point = this->layout.fieldNodeCoordinates(
                            n, this->layout.localToAMR(Point{ix, iy, iz}.as_signed()));

                        n(ix, iy, iz) = std::cosh(0.5 * point[0]) * std::cosh(0.5 * point[1])
                                        * std::cosh(0.5 * point[2]);
                        Vx(ix, iy, iz) = std::sinh(0.2 * point[0]) * std::sinh(0.2 * point[1])
                                         * std::sinh(0.2 * point[2]);
                        Vy(ix, iy, iz) = std::sinh(0.3 * point[0]) * std::sinh(0.3 * point[1])
                                         * std::sinh(0.3 * point[2]);
                        Vz(ix, iy, iz) = std::sinh(0.4 * point[0]) * std::sinh(0.4 * point[1])
                                         * std::sinh(0.4 * point[2]);
                    }
                    for (auto iz = gsi_d_Z; iz <= gei_d_Z; ++iz)
                    {
                        auto point = this->layout.fieldNodeCoordinates(
                            Jz, this->layout.localToAMR(Point{ix, iy, iz}.as_signed()));

                        Jz(ix, iy, iz) = std::tanh(0.4 * point[0]) * std::tanh(0.4 * point[1])
                                         * std::tanh(0.4 * point[2]);
                    }
                }
                for (auto iy = gsi_d_Y; iy <= gei_d_Y; ++iy)
                {
                    for (auto iz = gsi_p_Z; iz <= gei_p_Z; ++iz)
                    {
                        auto point = this->layout.fieldNodeCoordinates(
                            Jy, this->layout.localToAMR(Point{ix, iy, iz}.as_signed()));

                        Jy(ix, iy, iz) = std::tanh(0.3 * point[0]) * std::tanh(0.3 * point[1])
                                         * std::tanh(0.3 * point[2]);
                    }
                    for (auto iz = gsi_d_Z; iz <= gei_d_Z; ++iz)
                    {
                        auto point = this->layout.fieldNodeCoordinates(
                            Bx, this->layout.localToAMR(Point{ix, iy, iz}.as_signed()));

                        Bx(ix, iy, iz) = std::cosh(0.2 * point[0]) * std::cosh(0.2 * point[1])
                                         * std::cosh(0.2 * point[2]);
                    }
                }
            }
            for (auto ix = gsi_d_X; ix <= gei_d_X; ++ix)
            {
                for (auto iy = gsi_p_Y; iy <= gei_p_Y; ++iy)
                {
                    for (auto iz = gsi_p_Z; iz <= gei_p_Z; ++iz)
                    {
                        auto point = this->layout.fieldNodeCoordinates(
                            Jx, this->layout.localToAMR(Point{ix, iy, iz}.as_signed()));

                        Jx(ix, iy, iz) = std::tanh(0.2 * point[0]) * std::tanh(0.2 * point[1])
                                         * std::tanh(0.2 * point[2]);
                    }
                    for (auto iz = gsi_d_Z; iz <= gei_d_Z; ++iz)
                    {
                        auto point = this->layout.fieldNodeCoordinates(
                            By, this->layout.localToAMR(Point{ix, iy, iz}.as_signed()));

                        By(ix, iy, iz) = std::cosh(0.3 * point[0]) * std::cosh(0.3 * point[1])
                                         * std::cosh(0.3 * point[2]);
                    }
                }
                for (auto iy = gsi_d_Y; iy <= gei_d_Y; ++iy)
                {
                    for (auto iz = gsi_p_Z; iz <= gei_p_Z; ++iz)
                    {
                        auto point = this->layout.fieldNodeCoordinates(
                            Bz, this->layout.localToAMR(Point{ix, iy, iz}.as_signed()));

                        Bz(ix, iy, iz) = std::cosh(0.4 * point[0]) * std::cosh(0.4 * point[1])
                                         * std::cosh(0.4 * point[2]);
                    }
                }
            }
        }
    }

    ~OhmTest() {}
};



using OhmTupleInfos
    = testing::Types<std::pair<DimConst<1>, InterpConst<1>>, std::pair<DimConst<2>, InterpConst<1>>,
                     std::pair<DimConst<3>, InterpConst<1>>>;

TYPED_TEST_SUITE(OhmTest, OhmTupleInfos);




TYPED_TEST(OhmTest, ThatOhmInfoCanBeBuiltFromDict)
{
    auto info = OhmInfo::FROM(createDict());
}


// asEnumConstant enumerates [0, Enum::count), which is what replaced the EnumTraits value table
static_assert(std::is_same_v<EnumConstantVariant_t<HyperMode>,
                             std::variant<std::integral_constant<HyperMode, HyperMode::constant>,
                                          std::integral_constant<HyperMode, HyperMode::spatial>>>);

TYPED_TEST(OhmTest, ThatAsEnumConstantLiftsEveryHyperMode)
{
    for (auto const mode : {HyperMode::constant, HyperMode::spatial})
        std::visit([&](auto const tag) { EXPECT_EQ(mode, decltype(tag)::value); },
                   asEnumConstant(mode));

    EXPECT_THROW(asEnumConstant(HyperMode::count), std::runtime_error);
}


// hyper_mode is written to the dict as the int of the HyperMode member exposed to python by
// cpp_etc (see pharein.initialize.add_enum_int), and read back as the enum
TYPED_TEST(OhmTest, ThatHyperModeIsReadFromDictAsAnEnum)
{
    EXPECT_EQ(HyperMode::constant, OhmInfo::FROM(createDict()).hyper_mode); // absent, defaulted

    auto dict          = createDict();
    dict["hyper_mode"] = static_cast<int>(HyperMode::spatial);
    EXPECT_EQ(HyperMode::spatial, OhmInfo::FROM(dict).hyper_mode);

    dict["hyper_mode"] = static_cast<int>(HyperMode::constant);
    EXPECT_EQ(HyperMode::constant, OhmInfo::FROM(dict).hyper_mode);
}



std::vector<double> read(std::string filename)
{
    std::ifstream readFile(filename);
    assert(readFile.is_open());
    std::vector<double> x;

    std::copy(std::istream_iterator<double>(readFile), std::istream_iterator<double>(),
              std::back_inserter(x));
    return x;
}



TYPED_TEST(OhmTest, ThatElectricFieldIsOkFromOhmsLaw)
{
    using Ohm_t = TestFixture::Ohm_t;

    TypeParam pair;
    auto constexpr dim    = pair.first();
    auto constexpr interp = pair.second();

    std::string prefix{"ohm"};

    auto filenameX
        = prefix + "x_yee_" + std::to_string(dim) + "D_order" + std::to_string(interp) + ".txt";
    auto filenameY
        = prefix + "y_yee_" + std::to_string(dim) + "D_order" + std::to_string(interp) + ".txt";
    auto filenameZ
        = prefix + "z_yee_" + std::to_string(dim) + "D_order" + std::to_string(interp) + ".txt";
    auto expected_ohmX = read(filenameX);
    auto expected_ohmY = read(filenameY);
    auto expected_ohmZ = read(filenameZ);

    auto const layout = NDlayout<dim, interp>::create();

    // the reference values (test_ohm.py) use the isothermal pressure term, so build it the same way
    IsothermalPressureTerm<typename TestFixture::GridYee>{TestFixture::Te}(layout, this->n,
                                                                           this->pressureTerm);
    Ohm_t{this->ohm_info, layout}(this->n, this->V, this->pressureTerm, this->B, this->J,
                                  this->Enew);


    auto const& [Exnew, Eynew, Eznew] = this->Enew();

    if constexpr (dim == 1)
    {
        auto psi_X = this->layout.physicalStartIndex(Exnew, Direction::X);
        auto pei_X = this->layout.physicalEndIndex(Exnew, Direction::X);

        for (auto ix = psi_X; ix <= pei_X; ++ix)
        {
            EXPECT_THAT(Exnew(ix), ::testing::DoubleNear((expected_ohmX[ix]), 1e-12));
        }

        psi_X = this->layout.physicalStartIndex(Eynew, Direction::X);
        pei_X = this->layout.physicalEndIndex(Eynew, Direction::X);

        for (auto ix = psi_X; ix <= pei_X; ++ix)
        {
            EXPECT_THAT(Eynew(ix), ::testing::DoubleNear((expected_ohmY[ix]), 1e-12));
        }

        psi_X = this->layout.physicalStartIndex(Eznew, Direction::X);
        pei_X = this->layout.physicalEndIndex(Eznew, Direction::X);

        for (auto ix = psi_X; ix <= pei_X; ++ix)
        {
            EXPECT_THAT(Eznew(ix), ::testing::DoubleNear((expected_ohmZ[ix]), 1e-12));
        }
    }

    if constexpr (dim == 2)
    {
        auto psi_X = this->layout.physicalStartIndex(Exnew, Direction::X);
        auto pei_X = this->layout.physicalEndIndex(Exnew, Direction::X);
        auto psi_Y = this->layout.physicalStartIndex(Exnew, Direction::Y);
        auto pei_Y = this->layout.physicalEndIndex(Exnew, Direction::Y);

        for (auto ix = psi_X; ix <= pei_X; ++ix)
        {
            for (auto iy = psi_Y; iy <= pei_Y; ++iy)
            {
                auto nPts_  = this->layout.allocSize(HybridQuantity::Scalar::Ex);
                auto index_ = ix * nPts_[1] + iy;
                EXPECT_THAT(Exnew(ix, iy), ::testing::DoubleNear((expected_ohmX[index_]), 1e-12));
            }
        }

        psi_X = this->layout.physicalStartIndex(Eynew, Direction::X);
        pei_X = this->layout.physicalEndIndex(Eynew, Direction::X);
        psi_Y = this->layout.physicalStartIndex(Eynew, Direction::Y);
        pei_Y = this->layout.physicalEndIndex(Eynew, Direction::Y);

        for (auto ix = psi_X; ix <= pei_X; ++ix)
        {
            for (auto iy = psi_Y; iy <= pei_Y; ++iy)
            {
                auto nPts_  = this->layout.allocSize(HybridQuantity::Scalar::Ey);
                auto index_ = ix * nPts_[1] + iy;
                EXPECT_THAT(Eynew(ix, iy), ::testing::DoubleNear((expected_ohmY[index_]), 1e-12));
            }
        }

        psi_X = this->layout.physicalStartIndex(Eznew, Direction::X);
        pei_X = this->layout.physicalEndIndex(Eznew, Direction::X);
        psi_Y = this->layout.physicalStartIndex(Eznew, Direction::Y);
        pei_Y = this->layout.physicalEndIndex(Eznew, Direction::Y);

        for (auto ix = psi_X; ix <= pei_X; ++ix)
        {
            for (auto iy = psi_Y; iy <= pei_Y; ++iy)
            {
                auto nPts_  = this->layout.allocSize(HybridQuantity::Scalar::Ez);
                auto index_ = ix * nPts_[1] + iy;
                EXPECT_THAT(Eznew(ix, iy), ::testing::DoubleNear((expected_ohmZ[index_]), 1e-12));
            }
        }
    }

    if constexpr (dim == 3)
    {
        auto psi_X = this->layout.physicalStartIndex(Exnew, Direction::X);
        auto pei_X = this->layout.physicalEndIndex(Exnew, Direction::X);
        auto psi_Y = this->layout.physicalStartIndex(Exnew, Direction::Y);
        auto pei_Y = this->layout.physicalEndIndex(Exnew, Direction::Y);
        auto psi_Z = this->layout.physicalStartIndex(Exnew, Direction::Z);
        auto pei_Z = this->layout.physicalEndIndex(Exnew, Direction::Z);

        for (auto ix = psi_X; ix <= pei_X; ++ix)
        {
            for (auto iy = psi_Y; iy <= pei_Y; ++iy)
            {
                for (auto iz = psi_Z; iz <= pei_Z; ++iz)
                {
                    auto nPts_  = this->layout.allocSize(HybridQuantity::Scalar::Ex);
                    auto index_ = ix * nPts_[1] * nPts_[2] + iy * nPts_[2] + iz;
                    EXPECT_THAT(Exnew(ix, iy, iz),
                                ::testing::DoubleNear((expected_ohmX[index_]), 1e-10));
                }
            }
        }

        psi_X = this->layout.physicalStartIndex(Eynew, Direction::X);
        pei_X = this->layout.physicalEndIndex(Eynew, Direction::X);
        psi_Y = this->layout.physicalStartIndex(Eynew, Direction::Y);
        pei_Y = this->layout.physicalEndIndex(Eynew, Direction::Y);
        psi_Z = this->layout.physicalStartIndex(Eynew, Direction::Z);
        pei_Z = this->layout.physicalEndIndex(Eynew, Direction::Z);

        for (auto ix = psi_X; ix <= pei_X; ++ix)
        {
            for (auto iy = psi_Y; iy <= pei_Y; ++iy)
            {
                for (auto iz = psi_Z; iz <= pei_Z; ++iz)
                {
                    auto nPts_  = this->layout.allocSize(HybridQuantity::Scalar::Ey);
                    auto index_ = ix * nPts_[1] * nPts_[2] + iy * nPts_[2] + iz;
                    EXPECT_THAT(Eynew(ix, iy, iz),
                                ::testing::DoubleNear((expected_ohmY[index_]), 1e-10));
                }
            }
        }

        psi_X = this->layout.physicalStartIndex(Eznew, Direction::X);
        pei_X = this->layout.physicalEndIndex(Eznew, Direction::X);
        psi_Y = this->layout.physicalStartIndex(Eznew, Direction::Y);
        pei_Y = this->layout.physicalEndIndex(Eznew, Direction::Y);
        psi_Z = this->layout.physicalStartIndex(Eznew, Direction::Z);
        pei_Z = this->layout.physicalEndIndex(Eznew, Direction::Z);

        for (auto ix = psi_X; ix <= pei_X; ++ix)
        {
            for (auto iy = psi_Y; iy <= pei_Y; ++iy)
            {
                for (auto iz = psi_Z; iz <= pei_Z; ++iz)
                {
                    auto nPts_  = this->layout.allocSize(HybridQuantity::Scalar::Ez);
                    auto index_ = ix * nPts_[1] * nPts_[2] + iy * nPts_[2] + iz;
                    EXPECT_THAT(Eznew(ix, iy, iz),
                                ::testing::DoubleNear((expected_ohmZ[index_]), 1e-10));
                }
            }
        }
    }
}


// Ohm adds the pressure term it is given, whatever the closure that computed it: with
// V = B = J = 0 and no resistivity, E is the pressure term, value for value
TYPED_TEST(OhmTest, ThatElectricFieldIsThePressureTermWhenNothingElseActs)
{
    using Ohm_t = TestFixture::Ohm_t;

    auto& layout    = this->layout;
    auto const zero = [&](auto& field) {
        layout.evalOnGhostBox(field, [&](auto const&... ijk) { field(ijk...) = 0.; });
    };
    for (auto* vecfield : {&this->V, &this->B, &this->J})
        for (auto const component : {Component::X, Component::Y, Component::Z})
            zero((*vecfield)(component));

    auto k = 0;
    for (auto const c : {Component::X, Component::Y, Component::Z})
    {
        auto& term = this->pressureTerm(c);
        layout.evalOnBox(term, [&](auto const&... ijk) {
            auto const hash = std::sin(12.9898 * ++k) * 43758.5453;
            term(ijk...)    = hash - std::floor(hash) - 0.5;
        });
    }

    auto const dict = [] {
        PHARE::initializer::PHAREDict dict;
        dict["resistivity"]       = 0.0;
        dict["hyper_resistivity"] = 0.0;
        return dict;
    }();
    Ohm_t{OhmInfo::FROM(dict), layout}(this->n, this->V, this->pressureTerm, this->B, this->J,
                                       this->Enew);

    for (auto const c : {Component::X, Component::Y, Component::Z})
    {
        auto& Ec   = this->Enew(c);
        auto& term = this->pressureTerm(c);
        layout.evalOnBox(Ec, [&](auto const&... ijk) { EXPECT_EQ(Ec(ijk...), term(ijk...)); });
    }
}

// ---------------------------------------------------------------- damping layer near a face
//
// The layouts span x in [0, 5] (50 cells of 0.1). Layer on the x-upper face: L = 1 (10 cells).

namespace
{
PHARE::initializer::PHAREDict layerDict(double eta, double nu, double etaMax, double nuMax,
                                        bool withLayer = true)
{
    PHARE::initializer::PHAREDict dict;
    dict["resistivity"]       = eta;
    dict["hyper_resistivity"] = nu;
    if (withLayer)
    {
        auto& layers             = dict["damping_layers"];
        layers["count"]          = std::size_t{1};
        layers["0"]["direction"] = 0;
        layers["0"]["lower"]     = false;
        layers["0"]["face"]      = 5.0;
        layers["0"]["thickness"] = 1.0;
        layers["0"]["eta_max"]   = etaMax;
        layers["0"]["nu_max"]    = nuMax;
    }
    return dict;
}

double expectedRamp(double x) // x-upper face at 5, L = 1
{
    double const d = 5.0 - x;
    if (d >= 1.0)
        return 0.;
    double const r = d <= 0. ? 1. : 1. - d;
    return r * r;
}
} // namespace


TEST(DampingLayer, rampIsQuadraticFromTheInnerEdgeToTheFace)
{
    DampingLayer const upper{0, false, 5.0, 1.0, 1.0, 0.0};
    EXPECT_DOUBLE_EQ(0.0, upper.ramp(3.0));  // far inside
    EXPECT_DOUBLE_EQ(0.0, upper.ramp(4.0));  // inner edge
    EXPECT_DOUBLE_EQ(0.25, upper.ramp(4.5)); // half way: (1/2)^2
    EXPECT_DOUBLE_EQ(1.0, upper.ramp(5.0));  // face
    EXPECT_DOUBLE_EQ(1.0, upper.ramp(5.1));  // beyond the face (ghost)

    DampingLayer const lower{1, true, 0.0, 2.0, 0.0, 1.0};
    EXPECT_DOUBLE_EQ(1.0, lower.ramp(0.0));
    EXPECT_DOUBLE_EQ(0.5625, lower.ramp(0.5)); // (1 - 0.25)^2
    EXPECT_DOUBLE_EQ(0.0, lower.ramp(2.0));
}


TYPED_TEST(OhmTest, ThatOhmInfoReadsTheDampingLayers)
{
    auto const info = OhmInfo::FROM(layerDict(0., 0., 0.3, 0.7));
    ASSERT_EQ(1u, info.layers.size());
    auto const& l = info.layers[0];
    EXPECT_EQ(0u, l.direction);
    EXPECT_FALSE(l.lower);
    EXPECT_EQ(5.0, l.face);
    EXPECT_EQ(1.0, l.thickness);
    EXPECT_EQ(0.3, l.eta_max);
    EXPECT_EQ(0.7, l.nu_max);
    // a layer alone makes Ohm resistive / hyper-resistive
    EXPECT_TRUE(info.isResistive);
    EXPECT_TRUE(info.isHyperResistive);
    EXPECT_FALSE(OhmInfo::FROM(layerDict(0., 0., 0., 0., false)).hasLayers());
}


// V = B = 0, no pressure term, J = (0, 0, 1): E_z = η(x) J_z at every E_z point
TYPED_TEST(OhmTest, ThatTheLayerAddsEtaJNearTheFace)
{
    using Ohm_t    = TestFixture::Ohm_t;
    auto& layout   = this->layout;
    auto const set = [&](auto& f, double v) {
        layout.evalOnGhostBox(f, [&](auto const&... i) { f(i...) = v; });
    };
    for (auto* vf : {&this->V, &this->B, &this->J, &this->pressureTerm})
        for (auto const c : {Component::X, Component::Y, Component::Z})
            set((*vf)(c), 0.);
    set(this->J(Component::Z), 1.);

    double const eta = 0.01, etaMax = 0.4;
    Ohm_t{OhmInfo::FROM(layerDict(eta, 0., etaMax, 0.)),
          layout}(this->n, this->V, this->pressureTerm, this->B, this->J, this->Enew);

    auto& Ez        = this->Enew(Component::Z);
    std::size_t hit = 0;
    layout.evalOnBox(Ez, [&](auto const&... ijk) {
        auto const x
            = layout.fieldNodeCoordinates(Ez, layout.localToAMR(Point{ijk...}.as_signed()))[0];
        EXPECT_NEAR(eta + etaMax * expectedRamp(x), Ez(ijk...), 1e-14) << "x = " << x;
        hit += expectedRamp(x) > 0.;
    });
    EXPECT_GT(hit, 0u); // some E_z points are in the layer
}


// V = B = 0, no pressure term, J_z = x^2 (its discrete laplacian is exactly 2), η = 0:
// E_z = -ν(x) 2 at every E_z point (constant hyper mode)
TYPED_TEST(OhmTest, ThatTheLayerAddsNuLaplacianJNearTheFace)
{
    using Ohm_t  = TestFixture::Ohm_t;
    auto& layout = this->layout;
    for (auto* vf : {&this->V, &this->B, &this->J, &this->pressureTerm})
        for (auto const c : {Component::X, Component::Y, Component::Z})
        {
            auto& f = (*vf)(c);
            layout.evalOnGhostBox(f, [&](auto const&... i) { f(i...) = 0.; });
        }
    auto& Jz = this->J(Component::Z);
    layout.evalOnGhostBox(Jz, [&](auto const&... i) {
        auto const x
            = layout.fieldNodeCoordinates(Jz, layout.localToAMR(Point{i...}.as_signed()))[0];
        Jz(i...) = x * x;
    });

    double const nu = 0.001, nuMax = 0.05;
    Ohm_t{OhmInfo::FROM(layerDict(0., nu, 0., nuMax)), layout}(this->n, this->V, this->pressureTerm,
                                                               this->B, this->J, this->Enew);

    auto& Ez = this->Enew(Component::Z);
    layout.evalOnBox(Ez, [&](auto const&... ijk) {
        auto const x
            = layout.fieldNodeCoordinates(Ez, layout.localToAMR(Point{ijk...}.as_signed()))[0];
        EXPECT_NEAR(-(nu + nuMax * expectedRamp(x)) * 2., Ez(ijk...), 1e-9) << "x = " << x;
    });
}


// a layer with nothing to add gives E bit for bit as no layer: the position path changes nothing
TYPED_TEST(OhmTest, ThatAZeroLayerGivesTheSameEAsNoLayer)
{
    using Ohm_t  = TestFixture::Ohm_t;
    auto& layout = this->layout;
    UsableVecField<TestFixture::dim> Eref{"Eref", layout, HybridQuantity::Vector::E};

    Ohm_t{OhmInfo::FROM(layerDict(1.0, 0.01, 0., 0., false)),
          layout}(this->n, this->V, this->pressureTerm, this->B, this->J, Eref);
    Ohm_t{OhmInfo::FROM(layerDict(1.0, 0.01, 0., 0.)), layout}(this->n, this->V, this->pressureTerm,
                                                               this->B, this->J, this->Enew);

    for (auto const c : {Component::X, Component::Y, Component::Z})
    {
        auto& E = this->Enew(c);
        auto& R = Eref(c);
        layout.evalOnBox(E, [&](auto const&... ijk) { EXPECT_EQ(R(ijk...), E(ijk...)); });
    }
}


TEST(DampingLayer, reachesOnlyWhatOverlapsIt)
{
    DampingLayer const upper{0, false, 5.0, 1.0, 1.0, 0.0}; // (4, 5]
    EXPECT_TRUE(upper.reaches(3.0, 4.5));
    EXPECT_TRUE(upper.reaches(4.9, 6.0));
    EXPECT_FALSE(upper.reaches(0.0, 4.0)); // ends at the inner edge
    EXPECT_FALSE(upper.reaches(5.1, 7.0)); // beyond the face

    DampingLayer const lower{1, true, 0.0, 2.0, 0.0, 1.0}; // [0, 2)
    EXPECT_TRUE(lower.reaches(-1.0, 0.0));
    EXPECT_TRUE(lower.reaches(1.9, 3.0));
    EXPECT_FALSE(lower.reaches(2.0, 3.0));
}


TEST(DampingLayer, aBadLayerIsRefused)
{
    auto layer = [](int direction, double thickness) {
        PHARE::initializer::PHAREDict d;
        d["direction"] = direction;
        d["lower"]     = true;
        d["face"]      = 0.0;
        d["thickness"] = thickness;
        d["eta_max"]   = 0.1;
        d["nu_max"]    = 0.0;
        return d;
    };
    EXPECT_NO_THROW(DampingLayer::FROM(layer(1, 1.0)));
    EXPECT_THROW(DampingLayer::FROM(layer(3, 1.0)), std::runtime_error);
    EXPECT_THROW(DampingLayer::FROM(layer(-1, 1.0)), std::runtime_error);
    EXPECT_THROW(DampingLayer::FROM(layer(0, 0.0)), std::runtime_error);
}


// Ohm is built per patch: it keeps only the layers that reach its patch, so a patch far from
// every face takes the constant path. A layer along a direction the simulation does not have
// is refused.
TYPED_TEST(OhmTest, ThatOhmKeepsOnlyTheLayersThatReachItsPatch)
{
    using Ohm_t = TestFixture::Ohm_t;
    auto dict   = layerDict(0., 0., 0.4, 0.); // x-upper face at 5, L = 1: on this patch [0, 5]
    EXPECT_TRUE(Ohm_t(OhmInfo::FROM(dict), this->layout).hasLayers());

    dict["damping_layers"]["0"]["face"] = 20.0; // a face far from the patch
    Ohm_t const far{OhmInfo::FROM(dict), this->layout};
    EXPECT_FALSE(far.hasLayers());
    EXPECT_FALSE(far.isResistive); // η = 0 here, the layer is elsewhere

    if constexpr (TestFixture::dim < 3)
    {
        dict["damping_layers"]["0"]["direction"] = static_cast<int>(TestFixture::dim);
        EXPECT_THROW(Ohm_t(OhmInfo::FROM(dict), this->layout), std::runtime_error);
    }
}


// differential drift D = eta G: Ohm with G gives the E of Ohm without G plus eta G at each E
// point. G is linear in space, so its projection on the E points is exact. Without
// resistivity there is no D.
TYPED_TEST(OhmTest, ThatDriftTermAddsEtaG)
{
    using Ohm_t           = TestFixture::Ohm_t;
    constexpr auto dim    = TestFixture::dim;
    auto& layout          = this->layout;
    auto const components = {Component::X, Component::Y, Component::Z};
    auto const at         = [&](auto const& field, auto const&... ijk) {
        return layout.fieldNodeCoordinates(field, layout.localToAMR(Point{ijk...}.as_signed()));
    };
    auto const Gof = [](Component const c, auto const& x) {
        auto v = 0.3 + 0.1 * static_cast<double>(c);
        for (std::size_t d = 0; d < dim; ++d)
            v += 0.05 * static_cast<double>(d + 1 + static_cast<std::size_t>(c)) * x[d];
        return v;
    };

    UsableVecField<dim> G{"G", layout, HybridQuantity::Vector::V};
    UsableVecField<dim> Eref{"Eref", layout, HybridQuantity::Vector::E};
    for (auto const c : components)
        layout.evalOnGhostBox(G(c),
                              [&](auto const&... ijk) { G(c)(ijk...) = Gof(c, at(G(c), ijk...)); });

    Ohm_t{this->ohm_info, layout}(this->n, this->V, this->pressureTerm, this->B, this->J, Eref);
    Ohm_t{this->ohm_info, layout}(this->n, this->V, this->pressureTerm, this->B, this->J, &G,
                                  this->Enew);

    auto const eta = this->ohm_info.eta;
    ASSERT_GT(eta, 0.);
    for (auto const c : components)
    {
        auto& Ec = this->Enew(c);
        layout.evalOnBox(Ec, [&](auto const&... ijk) {
            auto const expected = Eref(c)(ijk...) + eta * Gof(c, at(Ec, ijk...));
            EXPECT_NEAR(Ec(ijk...), expected, 1e-10 * (1. + std::abs(expected)));
        });
    }

    auto const ideal = [] {
        PHARE::initializer::PHAREDict dict;
        dict["resistivity"]       = 0.0;
        dict["hyper_resistivity"] = 0.01;
        return OhmInfo::FROM(dict);
    }();
    Ohm_t{ideal, layout}(this->n, this->V, this->pressureTerm, this->B, this->J, Eref);
    Ohm_t{ideal, layout}(this->n, this->V, this->pressureTerm, this->B, this->J, &G, this->Enew);
    for (auto const c : components)
        layout.evalOnBox(this->Enew(c), [&](auto const&... ijk) {
            EXPECT_EQ(this->Enew(c)(ijk...), Eref(c)(ijk...));
        });
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);

    return RUN_ALL_TESTS();
}
