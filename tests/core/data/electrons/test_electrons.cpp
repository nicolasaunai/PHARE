

#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "initializer/data_provider.hpp"

#include "core/models/quantities/hybrid_quantities.hpp"
#include "core/data/grid/grid.hpp"
#include "core/data/ions/ions.hpp"
#include "core/data/vecfield/vecfield.hpp"
#include "core/data/electrons/electrons.hpp"
#include "core/data/electromag/electromag.hpp"
#include "core/numerics/ohm/ohm.hpp"
#include "core/data/tensorfield/tensorfield.hpp"
#include "core/data/ions/ion_population/ion_population.hpp"

#include "gtest/gtest.h"

#include "tests/initializer/init_functions.hpp"
#include "tests/core/data/vecfield/test_vecfield_fixtures.hpp"
#include "tests/core/data/tensorfield/test_tensorfield_fixtures.hpp"


#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <string_view>

using namespace PHARE::core;

double const Te           = 0.12;
double const densityFloor = 0.1; // not the default: it must come from the dict



template<int dim>
void setPopulation(PHARE::initializer::PHAREDict& dict, std::string const& popKey,
                   std::string const& name, double const mass, double const charge)
{
    using InitFunctionT = PHARE::initializer::InitFunction<dim>;

    auto density = makeSharedPtr<dim>();
    auto vx      = makeSharedPtr<dim>();
    auto vy      = makeSharedPtr<dim>();
    auto vz      = makeSharedPtr<dim>();
    auto vthx    = makeSharedPtr<dim>();
    auto vthy    = makeSharedPtr<dim>();
    auto vthz    = makeSharedPtr<dim>();

    auto& pop                           = dict["ions"][popKey];
    pop["name"]                         = name;
    pop["mass"]                         = mass;
    pop["particle_initializer"]["name"] = std::string{"maxwellian"};

    pop["particle_initializer"]["density"]            = static_cast<InitFunctionT>(density);
    pop["particle_initializer"]["bulk_velocity_x"]    = static_cast<InitFunctionT>(vx);
    pop["particle_initializer"]["bulk_velocity_y"]    = static_cast<InitFunctionT>(vy);
    pop["particle_initializer"]["bulk_velocity_z"]    = static_cast<InitFunctionT>(vz);
    pop["particle_initializer"]["thermal_velocity_x"] = static_cast<InitFunctionT>(vthx);
    pop["particle_initializer"]["thermal_velocity_y"] = static_cast<InitFunctionT>(vthy);
    pop["particle_initializer"]["thermal_velocity_z"] = static_cast<InitFunctionT>(vthz);

    pop["particle_initializer"]["nbr_part_per_cell"] = int{100};
    pop["particle_initializer"]["charge"]            = charge;
    pop["particle_initializer"]["basis"]             = std::string{"cartesian"};
}


template<int dim>
PHARE::initializer::PHAREDict createDict(double const hallLimiter = 0.)
{
    using InitFunctionT = PHARE::initializer::InitFunction<dim>;

    auto bx = makeSharedPtr<dim>();
    auto by = makeSharedPtr<dim>();
    auto bz = makeSharedPtr<dim>();
    auto ex = makeSharedPtr<dim>();
    auto ey = makeSharedPtr<dim>();
    auto ez = makeSharedPtr<dim>();


    PHARE::initializer::PHAREDict dict;
    dict["ions"]["nbrPopulations"] = std::size_t{1};
    setPopulation<dim>(dict, "pop0", "protons", /*mass=*/1., /*charge=*/-1.);

    dict["electromag"]["name"]             = std::string{"EM"};
    dict["electromag"]["electric"]["name"] = std::string{"E"};
    dict["electromag"]["magnetic"]["name"] = std::string{"B"};

    dict["electromag"]["electric"]["initializer"]["x_component"] = static_cast<InitFunctionT>(ex);
    dict["electromag"]["electric"]["initializer"]["y_component"] = static_cast<InitFunctionT>(ey);
    dict["electromag"]["electric"]["initializer"]["z_component"] = static_cast<InitFunctionT>(ez);

    dict["electromag"]["magnetic"]["initializer"]["x_component"] = static_cast<InitFunctionT>(bx);
    dict["electromag"]["magnetic"]["initializer"]["y_component"] = static_cast<InitFunctionT>(by);
    dict["electromag"]["magnetic"]["initializer"]["z_component"] = static_cast<InitFunctionT>(bz);

    dict["electrons"]["pressure_closure"]["name"] = std::string{"isothermal"};
    dict["electrons"]["pressure_closure"]["Te"]   = Te;
    dict["electrons"]["density_floor"]            = densityFloor;
    dict["electrons"]["hall_limiter_coefficient"] = hallLimiter;

    return dict;
}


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



template<typename TypeInfo /*= std::pair<DimConst<1>, InterpConst<1>>*/>
struct ElectronsTest : public ::testing::Test
{
    static constexpr auto dim    = typename TypeInfo::first_type{}();
    static constexpr auto interp = typename TypeInfo::second_type{}();


    using GridYee = PHARE::core::PHARE_Types<PHARE::SimOpts{dim, interp}>::Hybrid::GridLayout_t;

    using GridND           = Grid<NdArrayVector<dim>, HybridQuantity::Scalar>;
    using FieldND          = Field<dim, HybridQuantity::Scalar>;
    using VecFieldND       = VecField<FieldND, HybridQuantity>;
    using SymTensorFieldND = SymTensorField<FieldND, HybridQuantity>;
    using ParticleArray_t  = ParticleArray<dim>;
    using IonPopulationND  = IonPopulation<ParticleArray_t, VecFieldND, SymTensorFieldND>;
    using IonsT            = Ions<IonPopulationND, GridYee>;
    using PartPackND       = ParticlesPack<ParticleArray_t>;
    using StandardHybridElectronFluxComputerT = StandardHybridElectronFluxComputer<IonsT>;


    GridYee layout = NDlayout<dim, interp>::create();

    Electromag<VecFieldND> electromag;

    // read by the Hall limiter only
    UsableVecField<dim> B{"B", layout, HybridQuantity::Vector::B};
    UsableVecField<dim> J, F, Ve, Vi, chargeFlux, pressureTerm;
    UsableTensorField<dim> ionTensor, protonTensor;

    GridND ionChargeDensity, ionMassDensity, protonParticleDensity, protonChargeDensity, Pe;

    ParticleArray_t domainParticles{layout.AMRBox()};
    ParticleArray_t patchGhostParticles = domainParticles;
    ParticleArray_t levelGhostParticles = domainParticles;
    PartPackND pack{"particles", &domainParticles, &patchGhostParticles, &levelGhostParticles};

    IonsT ions;
    Electrons<IonsT> electrons;

    template<typename... Args>
    auto static _ions(Args&... args)
    {
        auto const& [ionFlux, ionChargeDensity, ionMassDensity, protonParticleDensity,
                     protonChargeDensity, Vi, chargeFlux, ionTensor, protonTensor, pack]
            = std::forward_as_tuple(args...);
        IonsT ions{createDict<dim>()["ions"]};
        {
            auto const& [V, m, d_c, d_m, c_f] = ions.getCompileTimeResourcesViewList();
            d_c.setBuffer(&ionChargeDensity);
            d_m.setBuffer(&ionMassDensity);
            Vi.set_on(V);
            chargeFlux.set_on(c_f);
            ionTensor.set_on(m);
        }
        auto& pops = ions.getRunTimeResourcesViewList();
        assert(pops.size() == 1);

        auto const& [F, m, Np, Nc, poppack] = pops[0].getCompileTimeResourcesViewList();
        Np.setBuffer(&protonParticleDensity);
        Nc.setBuffer(&protonChargeDensity);
        ionFlux.set_on(F);
        protonTensor.set_on(m);
        poppack.setBuffer(&pack);
        return ions;
    }


    explicit ElectronsTest(double const hallLimiter = 0.)
        : electromag{createDict<dim>()["electromag"]}
        , J{"J", layout, HybridQuantity::Vector::J}
        , F{"protons_flux", layout, HybridQuantity::Vector::V}
        , Ve{"StandardHybridElectronFluxComputer_Ve", layout, HybridQuantity::Vector::V}
        , Vi{"bulkVel", layout, HybridQuantity::Vector::V}
        , chargeFlux{"chargeFlux", layout, HybridQuantity::Vector::V}
        , pressureTerm{"pressureTerm", layout, HybridQuantity::Vector::E}
        , ionTensor{"momentumTensor", layout, HybridQuantity::Tensor::M}
        , protonTensor{"protons_momentumTensor", layout, HybridQuantity::Tensor::M}
        , ionChargeDensity{"chargeDensity", HybridQuantity::Scalar::rho,
                           layout.allocSize(HybridQuantity::Scalar::rho)}
        , ionMassDensity{"massDensity", HybridQuantity::Scalar::rho,
                         layout.allocSize(HybridQuantity::Scalar::rho)}
        , protonParticleDensity{"protons_particleDensity", HybridQuantity::Scalar::rho,
                                layout.allocSize(HybridQuantity::Scalar::rho)}
        , protonChargeDensity{"protons_chargeDensity", HybridQuantity::Scalar::rho,
                              layout.allocSize(HybridQuantity::Scalar::rho)}
        , Pe{"Pe", HybridQuantity::Scalar::P, layout.allocSize(HybridQuantity::Scalar::P)}
        , ions{_ions(F, ionChargeDensity, ionMassDensity, protonParticleDensity,
                     protonChargeDensity, Vi, chargeFlux, ionTensor, protonTensor, pack)}
        , electrons{createDict<dim>(hallLimiter)["electrons"], ions, J}
    {
        auto&& emm = std::get<0>(electrons.getCompileTimeResourcesViewList());
        auto&& fc  = std::get<0>(emm.getCompileTimeResourcesViewList());


        Ve.set_on(std::get<0>(fc.getCompileTimeResourcesViewList()));


        auto&& pc                 = std::get<1>(emm.getCompileTimeResourcesViewList());
        auto const& [_, P, Pterm] = pc.getCompileTimeResourcesViewList();
        P.setBuffer(&Pe);
        pressureTerm.set_on(Pterm);

        auto const& [Jx, Jy, Jz] = J();
        auto const& [Fx, Fy, Fz] = chargeFlux();


        if constexpr (dim == 1)
        {
            auto fill = [this](auto& field, auto const& filler) {
                layout.ghost_amr_lcl_idx(field, [&](auto const& amr_idx, auto const& lcl_idx) {
                    auto const point = this->layout.fieldNodeCoordinates(field, amr_idx);
                    field(lcl_idx)   = filler(point[0]);
                });
            };

            fill(Fx, [](double x) { return std::cosh(0.2 * x); });
            fill(Fy, [](double x) { return std::cosh(0.3 * x); });
            fill(Fz, [](double x) { return std::cosh(0.4 * x); });

            fill(Jx, [](double x) { return std::sinh(0.2 * x); });
            fill(Jy, [](double x) { return std::sinh(0.3 * x); });
            fill(Jz, [](double x) { return std::sinh(0.4 * x); });

            fill(ionChargeDensity, [](double x) { return std::cosh(0.1 * x); });
        }
        else if constexpr (dim == 2)
        {
            auto fill = [this](auto& field, auto const& filler) {
                for_each_point(layout.AMRGhostBoxFor(field), [&](auto const& amr_idx) {
                    auto point = this->layout.fieldNodeCoordinates(field, amr_idx);
                    field(layout.AMRToLocal(amr_idx)) = filler(point[0], point[1]);
                });
            };

            fill(Fx, [](double x, double y) { return std::cosh(0.2 * x) * std::cosh(0.2 * y); });
            fill(Fy, [](double x, double y) { return std::cosh(0.3 * x) * std::cosh(0.3 * y); });
            fill(Fz, [](double x, double y) { return std::cosh(0.4 * x) * std::cosh(0.4 * y); });

            fill(Jx, [](double x, double y) { return std::sinh(0.2 * x) * std::sinh(0.2 * y); });
            fill(Jy, [](double x, double y) { return std::sinh(0.3 * x) * std::sinh(0.3 * y); });
            fill(Jz, [](double x, double y) { return std::sinh(0.4 * x) * std::sinh(0.4 * y); });

            fill(ionChargeDensity,
                 [](double x, double y) { return std::cosh(0.1 * x) * std::cosh(0.1 * y); });
        }
        else if constexpr (dim == 3)
        {
            auto fill = [this](auto& field, auto const& filler) {
                for_each_point(layout.AMRGhostBoxFor(field), [&](auto const& amr_idx) {
                    auto point = this->layout.fieldNodeCoordinates(field, amr_idx);
                    field(layout.AMRToLocal(amr_idx)) = filler(point[0], point[1], point[2]);
                });
            };

            fill(Fx, [](double x, double y, double z) {
                return std::cosh(0.2 * x) * std::cosh(0.2 * y) * std::cosh(0.2 * z);
            });
            fill(Fy, [](double x, double y, double z) {
                return std::cosh(0.3 * x) * std::cosh(0.3 * y) * std::cosh(0.3 * z);
            });
            fill(Fz, [](double x, double y, double z) {
                return std::cosh(0.4 * x) * std::cosh(0.4 * y) * std::cosh(0.4 * z);
            });

            fill(Jx, [](double x, double y, double z) {
                return std::sinh(0.2 * x) * std::sinh(0.2 * y) * std::sinh(0.2 * z);
            });
            fill(Jy, [](double x, double y, double z) {
                return std::sinh(0.3 * x) * std::sinh(0.3 * y) * std::sinh(0.3 * z);
            });
            fill(Jz, [](double x, double y, double z) {
                return std::sinh(0.4 * x) * std::sinh(0.4 * y) * std::sinh(0.4 * z);
            });

            fill(ionChargeDensity, [](double x, double y, double z) {
                return std::cosh(0.1 * x) * std::cosh(0.1 * y) * std::cosh(0.1 * z);
            });
        }
    }
};


using ElectronsTupleInfos
    = testing::Types<std::pair<DimConst<1>, InterpConst<1>>, std::pair<DimConst<1>, InterpConst<2>>,
                     std::pair<DimConst<1>, InterpConst<3>>, std::pair<DimConst<2>, InterpConst<1>>,
                     std::pair<DimConst<2>, InterpConst<2>>, std::pair<DimConst<2>, InterpConst<3>>,
                     std::pair<DimConst<3>, InterpConst<1>>, std::pair<DimConst<3>, InterpConst<2>>,
                     std::pair<DimConst<3>, InterpConst<3>>>;

TYPED_TEST_SUITE(ElectronsTest, ElectronsTupleInfos, );



TYPED_TEST(ElectronsTest, ThatElectronsHasCtor)
{
    static constexpr auto dim    = typename TypeParam::first_type{}();
    static constexpr auto interp = typename TypeParam::second_type{}();

    std::cout << __FILE__ << " " << __LINE__ << " " << dim << std::endl;
    std::cout << __FILE__ << " " << __LINE__ << " " << interp << std::endl;
}



TYPED_TEST(ElectronsTest, ThatElectronsAreUsable)
{
    auto& electrons = this->electrons;
    EXPECT_TRUE(electrons.isUsable());
}



// one population: no differential drift term in Ohm's law, no field for it
TYPED_TEST(ElectronsTest, ThatOnePopulationHasNoDriftTerm)
{
    EXPECT_EQ(this->electrons.driftTerm(), nullptr);
}




TYPED_TEST(ElectronsTest, ThatElectronsDensityEqualIonDensity)
{
    static constexpr auto dim = typename TypeParam::first_type{}();

    auto& electrons = this->electrons;
    auto& layout    = this->layout;
    auto& ions      = this->ions;

    electrons.update(layout, this->B);

    auto& Ne = electrons.density();
    auto& Ni = ions.chargeDensity();

    if constexpr (dim == 1)
    {
        auto psi_X = layout.physicalStartIndex(Ne, Direction::X);
        auto pei_X = layout.physicalEndIndex(Ne, Direction::X);

        for (std::uint32_t i = psi_X; i < pei_X; ++i)
        {
            EXPECT_DOUBLE_EQ(Ni(i), Ne(i));
        }
    }
    else if constexpr (dim == 2)
    {
        auto psi_X = layout.physicalStartIndex(Ne, Direction::X);
        auto pei_X = layout.physicalEndIndex(Ne, Direction::X);
        auto psi_Y = layout.physicalStartIndex(Ne, Direction::Y);
        auto pei_Y = layout.physicalEndIndex(Ne, Direction::Y);

        for (std::uint32_t i = psi_X; i < pei_X; ++i)
        {
            for (std::uint32_t j = psi_Y; j < pei_Y; ++j)
            {
                EXPECT_DOUBLE_EQ(Ni(i, j), Ne(i, j));
            }
        }
    }
    else if constexpr (dim == 3)
    {
        auto psi_X = layout.physicalStartIndex(Ne, Direction::X);
        auto pei_X = layout.physicalEndIndex(Ne, Direction::X);
        auto psi_Y = layout.physicalStartIndex(Ne, Direction::Y);
        auto pei_Y = layout.physicalEndIndex(Ne, Direction::Y);
        auto psi_Z = layout.physicalStartIndex(Ne, Direction::Z);
        auto pei_Z = layout.physicalEndIndex(Ne, Direction::Z);

        for (std::uint32_t i = psi_X; i < pei_X; ++i)
        {
            for (std::uint32_t j = psi_Y; j < pei_Y; ++j)
            {
                for (std::uint32_t k = psi_Z; k < pei_Z; ++k)
                {
                    EXPECT_DOUBLE_EQ(Ni(i, j, k), Ne(i, j, k));
                }
            }
        }
    }
}


TYPED_TEST(ElectronsTest, ThatElectronsVelocityEqualChargeFluxMinusJOverNe)
{
    static constexpr auto dim    = typename TypeParam::first_type{}();
    static constexpr auto interp = typename TypeParam::second_type{}();
    using GridYee   = PHARE::core::PHARE_Types<PHARE::SimOpts{dim, interp}>::Hybrid::GridLayout_t;
    auto& electrons = this->electrons;
    auto& layout    = this->layout;
    electrons.update(layout, this->B);
    auto& Ne = electrons.density();

    auto check = [&layout]<auto src, auto dst>(auto const& Vecomp, auto const& Fcomp,
                                               auto const& Jcomp, auto const& Ne_) -> void {
        if constexpr (dim == 1)
        {
            auto psi_X = layout.physicalStartIndex(Fcomp, Direction::X);
            auto pei_X = layout.physicalEndIndex(Fcomp, Direction::X);
            for (std::uint32_t i = psi_X; i < pei_X; ++i)
            {
                auto const JOnV = GridYee::template project<src, dst>(Jcomp, {i});
                EXPECT_DOUBLE_EQ(Vecomp(i), (Fcomp(i) - JOnV) / Ne_(i));
            }
        }
        else if constexpr (dim == 2)
        {
            auto psi_X = layout.physicalStartIndex(Fcomp, Direction::X);
            auto pei_X = layout.physicalEndIndex(Fcomp, Direction::X);
            auto psi_Y = layout.physicalStartIndex(Fcomp, Direction::Y);
            auto pei_Y = layout.physicalEndIndex(Fcomp, Direction::Y);
            for (std::uint32_t i = psi_X; i < pei_X; ++i)
                for (std::uint32_t j = psi_Y; j < pei_Y; ++j)
                {
                    auto const JOnV = GridYee::template project<src, dst>(Jcomp, {i, j});
                    EXPECT_DOUBLE_EQ(Vecomp(i, j), (Fcomp(i, j) - JOnV) / Ne_(i, j));
                }
        }
        else if constexpr (dim == 3)
        {
            auto psi_X = layout.physicalStartIndex(Fcomp, Direction::X);
            auto pei_X = layout.physicalEndIndex(Fcomp, Direction::X);
            auto psi_Y = layout.physicalStartIndex(Fcomp, Direction::Y);
            auto pei_Y = layout.physicalEndIndex(Fcomp, Direction::Y);
            auto psi_Z = layout.physicalStartIndex(Fcomp, Direction::Z);
            auto pei_Z = layout.physicalEndIndex(Fcomp, Direction::Z);
            for (std::uint32_t i = psi_X; i < pei_X; ++i)
                for (std::uint32_t j = psi_Y; j < pei_Y; ++j)
                    for (std::uint32_t k = psi_Z; k < pei_Z; ++k)
                    {
                        auto const JOnV = GridYee::template project<src, dst>(Jcomp, {i, j, k});
                        EXPECT_DOUBLE_EQ(Vecomp(i, j, k), (Fcomp(i, j, k) - JOnV) / Ne_(i, j, k));
                    }
        }
    };

    auto const& [Jx, Jy, Jz]    = this->J();
    auto const& [Fx, Fy, Fz]    = this->chargeFlux();
    auto const& [Vex, Vey, Vez] = this->Ve();

    check.template operator()<HybridQuantity::Scalar::Jx, HybridQuantity::Scalar::Vx>(Vex, Fx, Jx,
                                                                                      Ne);
    check.template operator()<HybridQuantity::Scalar::Jy, HybridQuantity::Scalar::Vy>(Vey, Fy, Jy,
                                                                                      Ne);
    check.template operator()<HybridQuantity::Scalar::Jz, HybridQuantity::Scalar::Vz>(Vez, Fz, Jz,
                                                                                      Ne);
}


TYPED_TEST(ElectronsTest, ThatElectronsPressureEqualsNeTe)
{
    static constexpr auto dim = typename TypeParam::first_type{}();

    auto& electrons = this->electrons;
    auto& layout    = this->layout;

    electrons.update(layout, this->B);

    auto& Ne_ = electrons.density();
    auto& Pe_ = electrons.pressure();

    if constexpr (dim == 1)
    {
        auto psi_X = layout.physicalStartIndex(Ne_, Direction::X);
        auto pei_X = layout.physicalEndIndex(Ne_, Direction::X);

        for (std::uint32_t i = psi_X; i < pei_X; ++i)
        {
            EXPECT_DOUBLE_EQ(Pe_(i), Ne_(i) * Te);
        }
    }
    else if constexpr (dim == 2)
    {
        auto psi_X = layout.physicalStartIndex(Ne_, Direction::X);
        auto pei_X = layout.physicalEndIndex(Ne_, Direction::X);
        auto psi_Y = layout.physicalStartIndex(Ne_, Direction::Y);
        auto pei_Y = layout.physicalEndIndex(Ne_, Direction::Y);

        for (std::uint32_t i = psi_X; i < pei_X; ++i)
        {
            for (std::uint32_t j = psi_Y; j < pei_Y; ++j)
            {
                EXPECT_DOUBLE_EQ(Pe_(i, j), Ne_(i, j) * Te);
            }
        }
    }
    else if constexpr (dim == 3)
    {
        auto psi_X = layout.physicalStartIndex(Ne_, Direction::X);
        auto pei_X = layout.physicalEndIndex(Ne_, Direction::X);
        auto psi_Y = layout.physicalStartIndex(Ne_, Direction::Y);
        auto pei_Y = layout.physicalEndIndex(Ne_, Direction::Y);
        auto psi_Z = layout.physicalStartIndex(Ne_, Direction::Z);
        auto pei_Z = layout.physicalEndIndex(Ne_, Direction::Z);

        for (std::uint32_t i = psi_X; i < pei_X; ++i)
        {
            for (std::uint32_t j = psi_Y; j < pei_Y; ++j)
            {
                for (std::uint32_t k = psi_Z; k < pei_Z; ++k)
                {
                    EXPECT_DOUBLE_EQ(Pe_(i, j, k), Ne_(i, j, k) * Te);
                }
            }
        }
    }
}


// update() fills the pressure term with -Te grad(ln n), from the ion charge density and the
// closure's own Te
TYPED_TEST(ElectronsTest, ThatIsothermalPressureTermIsMinusTeGradLnNe)
{
    static constexpr auto dim = typename TypeParam::first_type{}();
    using GridYee             = TestFixture::GridYee;

    auto& electrons = this->electrons;
    auto& layout    = this->layout;

    electrons.update(layout, this->B);

    auto expected = UsableVecField<dim>{"expected", layout, HybridQuantity::Vector::E};
    IsothermalPressureTerm<GridYee>{Te}(layout, electrons.density(), expected);
    auto const& term = electrons.pressureTerm();

    auto nonZero = 0;
    for (auto const c : {Component::X, Component::Y, Component::Z})
        layout.evalOnBox(term(c), [&](auto const&... ijk) {
            ASSERT_TRUE(std::isfinite(term(c)(ijk...)));
            EXPECT_EQ(term(c)(ijk...), expected(c)(ijk...));
            nonZero += term(c)(ijk...) != 0.;
        });
    EXPECT_GT(nonZero, 0);
}




// a patch the plasma fills only in part: a drifting population whose density goes through every
// regime, down to nodes without any ion
template<typename TypeInfo>
struct PartlyEmptyPatchTest : public ElectronsTest<TypeInfo>
{
    using Base    = ElectronsTest<TypeInfo>;
    using GridYee = Base::GridYee;

    static constexpr std::array<double, 3> drift{1.5, -0.7, 0.3};
    static constexpr std::array<double, 3> uniformB{0.4, 5., -2.};

    UsableVecField<Base::dim> E{"E", this->layout, HybridQuantity::Vector::E};

    explicit PartlyEmptyPatchTest(double const hallLimiter = 0.)
        : Base{hallLimiter}
    {
        // 7 values: consecutive nodes differ along every direction of the patches used here
        setDensity([](std::size_t const node) {
            return std::array{1., 0.2, 1e-3, 1e-12, 0., 0., 0.}[node % 7];
        });
        for (std::size_t c = 0; c < 3; ++c)
            fill(this->B[c], uniformB[c]);
    }

    static void fill(auto& field, double const value)
    {
        std::fill(std::begin(field), std::end(field), value);
    }

    void setDensity(auto const& densityAt)
    {
        for (std::size_t node = 0; node < this->ionChargeDensity.size(); ++node)
        {
            auto const n                             = densityAt(node);
            this->protonParticleDensity.data()[node] = n;
            this->ionChargeDensity.data()[node]      = n;
            for (std::size_t c = 0; c < 3; ++c)
            {
                this->F[c].data()[node]          = n * drift[c];
                this->chargeFlux[c].data()[node] = n * drift[c];
            }
        }
    }

    void updateElectronsWithCurrent(double const J)
    {
        for (std::size_t c = 0; c < 3; ++c)
            fill(this->J[c], J);
        this->electrons.update(this->layout, this->B);
    }

    void computeE()
    {
        auto const info
            = OhmInfo{/*resistivity=*/0.01, /*hyperResistivity=*/0.01, HyperMode::spatial};
        Ohm<GridYee>{info, this->layout}(this->ionChargeDensity, this->Ve, this->pressureTerm,
                                         this->B, this->J, E);
    }
};

TYPED_TEST_SUITE(PartlyEmptyPatchTest, ElectronsTupleInfos, );


TYPED_TEST(PartlyEmptyPatchTest, ThatTheElectricFieldIsFinite)
{
    this->updateElectronsWithCurrent(0.5);
    this->computeE();

    for (auto const& Ecomp : this->E)
        this->layout.evalOnBox(
            Ecomp, [&](auto const&... ijk) { ASSERT_TRUE(std::isfinite(Ecomp(ijk...))); });
}


// Ve = F/n - J/max(n, n_f): the floor is under the current only
TYPED_TEST(PartlyEmptyPatchTest, ThatTheDensityFloorBoundsTheCurrentVelocity)
{
    auto const J = 0.5;
    this->updateElectronsWithCurrent(J);

    auto const& n = this->electrons.density();
    for (std::size_t c = 0; c < 3; ++c)
        this->layout.evalOnBox(n, [&](auto const&... ijk) {
            auto const ionVelocity = n(ijk...) > 0. ? this->drift[c] : 0.;
            EXPECT_NEAR(this->Ve[c](ijk...), ionVelocity - J / std::max(n(ijk...), densityFloor),
                        1e-13);
        });
}


TYPED_TEST(PartlyEmptyPatchTest, ThatThePressureTermUsesTheDensityFloorOfTheDict)
{
    this->updateElectronsWithCurrent(0.);

    auto expected
        = UsableVecField<TestFixture::dim>{"expected", this->layout, HybridQuantity::Vector::E};
    IsothermalPressureTerm<typename TestFixture::GridYee>{Te, ElectronDensityFloor{densityFloor}}(
        this->layout, this->electrons.density(), expected);
    for (std::size_t c = 0; c < 3; ++c)
        this->layout.evalOnBox(expected[c], [&](auto const&... ijk) {
            EXPECT_EQ(this->pressureTerm[c](ijk...), expected[c](ijk...));
        });
}


// without a current the electrons move with the ions, however few they are
TYPED_TEST(PartlyEmptyPatchTest, ThatElectronsFollowTheIonsWithoutCurrent)
{
    this->updateElectronsWithCurrent(0.);

    auto const& n = this->electrons.density();
    for (std::size_t c = 0; c < 3; ++c)
        this->layout.evalOnBox(n, [&](auto const&... ijk) {
            EXPECT_DOUBLE_EQ(this->Ve[c](ijk...), n(ijk...) > 0. ? this->drift[c] : 0.);
        });
}


TYPED_TEST(PartlyEmptyPatchTest, ThatEIsMinusViCrossBInATenuousPlasmaWithoutCurrent)
{
    this->setDensity([](auto const) { return 1e-6; });
    this->updateElectronsWithCurrent(0.);
    this->computeE(); // no pressure term, n is uniform

    auto const& Vi = this->drift;
    auto const& B  = this->uniformB;
    std::array const minusViCrossB{Vi[2] * B[1] - Vi[1] * B[2], Vi[0] * B[2] - Vi[2] * B[0],
                                   Vi[1] * B[0] - Vi[0] * B[1]};
    for (std::size_t c = 0; c < 3; ++c)
        this->layout.evalOnBox(this->E[c], [&](auto const&... ijk) {
            EXPECT_NEAR(this->E[c](ijk...), minusViCrossB[c], 1e-14);
        });
}


TYPED_TEST(PartlyEmptyPatchTest, ThatTheIonBulkVelocityIsZeroWhereThereIsNoIon)
{
    this->ions.computeBulkVelocity();

    auto const& n = this->protonParticleDensity;
    for (std::size_t c = 0; c < 3; ++c)
        for (std::size_t node = 0; node < n.size(); ++node)
            EXPECT_DOUBLE_EQ(this->Vi[c].data()[node], n.data()[node] > 0. ? this->drift[c] : 0.);
}



// nHall = max(n, n_f, C |B|) in a field that grows linearly from the origin: the second-order
// averages from the faces to the nodes are then exact, B at a node is the one of its position
template<typename TypeInfo>
struct HallLimiterTest : public PartlyEmptyPatchTest<TypeInfo>
{
    using Base = PartlyEmptyPatchTest<TypeInfo>;

    static constexpr double C = 0.012;
    static constexpr std::array<double, 3> current{0.5, -0.3, 0.8};

    UsableVecField<Base::dim> hallTerm{"LimitedHallTerm_onNodes", this->layout,
                                       HybridQuantity::Vector::V};

    HallLimiterTest()
        : Base{C}
    {
        auto& momentModel  = std::get<0>(this->electrons.getCompileTimeResourcesViewList());
        auto& fluxComputer = std::get<0>(momentModel.getCompileTimeResourcesViewList());
        auto& limited      = std::get<3>(fluxComputer.getCompileTimeResourcesViewList());
        hallTerm.set_on(limited.getRunTimeResourcesViewList().at(0));

        for (std::size_t c = 0; c < 3; ++c)
        {
            this->fill(this->J[c], current[c]);
            for_each_point(this->layout.AMRGhostBoxFor(this->B[c]), [&](auto const& node) {
                this->B[c](this->layout.AMRToLocal(node))
                    = this->uniformB[c] * distance(this->B[c], node);
            });
        }
        this->electrons.update(this->layout, this->B);
    }

    // x + y + z
    double distance(auto const& field, auto const& amrNode) const
    {
        auto const position = this->layout.fieldNodeCoordinates(field, amrNode);
        return std::accumulate(position.begin(), position.end(), 0.);
    }

    std::array<double, 3> BAt(auto const&... ijk) const
    {
        auto const scale
            = distance(this->ionChargeDensity, this->layout.localToAMR(Point{ijk...}.as_signed()));
        auto const [x, y, z] = this->uniformB;
        return {x * scale, y * scale, z * scale};
    }
};

TYPED_TEST_SUITE(HallLimiterTest, ElectronsTupleInfos, );


TYPED_TEST(HallLimiterTest, ThatTheHallTermTakesTheLargestOfTheThreeDensities)
{
    enum Regime { density, floor, limiter, count };
    std::array<std::size_t, Regime::count> nbrNodes{};

    auto const& [jx, jy, jz] = this->current;
    auto const& n            = this->electrons.density();
    this->layout.evalOnBox(n, [&](auto const&... ijk) {
        auto const [bx, by, bz] = this->BAt(ijk...);
        std::array const candidates{n(ijk...), densityFloor, this->C * std::hypot(bx, by, bz)};
        auto const largest = std::ranges::max_element(candidates);
        ++nbrNodes[std::distance(candidates.begin(), largest)];

        std::array const JxB{jy * bz - jz * by, jz * bx - jx * bz, jx * by - jy * bx};
        for (std::size_t c = 0; c < 3; ++c)
            EXPECT_NEAR(this->hallTerm[c](ijk...), JxB[c] / *largest, 1e-10);
    });

    for (auto const nbr : nbrNodes)
        EXPECT_GT(nbr, 0u);
}


// -F/n x B, the convection field, is the one of the ions however few they are
TYPED_TEST(HallLimiterTest, ThatTheElectronVelocityIsTheIonPartOnly)
{
    auto const& n = this->electrons.density();
    this->layout.evalOnBox(n, [&](auto const&... ijk) {
        for (std::size_t c = 0; c < 3; ++c)
            EXPECT_DOUBLE_EQ(this->Ve[c](ijk...), n(ijk...) > 0. ? this->drift[c] : 0.);
    });
}


TYPED_TEST(HallLimiterTest, ThatThePressureTermIsNotLimited)
{
    auto expected
        = UsableVecField<TestFixture::dim>{"expected", this->layout, HybridQuantity::Vector::E};
    IsothermalPressureTerm<typename TestFixture::GridYee>{Te, ElectronDensityFloor{densityFloor}}(
        this->layout, this->electrons.density(), expected);
    for (std::size_t c = 0; c < 3; ++c)
        this->layout.evalOnBox(expected[c], [&](auto const&... ijk) {
            EXPECT_EQ(this->pressureTerm[c](ijk...), expected[c](ijk...));
        });
}


// uniform J, B and n: the average from the nodes to the edges changes nothing
TYPED_TEST(HallLimiterTest, ThatTheHallTermIsAddedToTheElectricField)
{
    auto const n = 0.02;
    this->setDensity([&](auto const) { return n; });
    for (std::size_t c = 0; c < 3; ++c)
    {
        this->fill(this->B[c], this->uniformB[c]);
        this->fill(this->E[c], 1.);
    }
    this->electrons.update(this->layout, this->B);
    this->electrons.addLimitedHallTerm(this->E, this->layout);

    auto const& [bx, by, bz] = this->uniformB;
    auto const& [jx, jy, jz] = this->current;
    auto const nHall         = std::max(densityFloor, this->C * std::hypot(bx, by, bz));
    std::array const JxB{jy * bz - jz * by, jz * bx - jx * bz, jx * by - jy * bx};
    for (std::size_t c = 0; c < 3; ++c)
        this->layout.evalOnBox(this->E[c], [&](auto const&... ijk) {
            EXPECT_NEAR(this->E[c](ijk...), 1. + JxB[c] / nHall, 1e-12);
        });
}


TYPED_TEST(PartlyEmptyPatchTest, ThatNothingIsAddedToTheElectricFieldWithoutTheLimiter)
{
    this->updateElectronsWithCurrent(0.5);
    for (auto& Ecomp : this->E)
        this->fill(Ecomp, 1.);
    this->electrons.addLimitedHallTerm(this->E, this->layout);
    for (auto const& Ecomp : this->E)
        for (auto const value : Ecomp)
            ASSERT_EQ(value, 1.);
}


TYPED_TEST(ElectronsTest, ThatTheHallLimiterCoefficientMustBeFiniteAndPositive)
{
    for (auto const C : {-0.1, std::numeric_limits<double>::quiet_NaN()})
        EXPECT_THROW((Electrons<typename TestFixture::IonsT>{
                         createDict<TestFixture::dim>(C)["electrons"], this->ions, this->J}),
                     std::runtime_error);
}



// two populations with different q/m drifting relative to each other:
// the electron velocity must be (sum_s q_s F_s - J) / Ne, see issue #1466
template<typename TypeInfo>
struct TwoPopulationElectronsTest : public ::testing::Test
{
    using Base = ElectronsTest<TypeInfo>;

    static constexpr auto dim = Base::dim;

    using GridYee         = Base::GridYee;
    using GridND          = Base::GridND;
    using ParticleArray_t = Base::ParticleArray_t;
    using PartPackND      = Base::PartPackND;
    using IonsT           = Base::IonsT;

    struct Population
    {
        std::string name;
        double mass, charge, density;
        std::array<double, 3> velocity;
    };

    static constexpr std::size_t nbrPops = 2;
    std::array<Population, nbrPops> const pops{{
        {"protons", /*mass=*/1., /*charge=*/1., /*density=*/1., {1., 0.5, -0.3}},
        {"sodium", /*mass=*/23., /*charge=*/2., /*density=*/0.1, {-0.2, 0.4, 0.1}},
    }};
    std::array<double, 3> const current{0.1, -0.2, 0.3};

    struct PopulationBuffers
    {
        PopulationBuffers(std::string const& name, GridYee const& layout)
            : flux{name + "_flux", layout, HybridQuantity::Vector::V}
            , momentumTensor{name + "_momentumTensor", layout, HybridQuantity::Tensor::M}
            , particleDensity{name + "_particleDensity", HybridQuantity::Scalar::rho,
                              layout.allocSize(HybridQuantity::Scalar::rho)}
            , chargeDensity{name + "_chargeDensity", HybridQuantity::Scalar::rho,
                            layout.allocSize(HybridQuantity::Scalar::rho)}
            , domainParticles{layout.AMRBox()}
            , pack{name, &domainParticles, &patchGhostParticles, &levelGhostParticles}
        {
        }

        UsableVecField<dim> flux;
        UsableTensorField<dim> momentumTensor;
        GridND particleDensity, chargeDensity;
        ParticleArray_t domainParticles;
        ParticleArray_t patchGhostParticles = domainParticles;
        ParticleArray_t levelGhostParticles = domainParticles;
        PartPackND pack;
    };


    static auto createTwoPopulationDict(auto const& pops_)
    {
        auto dict                      = createDict<dim>();
        dict["ions"]["nbrPopulations"] = nbrPops;
        for (std::size_t i = 0; i < nbrPops; ++i)
            setPopulation<dim>(dict, "pop" + std::to_string(i), pops_[i].name, pops_[i].mass,
                               pops_[i].charge);
        return dict;
    }


    IonsT makeIons()
    {
        IonsT ions_{dict["ions"]};
        {
            auto const& [V, m, d_c, d_m, c_f] = ions_.getCompileTimeResourcesViewList();
            d_c.setBuffer(&ionChargeDensity);
            d_m.setBuffer(&ionMassDensity);
            Vi.set_on(V);
            chargeFlux.set_on(c_f);
            ionTensor.set_on(m);
        }
        auto& populations = ions_.getRunTimeResourcesViewList();
        assert(populations.size() == nbrPops);
        for (std::size_t i = 0; i < nbrPops; ++i)
        {
            auto& buffers                       = popBuffers[i];
            auto const& [F, m, Np, Nc, poppack] = populations[i].getCompileTimeResourcesViewList();
            Np.setBuffer(&buffers.particleDensity);
            Nc.setBuffer(&buffers.chargeDensity);
            buffers.flux.set_on(F);
            buffers.momentumTensor.set_on(m);
            poppack.setBuffer(&buffers.pack);
        }
        return ions_;
    }


    TwoPopulationElectronsTest()
        : J{"J", layout, HybridQuantity::Vector::J}
        , Ve{"StandardHybridElectronFluxComputer_Ve", layout, HybridQuantity::Vector::V}
        , Vi{"bulkVel", layout, HybridQuantity::Vector::V}
        , chargeFlux{"chargeFlux", layout, HybridQuantity::Vector::V}
        , pressureTerm{"pressureTerm", layout, HybridQuantity::Vector::E}
        , driftTerm{"StandardHybridElectronFluxComputer_driftTerm", layout,
                    HybridQuantity::Vector::V}
        , ionTensor{"momentumTensor", layout, HybridQuantity::Tensor::M}
        , ionChargeDensity{"chargeDensity", HybridQuantity::Scalar::rho,
                           layout.allocSize(HybridQuantity::Scalar::rho)}
        , ionMassDensity{"massDensity", HybridQuantity::Scalar::rho,
                         layout.allocSize(HybridQuantity::Scalar::rho)}
        , Pe{"Pe", HybridQuantity::Scalar::P, layout.allocSize(HybridQuantity::Scalar::P)}
        , popBuffers{{{pops[0].name, layout}, {pops[1].name, layout}}}
        , ions{makeIons()}
        , electrons{dict["electrons"], ions, J}
    {
        auto&& emm = std::get<0>(electrons.getCompileTimeResourcesViewList());
        auto&& fc  = std::get<0>(emm.getCompileTimeResourcesViewList());
        Ve.set_on(std::get<0>(fc.getCompileTimeResourcesViewList()));
        // charges 1 and 2: the flux computer holds the field of Ohm's drift term
        auto& drift = fc.getRunTimeResourcesViewList();
        assert(drift.size() == 1);
        driftTerm.set_on(drift[0]);

        auto&& pc                 = std::get<1>(emm.getCompileTimeResourcesViewList());
        auto const& [_, P, Pterm] = pc.getCompileTimeResourcesViewList();
        P.setBuffer(&Pe);
        pressureTerm.set_on(Pterm);

        // uniform moments everywhere, ghost nodes included
        auto fill = [](auto& field, double const value) {
            std::fill(std::begin(field), std::end(field), value);
        };

        for (std::size_t i = 0; i < nbrPops; ++i)
        {
            auto const& pop = pops[i];
            auto& buffers   = popBuffers[i];
            fill(buffers.particleDensity, pop.density);
            for (std::size_t c = 0; c < 3; ++c)
                fill(buffers.flux[c], pop.density * pop.velocity[c]);
        }
        for (std::size_t c = 0; c < 3; ++c)
            fill(J[c], current[c]);
    }


    GridYee layout                     = NDlayout<dim, Base::interp>::create();
    PHARE::initializer::PHAREDict dict = createTwoPopulationDict(pops);

    UsableVecField<dim> B{"B", layout, HybridQuantity::Vector::B};
    UsableVecField<dim> J, Ve, Vi, chargeFlux, pressureTerm, driftTerm;
    UsableTensorField<dim> ionTensor;
    GridND ionChargeDensity, ionMassDensity, Pe;
    std::array<PopulationBuffers, nbrPops> popBuffers;

    IonsT ions;
    Electrons<IonsT> electrons;
};


TYPED_TEST_SUITE(TwoPopulationElectronsTest, ElectronsTupleInfos, );


TYPED_TEST(TwoPopulationElectronsTest, ThatElectronVelocityIsChargeWeighted)
{
    auto& ions      = this->ions;
    auto& electrons = this->electrons;
    auto& layout    = this->layout;

    ions.computeChargeDensity();
    ions.computeBulkVelocity();
    ions.computeChargeFlux();
    electrons.update(layout, this->B);

    double Ne = 0;
    std::array<double, 3> chargeFlux{0., 0., 0.};
    for (auto const& pop : this->pops)
    {
        Ne += pop.charge * pop.density;
        for (std::size_t c = 0; c < 3; ++c)
            chargeFlux[c] += pop.charge * pop.density * pop.velocity[c];
    }

    for (std::size_t c = 0; c < 3; ++c)
    {
        auto const expected = (chargeFlux[c] - this->current[c]) / Ne;
        auto& Vecomp        = this->Ve[c];
        layout.evalOnBox(Vecomp, [&](auto const&... args) {
            EXPECT_DOUBLE_EQ(Vecomp(args...), expected) << "component " << c;
        });
    }
}




// charges 1 and 2: update() fills G of Ohm's differential drift term D = eta G,
// G = (n_e / S) sum_s q_s^2 F_s - sum_s q_s F_s, S = sum_s q_s^2 n_s, n_e = sum_s q_s n_s
TYPED_TEST(TwoPopulationElectronsTest, ThatDriftTermIsComputedWithMixedCharges)
{
    auto& ions      = this->ions;
    auto& electrons = this->electrons;

    ions.computeChargeDensity();
    ions.computeBulkVelocity();
    ions.computeChargeFlux();
    electrons.update(this->layout, this->B);
    ASSERT_NE(electrons.driftTerm(), nullptr);

    double Ne = 0, S = 0;
    std::array<double, 3> chargeFlux{0., 0., 0.}, q2Flux{0., 0., 0.};
    for (auto const& pop : this->pops)
    {
        Ne += pop.charge * pop.density;
        S += pop.charge * pop.charge * pop.density;
        for (std::size_t c = 0; c < 3; ++c)
        {
            chargeFlux[c] += pop.charge * pop.density * pop.velocity[c];
            q2Flux[c] += pop.charge * pop.charge * pop.density * pop.velocity[c];
        }
    }

    for (std::size_t c = 0; c < 3; ++c)
    {
        auto const expected = Ne / S * q2Flux[c] - chargeFlux[c];
        EXPECT_GT(std::abs(expected), 1e-3);
        for (auto const value : this->driftTerm[c])
            EXPECT_NEAR(value, expected, 1e-14) << "component " << c;
    }
}




int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);

    return RUN_ALL_TESTS();
}
