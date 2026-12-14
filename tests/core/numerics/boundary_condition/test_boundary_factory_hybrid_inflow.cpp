// What the BoundaryFactory builds for a hybrid inflow face.
//
//     fields      rho  -> None            (the particles give the moments)
//                 B    -> DivergenceFreeTransverseDirichlet, with the B of the face
//                 E    -> Dirichlet, E = -V_q x B: B of the face, V_q the charge-weighted
//                         velocity of the wind, sum q n V / sum q n (windChargeVelocity)
//     particles   a population listed in "populations" -> Inflow, with its own n, V, vth
//                 a population not listed               -> Open
//
// The dict is built as pyphare/pharein/boundary.py writes it (SuperMagnetofastHybridInflowBoundary
// .populate_dict).
//
// The prescribed-hybrid-face, daughton-open and open (hybrid) faces follow, each with its own map.

#include "core/boundary/boundary_factory.hpp"
#include "core/data/particles/particle_array.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition_inflow.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition_daughton.hpp"
#include "initializer/data_provider.hpp"

#include "hybrid_bc_test_fixtures.hpp"

#include "gtest/gtest.h"

#include <algorithm>
#include <array>
#include <tuple>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using namespace PHARE::core;
using PHARE::initializer::PHAREDict;

namespace
{
using ParticleArrayT = ParticleArray<1>;
using Factory        = BoundaryFactory<GridLayout1D, Field1D, ParticleArrayT>;
using Inflow_t       = ParticleBoundaryConditionInflow<ParticleArrayT, Field1D, GridLayout1D>;
using Scalar         = HybridQuantity::Scalar;
using Vector         = HybridQuantity::Vector;
using FBC            = FieldBoundaryConditionType;
using PBC            = ParticleBoundaryConditionType;

// what HybridModel registers
std::vector<Scalar> const scalars{Scalar::rho};
std::vector<Vector> const vectors{Vector::B, Vector::E};

// all components non-zero, so a wrong sign or a swapped component shows
std::array<double, 3> const faceB{1.0, 0.4, 0.7};

// two wind populations with different velocities: V_q is neither of them
double const protonN = 1.0, alphaN = 0.04;
double const protonQ = 1.0, alphaQ = 2.0;
std::array<double, 3> const protonV{2.0, 0.5, -0.3};
std::array<double, 3> const protonVth{0.3, 0.2, 0.1};
std::array<double, 3> const alphaV{2.2, -0.4, 0.6};
std::array<double, 3> const alphaVth{0.1, 0.1, 0.1};

// the populations of the model: the wind is protons + alphas, the beam is not in the wind
std::vector<ParticleBoundaryInfo> const populations{
    {.name = "protons", .nbrParticlesPerCell = 100, .seed = 1, .charge = protonQ},
    {.name = "alpha", .nbrParticlesPerCell = 50, .seed = 2, .charge = alphaQ},
    {.name = "beam", .nbrParticlesPerCell = 20, .seed = 3, .charge = 1.0}};


void addVector(PHAREDict& dict, std::string const& key, std::array<double, 3> const& v)
{
    dict[key]["x"] = v[0];
    dict[key]["y"] = v[1];
    dict[key]["z"] = v[2];
}

void addPopulation(PHAREDict& dict, std::string const& name, double const density,
                   std::array<double, 3> const& v, std::array<double, 3> const& vth)
{
    auto& pop      = dict["populations"][name];
    pop["density"] = density;
    addVector(pop, "velocity", v);
    addVector(pop, "vth", vth);
}

PHAREDict inflowDict()
{
    PHAREDict dict;
    dict["type"] = static_cast<int>(BoundaryType::SuperMagnetofastHybridInflow);
    addVector(dict, "B", faceB); // pyphare writes no face velocity: one per population
    addPopulation(dict, "protons", protonN, protonV, protonVth);
    addPopulation(dict, "alpha", alphaN, alphaV, alphaVth);
    return dict;
}

auto create(PHAREDict const& dict)
{
    return Factory::create(BoundaryLocation::XLower, dict, scalars, vectors, 0.0, populations);
}

// V_q = sum q n V / sum q n, written here from its definition
std::array<double, 3> chargeVelocity(std::array<double, 3> const& protonVelocity,
                                     std::array<double, 3> const& alphaVelocity)
{
    double const qp = protonQ * protonN, qa = alphaQ * alphaN;
    std::array<double, 3> v;
    for (std::size_t d = 0; d < 3; ++d)
        v[d] = (qp * protonVelocity[d] + qa * alphaVelocity[d]) / (qp + qa);
    return v;
}

std::array<double, 3> chargeVelocity()
{
    return chargeVelocity(protonV, alphaV);
}

// -V x B
std::array<double, 3> motionalE(std::array<double, 3> const& v, std::array<double, 3> const& B)
{
    return {-(v[1] * B[2] - v[2] * B[1]), -(v[2] * B[0] - v[0] * B[2]),
            -(v[0] * B[1] - v[1] * B[0])};
}

// applies the E condition of the x-lower @p boundary at @p time to a field of sentinels, then
// reads every ghost node of each component
void expectTheGhostsOfEToHold(Factory::boundary_ptr_type const& boundary,
                              std::array<double, 3> const& expected, double const time = 0.)
{
    auto bc = boundary->getFieldCondition(Vector::E);
    ASSERT_NE(bc, nullptr);

    GridLayout1D layout{{0.1}, {nCells}, {0.0}};
    UsableTensorField<1, 1> E{"E", layout, Vector::E};
    for (std::size_t c = 0; c < 3; ++c)
        for (std::uint32_t i = 0; i < E[c].shape()[0]; ++i)
            E[c](i) = ghostSentinel;

    bc->apply(E.super(), BoundaryLocation::XLower, lowerGhostCellBox(), layout, time);

    for (std::size_t c = 0; c < 3; ++c)
    {
        auto const qty   = HybridQuantity::componentsQuantities(Vector::E)[c];
        auto const start = layout.physicalStartIndex(qty, Direction::X);
        for (std::uint32_t i = 0; i < start; ++i)
            EXPECT_DOUBLE_EQ(expected[c], E[c](i))
                << "t = " << time << ", component " << c << ", ghost node " << i;
    }
}

} // namespace



TEST(SuperMagnetofastHybridInflowFactory, registersTheFieldConditions)
{
    auto boundary = create(inflowDict());
    ASSERT_NE(boundary, nullptr);
    EXPECT_EQ(BoundaryType::SuperMagnetofastHybridInflow, boundary->getType());

    auto rho = boundary->getFieldCondition(Scalar::rho);
    auto B   = boundary->getFieldCondition(Vector::B);
    auto E   = boundary->getFieldCondition(Vector::E);
    ASSERT_NE(rho, nullptr);
    ASSERT_NE(B, nullptr);
    ASSERT_NE(E, nullptr);
    EXPECT_EQ(FBC::None, rho->getType());
    EXPECT_EQ(FBC::DivergenceFreeTransverseDirichlet, B->getType());
    EXPECT_EQ(FBC::Dirichlet, E->getType());
}


TEST(SuperMagnetofastHybridInflowFactory, imposesTheMotionalElectricFieldInTheGhosts)
{
    expectTheGhostsOfEToHold(create(inflowDict()), motionalE(chargeVelocity(), faceB));
}


TEST(SuperMagnetofastHybridInflowFactory, windPopulationsGetInflowWithTheirOwnPlasma)
{
    auto boundary = create(inflowDict());

    struct Wind
    {
        std::string name;
        double density;
        std::array<double, 3> v, vth;
        std::uint32_t ppc;
    };
    for (auto const& wind : {Wind{"protons", protonN, protonV, protonVth, 100},
                             Wind{"alpha", alphaN, alphaV, alphaVth, 50}})
    {
        auto bc = boundary->getParticleCondition(wind.name);
        ASSERT_NE(bc, nullptr) << wind.name;
        EXPECT_EQ(PBC::Inflow, bc->getType()) << wind.name;

        auto inflow = std::dynamic_pointer_cast<Inflow_t>(bc);
        ASSERT_NE(inflow, nullptr) << wind.name;
        EXPECT_DOUBLE_EQ(wind.density, inflow->density().uniformValue()) << wind.name;
        // each population is drawn at its own velocity, not at V_q
        EXPECT_EQ(wind.v, uniformValues(inflow->velocity())) << wind.name;
        EXPECT_EQ(wind.vth, uniformValues(inflow->thermalVelocity())) << wind.name;
        EXPECT_EQ(wind.ppc, inflow->nbrParticlesPerCell()) << wind.name; // from the population
    }
}


// The plasma and the B of the face may be functions of the position and the time (pyphare writes
// a SpaceTimeFunction in place of the number): the particles are drawn from them, and
// E = -V_q x B is imposed with the values of each ghost node at the time of the fill.
namespace
{
double protonVyAt(double const x, double const t)
{
    return 0.5 + 2. * x - t;
}

double faceBzAt(double const x, double const t)
{
    return 0.7 + x * t;
}

// a user function f(x, t), as pyphare gives it: one value per point
PHARE::initializer::SpaceTimeFunction<1> userFunction(double (*f)(double x, double t))
{
    return [f](Span<double const> const& x, double const t) -> std::shared_ptr<Span<double>> {
        std::vector<double> values(x.size());
        std::transform(x.begin(), x.end(), values.begin(),
                       [&](double const xi) { return f(xi, t); });
        return std::make_shared<VectorSpan<double>>(std::move(values));
    };
}

PHAREDict inflowDictWithFunctions()
{
    auto dict                                       = inflowDict();
    dict["B"]["z"]                                  = userFunction(faceBzAt);
    dict["populations"]["protons"]["velocity"]["y"] = userFunction(protonVyAt);
    return dict;
}
} // namespace

TEST(SuperMagnetofastHybridInflowFactory, aWindPopulationIsDrawnFromItsFunctions)
{
    auto boundary = create(inflowDictWithFunctions());
    auto inflow   = std::dynamic_pointer_cast<Inflow_t>(boundary->getParticleCondition("protons"));
    ASSERT_NE(inflow, nullptr);

    EXPECT_DOUBLE_EQ(protonN, inflow->density().uniformValue());
    EXPECT_TRUE(inflow->velocity()[0].isUniform());
    ASSERT_FALSE(inflow->velocity()[1].isUniform());

    double const x = -0.05, time = 0.3;
    FaceProfile<1>::points_type const point{std::vector<double>{x}};
    EXPECT_DOUBLE_EQ(protonVyAt(x, time), inflow->velocity()[1].at(point, time)[0]);
}

TEST(SuperMagnetofastHybridInflowFactory, imposesTheMotionalElectricFieldOfEachGhostNode)
{
    auto boundary = create(inflowDictWithFunctions());
    auto bc       = boundary->getFieldCondition(Vector::E);
    ASSERT_NE(bc, nullptr);

    double const dx = 0.1, time = 0.3;
    GridLayout1D layout{{dx}, {nCells}, {0.0}};
    UsableTensorField<1, 1> E{"E", layout, Vector::E};
    bc->apply(E.super(), BoundaryLocation::XLower, lowerGhostCellBox(), layout, time);

    for (std::size_t c = 0; c < 3; ++c)
    {
        auto const qty   = HybridQuantity::componentsQuantities(Vector::E)[c];
        auto const start = layout.physicalStartIndex(qty, Direction::X);
        // E_x sits half a cell after its index, E_y and E_z on it; the face is at x = 0
        double const halfCell = layout.centering(qty)[0] == QtyCentering::dual ? 0.5 : 0.;
        for (std::uint32_t i = 0; i < start; ++i)
        {
            double const x = (static_cast<double>(i) - start + halfCell) * dx;
            auto const expected
                = motionalE(chargeVelocity({protonV[0], protonVyAt(x, time), protonV[2]}, alphaV),
                            {faceB[0], faceB[1], faceBzAt(x, time)});
            EXPECT_NEAR(expected[c], E[c](i), 1e-14) << "component " << c << ", ghost node " << i;
        }
    }
}


TEST(SuperMagnetofastHybridInflowFactory, populationsNotInTheWindGetOpen)
{
    auto boundary = create(inflowDict());
    auto bc       = boundary->getParticleCondition("beam");
    ASSERT_NE(bc, nullptr);
    EXPECT_EQ(PBC::Open, bc->getType());
}


TEST(SuperMagnetofastHybridInflowFactory, refusesAWindPopulationTheModelDoesNotHave)
{
    auto dict = inflowDict();
    addPopulation(dict, "protns", 1.0, protonV, protonVth); // a typo
    EXPECT_THROW(create(dict), std::runtime_error);
}


// B5: the typo is the only wind population. The message must name it (found in a run: the
// charge-weighted velocity was computed first, found no charge, and said so, without the name).
TEST(SuperMagnetofastHybridInflowFactory, aTypoAloneIsNamedInTheMessage)
{
    PHAREDict dict;
    dict["type"] = static_cast<int>(BoundaryType::SuperMagnetofastHybridInflow);
    addVector(dict, "B", faceB);
    addPopulation(dict, "protns", 1.0, protonV, protonVth);
    try
    {
        create(dict);
        FAIL() << "no throw";
    }
    catch (std::runtime_error const& e)
    {
        EXPECT_NE(std::string::npos, std::string{e.what()}.find("protns")) << e.what();
    }
}


// B3: a dict written by hand reaches the C++ without the pyphare checks. A negative density (the
// sum q n stays positive here, so the charge-weighted velocity alone does not see it) or a
// negative thermal velocity must stop the run.
TEST(SuperMagnetofastHybridInflowFactory, refusesAWindWithoutMeaning)
{
    {
        PHAREDict dict;
        dict["type"] = static_cast<int>(BoundaryType::SuperMagnetofastHybridInflow);
        addVector(dict, "B", faceB);
        addPopulation(dict, "protons", protonN, protonV, protonVth);
        addPopulation(dict, "alpha", -0.04, alphaV, alphaVth);
        EXPECT_THROW(create(dict), std::runtime_error) << "negative density";
    }
    {
        PHAREDict dict;
        dict["type"] = static_cast<int>(BoundaryType::SuperMagnetofastHybridInflow);
        addVector(dict, "B", faceB);
        addPopulation(dict, "protons", protonN, protonV, {0.1, -0.1, 0.1});
        EXPECT_THROW(create(dict), std::runtime_error) << "negative vth";
    }
}


TEST(SuperMagnetofastHybridInflowFactory, refusesAMissingKey)
{
    for (auto const key : {"B", "populations"})
    {
        PHAREDict dict;
        dict["type"] = static_cast<int>(BoundaryType::SuperMagnetofastHybridInflow);
        if (std::string{key} != "B")
            addVector(dict, "B", faceB);
        if (std::string{key} != "populations")
            addPopulation(dict, "protons", 1.0, protonV, protonVth);
        EXPECT_THROW(create(dict), std::runtime_error) << "missing " << key;
    }
}


// ---------------------------------------------------------------- prescribed-hybrid-face
//
//     particles   as the super-magnetofast hybrid inflow: Inflow for the wind, Open for the others
//     fields      fixed_B true -> B DivergenceFreeTransverseDirichlet, false -> B
//                 DivergenceFreeTransverseNeumann; fixed_E true -> E Dirichlet (-V_q x B), false ->
//                 E Neumann. Both flags default to false.

namespace
{
PHAREDict prescribedFaceDict()
{
    auto dict    = inflowDict();
    dict["type"] = static_cast<int>(BoundaryType::PrescribedHybridFace);
    return dict;
}

PHAREDict prescribedFaceDict(bool const fixedB, bool const fixedE)
{
    auto dict       = prescribedFaceDict();
    dict["fixed_B"] = fixedB;
    dict["fixed_E"] = fixedE;
    return dict;
}

void expectTheParticlesOfAHybridInflow(Factory::boundary_ptr_type const& boundary)
{
    for (auto const name : {"protons", "alpha"})
        EXPECT_EQ(PBC::Inflow, boundary->getParticleCondition(name)->getType()) << name;
    EXPECT_EQ(PBC::Open, boundary->getParticleCondition("beam")->getType());
}
} // namespace


TEST(PrescribedHybridFaceFactory, withoutFixedFieldsTheFieldsAreThoseOfAnOpenFace)
{
    for (auto const& dict : {prescribedFaceDict(), prescribedFaceDict(false, false)})
    {
        auto boundary = create(dict);
        ASSERT_NE(boundary, nullptr);
        EXPECT_EQ(BoundaryType::PrescribedHybridFace, boundary->getType());
        EXPECT_EQ(FBC::None, boundary->getFieldCondition(Scalar::rho)->getType());
        EXPECT_EQ(FBC::DivergenceFreeTransverseNeumann,
                  boundary->getFieldCondition(Vector::B)->getType());
        EXPECT_EQ(FBC::Neumann, boundary->getFieldCondition(Vector::E)->getType());
        expectTheParticlesOfAHybridInflow(boundary);
    }
}


TEST(PrescribedHybridFaceFactory, withBothFieldsFixedItIsTheSuperMagnetofastHybridInflow)
{
    auto const prescribed = create(prescribedFaceDict(true, true));
    auto const inflow     = create(inflowDict());
    for (auto const quantity : {Vector::B, Vector::E})
        EXPECT_EQ(inflow->getFieldCondition(quantity)->getType(),
                  prescribed->getFieldCondition(quantity)->getType());
    EXPECT_EQ(FBC::None, prescribed->getFieldCondition(Scalar::rho)->getType());
    expectTheParticlesOfAHybridInflow(prescribed);
}


// the driven face (fixed E, floating B) and its mirror case
TEST(PrescribedHybridFaceFactory, eachFlagFixesItsOwnFieldOnly)
{
    auto const drivenFace = create(prescribedFaceDict(false, true));
    EXPECT_EQ(FBC::DivergenceFreeTransverseNeumann,
              drivenFace->getFieldCondition(Vector::B)->getType());
    EXPECT_EQ(FBC::Dirichlet, drivenFace->getFieldCondition(Vector::E)->getType());

    auto const fixedBOnly = create(prescribedFaceDict(true, false));
    EXPECT_EQ(FBC::DivergenceFreeTransverseDirichlet,
              fixedBOnly->getFieldCondition(Vector::B)->getType());
    EXPECT_EQ(FBC::Neumann, fixedBOnly->getFieldCondition(Vector::E)->getType());
}


// the value of E is the drive of a driven face: -V_q x B whichever way the wind blows (on the
// x-lower face, a positive V_x comes in, a negative one goes out)
TEST(PrescribedHybridFaceFactory, aFixedEIsTheMotionalFieldOfTheWindInwardOrOutward)
{
    std::array<double, 3> const protonOut{-protonV[0], protonV[1], protonV[2]};
    std::array<double, 3> const alphaOut{-alphaV[0], alphaV[1], alphaV[2]};
    struct Wind
    {
        std::string direction;
        std::array<double, 3> protonVelocity, alphaVelocity;
    };
    for (auto const& wind : {Wind{"inward", protonV, alphaV}, Wind{"outward", protonOut, alphaOut}})
    {
        SCOPED_TRACE(wind.direction);
        auto dict = prescribedFaceDict(false, true);
        addPopulation(dict, "protons", protonN, wind.protonVelocity, protonVth);
        addPopulation(dict, "alpha", alphaN, wind.alphaVelocity, alphaVth);
        expectTheGhostsOfEToHold(
            create(dict),
            motionalE(chargeVelocity(wind.protonVelocity, wind.alphaVelocity), faceB));
    }
}


// ramp_time: the driven face starts smoothly. The imposed E and the bulk velocity of the drawn
// particles are both factor(t) x their value (Ramp: sin^2(pi t / (2 ramp_time))).
TEST(PrescribedHybridFaceFactory, theRampReachesTheEConditionAndTheInflowParticles)
{
    double const rampTime = 2.;
    auto dict             = prescribedFaceDict(false, true);
    dict["ramp_time"]     = rampTime;
    auto const boundary   = create(dict);

    auto const E = motionalE(chargeVelocity(), faceB);
    auto const half
        = std::array<double, 3>{0.5 * E[0], 0.5 * E[1], 0.5 * E[2]}; // sin^2(pi / 4) = 1 / 2
    expectTheGhostsOfEToHold(boundary, half, 0.5 * rampTime);
    expectTheGhostsOfEToHold(boundary, E, 2. * rampTime);

    for (auto const name : {"protons", "alpha"})
    {
        auto inflow = std::dynamic_pointer_cast<Inflow_t>(boundary->getParticleCondition(name));
        ASSERT_NE(inflow, nullptr) << name;
        EXPECT_DOUBLE_EQ(rampTime, inflow->ramp().duration) << name;
    }
}


TEST(PrescribedHybridFaceFactory, withoutARampTimeNothingIsRamped)
{
    auto const boundary = create(prescribedFaceDict(false, true));
    expectTheGhostsOfEToHold(boundary, motionalE(chargeVelocity(), faceB), 0.);
    auto inflow = std::dynamic_pointer_cast<Inflow_t>(boundary->getParticleCondition("protons"));
    ASSERT_NE(inflow, nullptr);
    EXPECT_FALSE(inflow->ramp().ramps());
}


TEST(PrescribedHybridFaceFactory, refusesAMeaninglessRampTime)
{
    for (double const rampTime : {-1., std::numeric_limits<double>::quiet_NaN()})
    {
        auto dict         = prescribedFaceDict(false, true);
        dict["ramp_time"] = rampTime;
        EXPECT_THROW(create(dict), std::runtime_error) << "ramp_time " << rampTime;
    }
}


// the super-magnetofast inflow imposes its wind from the start
TEST(SuperMagnetofastHybridInflowFactory, refusesARampTime)
{
    auto dict         = inflowDict();
    dict["ramp_time"] = 1.;
    EXPECT_THROW(create(dict), std::runtime_error);
}


// with neither field fixed nothing reads B: pyphare may leave it out (as for an open face)
TEST(PrescribedHybridFaceFactory, needsBOnlyWhenAFieldIsFixed)
{
    auto withoutB = [](bool const fixedB, bool const fixedE) {
        PHAREDict dict;
        dict["type"]    = static_cast<int>(BoundaryType::PrescribedHybridFace);
        dict["fixed_B"] = fixedB;
        dict["fixed_E"] = fixedE;
        addPopulation(dict, "protons", protonN, protonV, protonVth);
        return dict;
    };
    EXPECT_NO_THROW(create(withoutB(false, false)));
    EXPECT_THROW(create(withoutB(true, false)), std::runtime_error);
    EXPECT_THROW(create(withoutB(false, true)), std::runtime_error);
}


// ---------------------------------------------------------------- daughton-open
//
//     fields      rho -> None, E -> Neumann (as "open")
//                 B -> DivergenceFreeTransverseNeumann, or DivergenceFreeTransverseDirichlet if
//                      "B" is given
//     particles   a population named in "populations" (a list of names) -> Daughton
//                 a population not named                               -> Open
//     options     space_filter, time_filter (bools, default false), tau_R (default 1, in
//                 1/Omega_ci, read only with time_filter)

namespace
{
using Daughton_t = ParticleBoundaryConditionDaughton<ParticleArrayT, Field1D, GridLayout1D>;

PHAREDict daughtonDict()
{
    PHAREDict dict;
    dict["type"]        = static_cast<int>(BoundaryType::DaughtonOpen);
    dict["populations"] = std::vector<std::string>{"protons", "alpha"};
    dict["time_filter"] = true;
    dict["tau_R"]       = 2.5;
    return dict;
}
} // namespace


TEST(DaughtonOpenFactory, withoutBTheFieldsAreThoseOfAnOpenFace)
{
    auto boundary = create(daughtonDict());
    ASSERT_NE(boundary, nullptr);
    EXPECT_EQ(BoundaryType::DaughtonOpen, boundary->getType());
    EXPECT_EQ(FBC::None, boundary->getFieldCondition(Scalar::rho)->getType());
    EXPECT_EQ(FBC::DivergenceFreeTransverseNeumann,
              boundary->getFieldCondition(Vector::B)->getType());
    EXPECT_EQ(FBC::Neumann, boundary->getFieldCondition(Vector::E)->getType());
}


TEST(DaughtonOpenFactory, withAGivenBTheTransverseBIsDirichlet)
{
    auto dict = daughtonDict();
    addVector(dict, "B", faceB);
    auto boundary = create(dict);
    EXPECT_EQ(FBC::None, boundary->getFieldCondition(Scalar::rho)->getType());
    EXPECT_EQ(FBC::DivergenceFreeTransverseDirichlet,
              boundary->getFieldCondition(Vector::B)->getType());
    EXPECT_EQ(FBC::Neumann, boundary->getFieldCondition(Vector::E)->getType());
}


TEST(DaughtonOpenFactory, namedPopulationsGetDaughtonWithTauR)
{
    auto boundary = create(daughtonDict());
    for (auto const name : {"protons", "alpha"})
    {
        auto bc = boundary->getParticleCondition(name);
        ASSERT_NE(bc, nullptr) << name;
        EXPECT_EQ(PBC::Daughton, bc->getType()) << name;
        auto d = std::dynamic_pointer_cast<Daughton_t>(bc);
        ASSERT_NE(d, nullptr) << name;
        EXPECT_DOUBLE_EQ(2.5, d->options().tauR);
    }
    EXPECT_EQ(PBC::Open, boundary->getParticleCondition("beam")->getType());
}


TEST(DaughtonOpenFactory, bothFiltersAreOffByDefaultAndTheDefaultTauRIsOne)
{
    PHAREDict dict;
    dict["type"]        = static_cast<int>(BoundaryType::DaughtonOpen);
    dict["populations"] = std::vector<std::string>{"protons"};
    dict["tau_R"]       = 2.5; // ignored without the time filter
    auto d = std::dynamic_pointer_cast<Daughton_t>(create(dict)->getParticleCondition("protons"));
    ASSERT_NE(d, nullptr);
    EXPECT_DOUBLE_EQ(0., d->options().tauR);
    EXPECT_FALSE(d->options().spaceFilter);

    PHAREDict on;
    on["type"]         = static_cast<int>(BoundaryType::DaughtonOpen);
    on["populations"]  = std::vector<std::string>{"protons"};
    on["time_filter"]  = true;
    on["space_filter"] = true;
    d = std::dynamic_pointer_cast<Daughton_t>(create(on)->getParticleCondition("protons"));
    ASSERT_NE(d, nullptr);
    EXPECT_DOUBLE_EQ(1.0, d->options().tauR);
    EXPECT_TRUE(d->options().spaceFilter);
}


TEST(DaughtonOpenFactory, refusesAPopulationTheModelDoesNotHave)
{
    auto dict           = daughtonDict();
    dict["populations"] = std::vector<std::string>{"protons", "protns"}; // a typo
    EXPECT_THROW(create(dict), std::runtime_error);
}


TEST(DaughtonOpenFactory, refusesAFaceWithoutPopulations)
{
    PHAREDict dict;
    dict["type"] = static_cast<int>(BoundaryType::DaughtonOpen);
    EXPECT_THROW(create(dict), std::runtime_error);
}


// ---------------------------------------------------------------- open (hybrid)
//
//     one ghost state (OpenFaceState) per face, held by the boundary and shared by the particles
//     fields      rho -> None, B -> DivergenceFreeTransverseNeumann without the state (plain
//                 mirror), E -> OpenFaceE
//     particles   every population -> Open with the state
//     options     stiffness (default 0), total_pressure (required > 0 when stiffness > 0),
//                 max_amplitude (default 0.2, in (0, 1)),
//                 wave_memory (default 0, >= 0),
//                 reference_inside (an int; default 0 here, pyphare gives its own; cells, >= 0;
//                 not with wave_memory > 0)

namespace
{
PHAREDict openDict()
{
    PHAREDict dict;
    dict["type"] = static_cast<int>(BoundaryType::Open);
    return dict;
}

PHAREDict openDictWith(std::string const& key, auto const value)
{
    auto dict = openDict();
    dict[key] = value;
    return dict;
}
} // namespace


TEST(HybridOpenFaceFactory, theBoundaryHoldsAGhostStateWithTheFaceNormalAndTheDefaultOptions)
{
    auto boundary = create(openDict());
    ASSERT_NE(boundary, nullptr);
    EXPECT_EQ(BoundaryType::Open, boundary->getType());

    auto const state = boundary->openFaceState();
    ASSERT_NE(state, nullptr);
    EXPECT_EQ(0u, state->normal()); // x-lower
    EXPECT_DOUBLE_EQ(0., state->options().stiffness);
    EXPECT_DOUBLE_EQ(0., state->options().totalPressureRef);
    EXPECT_DOUBLE_EQ(0.2, state->options().maxAmplitude);
    EXPECT_DOUBLE_EQ(0., state->options().waveMemory);
    EXPECT_EQ(0, state->options().insideBandOffset);
    EXPECT_FALSE(state->options().readsItsReferenceInside());
}


TEST(HybridOpenFaceFactory, aFaceCanReadItsReferencesInsideTheBox)
{
    auto const state = create(openDictWith("reference_inside", 8))->openFaceState();
    ASSERT_NE(state, nullptr);
    EXPECT_EQ(8, state->options().insideBandOffset);
    EXPECT_TRUE(state->options().readsItsReferenceInside());
    EXPECT_TRUE(state->options().holdsTheIncomingAlfvenWave());

    EXPECT_THROW(create(openDictWith("reference_inside", -1)), std::runtime_error);

    // a remembered reference and one read inside are two different faces
    auto rememberingToo           = openDictWith("reference_inside", 8);
    rememberingToo["wave_memory"] = 4.;
    EXPECT_THROW(create(rememberingToo), std::runtime_error);

    // the pull towards a total pressure adds to the reference read inside
    auto pulledToo              = openDictWith("reference_inside", 8);
    pulledToo["stiffness"]      = 0.5;
    pulledToo["total_pressure"] = 1.7;
    EXPECT_NO_THROW(create(pulledToo));
}


TEST(HybridOpenFaceFactory, theOptionsOfTheDictReachTheState)
{
    auto dict              = openDict();
    dict["stiffness"]      = 0.5;
    dict["total_pressure"] = 1.7;
    dict["max_amplitude"]  = 0.1;
    dict["wave_memory"]    = 8.0;
    auto const state       = create(dict)->openFaceState();
    ASSERT_NE(state, nullptr);
    EXPECT_DOUBLE_EQ(0.5, state->options().stiffness);
    EXPECT_DOUBLE_EQ(1.7, state->options().totalPressureRef);
    EXPECT_DOUBLE_EQ(0.1, state->options().maxAmplitude);
    EXPECT_DOUBLE_EQ(8.0, state->options().waveMemory);
}


TEST(HybridOpenFaceFactory, registersTheOpenFaceConditions)
{
    auto boundary = create(openDict());
    EXPECT_EQ(FBC::None, boundary->getFieldCondition(Scalar::rho)->getType());
    EXPECT_EQ(FBC::DivergenceFreeTransverseNeumann,
              boundary->getFieldCondition(Vector::B)->getType());
    EXPECT_EQ(FBC::OpenFaceE, boundary->getFieldCondition(Vector::E)->getType());
    for (auto const& pop : populations)
    {
        auto bc = boundary->getParticleCondition(pop.name);
        ASSERT_NE(bc, nullptr) << pop.name;
        EXPECT_EQ(PBC::Open, bc->getType()) << pop.name;
        EXPECT_FALSE(bc->usesFaceSums()) << pop.name; // its fit sums the domain particles
    }
}


// the B condition ignores the wave of the boundary's own state: ghost B_t = mirror, even with
// a != 0 (B: plain mirror, see FieldBoundaryConditionDivergenceFreeTransverseNeumann)
TEST(HybridOpenFaceFactory, theBConditionIsThePlainMirrorWhateverTheWaveOfTheState)
{
    auto boundary    = create(openDict());
    auto const state = boundary->openFaceState();
    ASSERT_NE(state, nullptr);

    GridLayout1D layout{{0.1}, {nCells}, {0.0}};
    double const a = 0.1;
    FaceCellGhost ghost;
    ghost.a = a;
    state->set(layout.levelNumber(), {0}, ghost); // 1D: the face is a single cell

    UsableTensorField<1, 1> B{"B", layout, Vector::B};
    for (std::size_t c = 0; c < 3; ++c)
        for (std::uint32_t i = 0; i < B[c].shape()[0]; ++i)
            B[c](i) = interiorValue;
    // the ghosts of the transverse components only: their mirrors are inside and read 5
    auto const byQty   = HybridQuantity::componentsQuantities(Vector::B)[1];
    auto const byStart = layout.physicalStartIndex(byQty, Direction::X);
    for (std::size_t c = 1; c < 3; ++c)
        for (std::uint32_t i = 0; i < byStart; ++i)
            B[c](i) = ghostSentinel;

    boundary->getFieldCondition(Vector::B)->apply(B.super(), BoundaryLocation::XLower,
                                                  lowerGhostCellBox(), layout, 0.0);

    for (std::size_t c = 1; c < 3; ++c)
        for (std::uint32_t i = 0; i < byStart; ++i)
            EXPECT_DOUBLE_EQ(interiorValue, B[c](i)) << "component " << c << ", " << i;
}


TEST(HybridOpenFaceFactory, theNormalOfTheStateIsThatOfTheFace)
{
    using Factory2D = BoundaryFactory<GridLayout2D, Field2D>; // fields only: no particle array
    for (auto const location : {BoundaryLocation::YLower, BoundaryLocation::YUpper})
    {
        auto const boundary = Factory2D::create(location, openDict(), scalars, vectors);
        ASSERT_NE(boundary->openFaceState(), nullptr);
        EXPECT_EQ(1u, boundary->openFaceState()->normal());
    }
}


// pyphare refuses them too, but a dict written by hand reaches the C++ directly
TEST(HybridOpenFaceFactory, refusesMeaninglessOptions)
{
    double const nan = std::numeric_limits<double>::quiet_NaN();
    struct Bad
    {
        std::string key;
        double value;
    };
    for (auto const& bad :
         {Bad{"stiffness", -0.1}, Bad{"stiffness", nan}, Bad{"max_amplitude", 1.0},
          Bad{"max_amplitude", 1.5}, Bad{"max_amplitude", 0.0}, Bad{"max_amplitude", nan},
          Bad{"wave_memory", -1.0}, Bad{"wave_memory", nan}, Bad{"total_pressure", nan}})
    {
        EXPECT_THROW(create(openDictWith(bad.key, bad.value)), std::runtime_error)
            << bad.key << " = " << bad.value;
    }
}


TEST(HybridOpenFaceFactory, aStiffFaceNeedsAPositiveTotalPressure)
{
    EXPECT_THROW(create(openDictWith("stiffness", 0.5)), std::runtime_error);

    auto negativePressure              = openDictWith("stiffness", 0.5);
    negativePressure["total_pressure"] = -1.0;
    EXPECT_THROW(create(negativePressure), std::runtime_error);

    auto withPressure              = openDictWith("stiffness", 0.5);
    withPressure["total_pressure"] = 1.0;
    EXPECT_NO_THROW(create(withPressure));

    // stiffness 0 is the mirror: no reference to pull to
    EXPECT_NO_THROW(create(openDictWith("stiffness", 0.)));
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
