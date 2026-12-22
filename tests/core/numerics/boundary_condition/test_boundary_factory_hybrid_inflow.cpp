// What the BoundaryFactory builds for a hybrid inflow face.
//
//     fields      rho  -> None            (the particles give the moments)
//                 B    -> DivergenceFreeTransverseDirichlet, with the B of the face
//                 E    -> Dirichlet, E = -V_q x B: B of the face, V_q the charge-weighted
//                         velocity of the wind, sum q n V / sum q n (windChargeVelocity)
//     particles   a population listed in "populations" -> Inflow, with its own n, V, vth
//                 a population not listed               -> Outflow
//
// The dict is built as pyphare/pharein/boundary.py writes it (SuperMagnetofastHybridInflowBoundary
// .populate_dict).

#include "core/boundary/boundary_factory.hpp"
#include "core/data/particles/particle_array.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition_inflow.hpp"
#include "initializer/data_provider.hpp"

#include "hybrid_bc_test_fixtures.hpp"

#include "gtest/gtest.h"

#include <algorithm>
#include <array>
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
std::vector<Vector> const vectors{Vector::B, Vector::E, Vector::V};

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

// the face type and B, no population yet (pyphare writes no face velocity: one per population)
PHAREDict baseDict(bool const withB = true)
{
    PHAREDict dict;
    dict["type"] = static_cast<int>(BoundaryType::SuperMagnetofastHybridInflow);
    if (withB)
        addVector(dict, "B", faceB);
    return dict;
}

PHAREDict inflowDict()
{
    auto dict = baseDict();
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

} // namespace



TEST(SuperMagnetofastHybridInflowFactory, registersTheFieldConditions)
{
    auto boundary = create(inflowDict());
    ASSERT_NE(boundary, nullptr);
    EXPECT_EQ(BoundaryType::SuperMagnetofastHybridInflow, boundary->getType());

    auto rho = boundary->getFieldCondition(Scalar::rho);
    auto B   = boundary->getFieldCondition(Vector::B);
    auto E   = boundary->getFieldCondition(Vector::E);
    auto F   = boundary->getFieldCondition(Vector::V); // the ion charge flux
    ASSERT_NE(rho, nullptr);
    ASSERT_NE(B, nullptr);
    ASSERT_NE(E, nullptr);
    EXPECT_EQ(FBC::Neumann, rho->getType());
    EXPECT_EQ(FBC::DivergenceFreeTransverseDirichlet, B->getType());
    EXPECT_EQ(FBC::Dirichlet, E->getType());
    ASSERT_NE(nullptr, F);
    EXPECT_EQ(FBC::Neumann, F->getType());
}


// Ohm's law reads the ion density and charge flux one node beyond these faces too. No ion crosses a
// reflective one: its normal flux is 0 there (Symmetric)
TEST(HybridFaceFactory, theIonMomentsHaveAConditionAtReflectiveAndOpenFaces)
{
    for (auto const& [face, fluxCondition] :
         {std::pair{BoundaryType::Reflective, FBC::Symmetric}, {BoundaryType::Open, FBC::Neumann}})
    {
        PHAREDict dict;
        dict["type"]        = static_cast<int>(face);
        auto const boundary = create(dict);
        ASSERT_NE(boundary, nullptr);
        EXPECT_EQ(FBC::Neumann, boundary->getFieldCondition(Scalar::rho)->getType());
        EXPECT_EQ(fluxCondition, boundary->getFieldCondition(Vector::V)->getType());
    }
}


// the E that the boundary imposes in the ghosts of the lower face
void expectMotionalEInTheGhosts(PHAREDict const& dict, std::array<double, 3> const& B)
{
    auto boundary = create(dict);
    auto bc       = boundary->getFieldCondition(Vector::E);
    ASSERT_NE(bc, nullptr);

    GridLayout1D layout{{0.1}, {nCells}, {0.0}};
    UsableTensorField<1, 1> E{"E", layout, Vector::E};
    for (std::size_t c = 0; c < 3; ++c)
        for (std::uint32_t i = 0; i < E[c].shape()[0]; ++i)
            E[c](i) = ghostSentinel;

    bc->apply(E.super(), BoundaryLocation::XLower, lowerGhostCellBox(), layout, 0.0);

    auto const expected = motionalE(chargeVelocity(), B);
    for (std::size_t c = 0; c < 3; ++c)
    {
        auto const qty   = HybridQuantity::componentsQuantities(Vector::E)[c];
        auto const start = layout.physicalStartIndex(qty, Direction::X);
        for (std::uint32_t i = 0; i < start; ++i)
            EXPECT_DOUBLE_EQ(expected[c], E[c](i)) << "component " << c << ", ghost node " << i;
    }
}


TEST(SuperMagnetofastHybridInflowFactory, imposesTheMotionalElectricFieldInTheGhosts)
{
    expectMotionalEInTheGhosts(inflowDict(), faceB);
}


// the B of the face is the evolved field: the wind crosses the total one
TEST(SuperMagnetofastHybridInflowFactory, theMotionalElectricFieldIsThatOfTheTotalMagneticField)
{
    auto dict = inflowDict();
    addVector(dict, "external_B", {-0.6, 0.25, 2.0});

    expectMotionalEInTheGhosts(dict, {1.0 - 0.6, 0.4 + 0.25, 0.7 + 2.0});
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
    EXPECT_EQ(PBC::Outflow, bc->getType());
}


// A wind population the model does not have (a typo) is refused, among valid ones or alone. B5:
// alone, the message must name it (found in a run: the charge-weighted velocity was computed
// first, found no charge, and said so, without the name).
TEST(SuperMagnetofastHybridInflowFactory, refusesAWindPopulationTheModelDoesNotHave)
{
    for (auto dict : {inflowDict(), baseDict()})
    {
        addPopulation(dict, "protns", 1.0, protonV, protonVth);
        try
        {
            create(dict);
            ADD_FAILURE() << "no throw";
        }
        catch (std::runtime_error const& e)
        {
            EXPECT_NE(std::string::npos, std::string{e.what()}.find("protns")) << e.what();
        }
    }
}


// B3: a dict written by hand reaches the C++ without the pyphare checks. A negative density (the
// sum q n stays positive here, so the charge-weighted velocity alone does not see it) or a
// negative thermal velocity must stop the run.
TEST(SuperMagnetofastHybridInflowFactory, refusesAWindWithoutMeaning)
{
    {
        auto dict = baseDict();
        addPopulation(dict, "protons", protonN, protonV, protonVth);
        addPopulation(dict, "alpha", -0.04, alphaV, alphaVth);
        EXPECT_THROW(create(dict), std::runtime_error) << "negative density";
    }
    {
        auto dict = baseDict();
        addPopulation(dict, "protons", protonN, protonV, {0.1, -0.1, 0.1});
        EXPECT_THROW(create(dict), std::runtime_error) << "negative vth";
    }
}


TEST(SuperMagnetofastHybridInflowFactory, refusesAMissingKey)
{
    for (auto const key : {"B", "populations"})
    {
        auto dict = baseDict(std::string{key} != "B");
        if (std::string{key} != "populations")
            addPopulation(dict, "protons", 1.0, protonV, protonVth);
        EXPECT_THROW(create(dict), std::runtime_error) << "missing " << key;
    }
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
