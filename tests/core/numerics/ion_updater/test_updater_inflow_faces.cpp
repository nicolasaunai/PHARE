// What an inflow face lets in, on each of the 4 faces of a 2D patch and at interpolation orders
// 1, 2 and 3. Real IonUpdater, E = B = 0 (straight lines). Same physics as
// test_updater_inflow_flux.cpp (1D, x-lower, order 1), see the formulas in FaceFlux.
//
// One patch, 20 cells along the normal, 24 along the face, empty at the start. The stock is drawn
// only in front of a strip of 4 cells in the middle of the face:
//
//     along the face
//       23 ┤        │
//          │        │  domain (empty at t = 0)
//       13 ┤ ██████ │  ← the particles come in here, and stay far from the other faces
//       10 ┤ ██████ │     during the run (10 cells of margin, a particle moves at most 6)
//        0 ┤        │
//          stock    face
//
// Why a strip: a particle that enters near the end of the face would leave the patch along the
// face, and the count of what came in would be wrong. With the strip, nothing leaves: every domain
// particle came in through the face. The stock particles that drift along the face out of the
// strip are erased after each step, as the Leavers of a neighbour face box would.
//
// The stock is particle_ghost_width cells thick: 1 at order 1, 2 at orders 2 and 3. Here
// (u + 5 vth) dt = 0.055 < dx = 0.1: no particle can come from further than the stock.

#include "inflow_updater_fixture.hpp"

#include "gtest/gtest.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <type_traits>
#include <vector>

using namespace PHARE::core;
using namespace PHARE::core::inflow_test;

namespace
{
int constexpr nNormal = 20; // cells along the normal
int constexpr nAlong  = 24; // cells along the face
int constexpr stripLo = 10;
int constexpr stripHi = 13;
int constexpr stripLength = stripHi - stripLo + 1;

/** The plasma of one population of the wind, in the frame of the face. */
struct Wind
{
    double n;
    double un;  // velocity along the inward normal
    double ut;  // velocity along the face
    double vth; // isotropic thermal velocity
    std::uint32_t ppc;

    FaceFlux flux() const { return {n, un, vth, 2. * vth * vth + ut * ut}; }

    std::array<double, 3> velocity(Face const& face) const
    {
        std::array<double, 3> V{0., 0., 0.};
        V[face.axis]    = face.inward() * un;
        V[face.along()] = ut;
        return V;
    }
};

/** What came in through the face, per unit time and unit area of the face. */
struct Measured
{
    double number = 0., momentum = 0., energy = 0.;
    double meanVn = 0.;             // mean inward normal velocity of the particles that came in
    double meanVt = 0., sdVt = 0.;  // along the face
    double meanVz = 0., sdVz = 0.;
    std::size_t count = 0;
    std::vector<std::size_t> perStep;
    // smallest and largest velocity component over the particles that came in
    std::array<double, 3> vMin{1e300, 1e300, 1e300}, vMax{-1e300, -1e300, -1e300};
};

template<std::size_t interp>
typename Setup2D<interp>::Box_t patchBox(Face const& face)
{
    typename Setup2D<interp>::Box_t box{{0, 0}, {0, 0}};
    box.upper[face.axis]    = nNormal - 1;
    box.upper[face.along()] = nAlong - 1;
    return box;
}

/**
 * Run @p nSteps steps with an inflow face @p face whose wind is @p winds (one per population)
 * and return, per population, what came in.
 */
template<std::size_t interp>
std::vector<Measured> runStrip(Face const& face, std::vector<Wind> const& winds,
                               std::size_t const nSteps, double const dt = 0.01,
                               std::uint64_t const seed = 42)
{
    using S         = Setup2D<interp>;
    int constexpr w = S::ghostWidth;

    std::vector<std::string> names;
    for (std::size_t i = 0; i < winds.size(); ++i)
        names.push_back(i == 0 ? "protons" : "pop" + std::to_string(i));

    auto const box = patchBox<interp>(face);
    World<interp> world{names, {box}};
    world.dt       = dt;
    world.copyPush = false; // only the real push moves particles: the copies change nothing here

    std::vector<std::unique_ptr<typename S::Inflow_t>> inflows;
    auto const strip = beyond(box, face, w, stripLo, stripHi);
    for (std::size_t i = 0; i < winds.size(); ++i)
    {
        auto const& wd = winds[i];
        inflows.push_back(std::make_unique<typename S::Inflow_t>(
            wd.n, wd.velocity(face), std::array<double, 3>{wd.vth, wd.vth, wd.vth},
            ParticleBoundaryInfo{names[i], wd.ppc, seed}));
        world.rules[0].push_back({inflows.back().get(), i, face.location, strip});
    }

    // the stock cells of the face outside the strip: what a neighbour face box would empty
    auto const sideA = beyond(box, face, w, -w, stripLo - 1);
    auto const sideB = beyond(box, face, w, stripHi + 1, nAlong - 1 + w);

    std::vector<Measured> out(winds.size());
    world.init(0.);
    for (std::size_t step = 1; step <= nSteps; ++step)
    {
        std::vector<std::size_t> before;
        for (auto const& pop : world.patches[0]->pops)
            before.push_back(pop->domain.size());

        world.step(step * dt);

        for (std::size_t i = 0; i < winds.size(); ++i)
        {
            auto& pop = *world.patches[0]->pops[i];
            pop.levelGhost.erase_in(sideA);
            pop.levelGhost.erase_in(sideB);
            out[i].perStep.push_back(pop.domain.size() - before[i]);
        }
    }

    // a weight is a density times a cell: weight * dx * dy is a number of physical particles.
    // Per unit area of the face (stripLength * dx) and unit time:
    double const toFlux = (dx * dx) / (stripLength * dx) / (nSteps * dt);
    for (std::size_t i = 0; i < winds.size(); ++i)
    {
        auto& m          = out[i];
        auto const& dom  = world.patches[0]->pops[i]->domain;
        m.count          = dom.size();
        double sumVt2 = 0., sumVz2 = 0.;
        for (auto const& p : dom)
        {
            double const vn = face.inward() * p.v[face.axis];
            double const v2 = p.v[0] * p.v[0] + p.v[1] * p.v[1] + p.v[2] * p.v[2];
            m.number += p.weight;
            m.momentum += p.weight * vn;
            m.energy += p.weight * 0.5 * v2;
            m.meanVn += vn;
            m.meanVt += p.v[face.along()];
            m.meanVz += p.v[2];
            sumVt2 += p.v[face.along()] * p.v[face.along()];
            sumVz2 += p.v[2] * p.v[2];
            for (std::size_t c = 0; c < 3; ++c)
            {
                m.vMin[c] = std::min(m.vMin[c], p.v[c]);
                m.vMax[c] = std::max(m.vMax[c], p.v[c]);
            }
        }
        m.number *= toFlux;
        m.momentum *= toFlux;
        m.energy *= toFlux;
        if (m.count > 0)
        {
            m.meanVn /= m.count;
            m.meanVt /= m.count;
            m.meanVz /= m.count;
            m.sdVt = std::sqrt(sumVt2 / m.count - m.meanVt * m.meanVt);
            m.sdVz = std::sqrt(sumVz2 / m.count - m.meanVz * m.meanVz);
        }
    }
    return out;
}

void print(char const* what, std::size_t interp, Face const& face, Measured const& m,
           FaceFlux const& expected)
{
    std::cout << "[measured] " << what << " order " << interp << " " << face.name
              << ": particles in " << m.count << " | flux " << m.number << " (expected "
              << expected.number() << ") | momentum " << m.momentum << " (" << expected.momentum()
              << ") | energy " << m.energy << " (" << expected.energy() << ") | <vn> "
              << m.meanVn << " (" << expected.meanVn() << ")\n";
}

} // namespace



template<typename T>
struct InflowFaces : testing::Test
{
    static constexpr std::size_t interp = T::value;
};
using Orders = testing::Types<std::integral_constant<std::size_t, 1>,
                              std::integral_constant<std::size_t, 2>,
                              std::integral_constant<std::size_t, 3>>;
TYPED_TEST_SUITE(InflowFaces, Orders);


// A1 + A2: number, normal momentum and energy that come in, on the 4 faces. The drift is half the
// thermal velocity: the thermal part of each flux matters, so a wrong formula, a wrong sign at an
// upper face or a stock of the wrong thickness shows.
TYPED_TEST(InflowFaces, letsInTheFluxesOfADriftingMaxwellianOnEveryFace)
{
    constexpr auto interp = TestFixture::interp;
    Wind const wind{1., 0.5, 0., 1., 2500};
    auto const expected = wind.flux();

    for (auto const& face : faces2D)
    {
        SCOPED_TRACE(std::string{face.name} + ", order " + std::to_string(interp));
        auto const m = runStrip<interp>(face, {wind}, 20)[0];
        print("A1", interp, face, m, expected);

        // about 14000 particles come in: about 1 % of statistical error on the number
        EXPECT_NEAR(expected.number(), m.number, 0.04 * expected.number());
        EXPECT_NEAR(expected.momentum(), m.momentum, 0.04 * expected.momentum());
        EXPECT_NEAR(expected.energy(), m.energy, 0.05 * expected.energy());
        EXPECT_NEAR(expected.meanVn(), m.meanVn, 0.03);

        // along the face and along z, crossing changes nothing: the Maxwellian stays
        EXPECT_NEAR(0., m.meanVt, 0.03);
        EXPECT_NEAR(0., m.meanVz, 0.03);
        EXPECT_NEAR(wind.vth, m.sdVt, 0.03);
        EXPECT_NEAR(wind.vth, m.sdVz, 0.03);

        // a new stock at each step: the same stock would let in the same count at every step
        std::size_t sameAsFirst = 0;
        for (auto const c : m.perStep)
            sameAsFirst += (c == m.perStep[0]);
        EXPECT_LT(sameAsFirst, m.perStep.size());
    }
}


// A1, thick stock: at orders 2 and 3 the stock is 2 cells thick. Above, nothing crosses more
// than 1 cell per step, so the second cell is never used. Here u dt = 1.2 dx:
//
//     stock cell 2 │ stock cell 1 │ face
//          ●───────────────────────▶      a particle 1.2 dx away still comes in
//
// A 1-cell stock could give at most n dx / dt = 10 per unit time; the formula gives 12. The run
// is short (8 steps) so that nothing reaches the far face. Order 1 with the same wind is the
// known gap B7 (test-updater-inflow-known-gaps).
template<std::size_t interp>
void bothStockCellsSendParticles()
{
    static_assert(Setup2D<interp>::ghostWidth == 2);
    Wind const wind{1., 12., 0., 1., 500}; // (u + 5 vth) dt = 0.17 < 2 dx
    auto const expected = wind.flux();

    for (auto const& face : faces2D)
    {
        SCOPED_TRACE(std::string{face.name} + ", order " + std::to_string(interp));
        auto const m = runStrip<interp>(face, {wind}, 8)[0];
        print("A1 thick stock (u dt = 1.2 dx)", interp, face, m, expected);
        EXPECT_NEAR(expected.number(), m.number, 0.04 * expected.number());
        EXPECT_NEAR(expected.momentum(), m.momentum, 0.04 * expected.momentum());
        EXPECT_NEAR(expected.meanVn(), m.meanVn, 0.03);
    }
}
TEST(InflowThickStock, bothStockCellsSendParticlesAtOrder2)
{
    bothStockCellsSendParticles<2>();
}
TEST(InflowThickStock, bothStockCellsSendParticlesAtOrder3)
{
    bothStockCellsSendParticles<3>();
}


// A3: a cold beam (vth = 0). Every particle moves at V exactly, and the face lets in n u, the
// flux of a beam. A draw with a zero thermal velocity must give v = V, not a NaN or a crash.
TEST(InflowColdBeam, letsInNUAndEveryParticleMovesAtV)
{
    Wind const wind{1., 0.5, 0.2, 0., 2500};
    auto const expected = wind.flux();
    auto const& face    = faces2D[0];
    auto const V        = wind.velocity(face);

    auto const m = runStrip<1>(face, {wind}, 20)[0];
    print("A3 cold beam", 1, face, m, expected);

    // the stock is drawn uniformly in the cell: u dt / dx = 5 % of it crosses at each step, so
    // the count is random (binomial, about 1 %), the velocity is not
    EXPECT_NEAR(expected.number(), m.number, 0.04 * expected.number());
    ASSERT_GT(m.count, 0u);
    // every particle, every component: exactly V (a mean would add rounding errors)
    for (std::size_t c = 0; c < 3; ++c)
    {
        EXPECT_EQ(V[c], m.vMin[c]) << "component " << c;
        EXPECT_EQ(V[c], m.vMax[c]) << "component " << c;
    }
}


// B1: a wind with no velocity along the normal (V_n = 0, possibly a velocity along the face) is a
// thermal source: only the thermal motion carries particles in, n vth phi(0) = n vth / sqrt(2 pi)
// per unit time and area.
TEST(InflowThermalSource, withNoNormalVelocityLetsInTheThermalFluxOnly)
{
    for (double const ut : {0., 0.7})
    {
        SCOPED_TRACE("velocity along the face " + std::to_string(ut));
        Wind const wind{1., 0., ut, 1., 2500};
        auto const expected = wind.flux();
        EXPECT_NEAR(1. / std::sqrt(2. * std::numbers::pi), expected.number(), 1e-12);

        auto const& face = faces2D[0];
        auto const m     = runStrip<1>(face, {wind}, 20)[0];
        print("B1 thermal source", 1, face, m, expected);

        EXPECT_NEAR(expected.number(), m.number, 0.04 * expected.number());
        EXPECT_NEAR(expected.meanVn(), m.meanVn, 0.03); // vth sqrt(pi / 2) = 1.25
        EXPECT_NEAR(ut, m.meanVt, 0.03);
    }
}


// A4: two wind populations with their own density, velocity, thermal velocity and particles per
// cell. Each one comes in at its own flux. The same seed is given to both: they must still get
// different particles (the population name is in the key of the draw).
TEST(InflowTwoPopulations, eachComesInAtItsOwnFlux)
{
    Wind const protons{1., 0.5, 0.2, 1., 2500};
    Wind const alphas{0.1, 0.8, -0.3, 0.5, 1500};
    auto const& face = faces2D[0];

    auto const m = runStrip<1>(face, {protons, alphas}, 20);
    print("A4 protons", 1, face, m[0], protons.flux());
    print("A4 alphas", 1, face, m[1], alphas.flux());

    for (auto const& [wind, meas, name] :
         {std::tuple{protons, m[0], "protons"}, std::tuple{alphas, m[1], "alphas"}})
    {
        SCOPED_TRACE(name);
        auto const expected = wind.flux();
        EXPECT_NEAR(expected.number(), meas.number, 0.04 * expected.number());
        EXPECT_NEAR(expected.momentum(), meas.momentum, 0.04 * expected.momentum());
        EXPECT_NEAR(expected.meanVn(), meas.meanVn, 0.03 * wind.vth / 1. + 0.01);
        EXPECT_NEAR(wind.ut, meas.meanVt, 0.03 * wind.vth + 0.01);
        EXPECT_NEAR(wind.vth, meas.sdVt, 0.03 * wind.vth + 0.01);
    }
}

TEST(InflowTwoPopulations, sameSeedGivesDifferentParticles)
{
    using S = Setup2D<1>;
    S::Box_t const box{{0, 0}, {9, 7}};
    S::GridLayout layout{{dx, dx}, {10u, 8u}, {0., 0.}, box};
    auto const ghost = faceGhostBox(box, faces2D[0], S::ghostWidth);

    S::Inflow_t protons{1., {0.5, 0., 0.}, {1., 1., 1.}, ParticleBoundaryInfo{"protons", 10, 42}};
    S::Inflow_t alphas{1., {0.5, 0., 0.}, {1., 1., 1.}, ParticleBoundaryInfo{"alphas", 10, 42}};

    auto const draw = [&](S::Inflow_t& inflow) {
        S::ParticleArray domain{grow(box, 2)}, patchGhost{grow(box, 2)}, stock{grow(box, 2)};
        S::Grid rho{"rho", HybridQuantity::Scalar::rho,
                    layout.allocSize(HybridQuantity::Scalar::rho), 0.};
        UsableVecField<2> F{"F", layout, HybridQuantity::Vector::V};
        S::Condition_t::data_type data{domain, patchGhost, stock, *rho, F};
        inflow.apply(ParticleBoundaryStage::Init, data, BoundaryLocation::XLower, ghost, layout,
                     0.);
        std::vector<S::Particle_t> out(stock.begin(), stock.end());
        sortParticles(out);
        return out;
    };
    auto const a = draw(protons);
    auto const b = draw(alphas);
    ASSERT_EQ(a.size(), b.size());
    std::size_t same = 0;
    for (std::size_t i = 0; i < a.size(); ++i)
        same += (a[i].delta == b[i].delta and a[i].v == b[i].v);
    EXPECT_EQ(0u, same);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
