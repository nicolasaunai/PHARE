// What leaves through an outflow face, on each of the 4 faces of a 2D patch and at interpolation
// orders 1, 2 and 3. Real IonUpdater, E = 0. Mirror of test_updater_inflow_faces.cpp.
//
// One patch, 30 cells along the normal, 44 along the face. A uniform plasma is loaded in the patch
// cells (nothing beyond the faces). The outflow face lets out what crosses it and sends nothing
// back:
//
//      along the face
//        43 ┤                 │
//        29 ┤          ███████│  plasma (P1, P2): 12 cells deep, cells 14 to 29 along the face
//        14 ┤          ███████│  → out: flux, momentum, energy of the outgoing half-Maxwellian
//         0 ┤                 │
//           far face        outflow face
//
// P1  the number, normal momentum and energy that leave, against the drifting-Maxwellian formula
//     (FaceFlux, the same as what an inflow face lets in, with the drift taken outward)
// P2  with B, particles gyrate: one that leaves would come back in a real plasma. Here it never
//     does (each particle has its own weight, used as a label), and nothing is kept beyond the face
// P3  plasma at rest everywhere: the density and the flux at the nodes near the face follow the
//     free-streaming profile, the face nodes once completed by the condition included
//
// In 20 steps of 0.01 a particle moves at most (u + 5 vth) 0.2 = 1.1 = 11 cells: from 12 cells deep
// nothing reaches the far face, and the plasma keeps 14 cells of margin along the face. So in P1
// and P2 every particle that is gone left through the outflow face.

#include "inflow_updater_fixture.hpp"

#include "core/numerics/boundary_condition/particle_boundary_condition_outflow.hpp"

#include "gtest/gtest.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <random>
#include <set>
#include <string>
#include <type_traits>

using namespace PHARE::core;
using namespace PHARE::core::inflow_test;

namespace
{
int constexpr nNormal = 30; // cells along the normal
int constexpr nAlong  = 44; // cells along the face
int constexpr stripLo = 14;
int constexpr stripHi = 29;
int constexpr depth   = 12; // cells of plasma from the face (P1, P2)

template<std::size_t interp>
using Outflow_t = ParticleBoundaryConditionOutflow<typename Setup2D<interp>::ParticleArray,
                                                   typename Setup2D<interp>::Field_t,
                                                   typename Setup2D<interp>::GridLayout>;

template<typename Box_t>
Box_t patchBox(Face const& face)
{
    Box_t box{{0, 0}, {0, 0}};
    box.upper[face.axis]    = nNormal - 1;
    box.upper[face.along()] = nAlong - 1;
    return box;
}

/** the cells @p cells deep from @p face, from @p lo to @p hi along it */
template<typename Box_t>
Box_t nearFace(Face const& face, int const cells, int const lo, int const hi)
{
    Box_t b{{0, 0}, {0, 0}};
    b.lower[face.axis]    = face.side < 0 ? 0 : nNormal - cells;
    b.upper[face.axis]    = face.side < 0 ? cells - 1 : nNormal - 1;
    b.lower[face.along()] = lo;
    b.upper[face.along()] = hi;
    return b;
}

/**
 * Load a drifting Maxwellian (density n, velocity V, thermal velocity vth, ppc per cell) in the
 * cells of @p cells, each particle in the patch that holds its cell. Each cell has its own random
 * sequence: the particles do not depend on how the domain is cut into patches. With @p label, each
 * particle gets its own weight, n / ppc (1 + 1e-9 id): the pusher keeps the weight, so it names the
 * particle.
 */
template<std::size_t interp, typename Box_t>
std::size_t load(World<interp>& world, Box_t const& cells, double const n,
                 std::array<double, 3> const& V, double const vth, std::uint32_t const ppc,
                 bool const label = false, std::uint32_t const seed = 7)
{
    using Particle_t = typename Setup2D<interp>::Particle_t;
    std::size_t id   = 0;
    for (int i = cells.lower[0]; i <= cells.upper[0]; ++i)
        for (int j = cells.lower[1]; j <= cells.upper[1]; ++j)
        {
            std::seed_seq seq{seed, static_cast<std::uint32_t>(i + 1000),
                              static_cast<std::uint32_t>(j + 1000)};
            std::mt19937_64 gen{seq};
            std::uniform_real_distribution<double> uniform{0., 1.};
            std::normal_distribution<double> normal{0., 1.};

            std::array<int, 2> const cell{i, j};
            auto* owner = &world.patches[0]->pops[0]->domain;
            for (auto& patch : world.patches)
                if (isIn(cell, patch->box))
                    owner = &patch->pops[0]->domain;

            for (std::uint32_t k = 0; k < ppc; ++k)
            {
                std::array<double, 3> v{};
                for (std::size_t c = 0; c < 3; ++c)
                    v[c] = V[c] + vth * normal(gen);
                std::array<double, 2> const delta{uniform(gen), uniform(gen)};
                double const w = n / ppc * (label ? 1. + 1e-9 * static_cast<double>(id) : 1.);
                owner->push_back(Particle_t{w, cell, delta, v});
                ++id;
            }
        }
    return id;
}

/** sums over particles: weight, weight * outward normal velocity, weight * v^2 / 2 */
struct Sums
{
    double number = 0., momentum = 0., energy = 0.;
};

template<typename Particles>
Sums sums(Particles const& particles, Face const& face)
{
    Sums s;
    for (auto const& p : particles)
    {
        double const out = face.side * p.v[face.axis];
        double const v2  = p.v[0] * p.v[0] + p.v[1] * p.v[1] + p.v[2] * p.v[2];
        s.number += p.weight;
        s.momentum += p.weight * out;
        s.energy += p.weight * 0.5 * v2;
    }
    return s;
}

/** centred B-spline shape of interpolation order @p order, @p s in cells */
double bspline(std::size_t const order, double const s)
{
    double const a = std::abs(s);
    if (order == 1)
        return a < 1. ? 1. - a : 0.;
    if (order == 2)
        return a <= 0.5 ? 0.75 - a * a : (a < 1.5 ? 0.5 * (1.5 - a) * (1.5 - a) : 0.);
    return a <= 1. ? 2. / 3. - a * a + 0.5 * a * a * a : (a < 2. ? (2. - a) * (2. - a) * (2. - a) / 6. : 0.);
}

/** what a node k cells from the face reads for a profile f(d) (d in cells from the face, f = 0
 * beyond the face), divided by the part of its shape inside the domain: what the outflow face
 * gives after completing the node */
template<typename Fn>
double completedNode(std::size_t const order, std::size_t const k, double const insideFraction,
                     Fn&& f)
{
    int constexpr nq    = 40000;
    double const lo     = std::max(0., static_cast<double>(k) - 2.);
    double const hi     = static_cast<double>(k) + 2.;
    double const h      = (hi - lo) / nq;
    double sum          = 0.;
    for (int q = 0; q < nq; ++q)
    {
        double const d = lo + (q + 0.5) * h;
        sum += bspline(order, d - static_cast<double>(k)) * f(d) * h;
    }
    return sum / insideFraction;
}

} // namespace



template<typename T>
struct OutflowFaces : testing::Test
{
    static constexpr std::size_t interp = T::value;
    using S                             = Setup2D<interp>;
    using Box_t                         = typename S::Box_t;

    /** a world of one patch with an outflow condition on @p face */
    struct OneFace
    {
        World<interp> world;
        Outflow_t<interp> outflow;

        OneFace(Face const& face, double const dt)
            : world{{"protons"}, {patchBox<Box_t>(face)}}
        {
            world.dt = dt;
            world.rules[0].push_back({&outflow, 0, face.location,
                                      faceGhostBox(world.patches[0]->box, face, S::ghostWidth)});
        }
        auto& pop() { return *world.patches[0]->pops[0]; }
    };
};
using Orders = testing::Types<std::integral_constant<std::size_t, 1>,
                              std::integral_constant<std::size_t, 2>,
                              std::integral_constant<std::size_t, 3>>;
TYPED_TEST_SUITE(OutflowFaces, Orders);


// P1: number, normal momentum and energy that leave, on the 4 faces. The drift (outward) is half
// the thermal velocity, so the thermal part of each flux matters: a wrong sign at an upper face, or
// particles kept or sent back, would show.
TYPED_TEST(OutflowFaces, letsOutTheFluxesOfADriftingMaxwellianOnEveryFace)
{
    constexpr auto interp = TestFixture::interp;
    using Box_t           = typename TestFixture::Box_t;
    double const n = 1., u = 0.5, vth = 1., dt = 0.01;
    std::size_t const nSteps = 20;
    FaceFlux const expected{n, u, vth, 2. * vth * vth};

    for (auto const& face : faces2D)
    {
        SCOPED_TRACE(std::string{face.name} + ", order " + std::to_string(interp));
        typename TestFixture::OneFace w{face, dt};
        std::array<double, 3> V{0., 0., 0.};
        V[face.axis] = face.side * u; // outward
        load(w.world, nearFace<Box_t>(face, depth, stripLo, stripHi), n, V, vth, 400);

        auto const before = sums(w.pop().domain, face);
        w.world.init(0.);
        for (std::size_t step = 1; step <= nSteps; ++step)
            w.world.step(step * dt);
        auto const after = sums(w.pop().domain, face);

        // per unit area of the face (16 cells) and unit time; weight * dx * dy = particles
        double const toFlux   = (dx * dx) / ((stripHi - stripLo + 1) * dx) / (nSteps * dt);
        double const number   = (before.number - after.number) * toFlux;
        double const momentum = (before.momentum - after.momentum) * toFlux;
        double const energy   = (before.energy - after.energy) * toFlux;
        std::cout << "[measured] P1 order " << interp << " " << face.name << ": flux " << number
                  << " (expected " << expected.number() << ") | momentum " << momentum << " ("
                  << expected.momentum() << ") | energy " << energy << " (" << expected.energy()
                  << ")\n";

        // about 9000 particles leave: about 1 % of statistical error on the number
        EXPECT_NEAR(expected.number(), number, 0.04 * expected.number());
        EXPECT_NEAR(expected.momentum(), momentum, 0.04 * expected.momentum());
        EXPECT_NEAR(expected.energy(), energy, 0.05 * expected.energy());
    }
}


// P2 (and C5): with B along z, the particles gyrate (radius vth / B = 0.2 = 2 cells, period
// 2 pi / 5 = 126 steps). Half of a turn after leaving, a particle would be back in a real plasma.
// Here a particle that left is never seen again, and after each step nothing is kept beyond the
// face: the stock stays empty, the patch ghosts are emptied, every domain particle is in the patch.
TYPED_TEST(OutflowFaces, aParticleThatLeavesNeverComesBack)
{
    constexpr auto interp = TestFixture::interp;
    using Box_t           = typename TestFixture::Box_t;
    double const dt       = 0.01;

    for (auto const& face : faces2D)
    {
        SCOPED_TRACE(std::string{face.name} + ", order " + std::to_string(interp));
        typename TestFixture::OneFace w{face, dt};
        auto& patch = *w.world.patches[0];
        auto& bz    = patch.B.super()[2];
        std::fill(bz.data(), bz.data() + bz.size(), 5.);

        load(w.world, nearFace<Box_t>(face, depth, stripLo, stripHi), 1., {0., 0., 0.}, 1., 100,
             /*label=*/true);
        std::set<double> present, gone;
        for (auto const& p : w.pop().domain)
            present.insert(p.weight);
        ASSERT_EQ(w.pop().domain.size(), present.size()); // the labels are all different

        w.world.init(0.);
        std::size_t back = 0, outside = 0, kept = 0;
        for (std::size_t step = 1; step <= 60; ++step)
        {
            w.world.step(step * dt);
            std::set<double> now;
            for (auto const& p : w.pop().domain)
            {
                now.insert(p.weight);
                back += gone.count(p.weight);
                outside += !isIn(p.iCell, patch.box);
            }
            for (auto const label : present)
                if (!now.count(label))
                    gone.insert(label);
            present = now;
            kept += w.pop().levelGhost.size() + w.pop().patchGhost.size();
        }
        std::cout << "[measured] P2 order " << interp << " " << face.name << ": left "
                  << gone.size() << ", came back " << back << "\n";
        EXPECT_GT(gone.size(), 1000u); // the test has particles that leave and turn
        EXPECT_EQ(0u, back);
        EXPECT_EQ(0u, outside);
        EXPECT_EQ(0u, kept);
    }
}


// P3: a plasma at rest fills the patch. Nothing comes in through the face, so after a time t the
// density at d from the face is made of the particles that were not beyond it:
//
//     n(d, t) = n Phi( (u + d / t) / vth )              u: the drift, outward (here 0.3)
//     F(d, t) = n [ u Phi(z) + vth phi(z) ]  outward,  z = (u + d / t) / vth
//
// At the face the density is n Phi(u / vth) = 0.62: only the particles moving out are left. The
// nodes read the profile through their shape; the nodes the face cuts are completed (divided by
// the inside part of their shape). Measured: the mean over 17 nodes along the face, far from the
// ends (the side faces empty the plasma there too). Counting noise: about 0.01 on n, 0.012 on F.
TYPED_TEST(OutflowFaces, theFaceNodesReadTheFreeStreamingProfile)
{
    constexpr auto interp = TestFixture::interp;
    using Box_t           = typename TestFixture::Box_t;
    using Outflow         = Outflow_t<interp>;
    double const n = 1., u = 0.3, vth = 1., dt = 0.01;
    std::size_t const nSteps = 20;
    double const t           = nSteps * dt;
    int const jLo = 14, jHi = 30; // 14 cells from the ends: the side faces empty 10 at most

    auto const density = [&](double const d) { return n * Phi((u + d * dx / t) / vth); };
    auto const flux    = [&](double const d) {
        double const z = (u + d * dx / t) / vth;
        return n * (u * Phi(z) + vth * phi(z));
    };

    for (auto const& face : faces2D)
    {
        SCOPED_TRACE(std::string{face.name} + ", order " + std::to_string(interp));
        typename TestFixture::OneFace w{face, dt};
        std::array<double, 3> V{0., 0., 0.};
        V[face.axis] = face.side * u;
        load(w.world, nearFace<Box_t>(face, nNormal, 0, nAlong - 1), n, V, vth, 600);

        w.world.init(0.);
        for (std::size_t step = 1; step <= nSteps; ++step)
            w.world.step(step * dt);

        auto const& layout = w.world.patches[0]->layout;
        auto& P            = w.pop();
        auto const normal  = static_cast<Direction>(face.axis);
        auto const along   = static_cast<Direction>(face.along());
        auto const first   = face.side < 0 ? layout.physicalStartIndex(QtyCentering::primal, normal)
                                           : layout.physicalEndIndex(QtyCentering::primal, normal);
        auto const start   = layout.physicalStartIndex(QtyCentering::primal, along);

        for (std::size_t k = 0; k < 6; ++k)
        {
            double meanN = 0., meanF = 0.;
            for (int j = jLo; j <= jHi; ++j)
            {
                std::array<std::uint32_t, 2> ix{};
                ix[face.axis]    = face.side < 0 ? first + k : first - k;
                ix[face.along()] = start + j;
                meanN += (*P.density)(ix[0], ix[1]);
                meanF += face.side * P.flux[face.axis](ix[0], ix[1]);
            }
            meanN /= (jHi - jLo + 1);
            meanF /= (jHi - jLo + 1);
            double const f     = Outflow::insideFraction(k);
            double const expN  = completedNode(interp, k, f, density);
            double const expF  = completedNode(interp, k, f, flux);
            std::cout << "[measured] P3 order " << interp << " " << face.name << " node " << k
                      << ": n " << meanN << " (expected " << expN << ") | F out " << meanF
                      << " (" << expF << ")\n";
            EXPECT_NEAR(expN, meanN, 0.03) << "node " << k;
            EXPECT_NEAR(expF, meanF, 0.04) << "node " << k;
        }
    }
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
