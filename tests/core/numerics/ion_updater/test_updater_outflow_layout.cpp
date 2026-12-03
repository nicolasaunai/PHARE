// C3: the outflow face gives the same result whatever the cut of the domain into patches.
// Real IonUpdater, E = B = 0, orders 1, 2 and 3. Mirror of test_updater_inflow_layout.cpp.
//
// The same plasma (each cell has its own random sequence) fills a 24 x 24 domain whose x-lower
// and y-lower faces are outflow faces, cut into 1, 2 or 4 patches:
//
//       ┌─────────┐   ┌─────────┐   ┌────┬────┐
//       │         │   │         │   │    │    │
//       │    1    │   ├─────────┤   ├────┼────┤
//       │         │   │         │   │    │    │
//       └─────────┘   └─────────┘   └────┴────┘
//     outflow: x-lower (left) and y-lower (bottom), on each patch that touches them
//
// Each patch completes the nodes of its own rows along the face, ghost nodes at its ends included,
// and the border sums add the parts. The completion is linear, so the summed moments must not
// depend on the cut: a patch that scaled only its own nodes, or scaled a node twice, would show at
// the seams along the face (orders 2 and 3 deposit on nodes a neighbour owns). The corner node is
// scaled by both faces.
//
// The border sum is played here by adding, node by node (AMR index), what every patch holds.

#include "inflow_updater_fixture.hpp"

#include "core/numerics/boundary_condition/particle_boundary_condition_outflow.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <type_traits>
#include <vector>

using namespace PHARE::core;
using namespace PHARE::core::inflow_test;

namespace
{
int constexpr nCells = 24;

template<std::size_t interp>
using Outflow_t = ParticleBoundaryConditionOutflow<typename Setup2D<interp>::ParticleArray,
                                                   typename Setup2D<interp>::Field_t,
                                                   typename Setup2D<interp>::GridLayout>;

template<typename Box_t>
std::vector<Box_t> cut(int const nPatches)
{
    int constexpr h = nCells / 2, e = nCells - 1;
    if (nPatches == 1)
        return {Box_t{{0, 0}, {e, e}}};
    if (nPatches == 2)
        return {Box_t{{0, 0}, {e, h - 1}}, Box_t{{0, h}, {e, e}}};
    return {Box_t{{0, 0}, {h - 1, h - 1}}, Box_t{{h, 0}, {e, h - 1}}, Box_t{{0, h}, {h - 1, e}},
            Box_t{{h, h}, {e, e}}};
}

/** n per node (AMR index): density, flux x, y, z, summed over the patches */
using NodeSums = std::map<std::array<int, 2>, std::array<double, 4>>;

struct Result
{
    NodeSums nodes;
    std::size_t nParticles = 0;
};

/** @p nPatches patches, plasma in the cells [0, extent - 1]^2 with @p ppc per cell, 5 steps */
template<std::size_t interp>
Result run(int const nPatches, int const ppc = 50, int const extent = nCells)
{
    using S     = Setup2D<interp>;
    using Box_t = typename S::Box_t;

    auto const boxes = cut<Box_t>(nPatches);
    World<interp> world{{"protons"}, boxes};
    world.dt = 0.01;

    std::vector<std::unique_ptr<Outflow_t<interp>>> outflows;
    for (std::size_t ip = 0; ip < boxes.size(); ++ip)
        for (auto const& face : {faces2D[0], faces2D[2]}) // x-lower, y-lower
            if (boxes[ip].lower[face.axis] == 0)
            {
                outflows.push_back(std::make_unique<Outflow_t<interp>>());
                world.rules[ip].push_back({outflows.back().get(), 0, face.location,
                                           faceGhostBox(boxes[ip], face, S::ghostWidth)});
            }

    // n = 1, drifting toward the two outflow faces
    std::array<double, 3> const V{-0.3, -0.2, 0.1};
    for (int i = 0; i < extent; ++i)
        for (int j = 0; j < extent; ++j)
        {
            std::seed_seq seq{7u, static_cast<std::uint32_t>(i + 1000),
                              static_cast<std::uint32_t>(j + 1000)};
            std::mt19937_64 gen{seq};
            std::uniform_real_distribution<double> uniform{0., 1.};
            std::normal_distribution<double> normal{0., 1.};
            std::array<int, 2> const cell{i, j};
            for (auto& patch : world.patches)
                if (isIn(cell, patch->box))
                    for (int k = 0; k < ppc; ++k)
                    {
                        std::array<double, 3> v{};
                        for (std::size_t c = 0; c < 3; ++c)
                            v[c] = V[c] + normal(gen);
                        std::array<double, 2> const delta{uniform(gen), uniform(gen)};
                        patch->pops[0]->domain.push_back(
                            typename S::Particle_t{1. / ppc, cell, delta, v});
                    }
        }

    world.init(0.);
    for (std::size_t step = 1; step <= 5; ++step)
        world.step(step * world.dt);

    Result r;
    for (auto& patch : world.patches)
    {
        auto& P            = *patch->pops[0];
        auto const& layout = patch->layout;
        auto const s0      = layout.physicalStartIndex(QtyCentering::primal, Direction::X);
        auto const s1      = layout.physicalStartIndex(QtyCentering::primal, Direction::Y);
        auto& rho          = *P.density;
        auto const shape   = rho.shape();
        for (std::uint32_t ix = 0; ix < shape[0]; ++ix)
            for (std::uint32_t iy = 0; iy < shape[1]; ++iy)
            {
                std::array<int, 2> const amr{static_cast<int>(ix) - static_cast<int>(s0) + patch->box.lower[0],
                                             static_cast<int>(iy) - static_cast<int>(s1) + patch->box.lower[1]};
                auto& v = r.nodes[amr];
                v[0] += rho(ix, iy);
                for (std::size_t c = 0; c < 3; ++c)
                    v[1 + c] += P.flux[c](ix, iy);
            }
        r.nParticles += P.domain.size();
    }
    return r;
}

/** centred B-spline shape of interpolation order @p order, @p s in cells */
double bspline(std::size_t const order, double const s)
{
    double const a = std::abs(s);
    if (order == 1)
        return a < 1. ? 1. - a : 0.;
    if (order == 2)
        return a <= 0.5 ? 0.75 - a * a : (a < 1.5 ? 0.5 * (1.5 - a) * (1.5 - a) : 0.);
    return a <= 1. ? 2. / 3. - a * a + 0.5 * a * a * a
                   : (a < 2. ? (2. - a) * (2. - a) * (2. - a) / 6. : 0.);
}

/** node k cells from a lower outflow face, for the free-streaming profile of a plasma drifting
 * out at u (vth 1, time t): what the node reads, divided by the inside part of its shape */
double completedNode1D(std::size_t const order, std::size_t const k, double const f, double const u,
                       double const t)
{
    int constexpr nq = 40000;
    double const lo  = std::max(0., static_cast<double>(k) - 2.);
    double const h   = (static_cast<double>(k) + 2. - lo) / nq;
    double sum       = 0.;
    for (int q = 0; q < nq; ++q)
    {
        double const d = lo + (q + 0.5) * h;
        sum += bspline(order, d - static_cast<double>(k)) * Phi(u + d * dx / t) * h;
    }
    return sum / f;
}

/** largest difference between two node sums, over the nodes of both (a missing node is 0) */
double largestDifference(NodeSums const& a, NodeSums const& b)
{
    std::set<std::array<int, 2>> keys;
    for (auto const& [k, _] : a)
        keys.insert(k);
    for (auto const& [k, _] : b)
        keys.insert(k);
    double worst = 0.;
    for (auto const& k : keys)
    {
        std::array<double, 4> va{}, vb{};
        if (auto it = a.find(k); it != a.end())
            va = it->second;
        if (auto it = b.find(k); it != b.end())
            vb = it->second;
        for (std::size_t c = 0; c < 4; ++c)
            worst = std::max(worst, std::abs(va[c] - vb[c]));
    }
    return worst;
}

} // namespace



template<typename T>
struct OutflowLayout : testing::Test
{
    static constexpr std::size_t interp = T::value;
};
using Orders = testing::Types<std::integral_constant<std::size_t, 1>,
                              std::integral_constant<std::size_t, 2>,
                              std::integral_constant<std::size_t, 3>>;
TYPED_TEST_SUITE(OutflowLayout, Orders);


TYPED_TEST(OutflowLayout, theMomentsAfterTheBorderSumsDoNotDependOnThePatches)
{
    constexpr auto interp = TestFixture::interp;
    auto const one        = run<interp>(1);

    for (int const nPatches : {2, 4})
    {
        SCOPED_TRACE(std::to_string(nPatches) + " patches, order " + std::to_string(interp));
        auto const other = run<interp>(nPatches);
        double const diff = largestDifference(one.nodes, other.nodes);
        std::cout << "[measured] C3 order " << interp << ", " << nPatches
                  << " patches: particles " << other.nParticles << " (1 patch: "
                  << one.nParticles << ") | largest node difference " << diff << "\n";
        EXPECT_EQ(one.nParticles, other.nParticles);
        EXPECT_LT(diff, 1e-12); // round-off only: the sums are added in another order
    }
}


// C4 (corner of two outflow faces): the profile near the corner is the product of the two 1D
// free-streaming profiles (n Phi((u_x + d_x / t) / vth) Phi((u_y + d_y / t) / vth)), and the shape
// of a node is a product too. So the corner node, scaled by both faces (x 4 at its k = 0), and
// its neighbours read the product of the 1D completed values. Plasma in a 10 x 10 corner only,
// 4000 per cell (in 5 steps a particle moves at most 2.5 cells: the far edges do not reach the
// nodes checked).
TYPED_TEST(OutflowLayout, theCornerNodeIsCompletedByBothFaces)
{
    constexpr auto interp = TestFixture::interp;
    using Outflow         = Outflow_t<interp>;
    auto const r          = run<interp>(1, 4000, 10);
    double const t        = 5 * 0.01;
    for (auto const& [i, j] : {std::pair{0, 0}, std::pair{1, 0}, std::pair{0, 1}, std::pair{1, 1}})
    {
        double const expected
            = completedNode1D(interp, i, Outflow::insideFraction(i), 0.3, t)
              * completedNode1D(interp, j, Outflow::insideFraction(j), 0.2, t);
        double const measured = r.nodes.at({i, j})[0];
        std::cout << "[measured] C4 order " << interp << " node (" << i << ", " << j << "): n "
                  << measured << " (expected " << expected << ")\n";
        EXPECT_NEAR(expected, measured, 0.05) << "node (" << i << ", " << j << ")";
    }
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
