// The inflow face does not depend on where the patch borders fall, and leaves the ghost cells
// clean. 2D, order 1 and 2, real IonUpdater, E = B = 0, each step played as SolverPPC does it
// (push of copies, real push, Refill, Moments, Leavers, exchange: see inflow_updater_fixture.hpp).
//
// Domain: cells x in [0, 19], y in [0, 15], empty at the start, inflow face x-lower, open faces
// y-lower and y-upper. Cut in three ways:
//
//      1 patch            2 patches            4 patches
//     ┌─────────┐        ┌─────────┐        ┌────┬────┐
//     │         │        │         │        │    │    │
//   ▶ │         │      ▶ ├─────────┤      ▶ ├────┼────┤
//     │         │        │         │        │    │    │
//     └─────────┘        └─────────┘        └────┴────┘
//
// The draws are keyed by (seed, time, population, level, cell), and with E = B = 0 the push of a
// particle does not depend on its patch. So the particles that come in must be the same, bit for
// bit, whatever the cut. A particle counted twice at a seam, or lost there, shows.

#include "inflow_updater_fixture.hpp"

#include "core/numerics/boundary_condition/particle_boundary_condition_outflow.hpp"

#include "gtest/gtest.h"

#include <cstddef>
#include <cstdint>
#include <iostream>
#include <vector>

using namespace PHARE::core;
using namespace PHARE::core::inflow_test;

namespace
{
std::size_t constexpr nSteps = 30;
std::uint32_t constexpr ppc  = 200;

template<std::size_t interp>
using Boxes = std::vector<typename Setup2D<interp>::Box_t>;

template<std::size_t interp>
std::vector<Boxes<interp>> cuts()
{
    return {
        {{{0, 0}, {19, 15}}},
        {{{0, 0}, {19, 7}}, {{0, 8}, {19, 15}}},
        {{{0, 0}, {9, 7}}, {{10, 0}, {19, 7}}, {{0, 8}, {9, 15}}, {{10, 8}, {19, 15}}},
    };
}

template<std::size_t interp>
typename Setup2D<interp>::Box_t const domainBox{{0, 0}, {19, 15}};

/** a World on @p boxes with an inflow face x-lower and open faces y-lower and y-upper, on the
 * patches that touch them */
template<std::size_t interp>
struct InflowWorld
{
    using S = Setup2D<interp>;

    // vth large along y: many stock particles cross into the neighbour's cells (strays)
    typename S::Inflow_t inflow{
        1., {0.5, 0.3, 0.}, {1., 2., 1.}, ParticleBoundaryInfo{"protons", ppc, 1234}};
    ParticleBoundaryConditionOutflow<typename S::ParticleArray, typename S::Field_t,
                                     typename S::GridLayout>
        outflow;
    World<interp> world;

    InflowWorld(Boxes<interp> const& boxes)
        : world{{"protons"}, boxes}
    {
        for (std::size_t ip = 0; ip < boxes.size(); ++ip)
        {
            auto const& box                              = boxes[ip];
            auto const& [xLower, xUpper, yLower, yUpper] = faces2D;

            // the corners go to the y faces, as BoundaryManager chooses
            if (touchesInflow(ip))
                addRule_(ip, inflow, xLower,
                         *(faceGhostBox(box, xLower, S::ghostWidth) * betweenYFaces_()));
            if (box.lower[1] == domainBox<interp>.lower[1])
                addRule_(ip, outflow, yLower, faceGhostBox(box, yLower, S::ghostWidth));
            if (box.upper[1] == domainBox<interp>.upper[1])
                addRule_(ip, outflow, yUpper, faceGhostBox(box, yUpper, S::ghostWidth));
        }
    }

    bool touchesInflow(std::size_t const ip) const
    {
        return world.patches[ip]->box.lower[0] == domainBox<interp>.lower[0];
    }

private:
    static typename S::Box_t betweenYFaces_()
    {
        auto box = domainBox<interp>;
        box.lower[0] -= S::ghostWidth;
        return box;
    }

    void addRule_(std::size_t const ip, typename S::Condition_t& condition, Face const& face,
                  typename S::Box_t const& ghostBox)
    {
        world.rules[ip].push_back({&condition, 0, face.location, ghostBox});
    }
};

template<typename T>
struct InflowLayout : testing::Test
{
    static constexpr std::size_t interp = T::value;
};
using Orders = testing::Types<std::integral_constant<std::size_t, 1>,
                              std::integral_constant<std::size_t, 2>>;
TYPED_TEST_SUITE(InflowLayout, Orders);

} // namespace


// C4: same particles in the domain, bit for bit, for 1, 2 and 4 patches.
TYPED_TEST(InflowLayout, theParticlesThatComeInDoNotDependOnThePatches)
{
    constexpr auto interp = TestFixture::interp;
    using S               = Setup2D<interp>;

    std::vector<std::vector<typename S::Particle_t>> results;
    for (auto const& boxes : cuts<interp>())
    {
        InflowWorld<interp> w{boxes};
        w.world.init(0.);
        for (std::size_t step = 1; step <= nSteps; ++step)
            w.world.step(step * w.world.dt);
        auto all = w.world.allDomain();
        sortParticles(all);
        results.push_back(std::move(all));
    }

    std::cout << "[measured] C4 order " << interp << ": particles in, 1 / 2 / 4 patches: "
              << results[0].size() << " / " << results[1].size() << " / " << results[2].size()
              << "\n";
    ASSERT_GT(results[0].size(), 0u);
    for (std::size_t c = 1; c < results.size(); ++c)
    {
        SCOPED_TRACE("cut " + std::to_string(c) + " against 1 patch");
        ASSERT_EQ(results[0].size(), results[c].size());
        std::size_t different = 0;
        for (std::size_t i = 0; i < results[0].size(); ++i)
            different += !(results[0][i] == results[c][i]);
        EXPECT_EQ(0u, different);
    }
}


// C2: after each step, in every patch that touches the face:
//   - the stock (levelGhostParticles) is exactly one draw: cells(face ghost box) x ppc particles,
//     all inside the face ghost box (no stray left in a neighbour's cells);
//   - no domain particle outside the patch;
//   - no patch ghost particle beyond the face (the exchange would send it nowhere).
TYPED_TEST(InflowLayout, theGhostCellsHoldOnlyTheStockAfterEachStep)
{
    constexpr auto interp = TestFixture::interp;
    InflowWorld<interp> w{cuts<interp>()[2]};
    auto& world = w.world;
    world.init(0.);

    for (std::size_t step = 1; step <= nSteps; ++step)
    {
        double const t = step * world.dt;
        // the step of World, with a look before the exchange
        for (auto& p : world.patches)
            p->push(world.dt, UpdaterMode::domain_only);
        world.applyAll(ParticleBoundaryStage::PredictedRefill, t);
        world.applyAll(ParticleBoundaryStage::PredictedMoments, t);
        for (auto& p : world.patches)
            p->push(world.dt, UpdaterMode::all);
        world.applyAll(ParticleBoundaryStage::Refill, t);
        world.applyAll(ParticleBoundaryStage::Moments, t);
        world.applyAll(ParticleBoundaryStage::Leavers, t);

        for (std::size_t ip = 0; ip < world.patches.size(); ++ip)
        {
            SCOPED_TRACE("step " + std::to_string(step) + ", patch " + std::to_string(ip));
            auto const& patch = *world.patches[ip];
            auto const& pop   = *patch.pops[0];

            for (auto const& p : pop.domain)
                ASSERT_TRUE(isIn(p.iCell, patch.box));
            for (auto const& p : pop.patchGhost)
                ASSERT_GE(p.iCell[0], 0) << "a patch ghost beyond the face";

            if (!w.touchesInflow(ip))
            {
                EXPECT_EQ(0u, pop.levelGhost.size());
                continue;
            }
            auto const& ghostBox = world.rules[ip][0].ghostBox;
            EXPECT_EQ(ghostBox.size() * ppc, pop.levelGhost.size());
            std::size_t outside = 0;
            for (auto const& p : pop.levelGhost)
                outside += !isIn(p.iCell, ghostBox);
            EXPECT_EQ(0u, outside) << "stock particles outside the face ghost box";
        }
        world.exchange();
    }
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
