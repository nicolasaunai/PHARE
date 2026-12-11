// Tests of the fit of an open face on one patch (open_face_fit.hpp): the band of cells the sum
// fields need, the sampling of B and P_e at a face node, and the ghost state of every face node
// fitted from a uniform plasma deposited with depositSums, on one patch and on two.

#include "core/data/ions/particle_initializers/maxwellian_particle_initializer.hpp"
#include "core/data/particles/particle_array.hpp"
#include "core/numerics/boundary_condition/daughton_face_sums.hpp"
#include "core/numerics/boundary_condition/open_face_fit.hpp"
#include "core/numerics/boundary_condition/open_face_state.hpp"
#include "core/utilities/random.hpp"

#include "hybrid_bc_test_fixtures.hpp"

#include "gtest/gtest.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using namespace PHARE::core;

namespace
{
constexpr int nX    = static_cast<int>(nCellsX2D);
constexpr int nY    = static_cast<int>(nCellsY2D);
constexpr double dx = 0.1;

using ParticleArrayT = ParticleArray<2>;
using SumFieldsT     = PopulationSumFields<Field2D>;

//! the centering of a quantity on the face nodes of an x face (primal along y)
constexpr std::array<QtyCentering, 2> onANode{QtyCentering::primal, QtyCentering::primal};


//! the 10 sum fields of one population on one patch, zeroed
struct SumFields
{
    explicit SumFields(GridLayout2D const& layout)
    {
        grids.reserve(daughton::nbrSums);
        for (std::size_t k = 0; k < daughton::nbrSums; ++k)
            grids.emplace_back("sum" + std::to_string(k), HybridQuantity::Scalar::rho,
                               layout.allocSize(HybridQuantity::Scalar::rho), 0.);
        for (std::size_t k = 0; k < daughton::nbrSums; ++k)
            pointers[k] = &grids[k];
    }
    std::vector<Grid2D> grids;
    std::array<Field2D*, daughton::nbrSums> pointers{};
};


//! a patch of the domain [0, nX) x [0, nY) with its fields: sums of each population, B, P_e
struct Patch
{
    Patch(Box<int, 2> const& cells, std::size_t const nbrPopulations)
        : layout{{dx, dx},
                 {static_cast<std::uint32_t>(cells.shape()[0]),
                  static_cast<std::uint32_t>(cells.shape()[1])},
                 {dx * cells.lower[0], dx * cells.lower[1]},
                 cells}
        , B{"B", layout, HybridQuantity::Vector::B}
        , Pe{"Pe", HybridQuantity::Scalar::P, layout.allocSize(HybridQuantity::Scalar::P), 0.}
    {
        sums.reserve(nbrPopulations); // each SumFields points into its own grids
        for (std::size_t population = 0; population < nbrPopulations; ++population)
            sums.emplace_back(layout);
    }

    GridLayout2D layout;
    std::vector<SumFields> sums; // one per population
    UsableTensorField<2, 1> B;
    Grid2D Pe;
};


template<typename FieldT>
void fillWith(FieldT& field, double const value)
{
    std::fill_n(field.data(), field.size(), value);
}

//! every value of @p field, ghosts included, set from its AMR index
template<typename FieldT>
void setByAMRIndex(FieldT& field, GridLayout2D const& layout, auto&& valueAt)
{
    auto const centering = GridLayout2D::centering(field.physicalQuantity());
    auto const shape     = field.shape();
    auto const amrIndex  = [&](std::uint32_t const local, std::size_t const direction) {
        return static_cast<int>(local)
               - static_cast<int>(layout.physicalStartIndex(centering[direction],
                                                             static_cast<Direction>(direction)))
               + layout.AMRBox().lower[direction];
    };
    for (std::uint32_t ix = 0; ix < shape[0]; ++ix)
        for (std::uint32_t iy = 0; iy < shape[1]; ++iy)
            field(ix, iy) = valueAt(std::array<int, 2>{amrIndex(ix, 0), amrIndex(iy, 1)});
}


//! deposit, with the order-1 hat, the particles whose cell is in one of @p boxes
void depositIn(ParticleArrayT const& particles, SumFields& sums, GridLayout2D const& layout,
               std::vector<Box<int, 2>> const& boxes)
{
    daughton::depositSums(particles, sums.pointers, layout,
                          [&](auto const& cell) { return isIn(Point{cell}, boxes); });
}
} // namespace



struct OpenFaceFit2D : testing::Test
{
    static constexpr double density = 2.;
    static constexpr double mass    = 1.;
    static constexpr double Pe      = 0.4;
    std::array<double, 3> const velocity{0.3, 0.1, 0.};
    std::array<double, 3> const vth{1., 0.8, 0.6};
    std::array<double, 3> const uniformB{0.5, 1., 0.3};
    static constexpr std::uint32_t ppc = 2000;

    Box<int, 2> const domain{{0, 0}, {nX - 1, nY - 1}};
    ParticleArrayT plasma{grow(domain, 1)};

    OpenFaceFit2D()
    {
        loadMaxwellianInBox(plasma, domain, density, velocity, vth, ppc, 5, fnv1a64("protons"), 0);
    }

    //! the normal stress of the plasma, B and P_e at an x face: P_tot,ref for which a = 0
    double totalPressure() const
    {
        double const Pinn = mass * density * vth[0] * vth[0];
        double const Bt2  = uniformB[1] * uniformB[1] + uniformB[2] * uniformB[2];
        double const Bn2  = uniformB[0] * uniformB[0];
        return Pinn + Pe + Bt2 / 2 + Bn2 / 2;
    }

    //! rho cf^2 (1 - Mn^2) of the plasma: a = r dP / that, for a small offset dP of P_tot,ref
    double amplitudeScale() const
    {
        double const Pinn   = mass * density * vth[0] * vth[0];
        double const Bt2    = uniformB[1] * uniformB[1] + uniformB[2] * uniformB[2];
        double const rhoCf2 = 3. * Pinn + Pe + Bt2;
        double const Mn2    = velocity[0] * velocity[0] * mass * density / rhoCf2;
        return rhoCf2 / (1. - Mn2);
    }

    //! the patch holds what the border sums give: every particle that reaches its read nodes
    void depositAsAfterTheBorderSums(Patch& patch, BoundaryLocation const location,
                                     std::size_t const population = 0) const
    {
        auto const& cells = patch.layout.AMRBox();
        auto band         = faceSumBand(cells, location, 2);
        depositIn(plasma, patch.sums[population], patch.layout, {band});
    }

    void setUniformFields(Patch& patch) const
    {
        for (std::size_t component = 0; component < 3; ++component)
            fillWith(patch.B[component], uniformB[component]);
        fillWith(patch.Pe, Pe);
    }

    std::vector<SumFieldsT> populationsOf(Patch& patch) const
    {
        std::vector<SumFieldsT> populations;
        for (auto& sums : patch.sums)
            populations.push_back(SumFieldsT{sums.pointers, mass});
        return populations;
    }

    std::vector<double> massesOf(Patch const& patch) const
    {
        return std::vector<double>(patch.sums.size(), mass);
    }

    //! the records of @p location on @p patch, its ghost box reaching @p ghostBox along the face
    std::vector<FaceNodeRecord<2>> recordsOf(Patch& patch, BoundaryLocation const location,
                                             Box<int, 2> const& ghostBox,
                                             Field2D const* const electronPressure) const
    {
        return faceNodeRecords(OpenFaceOnPatch<2>{location, patch.layout.AMRBox(), ghostBox},
                               populationsOf(patch), patch.B, electronPressure, patch.layout);
    }

    //! the face table of @p location from @p patch alone, P_e computed, no time filter
    void fit(OpenFaceState<2>& state, Patch& patch, BoundaryLocation const location,
             Box<int, 2> const& ghostBox) const
    {
        state.rebuild(recordsOf(patch, location, ghostBox, &patch.Pe), massesOf(patch), xFace, 0.);
    }

    //! an x face of the whole domain on level 0: the nodes 0 to nY along y, physical ends
    static constexpr FaceExtent<2> xFace{{0, 0}, {0, nY}, {false, false}};

    // the x faces of the whole domain: no neighbour along y, the corners are physical ends
    Box<int, 2> const lowerFaceGhosts{{-1, 0}, {-1, nY - 1}};
    Box<int, 2> const upperFaceGhosts{{nX, 0}, {nX, nY - 1}};
};



// ---------------------------------------------------------------- the band (T5)

TEST_F(OpenFaceFit2D, theSumBandHoldsTheThreeCellsNextToTheFace)
{
    Box<int, 2> const cells{{4, 2}, {11, 9}};
    EXPECT_EQ((Box<int, 2>{{4, 1}, {6, 10}}), faceSumBand(cells, BoundaryLocation::XLower, 1));
    EXPECT_EQ((Box<int, 2>{{9, 1}, {11, 10}}), faceSumBand(cells, BoundaryLocation::XUpper, 1));
    EXPECT_EQ((Box<int, 2>{{3, 7}, {12, 9}}), faceSumBand(cells, BoundaryLocation::YUpper, 1));
}

TEST_F(OpenFaceFit2D, withTheBandNodes1And2AreCompleteAndEqual)
{
    // node k gathers cells k - 1 and k with the order-1 hat: a 2-cell band left node 2 half full
    Patch patch{domain, 1};
    depositAsAfterTheBorderSums(patch, BoundaryLocation::XLower);
    for (int j = 1; j < nY; ++j)
    {
        auto const node1 = daughton::readSums(patch.sums[0].pointers, patch.layout, {1, j});
        auto const node2 = daughton::readSums(patch.sums[0].pointers, patch.layout, {2, j});
        EXPECT_NEAR(density, node1.s0, 0.05 * density) << "row " << j;
        EXPECT_NEAR(density, node2.s0, 0.05 * density) << "row " << j;
        EXPECT_NEAR(density * velocity[0], node2.s1[0], 0.05 * density) << "row " << j;
        // node 3 only has cell 2: the band stops there
        auto const node3 = daughton::readSums(patch.sums[0].pointers, patch.layout, {3, j});
        EXPECT_NEAR(0.5 * density, node3.s0, 0.05 * density) << "row " << j;
    }
}


// ---------------------------------------------------------------- B and P_e at a face node

TEST_F(OpenFaceFit2D, BIsTakenAtTheLastInsideValuesAndAveragedAlongTheFace)
{
    // By: dual in x (cell i -> i + 1); Bz: dual in x and y (cell j -> j); Bx: primal in x
    // (node i -> 100 + i), dual in y
    Patch patch{domain, 1};
    setByAMRIndex(patch.B[0], patch.layout, [](auto const& index) { return 100. + index[0]; });
    setByAMRIndex(patch.B[1], patch.layout, [](auto const& index) { return 1. + index[0]; });
    setByAMRIndex(patch.B[2], patch.layout, [](auto const& index) { return 1. * index[1]; });

    OpenFaceOnPatch<2> const lower{BoundaryLocation::XLower, domain, lowerFaceGhosts};
    OpenFaceOnPatch<2> const upper{BoundaryLocation::XUpper, domain, upperFaceGhosts};
    for (int j = 0; j <= nY; ++j)
    {
        double const BzAtNode = j - 0.5; // mean of the cells j - 1 and j
        auto const atLower    = magneticSquaresAt(patch.B, patch.layout, lower, {0, j});
        EXPECT_DOUBLE_EQ(100. * 100., atLower.Bn2) << "row " << j;
        EXPECT_DOUBLE_EQ(1. + BzAtNode * BzAtNode, atLower.Bt2) << "row " << j; // By of cell 0

        auto const atUpper = magneticSquaresAt(patch.B, patch.layout, upper, {nX, j});
        EXPECT_DOUBLE_EQ((100. + nX) * (100. + nX), atUpper.Bn2) << "row " << j;
        EXPECT_DOUBLE_EQ(1. * nX * nX + BzAtNode * BzAtNode, atUpper.Bt2) << "row " << j;
    }
}

TEST_F(OpenFaceFit2D, electronPressureIsReadAtNode1AndOnlyWhereItWasComputed)
{
    Patch patch{domain, 1};
    setByAMRIndex(patch.Pe, patch.layout, [](auto const& index) { return 10. * index[0]; });
    OpenFaceOnPatch<2> const lower{BoundaryLocation::XLower, domain, lowerFaceGhosts};
    OpenFaceOnPatch<2> const upper{BoundaryLocation::XUpper, domain, upperFaceGhosts};
    Field2D const* const computed = &patch.Pe;
    EXPECT_DOUBLE_EQ(10., *electronPressureAt(computed, patch.layout, lower, {0, 3}));
    EXPECT_DOUBLE_EQ(10. * (nX - 1), *electronPressureAt(computed, patch.layout, upper, {nX, 3}));

    Field2D const* const notComputedYet = nullptr;
    EXPECT_FALSE(electronPressureAt(notComputedYet, patch.layout, lower, {0, 3}));
    fillWith(patch.Pe, std::numeric_limits<double>::quiet_NaN()); // fresh patch data
    EXPECT_FALSE(electronPressureAt(computed, patch.layout, lower, {0, 3}));
}


// ---------------------------------------------------------------- the fit of every face node

TEST_F(OpenFaceFit2D, aUniformDriftingPlasmaGivesItsMomentsAtEveryFaceNode)
{
    // stiffness 0: the ghost state is the fit. Cell ghosts are the mean of their 2 face nodes;
    // rows 0 and nY - 1 hold the end nodes, half covered and doubled by the table
    Patch patch{domain, 1};
    depositAsAfterTheBorderSums(patch, BoundaryLocation::XLower);
    depositAsAfterTheBorderSums(patch, BoundaryLocation::XUpper);
    setUniformFields(patch);

    for (auto const location : {BoundaryLocation::XLower, BoundaryLocation::XUpper})
    {
        bool const lower = location == BoundaryLocation::XLower;
        SCOPED_TRACE(lower ? "lower face" : "upper face");
        OpenFaceState<2> state{OpenFaceOptions{.stiffness = 0., .totalPressureRef = 0.}, location};
        fit(state, patch, location, lower ? lowerFaceGhosts : upperFaceGhosts);

        int const faceCell = lower ? 0 : nX - 1;
        for (int j = 0; j < nY; ++j)
        {
            auto const ghost = state.cellGhost(0, {faceCell, j}, 0);
            EXPECT_NEAR(density, ghost.n, 0.05 * density) << "row " << j;
            EXPECT_NEAR(velocity[0], ghost.U[0], 0.05) << "row " << j;
            EXPECT_NEAR(velocity[1], ghost.U[1], 0.05) << "row " << j;
            EXPECT_NEAR(vth[0] * vth[0], ghost.P[daughton::pairIndex(0, 0)] / ghost.n,
                        0.08 * vth[0] * vth[0])
                << "row " << j;
            EXPECT_NEAR(vth[1] * vth[1], ghost.P[daughton::pairIndex(1, 1)] / ghost.n,
                        0.08 * vth[1] * vth[1])
                << "row " << j;
        }
        for (int j = 0; j <= nY; ++j)
            EXPECT_EQ(0., state.amplitude(0, {faceCell, j}, onANode)) << "node " << j;
    }
}

TEST_F(OpenFaceFit2D, theAmplitudeIsZeroAtTheReferencePressureAndFollowsItsOffset)
{
    Patch patch{domain, 1};
    depositAsAfterTheBorderSums(patch, BoundaryLocation::XLower);
    setUniformFields(patch);

    double const offset = 0.5;
    OpenFaceState<2> atReference{
        OpenFaceOptions{.stiffness = 1., .totalPressureRef = totalPressure()},
        BoundaryLocation::XLower};
    OpenFaceState<2> aboveReference{
        OpenFaceOptions{.stiffness = 1., .totalPressureRef = totalPressure() + offset},
        BoundaryLocation::XLower};
    fit(atReference, patch, BoundaryLocation::XLower, lowerFaceGhosts);
    fit(aboveReference, patch, BoundaryLocation::XLower, lowerFaceGhosts);

    for (int j = 0; j <= nY; ++j)
    {
        EXPECT_NEAR(0., atReference.amplitude(0, {0, j}, onANode), 0.025) << "node " << j;
        EXPECT_NEAR(offset / amplitudeScale(), aboveReference.amplitude(0, {0, j}, onANode), 0.025)
            << "node " << j;
    }
}

TEST_F(OpenFaceFit2D, withoutElectronPressureTheStateIsTheFitAlone)
{
    // level creation: P_e is not computed yet, a = 0 whatever the reference
    Patch patch{domain, 1};
    depositAsAfterTheBorderSums(patch, BoundaryLocation::XLower);
    setUniformFields(patch);
    OpenFaceState<2> state{
        OpenFaceOptions{.stiffness = 1., .totalPressureRef = totalPressure() + 1.},
        BoundaryLocation::XLower};
    Field2D const* const notComputedYet = nullptr;
    auto const records
        = recordsOf(patch, BoundaryLocation::XLower, lowerFaceGhosts, notComputedYet);
    ASSERT_TRUE(std::isnan(records.front().Pe));
    state.rebuild(records, massesOf(patch), xFace, 0.);

    for (int j = 0; j <= nY; ++j)
        EXPECT_EQ(0., state.amplitude(0, {0, j}, onANode)) << "node " << j;
    EXPECT_NEAR(density, state.cellGhost(0, {0, 3}, 0).n, 0.05 * density);
}

TEST_F(OpenFaceFit2D, populationsKeepTheirOrderAndAPopulationWithoutSumsInjectsNothing)
{
    // population 1: the same particles at half the weight; population 2: no sum fields
    Patch patch{domain, 2};
    depositAsAfterTheBorderSums(patch, BoundaryLocation::XLower, 0);
    ParticleArrayT halfPlasma = plasma;
    for (auto& particle : halfPlasma)
        particle.weight *= 0.5;
    depositIn(halfPlasma, patch.sums[1], patch.layout,
              {faceSumBand(domain, BoundaryLocation::XLower, 2)});
    setUniformFields(patch);

    auto populations = populationsOf(patch);
    populations.push_back(SumFieldsT{{}, mass});
    OpenFaceState<2> state{OpenFaceOptions{.stiffness = 0., .totalPressureRef = 0.},
                           BoundaryLocation::XLower};
    Field2D const* const fittedPe = &patch.Pe;
    state.rebuild(
        faceNodeRecords(OpenFaceOnPatch<2>{BoundaryLocation::XLower, domain, lowerFaceGhosts},
                        populations, patch.B, fittedPe, patch.layout),
        {mass, mass, mass}, xFace, 0.);

    auto const first  = state.cellGhost(0, {0, 3}, 0);
    auto const second = state.cellGhost(0, {0, 3}, 1);
    EXPECT_NEAR(density, first.n, 0.05 * density);
    EXPECT_NEAR(0.5, second.n / first.n, 1e-12);
    EXPECT_EQ(0., state.cellGhost(0, {0, 3}, 2).n);
}

TEST_F(OpenFaceFit2D, twoPatchesAlongTheFaceGiveTheSameTableAsOne)
{
    // the patches split the face at row 4, both measure node 4; their records gathered in either
    // order give the table of the whole patch
    OpenFaceOptions const options{.stiffness = 1., .totalPressureRef = totalPressure() + 0.3};

    Patch whole{domain, 1};
    depositAsAfterTheBorderSums(whole, BoundaryLocation::XLower);
    setUniformFields(whole);
    OpenFaceState<2> fromOne{options, BoundaryLocation::XLower};
    fit(fromOne, whole, BoundaryLocation::XLower, lowerFaceGhosts);

    Patch below{Box<int, 2>{{0, 0}, {nX - 1, 3}}, 1};
    Patch above{Box<int, 2>{{0, 4}, {nX - 1, nY - 1}}, 1};
    for (auto* patch : {&below, &above})
    {
        depositAsAfterTheBorderSums(*patch, BoundaryLocation::XLower);
        setUniformFields(*patch);
    }
    auto const fromBelow
        = recordsOf(below, BoundaryLocation::XLower, Box<int, 2>{{-1, 0}, {-1, 4}}, &below.Pe);
    auto const fromAbove
        = recordsOf(above, BoundaryLocation::XLower, Box<int, 2>{{-1, 3}, {-1, nY - 1}}, &above.Pe);

    for (bool const belowFirst : {true, false})
    {
        SCOPED_TRACE(belowFirst ? "below first" : "above first");
        auto records       = belowFirst ? fromBelow : fromAbove;
        auto const& others = belowFirst ? fromAbove : fromBelow;
        records.insert(records.end(), others.begin(), others.end());
        OpenFaceState<2> fromTwo{options, BoundaryLocation::XLower};
        fromTwo.rebuild(records, massesOf(whole), xFace, 0.);

        for (int j = -1; j <= nY + 1; ++j)
        {
            EXPECT_NEAR(fromOne.amplitude(0, {0, j}, onANode),
                        fromTwo.amplitude(0, {0, j}, onANode), 1e-12)
                << "node " << j;
            auto const one = fromOne.cellGhost(0, {0, j}, 0);
            auto const two = fromTwo.cellGhost(0, {0, j}, 0);
            EXPECT_NEAR(one.n, two.n, 1e-12 * density) << "cell " << j;
            EXPECT_NEAR(one.U[0], two.U[0], 1e-12) << "cell " << j;
            EXPECT_NEAR(one.P[0], two.P[0], 1e-12) << "cell " << j;
        }
    }
}

TEST_F(OpenFaceFit2D, beyondAPhysicalEndOfTheFaceTheStateIsThatOfTheEndNode)
{
    // the corner ghost boxes that the face rules read nodes beyond its ends: the table continues
    // the end node there (zero gradient along the face), at any distance. With a wave, the
    // amplitude differs from node to node
    Patch patch{domain, 1};
    depositAsAfterTheBorderSums(patch, BoundaryLocation::XLower);
    setUniformFields(patch);
    OpenFaceState<2> state{
        OpenFaceOptions{.stiffness = 1., .totalPressureRef = totalPressure() + 0.5},
        BoundaryLocation::XLower};
    fit(state, patch, BoundaryLocation::XLower, lowerFaceGhosts);

    ASSERT_NE(0., state.amplitude(0, {0, 0}, onANode));
    for (int beyond = 1; beyond <= 5; ++beyond)
    {
        EXPECT_EQ(state.amplitude(0, {0, 0}, onANode), state.amplitude(0, {0, -beyond}, onANode));
        EXPECT_EQ(state.amplitude(0, {0, nY}, onANode),
                  state.amplitude(0, {0, nY + beyond}, onANode));
    }

    // the cells of the corner: both their nodes hold the end node's state, exactly. The cell -1
    // has the nodes -1 (the end node continued) and 0 (the end node): it is the end node's state
    auto const cornerCell = state.cellGhost(0, {-1, -4}, 0);
    auto const nextToEnd  = state.cellGhost(0, {-1, -1}, 0);
    EXPECT_EQ(nextToEnd.n, cornerCell.n);
    EXPECT_EQ(nextToEnd.U, cornerCell.U);
    EXPECT_EQ(nextToEnd.P, cornerCell.P);

    // and that state is the plasma with the end node's wave: n_g = (1 + a) n, a smoothed along
    // the face, n the end node's own fit. Statistically: the end node's s0 is (s1 + s2) / 2 of
    // nodes 1, 2 with the half hat along the face doubled, so
    // var(s0) = ppc w^2 (5/12 along the normal) (1/3 along the face) 4 = (5/9) n^2 / ppc, a
    // relative sigma of 1.7 % at ppc = 2000 (n is not smoothed along the face)
    double const endAmplitude = state.amplitude(0, {0, 0}, onANode);
    double const sigma        = std::sqrt(5. / (9. * ppc));
    EXPECT_NEAR((1. + endAmplitude) * density, cornerCell.n,
                4. * sigma * (1. + endAmplitude) * density);
}

TEST_F(OpenFaceFit2D, aTableNeedsEveryFaceNode)
{
    // the patch holds rows 0 to 3: alone, its records cover the nodes 0 to 4 of 0 to nY
    Patch below{Box<int, 2>{{0, 0}, {nX - 1, 3}}, 1};
    depositAsAfterTheBorderSums(below, BoundaryLocation::XLower);
    setUniformFields(below);
    OpenFaceState<2> state{OpenFaceOptions{.stiffness = 0., .totalPressureRef = 0.},
                           BoundaryLocation::XLower};
    auto const records
        = recordsOf(below, BoundaryLocation::XLower, Box<int, 2>{{-1, 0}, {-1, 4}}, &below.Pe);
    EXPECT_THROW(state.rebuild(records, massesOf(below), xFace, 0.), std::runtime_error);
}

// replaced by the face table: remove with fitOpenFace, once the messenger no longer calls it
TEST_F(OpenFaceFit2D, theLegacyFitStillFillsTheTable)
{
    Patch patch{domain, 1};
    depositAsAfterTheBorderSums(patch, BoundaryLocation::XLower);
    setUniformFields(patch);
    OpenFaceState<2> state{OpenFaceOptions{.stiffness = 0., .totalPressureRef = 0.}, 0};
    Field2D const* const fittedPe = &patch.Pe;
    fitOpenFace(state, 0, OpenFaceOnPatch<2>{BoundaryLocation::XLower, domain, lowerFaceGhosts},
                populationsOf(patch), patch.B, fittedPe, patch.layout);
    EXPECT_NEAR(density, state.cellGhost(0, {0, 3}, 0).n, 0.05 * density);
}

TEST_F(OpenFaceFit2D, aPatchTooThinForNode2IsRefused)
{
    Patch thin{Box<int, 2>{{0, 0}, {1, nY - 1}}, 1};
    setUniformFields(thin);
    OpenFaceState<2> state{OpenFaceOptions{.stiffness = 0., .totalPressureRef = 0.},
                           BoundaryLocation::XLower};
    EXPECT_THROW(fit(state, thin, BoundaryLocation::XLower, lowerFaceGhosts), std::runtime_error);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
