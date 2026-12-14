// Tests of what a level-0 patch measures at an open face (open_face_fit.hpp) and of the face
// table built from it: the band of cells, the sums of a cell, B and P_e at a face cell, and the
// ghost state of every face cell fitted from a plasma, on one patch and on patches that split the
// band along the normal or the face along the tangent.

#include "core/data/ions/particle_initializers/maxwellian_particle_initializer.hpp"
#include "core/data/particles/particle_array.hpp"
#include "core/numerics/boundary_condition/open_face_domain.hpp"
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
#include <random>
#include <stdexcept>
#include <vector>

using namespace PHARE::core;

namespace
{
constexpr int nX    = static_cast<int>(nCellsX2D);
constexpr int nY    = static_cast<int>(nCellsY2D);
constexpr double dx = 0.1;

using ParticleArrayT = ParticleArray<2>;
using Particle_t     = ParticleArrayT::value_type;
using Records        = std::vector<BandCellRecord<2>>;


//! a patch of the domain [0, nX) x [0, nY) with its fields: B and P_e
struct Patch
{
    explicit Patch(Box<int, 2> const& cells)
        : layout{{dx, dx},
                 {static_cast<std::uint32_t>(cells.shape()[0]),
                  static_cast<std::uint32_t>(cells.shape()[1])},
                 {dx * cells.lower[0], dx * cells.lower[1]},
                 cells}
        , B{"B", layout, HybridQuantity::Vector::B}
        , Pe{"Pe", HybridQuantity::Scalar::P, layout.allocSize(HybridQuantity::Scalar::P), 0.}
    {
    }

    GridLayout2D layout;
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

//! the particles of @p from in @p cells: the domain particles of a patch over them
ParticleArrayT particlesIn(Box<int, 2> const& cells, ParticleArrayT const& from)
{
    ParticleArrayT particles{grow(cells, 1)};
    from.export_particles(cells, particles);
    return particles;
}

//! the face cells of an x face, from below the lower end to beyond the upper one
constexpr int firstRowRead = -2;
constexpr int lastRowRead  = nY + 1;

//! both tables give every face cell the same state and amplitude, to the bit
void expectSameTable(OpenFaceState<2> const& table, OpenFaceState<2> const& other,
                     int const faceCell)
{
    for (int j = firstRowRead; j <= lastRowRead; ++j)
    {
        EXPECT_EQ(table.amplitudeOfCell({faceCell, j}), other.amplitudeOfCell({faceCell, j}))
            << "row " << j;
        auto const cell      = table.cellGhost(0, {faceCell, j}, 0);
        auto const otherCell = other.cellGhost(0, {faceCell, j}, 0);
        EXPECT_EQ(cell.n, otherCell.n) << "row " << j;
        EXPECT_EQ(cell.U, otherCell.U) << "row " << j;
        EXPECT_EQ(cell.P, otherCell.P) << "row " << j;
    }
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
    std::vector<double> const oneMass{mass};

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

    void setUniformFields(Patch& patch) const
    {
        for (std::size_t component = 0; component < 3; ++component)
            fillWith(patch.B[component], uniformB[component]);
        fillWith(patch.Pe, Pe);
    }

    //! the x face at @p location of the whole domain, not periodic: its ends are physical
    FaceExtent<2> xFace(BoundaryLocation const location) const
    {
        return faceExtentOf(domain, location, std::array{false, false}, dx);
    }

    //! the records of @p location on @p patch, whose populations' domain particles are given
    Records recordsOf(Patch& patch, BoundaryLocation const location,
                      std::vector<ParticleArrayT const*> const& populations,
                      Field2D const* const electronPressure) const
    {
        return bandCellRecords(OpenFaceBandOnPatch<2>{location, domain, patch.layout.AMRBox()},
                               populations, patch.B, electronPressure, patch.layout);
    }

    //! the records of @p location on a patch over @p cells holding the plasma, uniform B and P_e
    Records recordsOfPlasmaIn(Box<int, 2> const& cells, BoundaryLocation const location) const
    {
        Patch patch{cells};
        setUniformFields(patch);
        auto const particles = particlesIn(cells, plasma);
        return recordsOf(patch, location, {&particles}, &patch.Pe);
    }

    //! the face table of @p location from the plasma on one patch, P_e computed, no time filter
    void fit(OpenFaceState<2>& state, BoundaryLocation const location) const
    {
        state.rebuild(recordsOfPlasmaIn(domain, location), oneMass, xFace(location), 0.);
    }

    static int faceCellOf(BoundaryLocation const location)
    {
        return location == BoundaryLocation::XLower ? 0 : nX - 1;
    }
};



// ---------------------------------------------------------------- the band and its cells

TEST_F(OpenFaceFit2D, theSumBandHoldsTheThreeCellsNextToTheFace)
{
    Box<int, 2> const cells{{4, 2}, {11, 9}};
    EXPECT_EQ((Box<int, 2>{{4, 1}, {6, 10}}), faceSumBand(cells, BoundaryLocation::XLower, 1));
    EXPECT_EQ((Box<int, 2>{{9, 1}, {11, 10}}), faceSumBand(cells, BoundaryLocation::XUpper, 1));
    EXPECT_EQ((Box<int, 2>{{3, 7}, {12, 9}}), faceSumBand(cells, BoundaryLocation::YUpper, 1));
}

TEST_F(OpenFaceFit2D, theSumsOfACellCountEachOfItsParticlesOnceWithItsWeight)
{
    ParticleArrayT particles{grow(domain, 1)};
    particles.push_back(Particle_t{0.5, {1, 2}, {0.1, 0.9}, {1., -2., 0.5}});
    particles.push_back(Particle_t{0.25, {1, 2}, {0.7, 0.2}, {-3., 0., 1.}});
    particles.push_back(Particle_t{1., {1, 3}, {0.5, 0.5}, {9., 9., 9.}}); // the next cell

    daughton::Sums expected;
    expected.add(0.5, {1., -2., 0.5});
    expected.add(0.25, {-3., 0., 1.});
    auto const sums = cellSums(particles, {1, 2});
    EXPECT_EQ(expected.s0, sums.s0); // no shape: the position in the cell does not matter
    EXPECT_EQ(expected.s1, sums.s1);
    EXPECT_EQ(expected.s2, sums.s2);
}

TEST_F(OpenFaceFit2D, aPatchRecordsTheBandCellsItHoldsAndOnlyAtTheFaceBAndPe)
{
    // the patch at the face is 2 cells thick: its face cells have B and P_e, its second layer
    // not; the patch behind holds the third layer; a patch farther holds none of the band
    auto const atTheFace = recordsOfPlasmaIn({{0, 0}, {1, nY - 1}}, BoundaryLocation::XLower);
    auto const behind    = recordsOfPlasmaIn({{2, 0}, {nX - 1, nY - 1}}, BoundaryLocation::XLower);
    auto const farther   = recordsOfPlasmaIn({{3, 0}, {nX - 1, nY - 1}}, BoundaryLocation::XLower);

    ASSERT_EQ(static_cast<std::size_t>(2 * nY), atTheFace.size());
    for (auto const& record : atTheFace)
    {
        bool const isFaceCell = record.cell[0] == 0;
        EXPECT_EQ(isFaceCell, std::isfinite(record.B[1])) << "cell " << record.cell[0];
        EXPECT_EQ(isFaceCell, std::isfinite(record.Pe)) << "cell " << record.cell[0];
        EXPECT_EQ(cellSums(plasma, record.cell).s0, record.sums[0].s0);
    }
    ASSERT_EQ(static_cast<std::size_t>(nY), behind.size());
    for (auto const& record : behind)
    {
        EXPECT_EQ(2, record.cell[0]);
        bool const BNotMeasured = std::ranges::all_of(
            record.B, [](double const component) { return std::isnan(component); });
        EXPECT_TRUE(BNotMeasured and std::isnan(record.Pe));
    }
    EXPECT_TRUE(farther.empty());
}


// ---------------------------------------------------------------- B and P_e at a face cell

TEST_F(OpenFaceFit2D, BIsTakenAtTheLastInsideValuesAndAveragedOverTheCellAlongTheFace)
{
    // Bx: primal in x (node i), dual in y (cell j); By: dual in x (cell i), primal in y (nodes j
    // and j + 1 of the cell: their mean); Bz: dual in x and y
    Patch patch{domain};
    setByAMRIndex(patch.B[0], patch.layout,
                  [](auto const& index) { return 100. + index[0] + index[1]; });
    setByAMRIndex(patch.B[1], patch.layout,
                  [](auto const& index) { return 1. + index[0] + 10. * index[1]; });
    setByAMRIndex(patch.B[2], patch.layout, [](auto const& index) { return 1. * index[1]; });

    OpenFaceBandOnPatch<2> const lower{BoundaryLocation::XLower, domain, domain};
    OpenFaceBandOnPatch<2> const upper{BoundaryLocation::XUpper, domain, domain};
    for (int j = 0; j < nY; ++j)
    {
        double const Bz        = j;
        auto const atLower     = magneticFieldOfFaceCell(patch.B, patch.layout, lower, {0, j});
        double const ByAtLower = 1. + 10. * j + 5.; // cell 0, nodes j and j + 1
        EXPECT_DOUBLE_EQ(100. + j, atLower[0]) << "row " << j;
        EXPECT_DOUBLE_EQ(ByAtLower, atLower[1]) << "row " << j;
        EXPECT_DOUBLE_EQ(Bz, atLower[2]) << "row " << j;

        auto const atUpper     = magneticFieldOfFaceCell(patch.B, patch.layout, upper, {nX - 1, j});
        double const ByAtUpper = 1. + (nX - 1) + 10. * j + 5.; // cell nX - 1
        EXPECT_DOUBLE_EQ(100. + nX + j, atUpper[0]) << "row " << j;
        EXPECT_DOUBLE_EQ(ByAtUpper, atUpper[1]) << "row " << j;
        EXPECT_DOUBLE_EQ(Bz, atUpper[2]) << "row " << j;

        auto const squares = magneticSquaresOf(atLower, 0); // what the fast wave reads
        EXPECT_DOUBLE_EQ((100. + j) * (100. + j), squares.Bn2) << "row " << j;
        EXPECT_DOUBLE_EQ(ByAtLower * ByAtLower + Bz * Bz, squares.Bt2) << "row " << j;
    }
}

TEST_F(OpenFaceFit2D, electronPressureIsReadAtNode1OverTheCellAndOnlyWhereItWasComputed)
{
    Patch patch{domain};
    setByAMRIndex(patch.Pe, patch.layout,
                  [](auto const& index) { return 10. * index[0] + index[1]; });
    OpenFaceBandOnPatch<2> const lower{BoundaryLocation::XLower, domain, domain};
    OpenFaceBandOnPatch<2> const upper{BoundaryLocation::XUpper, domain, domain};
    Field2D const* const computed = &patch.Pe;
    // node 1 inside, the mean of the nodes 3 and 4 along y
    EXPECT_DOUBLE_EQ(10. + 3.5, *electronPressureOfFaceCell(computed, patch.layout, lower, {0, 3}));
    EXPECT_DOUBLE_EQ(10. * (nX - 1) + 3.5,
                     *electronPressureOfFaceCell(computed, patch.layout, upper, {nX - 1, 3}));

    Field2D const* const notComputedYet = nullptr;
    EXPECT_FALSE(electronPressureOfFaceCell(notComputedYet, patch.layout, lower, {0, 3}));
    fillWith(patch.Pe, std::numeric_limits<double>::quiet_NaN()); // fresh patch data
    EXPECT_FALSE(electronPressureOfFaceCell(computed, patch.layout, lower, {0, 3}));
}


// ---------------------------------------------------------------- the fit of every face cell

TEST_F(OpenFaceFit2D, aUniformDriftingPlasmaGivesItsMomentsAtEveryFaceCell)
{
    // stiffness 0: the ghost state is the fit. Every cell holds ppc particles of weight n / ppc:
    // the density is exact; U and P are statistical (3 ppc particles per face cell). The drift
    // along x (0.3) leaves through the upper face and enters through the lower one, faster than
    // the tolerance t v_x = 0.2 there: the ghost's U_x is cut to it
    for (auto const location : {BoundaryLocation::XLower, BoundaryLocation::XUpper})
    {
        SCOPED_TRACE(location == BoundaryLocation::XLower ? "lower face" : "upper face");
        OpenFaceState<2> state{OpenFaceOptions{.stiffness = 0., .totalPressureRef = 0.}, location};
        fit(state, location);

        int const faceCell      = faceCellOf(location);
        bool const driftsInward = location == BoundaryLocation::XLower;
        double const ghostNormalU
            = driftsInward ? openFaceInwardStreamTolerance * vth[0] : velocity[0];
        for (int j = 0; j < nY; ++j)
        {
            auto const ghost = state.cellGhost(0, {faceCell, j}, 0);
            EXPECT_NEAR(density, ghost.n, 1e-12 * density) << "row " << j;
            EXPECT_NEAR(ghostNormalU, ghost.U[0], 0.05) << "row " << j;
            EXPECT_NEAR(velocity[1], ghost.U[1], 0.05) << "row " << j;
            EXPECT_NEAR(vth[0] * vth[0], ghost.P[daughton::pairIndex(0, 0)] / ghost.n,
                        0.08 * vth[0] * vth[0])
                << "row " << j;
            EXPECT_NEAR(vth[1] * vth[1], ghost.P[daughton::pairIndex(1, 1)] / ghost.n,
                        0.08 * vth[1] * vth[1])
                << "row " << j;
            EXPECT_EQ(0., state.amplitudeOfCell({faceCell, j})) << "row " << j;
        }
    }
}

TEST_F(OpenFaceFit2D, aDensityPeakAlongTheFaceIsFittedAsItIs)
{
    // row 3 three times denser (a sheet one cell thick crossing the face): each face cell's fitted
    // density is the mean of its own band, and so is its ghost's with no stiffness. The fit
    // through the order-1 hat and the mean of two nodes lowered such a peak at each exchange
    int const peakRow     = 3;
    ParticleArrayT peaked = plasma;
    loadMaxwellianInBox(peaked, Box<int, 2>{{0, peakRow}, {nX - 1, peakRow}}, 2. * density,
                        velocity, vth, ppc, 6, fnv1a64("protons"), 0);
    Patch patch{domain};
    setUniformFields(patch);

    for (auto const location : {BoundaryLocation::XLower, BoundaryLocation::XUpper})
    {
        SCOPED_TRACE(location == BoundaryLocation::XLower ? "lower face" : "upper face");
        OpenFaceState<2> state{OpenFaceOptions{.stiffness = 0., .totalPressureRef = 0.}, location};
        state.rebuild(recordsOf(patch, location, {&peaked}, &patch.Pe), oneMass, xFace(location),
                      0.);

        int const faceCell = faceCellOf(location);
        for (int j = 0; j < nY; ++j)
        {
            double const ownDensity = j == peakRow ? 3. * density : density;
            EXPECT_NEAR(ownDensity, state.cellGhost(0, {faceCell, j}, 0).n, 1e-12 * ownDensity)
                << "row " << j;
        }
    }
}

TEST_F(OpenFaceFit2D, theAmplitudeIsZeroAtTheReferencePressureAndFollowsItsOffset)
{
    double const offset = 0.5;
    OpenFaceState<2> atReference{
        OpenFaceOptions{.stiffness = 1., .totalPressureRef = totalPressure()},
        BoundaryLocation::XLower};
    OpenFaceState<2> aboveReference{
        OpenFaceOptions{.stiffness = 1., .totalPressureRef = totalPressure() + offset},
        BoundaryLocation::XLower};
    fit(atReference, BoundaryLocation::XLower);
    fit(aboveReference, BoundaryLocation::XLower);

    for (int j = 0; j < nY; ++j)
    {
        EXPECT_NEAR(0., atReference.amplitudeOfCell({0, j}), 0.025) << "row " << j;
        EXPECT_NEAR(offset / amplitudeScale(), aboveReference.amplitudeOfCell({0, j}), 0.025)
            << "row " << j;
    }
}

TEST_F(OpenFaceFit2D, withoutElectronPressureTheStateIsTheFitAlone)
{
    // level creation: P_e is not computed yet, a = 0 whatever the reference
    Patch patch{domain};
    setUniformFields(patch);
    OpenFaceState<2> state{
        OpenFaceOptions{.stiffness = 1., .totalPressureRef = totalPressure() + 1.},
        BoundaryLocation::XLower};
    Field2D const* const notComputedYet = nullptr;
    auto const records = recordsOf(patch, BoundaryLocation::XLower, {&plasma}, notComputedYet);
    ASSERT_TRUE(
        std::ranges::all_of(records, [](auto const& record) { return std::isnan(record.Pe); }));
    state.rebuild(records, oneMass, xFace(BoundaryLocation::XLower), 0.);

    for (int j = 0; j < nY; ++j)
        EXPECT_EQ(0., state.amplitudeOfCell({0, j})) << "row " << j;
    EXPECT_NEAR(density, state.cellGhost(0, {0, 3}, 0).n, 1e-12 * density);
}

TEST_F(OpenFaceFit2D, populationsKeepTheirOrderAndAPopulationWithoutParticlesInjectsNothing)
{
    // population 1: the same particles at half the weight; population 2: none in the band
    ParticleArrayT halfPlasma = plasma;
    for (auto& particle : halfPlasma)
        particle.weight *= 0.5;
    ParticleArrayT const none{grow(domain, 1)};
    Patch patch{domain};
    setUniformFields(patch);

    OpenFaceState<2> state{OpenFaceOptions{.stiffness = 0., .totalPressureRef = 0.},
                           BoundaryLocation::XLower};
    state.rebuild(
        recordsOf(patch, BoundaryLocation::XLower, {&plasma, &halfPlasma, &none}, &patch.Pe),
        {mass, mass, mass}, xFace(BoundaryLocation::XLower), 0.);

    auto const first  = state.cellGhost(0, {0, 3}, 0);
    auto const second = state.cellGhost(0, {0, 3}, 1);
    EXPECT_NEAR(density, first.n, 1e-12 * density);
    EXPECT_NEAR(0.5, second.n / first.n, 1e-12);
    EXPECT_EQ(0., state.cellGhost(0, {0, 3}, 2).n);
}

TEST_F(OpenFaceFit2D, aBandSplitAlongTheNormalGivesTheTableOfOnePatchToTheBit)
{
    // the patch at the face is 2 cells thick, its neighbour behind holds the third layer of the
    // band: their records, gathered in either order, give the table of one patch, to the bit
    OpenFaceOptions const options{.stiffness = 1., .totalPressureRef = totalPressure() + 0.3};
    for (auto const location : {BoundaryLocation::XLower, BoundaryLocation::XUpper})
    {
        bool const lower = location == BoundaryLocation::XLower;
        SCOPED_TRACE(lower ? "lower face" : "upper face");
        OpenFaceState<2> fromOne{options, location};
        fit(fromOne, location);

        Box<int, 2> const thin
            = lower ? Box<int, 2>{{0, 0}, {1, nY - 1}} : Box<int, 2>{{nX - 2, 0}, {nX - 1, nY - 1}};
        Box<int, 2> const behind
            = lower ? Box<int, 2>{{2, 0}, {nX - 1, nY - 1}} : Box<int, 2>{{0, 0}, {nX - 3, nY - 1}};
        auto const fromThin   = recordsOfPlasmaIn(thin, location);
        auto const fromBehind = recordsOfPlasmaIn(behind, location);
        ASSERT_EQ(static_cast<std::size_t>(nY), fromBehind.size());

        for (bool const thinFirst : {true, false})
        {
            SCOPED_TRACE(thinFirst ? "thin first" : "behind first");
            auto records       = thinFirst ? fromThin : fromBehind;
            auto const& others = thinFirst ? fromBehind : fromThin;
            records.insert(records.end(), others.begin(), others.end());
            OpenFaceState<2> fromTwo{options, location};
            fromTwo.rebuild(records, oneMass, xFace(location), 0.);
            expectSameTable(fromOne, fromTwo, faceCellOf(location));
        }
    }
}

TEST_F(OpenFaceFit2D, aFaceSplitAlongTheTangentGivesTheTableOfOnePatchToTheBit)
{
    // the patches split the face at row 4; their records, shuffled, give the table of one patch
    OpenFaceOptions const options{.stiffness = 1., .totalPressureRef = totalPressure() + 0.3};
    OpenFaceState<2> fromOne{options, BoundaryLocation::XLower};
    fit(fromOne, BoundaryLocation::XLower);

    auto records     = recordsOfPlasmaIn({{0, 0}, {nX - 1, 3}}, BoundaryLocation::XLower);
    auto const above = recordsOfPlasmaIn({{0, 4}, {nX - 1, nY - 1}}, BoundaryLocation::XLower);
    records.insert(records.end(), above.begin(), above.end());
    std::mt19937 shuffler{12345};
    std::ranges::shuffle(records, shuffler);

    OpenFaceState<2> fromTwo{options, BoundaryLocation::XLower};
    fromTwo.rebuild(records, oneMass, xFace(BoundaryLocation::XLower), 0.);
    ASSERT_NE(fromOne.amplitudeOfCell({0, 0}), fromOne.amplitudeOfCell({0, 3}));
    expectSameTable(fromOne, fromTwo, 0);
}

TEST_F(OpenFaceFit2D, beyondAPhysicalEndOfTheFaceTheStateIsThatOfTheEndCell)
{
    // the corner ghost cells that the face rules are beyond its ends: they take the end cell's
    // state (zero gradient along the face), at any distance. With a wave, the amplitude differs
    // from cell to cell
    OpenFaceState<2> state{
        OpenFaceOptions{.stiffness = 1., .totalPressureRef = totalPressure() + 0.5},
        BoundaryLocation::XLower};
    fit(state, BoundaryLocation::XLower);

    double const endAmplitude = state.amplitudeOfCell({0, 0});
    ASSERT_NE(0., endAmplitude);
    auto const endCell      = state.cellGhost(0, {-1, 0}, 0);
    auto const upperEndCell = state.cellGhost(0, {-1, nY - 1}, 0);
    for (int beyond = 1; beyond <= 5; ++beyond)
    {
        EXPECT_EQ(endAmplitude, state.amplitudeOfCell({0, -beyond}));
        auto const corner = state.cellGhost(0, {-1, -beyond}, 0);
        EXPECT_EQ(endCell.n, corner.n);
        EXPECT_EQ(endCell.U, corner.U);
        EXPECT_EQ(endCell.P, corner.P);
        EXPECT_EQ(upperEndCell.n, state.cellGhost(0, {-1, nY - 1 + beyond}, 0).n);
    }

    // and that state is the plasma with the end cell's wave: n_g = (1 + a) n, n exact here
    EXPECT_NEAR((1. + endAmplitude) * density, endCell.n, 1e-12 * density);
}

// ---------------------------------------------------------------- the inside band

TEST_F(OpenFaceFit2D, aFaceThatReadsInsideRecordsItsTwoBandsWithBAndPeWhereEachStarts)
{
    // the inside band starts 5 cells inside: layers 0 to 2 and 5 to 7 are recorded, not 3 and 4
    constexpr int insideOffset = 5;
    OpenFaceOptions const readingInside{
        .stiffness = 0., .totalPressureRef = 0., .insideBandOffset = insideOffset};
    auto const insideBand = insideBandLayers(readingInside);
    ASSERT_GE(nX, measuredBandDepth(insideBand));

    Patch patch{domain};
    setUniformFields(patch);
    auto const particles = particlesIn(domain, plasma);
    for (auto const location : {BoundaryLocation::XLower, BoundaryLocation::XUpper})
    {
        OpenFaceBandOnPatch<2> const band{location, domain, domain, insideBand};
        std::vector<ParticleArrayT const*> const populations{&particles};
        auto const records = bandCellRecords(band, populations, patch.B, &patch.Pe, patch.layout);

        ASSERT_EQ(static_cast<std::size_t>(2 * faceSumBandDepth * nY), records.size());
        for (auto const& record : records)
        {
            int const layer = band.depthOf(record.cell);
            EXPECT_TRUE(layer < faceSumBandDepth or layer >= insideOffset) << "layer " << layer;
            bool const startsABand = layer == 0 or layer == insideOffset;
            EXPECT_EQ(startsABand, std::isfinite(record.B[1])) << "layer " << layer;
            EXPECT_EQ(startsABand, std::isfinite(record.Pe)) << "layer " << layer;
            EXPECT_EQ(cellSums(plasma, record.cell).s0, record.sums[0].s0);
        }
    }
}

TEST_F(OpenFaceFit2D, BAndPeOfTheInsideBandAreReadAsIfTheFaceWereAtItsFirstCell)
{
    // the fields of BIsTakenAtTheLastInsideValues and electronPressureIsReadAtNode1, read 5 cells
    // deeper: Bx at node 5 (nX - 5 from the upper face), By in cell 5 (nX - 6), P_e at node 6
    // (nX - 6)
    constexpr int depth = 5;
    Patch patch{domain};
    setByAMRIndex(patch.B[0], patch.layout,
                  [](auto const& index) { return 100. + index[0] + index[1]; });
    setByAMRIndex(patch.B[1], patch.layout,
                  [](auto const& index) { return 1. + index[0] + 10. * index[1]; });
    setByAMRIndex(patch.B[2], patch.layout, [](auto const& index) { return 1. * index[1]; });
    setByAMRIndex(patch.Pe, patch.layout,
                  [](auto const& index) { return 10. * index[0] + index[1]; });

    OpenFaceBandOnPatch<2> const lower{BoundaryLocation::XLower, domain, domain};
    OpenFaceBandOnPatch<2> const upper{BoundaryLocation::XUpper, domain, domain};
    int const j = 3;

    auto const atLower = magneticFieldOfFaceCell(patch.B, patch.layout, lower, {depth, j});
    EXPECT_DOUBLE_EQ(100. + depth + j, atLower[0]);
    EXPECT_DOUBLE_EQ(1. + depth + 10. * j + 5., atLower[1]);
    EXPECT_DOUBLE_EQ(1. * j, atLower[2]);

    int const upperCell = nX - 1 - depth;
    auto const atUpper  = magneticFieldOfFaceCell(patch.B, patch.layout, upper, {upperCell, j});
    EXPECT_DOUBLE_EQ(100. + (nX - depth) + j, atUpper[0]);
    EXPECT_DOUBLE_EQ(1. + upperCell + 10. * j + 5., atUpper[1]);
    EXPECT_DOUBLE_EQ(1. * j, atUpper[2]);

    Field2D const* const computed = &patch.Pe;
    EXPECT_DOUBLE_EQ(10. * (1 + depth) + 3.5,
                     *electronPressureOfFaceCell(computed, patch.layout, lower, {depth, j}));
    EXPECT_DOUBLE_EQ(10. * (nX - 1 - depth) + 3.5,
                     *electronPressureOfFaceCell(computed, patch.layout, upper, {upperCell, j}));
}

TEST_F(OpenFaceFit2D, aUniformPlasmaGivesNoWaveToAFaceThatReadsInside)
{
    // the two bands hold the same plasma up to its noise: a = k (W - w) / (rho cf^2) is small,
    // where the fixed reference of a wrong P_tot,ref would give a wave of its full offset
    OpenFaceOptions const readingInside{
        .stiffness = 0., .totalPressureRef = 0., .insideBandOffset = 5};
    auto const insideBand = insideBandLayers(readingInside);
    Patch patch{domain};
    setUniformFields(patch);
    auto const particles = particlesIn(domain, plasma);
    std::vector<ParticleArrayT const*> const populations{&particles};
    for (auto const location : {BoundaryLocation::XLower, BoundaryLocation::XUpper})
    {
        OpenFaceState<2> state{readingInside, location};
        state.rebuild(bandCellRecords(OpenFaceBandOnPatch<2>{location, domain, domain, insideBand},
                                      populations, patch.B, &patch.Pe, patch.layout),
                      oneMass, xFace(location), 0.);
        for (int j = 0; j < nY; ++j)
            EXPECT_NEAR(0., state.amplitudeOfCell({faceCellOf(location), j}), 0.05) << "row " << j;
    }
}

TEST_F(OpenFaceFit2D, aTableNeedsTheWholeBandOfEveryFaceCell)
{
    OpenFaceState<2> state{OpenFaceOptions{.stiffness = 0., .totalPressureRef = 0.},
                           BoundaryLocation::XLower};
    // rows 0 to 3 only: face cells missing
    EXPECT_THROW(state.rebuild(recordsOfPlasmaIn({{0, 0}, {nX - 1, 3}}, BoundaryLocation::XLower),
                               oneMass, xFace(BoundaryLocation::XLower), 0.),
                 std::runtime_error);
    // the patch at the face alone, 2 cells thick: the third layer of every band is missing
    EXPECT_THROW(state.rebuild(recordsOfPlasmaIn({{0, 0}, {1, nY - 1}}, BoundaryLocation::XLower),
                               oneMass, xFace(BoundaryLocation::XLower), 0.),
                 std::runtime_error);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
