#include "core/data/field/field.hpp"
#include "core/data/grid/gridlayout.hpp"
#include "core/data/ndarray/ndarray_vector.hpp"
#include "core/inner_boundary/field_aligned_momentum_inner_boundary_condition.hpp"
#include "core/inner_boundary/inner_boundary_mesh_classifier.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "core/utilities/box/box.hpp"

#include "gtest/gtest.h"
#include "tests/core/data/vecfield/test_vecfield_fixtures_mhd.hpp"
#include "tests/core/utilities/inner_boundary/inner_boundary_test_fixtures.hpp"
#include "tests/core/utilities/inner_boundary/plane_inner_boundary.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

namespace
{
using namespace PHARE::core;

constexpr double eps = 1e-12;

using GridLayout  = IBTestGridLayout2D;
using Classifier  = InnerBoundaryMeshClassifier<2, GridLayout, MHDQuantity>;
using MeshData    = InnerBoundaryMeshData<2, MHDQuantity>;
using ScalarField = Field<2, MHDQuantity::Scalar, double>;
using Vec3        = std::array<double, 3>;

constexpr std::array<QtyCentering, 2> kCellC = {QtyCentering::dual, QtyCentering::dual};

struct State
{
    using vecfield_type = VecFieldMHD<2>;

    explicit State(GridLayout const& layout)
        : rho_storage{layout.allocSize(MHDQuantity::Scalar::rho)}
        , rho{"rho", MHDQuantity::Scalar::rho, rho_storage.data(), rho_storage.shape()}
        , rhoV{"rhoV", layout, MHDQuantity::Vector::rhoV}
        , B1{"B1", layout, MHDQuantity::Vector::B1}
        , B0{"B0", layout, MHDQuantity::Vector::B1}
    {
    }

    NdArrayVector<2, double> rho_storage;
    ScalarField rho;
    UsableVecFieldMHD<2> rhoV;
    UsableVecFieldMHD<2> B1;
    UsableVecFieldMHD<2> B0;
};

using BC = FieldAlignedMomentumInnerBoundaryCondition<VecFieldMHD<2>, GridLayout, State>;

void fillScalar(ScalarField& f, double v)
{
    for (auto i = 0u; i < f.shape()[0]; ++i)
        for (auto j = 0u; j < f.shape()[1]; ++j)
            f(i, j) = v;
}

void fillVec(UsableVecFieldMHD<2>& v, Vec3 const& values)
{
    for (auto c : {Component::X, Component::Y, Component::Z})
        fillScalar(v.getComponent(c), values[static_cast<std::size_t>(c)]);
}

Vec3 at(UsableVecFieldMHD<2>& v, Point<std::uint32_t, 2> const& idx)
{
    return {v(Component::X)(idx), v(Component::Y)(idx), v(Component::Z)(idx)};
}

double dot(Vec3 const& a, Vec3 const& b)
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

Vec3 scaled(Vec3 const& a, double s)
{
    return {a[0] * s, a[1] * s, a[2] * s};
}

Vec3 reflectAbout(Vec3 const& v, Vec3 const& axis)
{
    auto const n  = std::sqrt(dot(axis, axis));
    Vec3 const u  = scaled(axis, 1.0 / n);
    auto const vu = dot(v, u);
    return {2 * vu * u[0] - v[0], 2 * vu * u[1] - v[1], 2 * vu * u[2] - v[2]};
}

struct Fixture
{
    PlaneInnerBoundary<2> plane{"plane", {0.3, 0.0}, {1.0, 0.0}};
    Box<int, 2> amr_box{{-6, 0}, {5, 3}};
    GridLayout layout{{1.0, 1.0}, {12u, 4u}, {0.0, 0.0}, amr_box};

    std::vector<NdArrayVector<2, double>> elem_storages;
    NdArrayVector<2, double> phi_storage{layout.allocSize(MHDQuantity::Scalar::NodeCentered)};
    GhostElemPack<2>::ghost_elem_array_type ghost_array{};
    GhostElemPack<2>::ghost_elem_array_type degraded_array{};
    MeshData meshData{"plane"};
    State state{layout};

    Fixture()
    {
        ScalarField phi{meshData.signedDistanceAtNodes.name(), MHDQuantity::Scalar::NodeCentered,
                        phi_storage.data(), phi_storage.shape()};
        meshData.signedDistanceAtNodes.setBuffer(&phi);
        for (std::size_t i = 0; i < MeshData::num_elem_types; ++i)
            elem_storages.emplace_back(
                layout.allocSize(MeshData::scalarFromCentering(MeshData::idxToCentering(i))));
        for (std::size_t i = 0; i < MeshData::num_elem_types; ++i)
        {
            auto const qty = MeshData::scalarFromCentering(MeshData::idxToCentering(i));
            ScalarField tmp{meshData.elemStatus[i].name(), qty, elem_storages[i].data(),
                            elem_storages[i].shape()};
            meshData.elemStatus[i].setBuffer(&tmp);
        }
        meshData.ghostElemsData._data    = &ghost_array;
        meshData.degradedElemsData._data = &degraded_array;

        Classifier::Overrides ov;
        ov.cut_eps      = 1e-12;
        ov.inactive_eps = 0.0;
        Classifier::withDefaults(plane, layout, ov)(layout, meshData);

        fillScalar(state.rho, 2.0);
        fillVec(state.rhoV, {0.6, -0.4, 0.2});
        fillVec(state.B1, {0.0, 0.0, 0.0});
        fillVec(state.B0, {0.0, 0.0, 0.0});
    }

    std::vector<GhostElemData<2>> interpolableGhosts() const
    {
        std::vector<GhostElemData<2>> out;
        for (auto const& g : meshData.getGhostDataFromCentering(kCellC))
            if (g.mirrorIsInterpolable)
                out.push_back(g);
        return out;
    }

    void apply(bool withB0, ParallelVelocity pv = ParallelVelocity::ZeroGradient)
    {
        BC bc{pv};
        InnerBCContext<State> ctx{state, state, 0.0, 0.0};
        if (withB0)
            ctx.B0 = &state.B0;
        bc.apply(state.rhoV, layout, meshData, ctx);
    }
};

} // namespace

TEST(FieldAlignedMomentumInnerBoundaryCondition, interfaceValues)
{
    BC bc;
    EXPECT_EQ(bc.getType(), FieldInnerBoundaryConditionType::FieldAligned);
    EXPECT_EQ(bc.priority(), 5);
    EXPECT_FALSE(bc.fillsNonInterpolableGhosts());
}

TEST(FieldAlignedMomentumInnerBoundaryCondition, obliqueFieldReflectsAboutBhat)
{
    Fixture fix;
    Vec3 const B{1.0, 1.0, 0.5};
    fillVec(fix.state.B1, B);
    fix.apply(false);

    Vec3 const vm     = scaled(Vec3{0.6, -0.4, 0.2}, 1.0 / 2.0);
    auto const ghosts = fix.interpolableGhosts();
    ASSERT_FALSE(ghosts.empty());
    for (auto const& g : ghosts)
    {
        auto const vg = scaled(at(fix.state.rhoV, g.index), 1.0 / 2.0);
        Vec3 const mean{0.5 * (vg[0] + vm[0]), 0.5 * (vg[1] + vm[1]), 0.5 * (vg[2] + vm[2])};
        Vec3 const cross{mean[1] * B[2] - mean[2] * B[1], mean[2] * B[0] - mean[0] * B[2],
                         mean[0] * B[1] - mean[1] * B[0]};
        EXPECT_NEAR(std::sqrt(dot(cross, cross)), 0.0, eps);
        EXPECT_NEAR(std::sqrt(dot(vg, vg)), std::sqrt(dot(vm, vm)), eps);
    }
}

TEST(FieldAlignedMomentumInnerBoundaryCondition, ghostDensityScalesMomentum)
{
    Fixture fix;
    Vec3 const B{1.0, 1.0, 0.5};
    fillVec(fix.state.B1, B);
    fillScalar(fix.state.rho, 1.0);
    for (auto const& g : fix.meshData.getGhostDataFromCentering(kCellC))
        fix.state.rho(g.index) = 4.0;
    fix.apply(false);

    auto const expected = scaled(reflectAbout(Vec3{0.6, -0.4, 0.2}, B), 4.0);
    auto const ghosts   = fix.interpolableGhosts();
    ASSERT_FALSE(ghosts.empty());
    for (auto const& g : ghosts)
    {
        auto const got = at(fix.state.rhoV, g.index);
        for (std::size_t c = 0; c < 3; ++c)
            EXPECT_NEAR(got[c], expected[c], eps);
    }
}

TEST(FieldAlignedMomentumInnerBoundaryCondition, zeroFieldGivesSlipWall)
{
    Fixture fix;
    fix.apply(false);

    Vec3 const expected{-0.6, -0.4, 0.2};
    auto const ghosts = fix.interpolableGhosts();
    ASSERT_FALSE(ghosts.empty());
    for (auto const& g : ghosts)
    {
        auto const got = at(fix.state.rhoV, g.index);
        for (std::size_t c = 0; c < 3; ++c)
        {
            EXPECT_TRUE(std::isfinite(got[c]));
            EXPECT_NEAR(got[c], expected[c], eps);
        }
    }
}

TEST(FieldAlignedMomentumInnerBoundaryCondition, noB0UsesB1Only)
{
    Fixture fix;
    fillVec(fix.state.B1, {1.0, 0.0, 0.0});
    fillVec(fix.state.B0, {0.0, 1.0, 0.0});
    fix.apply(false);

    Vec3 const expected{0.6, 0.4, -0.2};
    auto const ghosts = fix.interpolableGhosts();
    ASSERT_FALSE(ghosts.empty());
    for (auto const& g : ghosts)
    {
        auto const got = at(fix.state.rhoV, g.index);
        for (std::size_t c = 0; c < 3; ++c)
            EXPECT_NEAR(got[c], expected[c], eps);
    }
}

TEST(FieldAlignedMomentumInnerBoundaryCondition, b0AloneSetsBhat)
{
    Fixture fix;
    fillVec(fix.state.B1, {1.0, 0.0, 0.0});
    fillVec(fix.state.B0, {0.0, 1.0, 0.0});
    fix.apply(true);

    auto const expected = reflectAbout(Vec3{0.6, -0.4, 0.2}, Vec3{0.0, 1.0, 0.0});
    auto const ghosts   = fix.interpolableGhosts();
    ASSERT_FALSE(ghosts.empty());
    for (auto const& g : ghosts)
    {
        auto const got = at(fix.state.rhoV, g.index);
        for (std::size_t c = 0; c < 3; ++c)
            EXPECT_NEAR(got[c], expected[c], eps);
    }
}

TEST(FieldAlignedMomentumInnerBoundaryCondition, withoutB0B1IsReadAtTheMirror)
{
    Fixture fix;
    fillVec(fix.state.B1, {1.0, 0.0, 0.0});
    for (auto c : {Component::X, Component::Y, Component::Z})
    {
        auto& f            = fix.state.B1(c);
        auto const& status = fix.meshData.getStatusFieldFromCentering(fix.layout.centering(f));
        for (auto i = 0u; i < f.shape()[0]; ++i)
            for (auto j = 0u; j < f.shape()[1]; ++j)
                if (status(i, j) == toDouble(ElemStatus::Ghost)
                    || status(i, j) == toDouble(ElemStatus::Inactive))
                    f(i, j) = (c == Component::Y) ? 5.0 : 0.0;
    }
    fix.apply(false);

    auto const expected = scaled(reflectAbout(Vec3{0.3, -0.2, 0.1}, Vec3{1.0, 0.0, 0.0}), 2.0);
    auto const ghosts   = fix.interpolableGhosts();
    ASSERT_FALSE(ghosts.empty());
    for (auto const& g : ghosts)
    {
        auto const got = at(fix.state.rhoV, g.index);
        for (std::size_t c = 0; c < 3; ++c)
            EXPECT_NEAR(got[c], expected[c], eps);
    }
}

TEST(FieldAlignedMomentumInnerBoundaryCondition, mirrorReplacesTheSurfacePointOnlyBeyondTheLastNode)
{
    Fixture fix;
    // the last cell-centred node of the patch is at x = 7.5
    Point<double, 2> const ghostBeyond{8.6, 1.5};
    Point<double, 2> const mirror{7.0, 1.5};
    auto const sampleBeyond = BC::fieldSamplePoint(fix.layout, ghostBeyond, mirror);
    EXPECT_DOUBLE_EQ(sampleBeyond[0], mirror[0]);
    EXPECT_DOUBLE_EQ(sampleBeyond[1], mirror[1]);

    Point<double, 2> const ghostInRing{7.6, 1.5};
    Point<double, 2> const mirrorInRing{6.6, 1.5};
    auto const surfaceInRing = BC::fieldSamplePoint(fix.layout, ghostInRing, mirrorInRing);
    EXPECT_DOUBLE_EQ(surfaceInRing[0], 7.1);
    EXPECT_DOUBLE_EQ(surfaceInRing[1], 1.5);

    Point<double, 2> const ghostInside{-1.5, 1.5};
    Point<double, 2> const mirrorInside{2.1, 1.5};
    auto const surface = BC::fieldSamplePoint(fix.layout, ghostInside, mirrorInside);
    EXPECT_DOUBLE_EQ(surface[0], 0.3);
    EXPECT_DOUBLE_EQ(surface[1], 1.5);
}

TEST(FieldAlignedMomentumInnerBoundaryCondition, nonPositiveMirrorDensityIsSkipped)
{
    Fixture fix;
    fillVec(fix.state.B1, {1.0, 1.0, 0.5});
    fillScalar(fix.state.rho, 0.0);
    for (auto const& g : fix.meshData.getGhostDataFromCentering(kCellC))
        for (auto c : {Component::X, Component::Y, Component::Z})
            fix.state.rhoV(c)(g.index) = 123.0;
    fix.apply(false);

    auto const ghosts = fix.interpolableGhosts();
    ASSERT_FALSE(ghosts.empty());
    for (auto const& g : ghosts)
        for (auto c : {Component::X, Component::Y, Component::Z})
            EXPECT_EQ(fix.state.rhoV(c)(g.index), 123.0);
}

TEST(FieldAlignedMomentumInnerBoundaryCondition, fluidCellsUntouched)
{
    Fixture fix;
    fillVec(fix.state.B1, {1.0, 1.0, 0.5});
    fix.apply(false);

    auto const& status  = fix.meshData.getStatusFieldFromCentering(kCellC);
    std::size_t checked = 0;
    for (auto i = 0u; i < status.shape()[0]; ++i)
        for (auto j = 0u; j < status.shape()[1]; ++j)
        {
            auto const s = status(i, j);
            if (s != toDouble(ElemStatus::Fluid) && s != toDouble(ElemStatus::Cut))
                continue;
            ++checked;
            EXPECT_EQ(fix.state.rhoV(Component::X)(i, j), 0.6);
            EXPECT_EQ(fix.state.rhoV(Component::Y)(i, j), -0.4);
            EXPECT_EQ(fix.state.rhoV(Component::Z)(i, j), 0.2);
        }
    EXPECT_GT(checked, 0u);
}

TEST(FieldAlignedMomentumInnerBoundaryCondition, fluxTubeScalesParallelVelocityByFieldRatio)
{
    Fixture fix;
    auto& B0x         = fix.state.B0(Component::X);
    auto const startX = fix.layout.physicalStartIndex(B0x, Direction::X);
    for (auto i = 0u; i < B0x.shape()[0]; ++i)
    {
        double const x
            = (static_cast<double>(i) - static_cast<double>(startX) + fix.amr_box.lower[0])
              * fix.layout.meshSize()[0];
        for (auto j = 0u; j < B0x.shape()[1]; ++j)
            B0x(i, j) = 1.0 + 0.1 * x;
    }
    fix.apply(true, ParallelVelocity::FluxTube);

    std::size_t checked = 0;
    for (auto const& g : fix.interpolableGhosts())
    {
        auto const xg     = fix.layout.fieldNodeCoordinates(fix.state.rhoV(Component::X),
                                                            fix.layout.localToAMR(g.index));
        bool interpolable = true;
        for (auto const qty : MHDQuantity::B1())
            interpolable = interpolable
                           && FieldAtPoint<2, 1>::pointIsInterpolable(fix.layout, xg,
                                                                      fix.layout.centering(qty));
        if (!interpolable)
            continue;
        ++checked;
        double const factor = (1.0 + 0.1 * xg[0]) / (1.0 + 0.1 * g.mirrorPoint[0]);
        Vec3 const expected{2.0 * factor * 0.3, 2.0 * 0.2, -2.0 * 0.1};
        auto const got = at(fix.state.rhoV, g.index);
        for (std::size_t c = 0; c < 3; ++c)
            EXPECT_NEAR(got[c], expected[c], eps);
    }
    EXPECT_GT(checked, 0u);
}

TEST(FieldAlignedMomentumInnerBoundaryCondition, fluxTubeWithoutB0IsZeroGradient)
{
    Fixture fix;
    Vec3 const B{1.0, 1.0, 0.5};
    fillVec(fix.state.B1, B);
    fix.apply(false, ParallelVelocity::FluxTube);

    auto const expected = scaled(reflectAbout(Vec3{0.3, -0.2, 0.1}, B), 2.0);
    auto const ghosts   = fix.interpolableGhosts();
    ASSERT_FALSE(ghosts.empty());
    for (auto const& g : ghosts)
    {
        auto const got = at(fix.state.rhoV, g.index);
        for (std::size_t c = 0; c < 3; ++c)
            EXPECT_NEAR(got[c], expected[c], eps);
    }
}

TEST(FieldAlignedMomentumInnerBoundaryCondition, zeroNormalObliqueFieldGivesNoSlip)
{
    Fixture fix;
    fillVec(fix.state.B1, {1.0, 1.0, 0.5});
    fix.apply(false, ParallelVelocity::ZeroNormal);

    Vec3 const expected{-0.6, 0.4, -0.2};
    auto const ghosts = fix.interpolableGhosts();
    ASSERT_FALSE(ghosts.empty());
    for (auto const& g : ghosts)
    {
        auto const got = at(fix.state.rhoV, g.index);
        for (std::size_t c = 0; c < 3; ++c)
            EXPECT_NEAR(got[c], expected[c], eps);
    }
}

TEST(FieldAlignedMomentumInnerBoundaryCondition, zeroNormalTangentialFieldIsZeroGradient)
{
    Fixture fix;
    Vec3 const B{0.0, 1.0, 0.5};
    fillVec(fix.state.B1, B);
    fix.apply(false, ParallelVelocity::ZeroNormal);

    auto const expected = scaled(reflectAbout(Vec3{0.3, -0.2, 0.1}, B), 2.0);
    auto const ghosts   = fix.interpolableGhosts();
    ASSERT_FALSE(ghosts.empty());
    for (auto const& g : ghosts)
    {
        auto const got = at(fix.state.rhoV, g.index);
        for (std::size_t c = 0; c < 3; ++c)
            EXPECT_NEAR(got[c], expected[c], eps);
    }
}

int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
