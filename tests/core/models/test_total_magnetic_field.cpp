#include "core/models/total_magnetic_field.hpp"

#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "tests/core/data/gridlayout/test_gridlayout.hpp"
#include "tests/core/models/test_external_field_fixtures.hpp"

#include "gtest/gtest.h"

#include <cstddef>

using namespace PHARE;
using namespace PHARE::core;

namespace
{
using VecField2D = VecFieldMHD<2>;

constexpr SimOpts mhdOpts{.dimension           = 2,
                          .interp_order        = 1,
                          .reconstruction_type = MHDOpts::ReconstructionType::Constant,
                          .slope_limiter_type  = MHDOpts::SlopeLimiterType::None,
                          .riemann_solver_type = MHDOpts::RiemannSolverType::Rusanov};

using Layout = TestGridLayout<PHARE_Types<mhdOpts>::MHD::GridLayout_t>;

// every node of every component, ghosts included, gets its own value
void fill(VecField2D& field, double const scale)
{
    double value = 1.;
    for (auto& component : field)
        for (auto& node : component)
            node = scale * value++;
}

struct TotalMagneticFieldTest : public ::testing::Test
{
    TotalMagneticFieldTest()
    {
        fill(externalField.super().B0(), 1000.);
        fill(B1.super(), 1.);
    }

    Layout const layout{8};
    UsableExternalFieldState<2> externalField{"ext", layout, false};
    UsableVecFieldMHD<2> B1{"B1", layout, MHDQuantity::Vector::B};
};

void expectNodes(VecField2D const& field, double const scale)
{
    double value = 1.;
    for (auto const& component : field)
        for (auto const& node : component)
            ASSERT_DOUBLE_EQ(node, scale * value++) << component.name();
}
} // namespace


TEST_F(TotalMagneticFieldTest, isTheSumOnEveryNodeAndLeavesBothFieldsAlone)
{
    TotalMagneticField const B{externalField.super(), B1.super()};

    expectNodes(*B, 1001.);
    expectNodes(B1.super(), 1.);
    expectNodes(externalField.super().B0(), 1000.);
}


TEST_F(TotalMagneticFieldTest, withoutExternalFieldIsTheEvolvedFieldNotACopy)
{
    ExternalFieldState<VecField2D> const none{"none", false};
    TotalMagneticField const B{none, B1.super()};

    for (std::size_t component = 0; component < 3; ++component)
        EXPECT_EQ((*B)[component].data(), B1.super()[component].data());
}


TEST_F(TotalMagneticFieldTest, addExternalFieldAddsInPlace)
{
    addExternalField(externalField.super(), B1.super());
    expectNodes(B1.super(), 1001.);

    addExternalField(ExternalFieldState<VecField2D>{"none", false}, B1.super());
    expectNodes(B1.super(), 1001.);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
