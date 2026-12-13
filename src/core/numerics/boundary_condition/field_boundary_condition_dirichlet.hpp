#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_FIELD_BOUNDARY_CONDITION_DIRICHLET_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_FIELD_BOUNDARY_CONDITION_DIRICHLET_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/utilities/point/point.hpp"
#include "core/numerics/boundary_condition/face_profile.hpp"
#include "core/numerics/boundary_condition/field_boundary_condition.hpp"
#include "core/numerics/boundary_condition/ramp.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace PHARE::core
{
enum class DirichletExtrapolation : std::uint8_t { Constant = 0, Linear = 1 };

/**
 * @brief Dirichlet boundary condition for scalar and vector fields.
 *
 * Impose a value on the boundary by extrapolating the (tensor) field in the ghost cells, either
 * linearly through the boundary value or as a constant equal to it. The imposed value is, per
 * component for a tensor field, a number or values that depend on the position and the time
 * (FaceProfile, evaluated at the ghost nodes at the time the condition is applied at), times an
 * optional Ramp of that time (the drive of a driven face starts smoothly).
 *
 * @tparam ScalarOrTensorFieldT Type of the field or tensor field.
 * @tparam GridLayoutT Grid layout configuration.
 *
 */
template<typename ScalarOrTensorFieldT, typename GridLayoutT>
class FieldBoundaryConditionDirichlet
    : public IFieldBoundaryCondition<ScalarOrTensorFieldT, GridLayoutT>
{
public:
    using Super                = IFieldBoundaryCondition<ScalarOrTensorFieldT, GridLayoutT>;
    using tensor_quantity_type = Super::tensor_quantity_type;
    using field_type           = Super::field_type;
    using value_type           = field_type::value_type;

    static constexpr std::size_t dimension = Super::dimension;
    static constexpr std::size_t N         = Super::N;
    static constexpr bool is_scalar        = Super::is_scalar;

    using profile_type = FaceProfile<dimension>;

    FieldBoundaryConditionDirichlet() = default;

    FieldBoundaryConditionDirichlet(value_type value, DirichletExtrapolation extrapolation)
        requires(is_scalar)
        : value_{profile_type{value}}
        , extrapolation_{extrapolation} {};

    FieldBoundaryConditionDirichlet(std::array<value_type, N> const& value,
                                    DirichletExtrapolation extrapolation, Ramp const ramp = {})
        : FieldBoundaryConditionDirichlet{uniformProfiles<dimension>(value), extrapolation, ramp}
    {
    }

    FieldBoundaryConditionDirichlet(profile_type const& value, DirichletExtrapolation extrapolation)
        requires(is_scalar)
        : FieldBoundaryConditionDirichlet{std::array<profile_type, N>{value}, extrapolation}
    {
    }

    FieldBoundaryConditionDirichlet(std::array<profile_type, N> const& value,
                                    DirichletExtrapolation extrapolation, Ramp const ramp = {})
        : value_{value}
        , extrapolation_{extrapolation}
        , ramp_{ramp}
    {
        // a value that varies is evaluated at the ghost nodes; the linear extrapolation needs it
        // on the boundary itself
        if (extrapolation_ == DirichletExtrapolation::Linear and !areUniform(value_))
            throw std::runtime_error("Dirichlet boundary condition: a value that depends on the "
                                     "position or the time takes the constant extrapolation.");
    }

    FieldBoundaryConditionDirichlet(FieldBoundaryConditionDirichlet const&)            = default;
    FieldBoundaryConditionDirichlet& operator=(FieldBoundaryConditionDirichlet const&) = default;
    FieldBoundaryConditionDirichlet(FieldBoundaryConditionDirichlet&&)                 = default;
    FieldBoundaryConditionDirichlet& operator=(FieldBoundaryConditionDirichlet&&)      = default;

    NO_DISCARD FieldBoundaryConditionType getType() const override
    {
        return FieldBoundaryConditionType::Dirichlet;
    }

    void apply(ScalarOrTensorFieldT& scalarOrTensorField, BoundaryLocation const boundaryLocation,
               Box<std::uint32_t, dimension> const& localGhostBox, GridLayoutT const& gridLayout,
               double const time) override
    {
        Direction const direction = getDirection(boundaryLocation);
        Side const side           = getSide(boundaryLocation);

        auto fields = Super::asComponentTuple(scalarOrTensorField);

        std::size_t const iDir = static_cast<std::size_t>(direction);

        // each stage fills the ghosts at its own time, so it imposes the value of that time
        value_type const rampFactor = ramp_.factor(time);

        for_N<N>([&](auto i) {
            field_type& field            = std::get<i>(fields);
            QtyCentering const centering = GridLayoutT::centering(field.physicalQuantity())[iDir];
            auto fieldBox = gridLayout.toFieldBox(localGhostBox, field.physicalQuantity());

            auto extrapolate = [&](auto const& index, value_type const v) {
                auto const mirrorIndex
                    = gridLayout.boundaryMirrored(direction, side, centering, index);
                field(index) = (extrapolation_ == DirichletExtrapolation::Constant
                                || mirrorIndex[iDir] == index[iDir])
                                   ? v
                                   : 2.0 * v - field(mirrorIndex);
            };

            auto const& imposedProfile = value_[i];
            if (imposedProfile.isUniform())
            {
                value_type const value = rampFactor * imposedProfile.uniformValue();
                for_each_point(fieldBox, [&](auto const& index) { extrapolate(index, value); });
            }
            else
            {
                // one value per node, read back in the order nodesOf_ listed the nodes
                auto const values
                    = imposedProfile.at(nodesOf_(field, fieldBox, gridLayout), time);
                std::size_t node  = 0;
                for_each_point(fieldBox, [&](auto const& index) {
                    extrapolate(index, rampFactor * values[node++]);
                });
            }
        });
    }

private:
    //! where the nodes of @p field in @p localFieldBox are, in the order for_each_point visits
    //! them
    static typename profile_type::points_type
    nodesOf_(field_type const& field, Box<std::uint32_t, dimension> const& localFieldBox,
             GridLayoutT const& gridLayout)
    {
        return pointsOf(localFieldBox, [&](auto const& localIndex) {
            return gridLayout.fieldNodeCoordinates(field,
                                                   gridLayout.localToAMR(Point{localIndex}));
        });
    }

    std::array<profile_type, N> value_{};
    DirichletExtrapolation extrapolation_{DirichletExtrapolation::Linear};
    Ramp ramp_{}; //!< none by default: the value is imposed from the start

}; // class FieldBoundaryConditionDirichlet

} // namespace PHARE::core
#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_FIELD_BOUNDARY_CONDITION_DIRICHLET_HPP
