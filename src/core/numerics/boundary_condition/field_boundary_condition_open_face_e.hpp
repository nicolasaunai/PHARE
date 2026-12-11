#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_FIELD_BOUNDARY_CONDITION_OPEN_FACE_E_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_FIELD_BOUNDARY_CONDITION_OPEN_FACE_E_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/numerics/boundary_condition/field_boundary_condition.hpp"

#include <cstddef>
#include <cstdint>

namespace PHARE::core
{
/**
 * @brief Boundary condition for the electric field E at an open face.
 *
 * The components primal along the face normal (the tangential components E_t) live on the face
 * plane, where Ohm's law gives them a value: every ghost takes the value of the face node with the
 * same tangential index (constant extrapolation of the face value). A mirror would instead give
 * the ghost the value of an inside node, which is not what Ohm computes on the face.
 * The face node itself is not modified.
 *
 * The component dual along the normal (E_n) has no node on the face: it is mirrored, as in the
 * Neumann condition.
 *
 * @tparam ScalarOrTensorFieldT Type of the field or tensor field.
 * @tparam GridLayoutT Grid layout configuration.
 */
template<typename ScalarOrTensorFieldT, typename GridLayoutT>
class FieldBoundaryConditionOpenFaceE
    : public IFieldBoundaryCondition<ScalarOrTensorFieldT, GridLayoutT>
{
public:
    using Super                = IFieldBoundaryCondition<ScalarOrTensorFieldT, GridLayoutT>;
    using tensor_quantity_type = Super::tensor_quantity_type;
    using field_type           = Super::field_type;

    static constexpr std::size_t dimension = Super::dimension;
    static constexpr std::size_t N         = Super::N;
    static constexpr bool is_scalar        = Super::is_scalar;

    FieldBoundaryConditionOpenFaceE() = default;

    FieldBoundaryConditionOpenFaceE(FieldBoundaryConditionOpenFaceE const&)            = default;
    FieldBoundaryConditionOpenFaceE& operator=(FieldBoundaryConditionOpenFaceE const&) = default;
    FieldBoundaryConditionOpenFaceE(FieldBoundaryConditionOpenFaceE&&)                 = default;
    FieldBoundaryConditionOpenFaceE& operator=(FieldBoundaryConditionOpenFaceE&&)      = default;

    FieldBoundaryConditionType getType() const override
    {
        return FieldBoundaryConditionType::OpenFaceE;
    }

    void apply(ScalarOrTensorFieldT& scalarOrTensorField, BoundaryLocation const boundaryLocation,
               Box<std::uint32_t, dimension> const& localGhostBox, GridLayoutT const& gridLayout,
               [[maybe_unused]] double const time) override
    {
        using Index               = Point<std::uint32_t, dimension>;
        Direction const direction = getDirection(boundaryLocation);
        Side const side           = getSide(boundaryLocation);

        std::size_t const iDir = static_cast<std::size_t>(direction);

        auto fields = Super::asComponentTuple(scalarOrTensorField);

        for_N<N>([&](auto i) {
            field_type& field            = std::get<i>(fields);
            QtyCentering const centering = GridLayoutT::centering(field.physicalQuantity())[iDir];
            auto fieldBox = gridLayout.toFieldBox(localGhostBox, field.physicalQuantity());

            if (centering == QtyCentering::primal)
            {
                // the face node: where the mirror of a primal component is centred
                std::uint32_t const faceNode
                    = (side == Side::Lower) ? gridLayout.physicalStartIndex(centering, direction)
                                            : gridLayout.physicalEndIndex(centering, direction);

                for_each_point(fieldBox, [&](Index const& index) {
                    Index faceIndex = index;
                    faceIndex[iDir] = faceNode;
                    field(index)    = field(faceIndex);
                });
            }
            else
            {
                for_each_point(fieldBox, [&](Index const& index) {
                    Index const mirrorIndex
                        = gridLayout.boundaryMirrored(direction, side, centering, index);
                    field(index) = field(mirrorIndex);
                });
            }
        });
    }
}; // class FieldBoundaryConditionOpenFaceE

} // namespace PHARE::core
#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_FIELD_BOUNDARY_CONDITION_OPEN_FACE_E_HPP
