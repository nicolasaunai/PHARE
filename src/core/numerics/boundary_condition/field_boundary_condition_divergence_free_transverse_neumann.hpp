#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_FIELD_BOUNDARY_CONDITION_DIVERGENCE_FREE_TRANSVERSE_NEUMANN_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_FIELD_BOUNDARY_CONDITION_DIVERGENCE_FREE_TRANSVERSE_NEUMANN_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/numerics/boundary_condition/divergence_free_transverse_common.hpp"
#include "core/numerics/boundary_condition/field_boundary_condition.hpp"
#include "core/numerics/boundary_condition/open_face_state.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <utility>

namespace PHARE::core
{
/**
 * @brief Boundary condition for the magnetic field B that enforces zero normal derivative on the
 * transverse components and sets the normal component so that the numerical divergence of B is
 * zero.
 *
 * On the transverse components the ghost value mirrors the first interior value (zero normal
 * gradient): B(index) = B(mirror). The normal component is then set so that div B = 0.
 *
 * With an OpenFaceState (an open face of the hybrid model) the transverse mirror is scaled by the
 * incoming wave: B(index) = (1 + a) B(mirror), a being the amplitude of the state at the tangential
 * position of the ghost point. Without a state the condition is the plain mirror.
 *
 * @warning Only valid for vector fields with the same centering as the magnetic field.
 *
 * @tparam VecFieldT Type of the vector field.
 * @tparam GridLayoutT Grid layout configuration.
 *
 */
template<typename VecFieldT, typename GridLayoutT>
class FieldBoundaryConditionDivergenceFreeTransverseNeumann
    : public IFieldBoundaryCondition<VecFieldT, GridLayoutT>
{
public:
    using Super                = IFieldBoundaryCondition<VecFieldT, GridLayoutT>;
    using tensor_quantity_type = Super::tensor_quantity_type;
    using field_type           = Super::field_type;

    static constexpr std::size_t dimension = Super::dimension;
    static constexpr std::size_t N         = Super::N;
    static_assert(
        N == 3,
        "Divergence-free transverse Neumann boundary condition only applies to vector fields.");

    //! @param openFaceState shared with the other conditions of the same open face; none = mirror
    explicit FieldBoundaryConditionDivergenceFreeTransverseNeumann(
        std::shared_ptr<OpenFaceState<dimension>> openFaceState = nullptr)
        : openFaceState_{std::move(openFaceState)}
    {
    }

    FieldBoundaryConditionDivergenceFreeTransverseNeumann(
        FieldBoundaryConditionDivergenceFreeTransverseNeumann const&)
        = default;
    FieldBoundaryConditionDivergenceFreeTransverseNeumann&
    operator=(FieldBoundaryConditionDivergenceFreeTransverseNeumann const&)
        = default;
    FieldBoundaryConditionDivergenceFreeTransverseNeumann(
        FieldBoundaryConditionDivergenceFreeTransverseNeumann&&)
        = default;
    FieldBoundaryConditionDivergenceFreeTransverseNeumann&
    operator=(FieldBoundaryConditionDivergenceFreeTransverseNeumann&&)
        = default;

    FieldBoundaryConditionType getType() const override
    {
        return FieldBoundaryConditionType::DivergenceFreeTransverseNeumann;
    }

    void apply(VecFieldT& vecField, BoundaryLocation const boundaryLocation,
               Box<std::uint32_t, dimension> const& localGhostBox, GridLayoutT const& gridLayout,
               [[maybe_unused]] double const time) override
    {
        Direction const direction = getDirection(boundaryLocation);
        Side const side           = getSide(boundaryLocation);
        std::size_t const iNormal = static_cast<std::size_t>(direction);

        auto fields = vecField.components();

        assert(gridLayout.centering(vecField) == gridLayout.centering(tensor_quantity_type::B));

        // transverse components: zero normal gradient, B(index) = B(mirror)
        for_N<N>([&](auto iTransverse) {
            if (static_cast<std::size_t>(iTransverse) != iNormal)
            {
                field_type& Bc = std::get<iTransverse>(fields);

                // iNormal < dimension always holds: the std::min is a no-op that only lets GCC
                // prove the index is in bounds, otherwise the 1D instantiation (centering array of
                // size 1) triggers a false-positive -Werror=array-bounds in optimized builds.
                QtyCentering const centering = GridLayoutT::centering(
                    Bc.physicalQuantity())[std::min(iNormal, dimension - 1)];
                auto fieldBox = gridLayout.toFieldBox(localGhostBox, Bc.physicalQuantity());

                if (openFaceState_)
                {
                    for_each_point(fieldBox, [&](auto const& index) {
                        auto const mirrorIndex
                            = gridLayout.boundaryMirrored(direction, side, centering, index);
                        double const a = amplitudeAt(Bc, index, iNormal, gridLayout);
                        Bc(index)      = (1.0 + a) * Bc(mirrorIndex);
                    });
                }
                else
                {
                    for_each_point(fieldBox, [&](auto const& index) {
                        auto const mirrorIndex
                            = gridLayout.boundaryMirrored(direction, side, centering, index);
                        Bc(index) = Bc(mirrorIndex);
                    });
                }
            }
        });

        // set the normal component so the discrete divergence of B is zero, given the transverse
        // ghosts filled above (shared with the transverse-Dirichlet condition).
        applyDivergenceFreeNormalComponent<dimension>(fields, iNormal, side, gridLayout,
                                                      localGhostBox);
    }

private:
    /**
     * @brief The amplitude of the open face state at the ghost point @p index of the component
     * @p Bc (local index), along the face.
     *
     * The state lives on face nodes. Along a tangent where the component is primal the ghost point
     * sits on a node; along a tangent where it is dual it sits between two nodes, so the amplitude
     * is the mean of the nodes around it (the mean over the 2^(dual tangents) nodes covers a
     * component that is primal along one tangent and dual along the other, as in 3D).
     */
    template<typename Index, typename GridLayoutType>
    double amplitudeAt(field_type const& Bc, Index const& index, std::size_t const iNormal,
                       GridLayoutType const& gridLayout) const
    {
        auto const centerings = GridLayoutT::centering(Bc.physicalQuantity());

        std::array<std::size_t, dimension> dualTangents{};
        std::size_t dualCount = 0;
        for (std::size_t direction = 0; direction < dimension; ++direction)
            if (direction != iNormal and centerings[direction] == QtyCentering::dual)
                dualTangents[dualCount++] = direction;

        auto const node         = gridLayout.localToAMR(index).toArray();
        std::size_t const count = std::size_t{1} << dualCount;
        double total            = 0.0;
        for (std::size_t corner = 0; corner < count; ++corner)
        {
            auto cornerNode = node;
            for (std::size_t dual = 0; dual < dualCount; ++dual)
                cornerNode[dualTangents[dual]] += static_cast<int>((corner >> dual) & 1u);
            total += openFaceState_->amplitude(gridLayout.levelNumber(), cornerNode,
                                               QtyCentering::primal);
        }
        return total / static_cast<double>(count);
    }


    std::shared_ptr<OpenFaceState<dimension>> openFaceState_;

}; // class FieldBoundaryConditionDivergenceFreeTransverseNeumann

} // namespace PHARE::core
#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_FIELD_BOUNDARY_CONDITION_DIVERGENCE_FREE_TRANSVERSE_NEUMANN_HPP
