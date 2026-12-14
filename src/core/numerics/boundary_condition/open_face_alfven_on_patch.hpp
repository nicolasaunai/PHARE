#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_ALFVEN_ON_PATCH_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_ALFVEN_ON_PATCH_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/def.hpp"
#include "core/models/quantities/hybrid_quantities.hpp"
#include "core/numerics/boundary_condition/open_face_alfven.hpp"
#include "core/numerics/boundary_condition/open_face_fit.hpp"
#include "core/numerics/boundary_condition/open_face_state.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/utilities/index/index.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>

/**
 * @file
 * The incoming Alfvén wave of an open face held on the face nodes of one patch, with plain
 * fields and a GridLayout, no SAMRAI: what the rule of open_face_alfven.hpp reads at each node,
 * and where it writes.
 */
namespace PHARE::core
{
/**
 * @brief The ion moments of one patch the rule reads, by name: the mass density, the charge
 * density, the bulk velocity (mass weighted) and the charge flux, which it changes.
 */
template<typename FieldT, typename VecFieldT>
struct IonMomentsOnPatch
{
    FieldT const& massDensity;
    FieldT const& chargeDensity;
    VecFieldT const& bulkVelocity;
    VecFieldT& chargeFlux;
};


namespace open_face_alfven_detail
{
    //! the moment nodes of @p patchCells on the face at @p location, in AMR indices. Trap: for a
    //! patch that does not touch the face it is an interior layer of nodes:
    //! holdIncomingAlfvenWaveOnFaceNodes requires a patch that touches the face
    template<std::size_t dim>
    NO_DISCARD Box<int, dim> faceNodesOf(Box<int, dim> const& patchCells,
                                         BoundaryLocation const location)
    {
        auto const normal = static_cast<std::size_t>(getDirection(location));
        auto nodes        = patchCells;
        for (std::size_t direction = 0; direction < dim; ++direction)
            nodes.upper[direction] += 1; // one node more than cells
        int const faceNode  = getSide(location) == Side::Lower ? patchCells.lower[normal]
                                                               : patchCells.upper[normal] + 1;
        nodes.lower[normal] = faceNode;
        nodes.upper[normal] = faceNode;
        return nodes;
    }


    //! the face cells that touch the face node @p node: i - 1 and i along each tangent (the
    //! index along the normal does not matter to the table)
    template<std::size_t dim>
    NO_DISCARD Box<int, dim> faceCellsAround(std::array<int, dim> const& node,
                                             std::size_t const normal)
    {
        Box<int, dim> cells{node, node};
        for (std::size_t direction = 0; direction < dim; ++direction)
            if (direction != normal)
                cells.lower[direction] -= 1;
        return cells;
    }


    /**
     * @brief The mean of the Alfvén references of the face cells around @p node that have one;
     * none if none has. Added in the order of the cells: two patches sharing the node agree.
     */
    template<std::size_t dim>
    NO_DISCARD std::optional<AlfvenReference>
    alfvenReferenceAtNode(OpenFaceState<dim> const& state, int const level,
                          std::array<int, dim> const& node)
    {
        AlfvenReference total{};
        int referencesFound = 0;
        for_each_point(faceCellsAround(node, state.normal()), [&](auto const& point) {
            if (auto const reference = state.alfvenReferenceOfCell(level, point.toArray()))
            {
                total += *reference;
                ++referencesFound;
            }
        });
        if (referencesFound == 0)
            return std::nullopt;
        total *= 1. / static_cast<double>(referencesFound);
        return total;
    }


    //! the mesh index of the moment node of local index @p local, as GridLayout::project reads it
    template<std::size_t dim>
    NO_DISCARD MeshIndex<dim> meshIndexOf(std::array<std::uint32_t, dim> const& local)
    {
        std::array<std::size_t, dim> index;
        std::ranges::copy(local, index.begin());
        return MeshIndex<dim>{index};
    }


    //! the ion moments at the moment node of local index @p local, and B projected there
    template<typename GridLayoutT, typename FieldT, typename VecFieldT>
    NO_DISCARD FaceNodePlasma
    plasmaAt(VecFieldT const& B, IonMomentsOnPatch<FieldT, VecFieldT> const& ionMoments,
             std::array<std::uint32_t, GridLayoutT::dimension> const& local)
    {
        using Scalar         = HybridQuantity::Scalar;
        auto const meshIndex = meshIndexOf(local);
        auto const valuesOf  = [&](VecFieldT const& vector) -> std::array<double, 3> {
            return {vector[0](local), vector[1](local), vector[2](local)};
        };
        return {.rho        = ionMoments.massDensity(local),
                .Ne         = ionMoments.chargeDensity(local),
                .u          = valuesOf(ionMoments.bulkVelocity),
                .chargeFlux = valuesOf(ionMoments.chargeFlux),
                .B = {GridLayoutT::template project<Scalar::Bx, Scalar::Vx>(B[0], meshIndex),
                      GridLayoutT::template project<Scalar::By, Scalar::Vy>(B[1], meshIndex),
                      GridLayoutT::template project<Scalar::Bz, Scalar::Vz>(B[2], meshIndex)}};
    }
} // namespace open_face_alfven_detail


/**
 * @brief On the face nodes of one patch, the ion charge flux with the incoming Alfvén wave held at
 * the references of the face table (open_face_alfven.hpp); the references of a node are the mean
 * of those of the face cells that touch it. Nothing without wave memory (no reference: the face
 * is left as it was, to the bit), nor at a node with no reference yet.
 *
 * The patch must touch the face. A node two patches share gets the same value from both: the
 * moments there are border-summed, B is the same, and each patch writes it once. A node that also
 * lies on another non-periodic face of the domain (an edge or a corner of the box) is skipped: at
 * an edge the two normals disagree on what is tangential.
 *
 * @param B the field the ions were moved with, its ghosts filled: along the normal, the face
 * node reads the last cell and its mirror.
 */
template<typename GridLayoutT, typename VecFieldT, typename FieldT>
void holdIncomingAlfvenWaveOnFaceNodes(OpenFaceState<GridLayoutT::dimension> const& state,
                                       BoundaryLocation const location, GridLayoutT const& layout,
                                       VecFieldT const& B,
                                       IonMomentsOnPatch<FieldT, VecFieldT> const& ionMoments)
{
    using namespace open_face_alfven_detail;
    if (!state.options().holdsTheIncomingAlfvenWave())
        return;

    auto const side      = getSide(location);
    auto const normal    = state.normal();
    auto const level     = layout.levelNumber();
    auto const centering = GridLayoutT::centering(HybridQuantity::Scalar::rho);
    for_each_point(faceNodesOf(layout.AMRBox(), location), [&](auto const& point) {
        auto const node = point.toArray();
        if (state.liesOnAnotherPhysicalFace(level, node))
            return;
        auto const reference = alfvenReferenceAtNode(state, level, node);
        if (!reference)
            return;
        auto const local  = localIndexOf(layout, centering, node);
        auto const plasma = plasmaAt<GridLayoutT>(B, ionMoments, local);
        auto const heldChargeFlux
            = chargeFluxHoldingTheAlfvenReference(plasma, *reference, side, normal);
        for (std::size_t component = 0; component < 3; ++component)
            ionMoments.chargeFlux[component](local) = heldChargeFlux[component];
    });
}

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_ALFVEN_ON_PATCH_HPP
