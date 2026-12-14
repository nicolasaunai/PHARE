#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_DOMAIN_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_DOMAIN_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/def.hpp"
#include "core/numerics/boundary_condition/open_face_state.hpp"
#include "core/utilities/box/box.hpp"

#include <array>
#include <cstddef>

/**
 * @file
 * The open faces seen from the level-0 domain, whatever the patches (IMPL_SPEC_AMR_v1 1.2): where
 * each face's table runs. Every rank computes the same answer from the domain box, so the tables
 * of every rank agree.
 */
namespace PHARE::core
{
/**
 * @brief The level-0 face cells of the face at @p location: along each tangent the cells of the
 * domain, and which directions are periodic; along the normal, the layer of cells just inside the
 * face, and the size of one cell (@p cellSizeAlongNormal).
 */
template<std::size_t dim>
NO_DISCARD FaceExtent<dim>
faceExtentOf(Box<int, dim> const& domainCells, BoundaryLocation const location,
             std::array<bool, dim> const& periodic, double const cellSizeAlongNormal)
{
    auto const normal      = static_cast<std::size_t>(getDirection(location));
    bool const onLowerFace = getSide(location) == Side::Lower;

    FaceExtent<dim> extent;
    for (std::size_t direction = 0; direction < dim; ++direction)
    {
        extent.lowerCell[direction] = domainCells.lower[direction];
        extent.upperCell[direction] = domainCells.upper[direction];
    }
    int const faceCellLayer  = onLowerFace ? domainCells.lower[normal] : domainCells.upper[normal];
    extent.lowerCell[normal] = faceCellLayer;
    extent.upperCell[normal] = faceCellLayer;
    extent.periodic          = periodic;
    extent.cellSizeAlongNormal = cellSizeAlongNormal;
    return extent;
}

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_DOMAIN_HPP
