#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_DOMAIN_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_DOMAIN_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/def.hpp"
#include "core/numerics/boundary_condition/open_face_fit.hpp"
#include "core/numerics/boundary_condition/open_face_state.hpp"
#include "core/utilities/box/box.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <iterator>
#include <vector>

/**
 * @file
 * The open faces seen from the level-0 domain, whatever the patches (IMPL_SPEC_AMR_v1 1.2-1.3):
 * where each face's table runs, and which cells the fit deposits into the sum fields. Every rank
 * computes the same answer from the domain box, so the collective steps of the fit agree.
 */
namespace PHARE::core
{
/**
 * @brief The level-0 face nodes of the face at @p location: along each tangent from the lower
 * edge of the domain to its upper edge (the node after the last cell, also where the direction is
 * periodic: a patch at the end of the domain records it), and which directions are periodic.
 * Along the normal, the face node itself.
 */
template<std::size_t dim>
NO_DISCARD FaceExtent<dim> faceExtentOf(Box<int, dim> const& domainCells,
                                        BoundaryLocation const location,
                                        std::array<bool, dim> const& periodic)
{
    auto const normal      = static_cast<std::size_t>(getDirection(location));
    bool const onLowerFace = getSide(location) == Side::Lower;

    FaceExtent<dim> extent;
    for (std::size_t direction = 0; direction < dim; ++direction)
    {
        extent.lowerNode[direction] = domainCells.lower[direction];
        extent.upperNode[direction] = domainCells.upper[direction] + 1;
    }
    int const faceNode = onLowerFace ? domainCells.lower[normal] : domainCells.upper[normal] + 1;
    extent.lowerNode[normal] = faceNode;
    extent.upperNode[normal] = faceNode;
    extent.periodic          = periodic;
    return extent;
}


/**
 * @brief The cells whose particles the open faces' fit deposits: for each face of
 * @p openFaces, the faceSumBandDepth cells of the domain next to it, along the whole face. Only
 * domain particles are deposited, so nothing beyond the domain is needed.
 */
template<std::size_t dim>
NO_DISCARD std::vector<Box<int, dim>> faceSumBandsOf(Box<int, dim> const& domainCells,
                                                     std::vector<BoundaryLocation> const& openFaces)
{
    constexpr int noOverhang = 0;
    std::vector<Box<int, dim>> bands;
    bands.reserve(openFaces.size());
    std::ranges::transform(openFaces, std::back_inserter(bands), [&](auto const location) {
        return faceSumBand(domainCells, location, noOverhang);
    });
    return bands;
}


//! true if some cell of @p patchCells is in one of @p bands: the patch has particles to deposit
template<std::size_t dim>
NO_DISCARD bool intersectsAny(Box<int, dim> const& patchCells,
                              std::vector<Box<int, dim>> const& bands)
{
    return std::ranges::any_of(bands,
                               [&](auto const& band) { return (patchCells * band).has_value(); });
}

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_DOMAIN_HPP
