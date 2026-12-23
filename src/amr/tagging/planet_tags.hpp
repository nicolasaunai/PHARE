#ifndef PHARE_AMR_PLANET_TAGS_HPP
#define PHARE_AMR_PLANET_TAGS_HPP

// Tags the cells of a planet and a margin, so that the finer level covers them. The border of this
// level must not cross a planet that has an interior:
//   - beyond the border the electric field comes from the coarser level, whose planet has another
//     staircase: the ions next to the mantle would feel a part of eta_m J, which is a friction in
//     the planet and not a force on them;
//   - in the core the magnetic field never changes: where a level appears over it, the field
//     interpolated from the coarser level would stay for ever.

#include "phare_mpi.hpp" // IWYU pragma: keep

#include "core/def.hpp"
#include "core/models/planet.hpp"

#include "amr/tagging/tag_cells.hpp"
#include "amr/utilities/box/amr_box.hpp"
#include "amr/utilities/scoped_cell_variable.hpp"

#include <SAMRAI/geom/CartesianPatchGeometry.h>
#include <SAMRAI/hier/Box.h>
#include <SAMRAI/hier/PatchHierarchy.h>
#include <SAMRAI/hier/PatchLevel.h>
#include <SAMRAI/pdat/CellIndex.h>

#include <algorithm>
#include <cstddef>

namespace PHARE::amr
{
//! coarse cells between the planet and the border of the finer level, at least
inline constexpr int minCellsToLevelBorder = 2;

/**
 * @brief How many cells of a level to refine on each side of the planet.
 *
 * The finer level interpolates its ghost values from this level. They must not depend on the planet
 * of this level, whose staircase is another one:
 *   - the interpolation reads the coarse points up to one cell inside the border;
 *   - the first electric field points out of the planet still depend on it: one more cell.
 *
 * SAMRAI also refines nothing closer to the border of a level than the nesting buffer. With m cells
 * tagged here, the finer level has 2m of its own on each side of the planet, and tags m of them: m
 * are left up to its border, enough if m is at least the nesting buffer.
 */
NO_DISCARD inline int marginAroundPlanet(SAMRAI::hier::PatchHierarchy const& hierarchy,
                                         int const levelNumber)
{
    return std::max(minCellsToLevelBorder, hierarchy.getProperNestingBuffer(levelNumber));
}


//! tags the cells of the planet, and those within `margin` cells of it
template<std::size_t dim>
void tagPlanetAndMargin(core::Planet<dim> const& planet, SAMRAI::hier::PatchLevel const& level,
                        int const tagIndex, int const margin)
{
    for (auto const& patch : level)
    {
        auto const* const meshSize
            = dynamic_cast<SAMRAI::geom::CartesianPatchGeometry const&>(*patch->getPatchGeometry())
                  .getDx();
        auto const isNearPlanet = [&](SAMRAI::hier::Box const& box) {
            return planet.reaches(core::grow(phare_box_from<dim>(box), margin), meshSize);
        };

        auto const& patchBox = patch->getBox();
        if (not isNearPlanet(patchBox))
            continue;

        auto tags = cellData<int>(*patch, tagIndex);
        for (auto const& cell : patchBox)
            if (isNearPlanet(SAMRAI::hier::Box{cell, cell, patchBox.getBlockId()}))
                (*tags)(SAMRAI::pdat::CellIndex{cell}) = tagToRefine;
    }
}

} // namespace PHARE::amr

#endif
