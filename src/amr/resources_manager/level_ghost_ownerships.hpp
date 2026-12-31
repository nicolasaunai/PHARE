#ifndef PHARE_AMR_LEVEL_GHOST_OWNERSHIPS_HPP
#define PHARE_AMR_LEVEL_GHOST_OWNERSHIPS_HPP

#include "phare_mpi.hpp" // IWYU pragma: keep

#include "core/def.hpp"
#include "core/numerics/moments/level_ghost_ownership.hpp"

#include "amr/resources_manager/amr_utils.hpp"

#include <SAMRAI/hier/GlobalId.h>
#include <SAMRAI/hier/Patch.h>
#include <SAMRAI/hier/PatchHierarchy.h>
#include <SAMRAI/hier/PatchLevel.h>

#include <map>
#include <memory>

namespace PHARE::amr
{
/**
 * @brief The ghost cells whose ions each patch deposits (core::LevelGhostOwnership), for every level.
 *
 * The model holds the only one, for all those who deposit such ions: the messenger (split from the
 * coarser level), the boundary conditions (the stock beyond an inflow face) and the outputs. Whoever
 * starts to work on a level updates it first. It is made of boxes, and keeps no level alive.
 */
template<typename GridLayoutT>
class LevelGhostOwnerships
{
    using Ownership = core::LevelGhostOwnership<GridLayoutT::dimension>;

public:
    //! does nothing if the level is still the one of the last call. Collective
    void update(SAMRAI::hier::PatchHierarchy const& hierarchy, int const levelNumber)
    {
        auto const level = hierarchy.getPatchLevel(levelNumber);
        auto& ofLevel    = ofLevels_[levelNumber];
        if (ofLevel.level.lock() == level)
            return;

        ofLevel = {level, makeLevelGhostOwnershipOfLevel<GridLayoutT>(hierarchy, levelNumber)};
        PHARE_DEBUG_DO(checkLevelGhostOwnership<GridLayoutT>(
                           hierarchy, *level,
                           [&](auto const& patch) -> auto const& { return of(patch); });)
    }

    NO_DISCARD Ownership const& of(SAMRAI::hier::Patch const& patch) const
    {
        return ofLevels_.at(patch.getPatchLevelNumber()).ofPatches.at(patch.getGlobalId());
    }

private:
    struct OfLevel
    {
        std::weak_ptr<SAMRAI::hier::PatchLevel> level; // SAMRAI replaces it at a regrid
        std::map<SAMRAI::hier::GlobalId, Ownership> ofPatches;
    };
    std::map<int, OfLevel> ofLevels_;
};

} // namespace PHARE::amr

#endif
