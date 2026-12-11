#ifndef PHARE_AMR_PARTICLE_BOUNDARY_PATCH_STRATEGY_HPP
#define PHARE_AMR_PARTICLE_BOUNDARY_PATCH_STRATEGY_HPP

#include "amr/data/field/field_data.hpp"
#include "amr/data/particles/particles_data.hpp"
#include "amr/data/tensorfield/tensor_field_data.hpp"
#include "amr/utilities/boundary/physical_boundary_boxes.hpp"

#include "SAMRAI/hier/HierarchyNeighbors.h"
#include "SAMRAI/hier/IntVector.h"
#include "SAMRAI/hier/Patch.h"

#include "amr/utilities/box/amr_box.hpp"

#include "core/def.hpp"
#include "core/numerics/boundary_condition/daughton_face_sums.hpp"
#include "core/numerics/boundary_condition/open_face_domain.hpp"
#include "core/numerics/boundary_condition/open_face_fit.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition.hpp"
#include "core/utilities/box/box.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <vector>
#include <memory>
#include <ranges>
#include <stdexcept>
#include <string>
#include <utility>

namespace PHARE::amr
{

/**
 * @brief The boxes of the same-level patches near @p patch, periodic images included, @p patch
 * itself left out: what a particle boundary condition needs on a refined level to tell a
 * neighbour's cells from the coarse-fine level-ghost cells (core::ParticleBoundaryData).
 *
 * @p neighbors must find every patch whose particle ghost box overlaps that of @p patch:
 * makeLevelGhostNeighbors (amr_utils.hpp) does. A periodic image of @p patch itself is kept: it is
 * a neighbour for the cells it covers.
 */
template<std::size_t dimension>
NO_DISCARD std::vector<core::Box<int, dimension>>
sameLevelNeighbourBoxes(SAMRAI::hier::Patch const& patch,
                        SAMRAI::hier::HierarchyNeighbors const& neighbors)
{
    auto const patchBox = phare_box_from<dimension>(patch.getBox());
    std::vector<core::Box<int, dimension>> boxes;
    for (auto const& neighbour :
         neighbors.getSameLevelNeighbors(patch.getBox(), patch.getPatchLevelNumber()))
    {
        auto const box    = phare_box_from<dimension>(neighbour);
        bool const isSelf = neighbour.getGlobalId() == patch.getGlobalId() and box == patchBox;
        if (!isSelf)
            boxes.push_back(box);
    }
    return boxes;
}


/**
 * @brief Applies the particle boundary conditions of a population on one patch.
 *
 * It plays for particles the role FieldRefinePatchStrategy plays for fields: it finds the boxes of
 * ghost cells of the patch that lie outside the physical domain, finds the boundary that rules each
 * of them, and hands the work to the particle boundary condition registered there for the
 * population.
 *
 * Unlike FieldRefinePatchStrategy it is not a SAMRAI::xfer::RefinePatchStrategy and no schedule
 * calls it. Particle boundary conditions act at different moments of a time step, so the
 * messenger calls apply() by hand, on patches whose data is already set, and says which moment
 * it is (core::ParticleBoundaryStage).
 *
 * One strategy serves one population. It keeps the name of the population, to find its particle
 * boundary condition, and the patch data ids of its particles, density and flux, to reach them on
 * a patch. So apply() only needs the patch.
 *
 * @tparam GridLayoutT The grid layout type.
 * @tparam GridT The grid type, which holds the data of a field.
 * @tparam BoundaryManagerT Manager responsible for providing boundary condition objects.
 */
template<typename GridLayoutT, typename GridT, typename BoundaryManagerT>
class ParticleBoundaryPatchStrategy
{
public:
    static constexpr std::size_t dimension = GridLayoutT::dimension;

    using boundary_type           = BoundaryManagerT::boundary_type;
    using boundary_box_type       = PhysicalBoundaryBox<dimension, boundary_type>;
    using boundary_condition_type = boundary_type::particle_condition_type;
    using data_type               = boundary_condition_type::data_type;

    using particle_array_type = boundary_type::particle_array_type;
    using particles_data_type = ParticlesData<particle_array_type>;
    using field_data_type     = FieldData<GridLayoutT, GridT>;
    using vecfield_data_type
        = TensorFieldData<1, GridLayoutT, GridT, typename boundary_type::physical_quantity_type>;

    ParticleBoundaryPatchStrategy(BoundaryManagerT& boundaryManager, std::string populationName)
        : boundaryManager_{boundaryManager}
        , populationName_{std::move(populationName)}
    {
    }

    /**
     * @brief Register the SAMRAI patch data ids of the population.
     * @param particlesId id of the population's particles (ParticlesData).
     * @param densityId id of the population's particle density.
     * @param fluxId id of the population's flux.
     */
    void registerIDs(int const particlesId, int const densityId, int const fluxId)
    {
        particlesId_ = particlesId;
        densityId_   = densityId;
        fluxId_      = fluxId;
    }

    /**
     * @brief Register the patch data ids of the population's 10 sum fields (Daughton fit, D8).
     * Only for a population with a condition that usesFaceSums(); the others keep none.
     */
    void registerSumIDs(std::array<int, core::daughton::nbrSums> const& ids) { sumIds_ = ids; }

    NO_DISCARD bool hasSums() const { return sumIds_[0] >= 0; }

    NO_DISCARD std::string const& populationName() const { return populationName_; }

    using sum_fields_type
        = std::array<typename boundary_condition_type::field_type*, core::daughton::nbrSums>;

    //! the population's 10 sum fields on @p patch; null pointers if it has none (hasSums)
    NO_DISCARD sum_fields_type sumFields(SAMRAI::hier::Patch const& patch) const
    {
        sum_fields_type fields{};
        if (hasSums())
            for (std::size_t k = 0; k < core::daughton::nbrSums; ++k)
                fields[k] = &*field_data_type::getField(patch, sumIds_[k]); // Grid -> its Field
        return fields;
    }

    /**
     * @brief True if a face of this population fits its state at StepStart from the sums of the
     * last Init or Moments stage (Daughton): they are then deposited at those stages, on the root
     * level. The open faces' fit deposits its own sums when it runs (depositDomainSums).
     */
    NO_DISCARD bool fitsFromMomentsSums() const
    {
        auto const fitsFromMomentsSums = [&](std::size_t const location) {
            auto const* boundary
                = boundaryManager_.getBoundary(static_cast<core::BoundaryLocation>(location));
            if (!boundary)
                return false;
            auto const condition = boundary->getParticleCondition(populationName_);
            return condition and condition->usesFaceSums()
                   and condition->getType() == core::ParticleBoundaryConditionType::Daughton;
        };
        return hasSums()
               and std::ranges::any_of(std::views::iota(std::size_t{0}, 2 * dimension),
                                       fitsFromMomentsSums);
    }

    /**
     * @brief Zero the 10 sum fields of @p patch and deposit, with the order-1 hat, its domain
     * particles whose cell is in one of @p bands (the open faces' fit). It runs where every
     * particle is in exactly one domain array (the particle exchange is done), so the domain
     * arrays are all it needs. Nothing if the population has no sum fields.
     *
     * Every patch zeroes its fields, also one that the bands miss: they are allocated with NaNs,
     * and the border sums add a patch's ghost nodes into its neighbours' nodes.
     */
    void depositDomainSums(SAMRAI::hier::Patch const& patch,
                           std::vector<core::Box<int, dimension>> const& bands) const
    {
        if (!hasSums())
            return;
        auto const fields = sumFields(patch);
        for (auto* field : fields)
            field->zero();

        auto const patchCells = phare_box_from<dimension>(patch.getBox());
        if (!core::intersectsAny(patchCells, bands))
            return;
        auto const& layout = field_data_type::getLayout(patch, sumIds_[0]);
        auto const inBands = [&](auto const& cell) { return core::isIn(core::Point{cell}, bands); };
        core::daughton::depositSums(getParticlesData_(patch).domainParticles, fields, layout,
                                    inBands);
    }

    /**
     * @brief Apply, on @p patch, the boundary conditions that act at this moment of the step.
     *
     * For each box of ghost cells beyond a face, the condition of that face is asked if it acts
     * at @p stage. If not, the box is skipped. So, for example, at the Refill moment only the
     * inflow faces do something. On a refined level, a condition that keeps its stock in
     * levelGhostParticles is skipped: that array holds the particles of the coarser level there.
     *
     * @param patch the patch. Nothing happens if it does not touch a physical face.
     * @param stage the moment of the step.
     * @param time the time of the stage (see core::ParticleBoundaryStage).
     * @param dt the duration of the step, 0 outside a step.
     * @param sameLevelNeighbours on a refined level, the boxes of the same-level patches near
     * @p patch (sameLevelNeighbourBoxes); null on the root level.
     */
    void apply(SAMRAI::hier::Patch const& patch, core::ParticleBoundaryStage const stage,
               double const time, double const dt,
               std::vector<core::Box<int, dimension>> const* sameLevelNeighbours = nullptr)
    {
        assertIDsSet_();

        bool const onRootLevel = patch.getPatchLevelNumber() == 0;

        // the 10 sums near the Daughton faces: deposited once per patch, before the conditions
        // act; the messenger border-sums them after this stage
        bool const depositsMomentsSums = stage == core::ParticleBoundaryStage::Init
                                         or stage == core::ParticleBoundaryStage::Moments;
        if (onRootLevel and depositsMomentsSums and fitsFromMomentsSums())
            depositSums_(patch);

        forEachPhysicalBoundaryBox<dimension>(
            patch, ghostWidth_, boundaryManager_, [&](boundary_box_type const& boundaryBox) {
                auto const condition        = getCondition_(boundaryBox);
                bool const stockIsTakenHere = !onRootLevel and condition->usesLevelGhostStock();
                if (stockIsTakenHere or !condition->actsAt(stage))
                    return;

                // the data is reached only here, so a face with nothing to do costs nothing
                auto& particles = getParticlesData_(patch);
                auto flux       = vecfield_data_type::getTensorField(patch, fluxId_);
                data_type data{particles.domainParticles, particles.patchGhostParticles,
                               particles.levelGhostParticles,
                               *field_data_type::getField(patch, densityId_), flux};
                if (hasSums())
                    data.sums = sumFields(patch);
                data.sameLevelNeighbours = sameLevelNeighbours;

                condition->apply(stage, data, boundaryBox.location, boundaryBox.box,
                                 field_data_type::getLayout(patch, densityId_), time, dt);
            });
    }

private:
    /**
     * @brief Zero the 10 sum fields of @p patch and deposit, with the order-1 hat, the particles
     * that the Daughton fits read: those in the core::faceSumBandDepth (3) cells next to each
     * Daughton face, along the whole face and the ghost overhang. With the order-1 hat node k
     * gathers the cells k - 1 and k, so the face node (with the ghost layer) and node 1 are
     * complete; the third cell only adds to nodes 2 and 3, which the Daughton fit does not read
     * (the band is the open faces' one, see depositDomainSums). That is the domain
     * particles, the ones in transit to a neighbour (patchGhostParticles: this patch deposits
     * them, the border sums carry it over) and the strays (in levelGhostParticles, in a
     * neighbour's cells, this patch holds the only copy).
     * At Moments the Daughton condition then adds its ghost layer beyond the face (decision B,
     * 2026-12-02): the face node of the sums is full, as the one of rho.
     *
     * A patch with no such face zeroes its fields too: they are allocated with NaNs, and the
     * border sums add a patch's ghost nodes into its neighbours' nodes, near the face included.
     */
    void depositSums_(SAMRAI::hier::Patch const& patch) const
    {
        auto const fields = sumFields(patch);
        for (auto* field : fields)
            field->zero();

        auto const domainBox = phare_box_from<dimension>(patch.getBox());
        std::vector<core::Box<int, dimension>> bands, strays;
        forEachPhysicalBoundaryBox<dimension>(
            patch, ghostWidth_, boundaryManager_, [&](boundary_box_type const& boundaryBox) {
                auto const condition = getCondition_(boundaryBox);
                bool const isDaughtonFace
                    = condition->getType() == core::ParticleBoundaryConditionType::Daughton;
                if (!isDaughtonFace or !condition->usesFaceSums())
                    return;
                bands.push_back(core::faceSumBand(domainBox, boundaryBox.location, ghostWidth_[0]));
                auto const s = core::strayBoxes(boundaryBox.box, domainBox);
                strays.insert(strays.end(), s.begin(), s.end());
            });
        if (bands.empty())
            return;

        auto const& layout = field_data_type::getLayout(patch, sumIds_[0]);
        auto& particles    = getParticlesData_(patch);
        auto const inBands = [&](auto const& cell) { return core::isIn(core::Point{cell}, bands); };
        core::daughton::depositSums(particles.domainParticles, fields, layout, inBands);
        core::daughton::depositSums(particles.patchGhostParticles, fields, layout, inBands);
        if (!strays.empty())
            core::daughton::depositSums(
                particles.levelGhostParticles, fields, layout,
                [&](auto const& cell) { return core::isIn(core::Point{cell}, strays); });
    }

    void assertIDsSet_() const
    {
        assert(particlesId_ >= 0 && densityId_ >= 0 && fluxId_ >= 0
               && "ParticleBoundaryPatchStrategy: IDs must be registered before use");
    }

    /** @brief The particle boundary condition of the population on the boundary of
     *  @p boundaryBox. */
    std::shared_ptr<boundary_condition_type>
    getCondition_(boundary_box_type const& boundaryBox) const
    {
        auto condition = boundaryBox.boundary.getParticleCondition(populationName_);
        if (!condition)
            throw std::runtime_error("Particle boundary condition not found for population "
                                     + populationName_ + ".");
        return condition;
    }

    /** @brief The particle arrays of the population on @p patch. */
    particles_data_type& getParticlesData_(SAMRAI::hier::Patch const& patch) const
    {
        auto particles
            = std::dynamic_pointer_cast<particles_data_type>(patch.getPatchData(particlesId_));
        if (!particles)
            throw std::runtime_error("cannot cast to ParticlesData");
        return *particles;
    }

    BoundaryManagerT& boundaryManager_; //!< a reference to the boundary manager
    std::string populationName_;        //!< the population this strategy serves

    //! width of the particle ghost layer, the layer the boundary conditions act on
    SAMRAI::hier::IntVector const ghostWidth_{
        SAMRAI::tbox::Dimension{static_cast<unsigned short>(dimension)},
        static_cast<int>(GridLayoutT::options.particle_ghost_width)};

    int particlesId_ = -1; //!< patch data id of the population's particles
    int densityId_   = -1; //!< patch data id of the population's particle density
    int fluxId_      = -1; //!< patch data id of the population's flux
    //! patch data ids of the population's 10 sum fields (-1: none)
    std::array<int, core::daughton::nbrSums> sumIds_ = [] {
        std::array<int, core::daughton::nbrSums> ids;
        ids.fill(-1);
        return ids;
    }();
};

} // namespace PHARE::amr

#endif // PHARE_AMR_PARTICLE_BOUNDARY_PATCH_STRATEGY_HPP
