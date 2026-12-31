#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PARTICLE_BOUNDARY_CONDITION_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PARTICLE_BOUNDARY_CONDITION_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/data/vecfield/vecfield.hpp"
#include "core/numerics/moments/level_ghost_ownership.hpp"
#include "core/utilities/box/box.hpp"
#include "core/def.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>

namespace PHARE::core
{
/**
 * @brief Supported types of particle boundary conditions.
 */
enum class ParticleBoundaryConditionType : int {
    None,
    Reflective,
    Outflow,
    Inflow,
};


/**
 * @brief The moments of a time step where a particle boundary condition may act.
 *
 * Each condition acts at some of these moments only, and says which ones in actsAt(). At each
 * moment, only the conditions that act then are called. Order in a time step:
 *
 *     Refill            when a level is created, or regridded
 *     Moments           then, once the domain particles are deposited
 *     ----              push of copies (domain_only, part 1 of the step)
 *     PredictedRefill   after it
 *     PredictedMoments  then, before the border sums
 *     ----              real push (all, part 2 of the step)
 *     Refill            after it
 *     Moments           then, before the border sums
 *     ----              border sums
 *     ----              particle exchange (part 2 only)
 *
 * Both parts of the step do the same thing: refill, then deposit. They differ in what the
 * particle arrays hold: after the push of copies, the arrays have not moved (they are still at
 * the start of the step, and the real push needs them so), so the Predicted stages must not
 * change them; after the real push, they have moved.
 *
 * What each condition does:
 *
 *                     Inflow                  Outflow                 Reflective
 *     PredictedRefill draw a temp stock at    -                       -
 *                     the new time
 *     PredictedMoments deposit the temp stock complete the face nodes make rho and F symmetric
 *     Refill          draw the stock (or take erase the ions there    -
 *                     the temp one)
 *     Moments         deposit the stock       complete the face nodes make rho and F symmetric
 *
 * The "stock" is the set of particles kept in the ghost cells beyond the face. Outflow keeps none:
 * the updater erases the particles that cross the face, and Outflow only completes the nodes the
 * face cuts.
 */
enum class ParticleBoundaryStage : int {
    PredictedRefill,
    PredictedMoments,
    Refill,
    Moments,
};


/**
 * @brief What a particle boundary condition needs to know about one ion population.
 *
 * Taken from the population's particle initializer, so that the particles drawn at a boundary
 * look like those drawn in the domain (same number per cell, so the same weight for the same
 * density).
 */
struct ParticleBoundaryInfo
{
    std::string name;                      //!< name of the population
    std::uint32_t nbrParticlesPerCell = 0; //!< particles drawn per cell
    std::optional<std::size_t> seed{};     //!< random seed; none means a random one
    double charge = 0.;                    //!< charge of its particles (0 if not given)
};


/**
 * @brief What a particle boundary condition may read or change: the particle arrays and the
 * moments of one population on one patch.
 *
 * It only holds references. It is built just before a call and thrown away after.
 */
template<typename ParticleArrayT, typename FieldT, typename VecFieldT>
struct ParticleBoundaryData
{
    ParticleArrayT& domainParticles;     //!< particles inside the patch
    ParticleArrayT& patchGhostParticles; //!< copies of the particles that just left the patch
    ParticleArrayT& levelGhostParticles; //!< on the root level: the stock beyond the faces
    FieldT& density;                     //!< particle density of the population
    VecFieldT& flux;                     //!< flux of the population

    //! the ghost cells whose stock this patch deposits: every patch in reach of a cell holds its
    //! stock, one of them deposits it. They hold the same particles (draws are keyed by cell),
    //! another draw of the same plasma across a periodic seam (there the cell has two indices)
    LevelGhostOwnership<ParticleArrayT::dimension> const& ghostOwnership;
};


/**
 * @brief Interface of the particle boundary conditions.
 *
 * A concrete condition (inflow, outflow, ...) says at which moments of the step it acts (actsAt)
 * and what it does then (apply). apply is only called at the moments where actsAt is true.
 *
 * @tparam ParticleArrayT The type of the particle array.
 * @tparam FieldT The type of a scalar field (the density).
 * @tparam GridLayoutT The grid layout type.
 */
template<typename ParticleArrayT, typename FieldT, typename GridLayoutT>
class IParticleBoundaryCondition
{
public:
    static constexpr std::size_t dimension = GridLayoutT::dimension;

    using particle_array_type = ParticleArrayT;
    using field_type          = FieldT;
    using grid_layout_type    = GridLayoutT;
    using physical_quantity_type = decltype(GridLayoutT::options.field_options)::Quantity;
    using vector_field_type      = VecField<FieldT, physical_quantity_type>;
    using data_type = ParticleBoundaryData<ParticleArrayT, FieldT, vector_field_type>;

    virtual ~IParticleBoundaryCondition() = default;

    /** @brief Return the type of the boundary condition. */
    virtual ParticleBoundaryConditionType getType() const = 0;

    /** @brief True if the condition has something to do at this moment of the step. */
    virtual bool actsAt(ParticleBoundaryStage const stage) const = 0;

    /** @brief True if the condition also acts on the refined levels, false: root level only. */
    virtual bool actsOnRefinedLevels() const { return false; }

    /**
     * @brief Do the work of this moment of the step, in one box of ghost cells beyond a face.
     *
     * @param stage the moment of the step. actsAt(stage) is true.
     * @param data the particles and moments of the population on the patch.
     * @param location the face that rules the box. It gives the normal direction and the side.
     * @param ghostBox the box of ghost cells, in AMR indices (like a particle's iCell).
     * @param gridLayout the layout of the patch.
     * @param time the time of the step.
     */
    virtual void apply(ParticleBoundaryStage const stage, data_type& data,
                       BoundaryLocation const location, Box<int, dimension> const& ghostBox,
                       GridLayoutT const& gridLayout, double const time)
        = 0;
};

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PARTICLE_BOUNDARY_CONDITION_HPP
