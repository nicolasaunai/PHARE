#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PARTICLE_BOUNDARY_CONDITION_OPEN_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PARTICLE_BOUNDARY_CONDITION_OPEN_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/data/ions/particle_initializers/maxwellian_particle_initializer.hpp"
#include "core/numerics/boundary_condition/ballistic_advance.hpp"
#include "core/numerics/boundary_condition/daughton_face_sums.hpp"
#include "core/numerics/boundary_condition/daughton_injection.hpp"
#include "core/numerics/boundary_condition/open_face_ghost_state.hpp"
#include "core/numerics/boundary_condition/open_face_state.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition.hpp"
#include "core/numerics/interpolator/interpolator.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/utilities/random.hpp"
#include "core/def.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <iterator>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace PHARE::core
{
/**
 * @brief Particle boundary condition of an open face, for one population (IMPL_SPEC_v1 section
 * 1.5, PLAN_v4 section 3, piece B1).
 *
 * With a ghost state (an OpenFaceState shared with the field conditions of the face), particles
 * leave freely through the face (the updater drops them) and come in from a reservoir PRIVATE to
 * this condition: it is drawn at each step in the particle ghost cells in front of the patch's own
 * cells, from the full-covariance Gaussian of the ghost state, and pushed in a straight line (no
 * E, no B) by the condition itself. levelGhostParticles is never used, and the updater never sees
 * the reservoir.
 *
 *     StepStart         draw the reservoir: ppc particles per ghost cell, uniform in the cell,
 *                       weight n_g / ppc, velocity from the cell's ghost state
 *     PredictedMoments  deposit a copy of the reservoir advanced by dt, the part of it now inside
 *                       the domain (own cells or a neighbour's), then the ghost layer. The
 *                       particle arrays are not changed
 *     Refill            advance the reservoir by dt: entrants in the own cells become domain
 *                       particles (and are kept), entrants in a neighbour's cells are kept as
 *                       strays, the rest is dropped
 *     Moments           deposit the entrants and the strays (the updater deposited the domain
 *                       before they came in), the strays into the 10 sum fields too, then the
 *                       ghost layer. At level creation (dt = 0): the ghost layer only
 *     Leavers           hand the strays to the neighbour (patchGhostParticles: the particle
 *                       exchange gives them to its domain), then forget the step
 *
 * The ghost layer is a fresh draw of the same recipe (another key), never pushed and never kept:
 * it fills the ghost cells so that the face nodes of rho and F are complete. Both deposits of a
 * step draw it at the same time, so it is the same particles.
 *
 * Draws are keyed by (seed, time, tag, population, level, ghost cell), as the Daughton condition's,
 * so they do not depend on the patch layout: one patch along a face gives the same particles as
 * two. Each patch draws only in front of its own cells, so no particle has a twin.
 *
 * A particle of the reservoir moves at most its speed times dt: one that starts beyond the
 * reservoir (deeper than the particle ghost width) is never drawn. A warning is given once when a
 * ghost state makes (|u_n| + 3 v_th,n) dt / dx exceed that width.
 *
 * Without a ghost state (null pointer, or the default constructor: what the factory registers
 * today), nothing comes in: particles leave, and the condition only hands its strays over at
 * Leavers, as the stub it replaces did.
 */
template<typename ParticleArrayT, typename FieldT, typename GridLayoutT>
class ParticleBoundaryConditionOpen
    : public IParticleBoundaryCondition<ParticleArrayT, FieldT, GridLayoutT>
{
public:
    using Super     = IParticleBoundaryCondition<ParticleArrayT, FieldT, GridLayoutT>;
    using data_type = Super::data_type;
    static constexpr std::size_t dimension = Super::dimension;
    using state_type                       = OpenFaceState<dimension>;

    //! no ghost state: particles leave, nothing comes in
    ParticleBoundaryConditionOpen() = default;

    /**
     * @param population the population: name, particles per cell, seed.
     * @param state the ghost state of the face, shared with its field conditions; null: nothing
     * comes in (as the default constructor).
     * @param populationIndex index of the population in the state's populations.
     */
    ParticleBoundaryConditionOpen(ParticleBoundaryInfo const& population,
                                  std::shared_ptr<state_type const> state,
                                  std::size_t const populationIndex)
        : state_{std::move(state)}
        , populationIndex_{populationIndex}
        , populationName_{population.name}
        , nbrParticlesPerCell_{population.nbrParticlesPerCell}
        , seed_{MaxwellianParticleInitializer<ParticleArrayT, GridLayoutT>::baseSeed(
              population.seed)}
        , populationKey_{fnv1a64(population.name)}
    {
        if (hasGhostState_() and nbrParticlesPerCell_ == 0)
            throw std::runtime_error("Open boundary: population '" + population.name
                                     + "' has no particles per cell.");
    }

    ParticleBoundaryConditionType getType() const override
    {
        return ParticleBoundaryConditionType::Open;
    }

    bool actsAt(ParticleBoundaryStage const stage) const override
    {
        switch (stage)
        {
            case ParticleBoundaryStage::PredictedMoments:
            case ParticleBoundaryStage::Moments:
            case ParticleBoundaryStage::Leavers: return true;
            case ParticleBoundaryStage::StepStart:
            case ParticleBoundaryStage::Refill: return hasGhostState_();
            case ParticleBoundaryStage::Init:
            case ParticleBoundaryStage::PredictedRefill: return false;
        }
        return false;
    }

    //! without a ghost state its strays are in levelGhostParticles, where the updater deposits
    //! them; with one, the updater never sees the reservoir and the condition deposits them
    bool handsStraysOver() const override { return !hasGhostState_(); }

    //! the fit of the ghost state reads the border-summed sums of the nodes inside the face
    bool usesFaceSums() const override { return hasGhostState_(); }
    bool usesLevelGhostStock() const override { return !hasGhostState_(); }

    //! true once the depth warning was given (see the class documentation)
    NO_DISCARD bool depthWarningIssued() const { return depthWarningIssued_; }

    void apply(ParticleBoundaryStage const stage, data_type& data, BoundaryLocation const location,
               Box<int, dimension> const& ghostBox, GridLayoutT const& gridLayout,
               double const time, double const dt) override
    {
        if (!hasGhostState_())
        {
            applyWithoutGhostState_(stage, data, ghostBox, gridLayout);
            return;
        }

        Face const face{location, ghostBox, gridLayout};
        switch (stage)
        {
            case ParticleBoundaryStage::StepStart:
                drawReservoir_(reservoirOf_(face), face, time, dt);
                break;
            case ParticleBoundaryStage::PredictedMoments:
                if (auto const* reservoir = findReservoir_(face))
                    depositPredictedEntrants_(*reservoir, data, face, gridLayout, dt);
                depositGhostLayer_(data, face, gridLayout, time);
                break;
            case ParticleBoundaryStage::Refill:
                if (auto* reservoir = findReservoir_(face))
                    admitEntrants_(*reservoir, data, face, dt);
                break;
            case ParticleBoundaryStage::Moments:
            {
                bool const levelCreation = !(dt > 0.);
                if (auto* reservoir = findReservoir_(face); reservoir and !levelCreation)
                    depositEntrants_(*reservoir, data, gridLayout);
                depositGhostLayer_(data, face, gridLayout, time);
                break;
            }
            case ParticleBoundaryStage::Leavers:
                if (auto* reservoir = findReservoir_(face))
                    handStraysOver_(*reservoir, data);
                forget_(face);
                break;
            case ParticleBoundaryStage::Init:
            case ParticleBoundaryStage::PredictedRefill: break; // does not act then
        }
    }

private:
    using Point         = std::array<int, dimension>;
    using particle_type = ParticleArrayT::value_type;
    using Particles     = std::vector<particle_type>;
    using interpolator_type
        = Interpolator<dimension, GridLayoutT::options.interp_order>;

    //! depth of the reservoir, in cells: the particle ghost layer
    static constexpr int reservoirDepth = GridLayoutT::options.particle_ghost_width;

    static constexpr std::uint64_t reservoirTag_  = 0x11;
    static constexpr std::uint64_t ghostLayerTag_ = 0x12;


    /** @brief What the stages need to know of the face, on one patch, in AMR indices. */
    struct Face
    {
        Face(BoundaryLocation const location, Box<int, dimension> const& ghostBox,
             GridLayoutT const& layout)
            : normal{static_cast<std::size_t>(getDirection(location))}
            , level{layout.levelNumber()}
            , ghostBox{ghostBox}
            , ownCells{layout.AMRBox()}
            , reservoirCells{frontOfOwnCells(ghostBox, ownCells)}
            , neighbourCells{strayBoxes(ghostBox, ownCells)}
            , meshSize{layout.meshSize()}
        {
        }

        std::size_t normal; //!< 0, 1, 2: x, y, z
        int level;
        Box<int, dimension> ghostBox;
        Box<int, dimension> ownCells;
        Box<int, dimension> reservoirCells;              //!< the ghost cells this patch draws
        std::vector<Box<int, dimension>> neighbourCells; //!< where a stray can land
        std::array<double, dimension> meshSize;
    };


    /** @brief Where a particle of the reservoir is after a straight move. */
    enum class Landing { OwnCell, NeighbourCell, Elsewhere };

    static Landing landingOf_(particle_type const& particle, Face const& face)
    {
        if (isIn(particle.iCell, face.ownCells))
            return Landing::OwnCell;
        if (isIn(particle.iCell, face.neighbourCells))
            return Landing::NeighbourCell;
        return Landing::Elsewhere; // still beyond the face, or out of the deposit's reach
    }


    /** @brief One reservoir per ghost box: one condition serves every patch of its face on this
     * rank, and the stages of a step visit the patches one after the other. */
    struct Reservoir
    {
        int level;
        Box<int, dimension> ghostBox;
        Particles particles; //!< drawn at StepStart, beyond the face
        Particles entrants;  //!< came into the own cells at Refill
        Particles strays;    //!< came into a neighbour's cells at Refill

        bool isFor(Face const& face) const
        {
            return level == face.level and ghostBox == face.ghostBox;
        }
    };


    bool hasGhostState_() const { return state_ != nullptr; }


    /** @brief No ghost state: the stub's behaviour. Strays (stock particles the real push took
     * into a neighbour's cells) are handed to the neighbour through the particle exchange, which
     * sends the patch ghosts in a neighbour's cells to that neighbour's domain. What to deposit
     * at PredictedMoments and Moments was never decided: nothing. */
    void applyWithoutGhostState_(ParticleBoundaryStage const stage, data_type& data,
                                 Box<int, dimension> const& ghostBox, GridLayoutT const& layout)
    {
        if (stage != ParticleBoundaryStage::Leavers)
            return;
        auto& stock = data.levelGhostParticles;
        for (auto const& strays : strayBoxes(ghostBox, layout.AMRBox()))
        {
            stock.export_particles(strays, data.patchGhostParticles);
            stock.erase_in(strays);
        }
    }


    // ---------------------------------------------------------------- the stages

    void drawReservoir_(Reservoir& reservoir, Face const& face, double const time,
                        double const dt)
    {
        reservoir.particles.clear();
        reservoir.entrants.clear();
        reservoir.strays.clear();
        forEachDrawableCell_(face, [&](Point const& ghostCell, daughton::Moments const& ghost) {
            drawCell_(reservoir.particles, ghostCell, ghost, face,
                      generator_(ghostCell, time, reservoirTag_, face.level));
            warnOnceIfEntrantsAreMissed_(ghost, face, dt);
        });
    }


    //! the predicted push moved copies only: the reservoir stays at the start of the step
    void depositPredictedEntrants_(Reservoir const& reservoir, data_type& data, Face const& face,
                                   GridLayoutT const& layout, double const dt)
    {
        predicted_ = reservoir.particles;
        ballisticAdvance(predicted_, face.meshSize, dt);
        std::erase_if(predicted_, [&](particle_type const& particle) {
            return landingOf_(particle, face) == Landing::Elsewhere;
        });
        interpolator_(predicted_, data.density, data.flux, layout);
    }


    void admitEntrants_(Reservoir& reservoir, data_type& data, Face const& face, double const dt)
    {
        ballisticAdvance(reservoir.particles, face.meshSize, dt);
        auto const landsIn = [&](Landing const landing) {
            return [&face, landing](particle_type const& particle) {
                return landingOf_(particle, face) == landing;
            };
        };
        std::ranges::copy_if(reservoir.particles, std::back_inserter(reservoir.entrants),
                             landsIn(Landing::OwnCell));
        std::ranges::copy_if(reservoir.particles, std::back_inserter(reservoir.strays),
                             landsIn(Landing::NeighbourCell));
        reservoir.particles.clear(); // the rest did not come in: dropped

        data.domainParticles.reserve(data.domainParticles.size() + reservoir.entrants.size());
        for (auto const& entrant : reservoir.entrants)
            data.domainParticles.push_back(entrant);
    }


    /** @brief The updater deposited the domain before the entrants came in, and never sees the
     * strays. The entrants are in the domain when the sum fields are filled (just before this
     * stage): only the strays are added to them. */
    void depositEntrants_(Reservoir& reservoir, data_type& data, GridLayoutT const& layout)
    {
        interpolator_(reservoir.entrants, data.density, data.flux, layout);
        interpolator_(reservoir.strays, data.density, data.flux, layout);
        if (data.sums[0])
            daughton::depositSums(reservoir.strays, data.sums, layout,
                                  [](auto const& /*cell*/) { return true; });
    }


    //! the strays are this patch's only copy: the particle exchange gives them to the neighbour
    static void handStraysOver_(Reservoir const& reservoir, data_type& data)
    {
        data.patchGhostParticles.reserve(data.patchGhostParticles.size()
                                         + reservoir.strays.size());
        for (auto const& stray : reservoir.strays)
            data.patchGhostParticles.push_back(stray);
    }


    void depositGhostLayer_(data_type& data, Face const& face, GridLayoutT const& layout,
                            double const time)
    {
        ghostLayer_.clear();
        forEachDrawableCell_(face, [&](Point const& ghostCell, daughton::Moments const& ghost) {
            drawCell_(ghostLayer_, ghostCell, ghost, face,
                      generator_(ghostCell, time, ghostLayerTag_, face.level));
        });
        interpolator_(ghostLayer_, data.density, data.flux, layout);
    }


    // ---------------------------------------------------------------- the draws

    //! calls @p fn(ghostCell, ghostState) for each ghost cell this patch draws where the
    //! population is present (drawableState: a thin one is not drawn, a cold one is, as a beam)
    template<typename Fn>
    void forEachDrawableCell_(Face const& face, Fn&& fn) const
    {
        for_each_point(face.reservoirCells, [&](auto const& point) {
            Point const ghostCell = point.toArray();
            if (auto const ghost
                = drawableState(state_->cellGhost(face.level, ghostCell, populationIndex_)))
                fn(ghostCell, *ghost);
        });
    }


    //! ppc particles uniform in @p ghostCell, of weight n_g / ppc, from the Gaussian of @p ghost
    void drawCell_(Particles& into, Point const& ghostCell, daughton::Moments const& ghost,
                   Face const& face, SplitMix64 generator) const
    {
        std::normal_distribution<double> gauss{0., 1.};
        ParticleDeltaDistribution<double> uniformInCell;
        double const weight = ghost.n / nbrParticlesPerCell_;
        for (std::uint32_t i = 0; i < nbrParticlesPerCell_; ++i)
        {
            // a braced list is evaluated in order: the normal draw first, the same draws as before
            std::array<double, 3> const standardNormals{gauss(generator), gauss(generator),
                                                        gauss(generator)};
            auto const velocity = ghostVelocity(ghost, face.normal, standardNormals);
            auto const delta
                = for_N_make_array<dimension>([&](auto) { return uniformInCell(generator); });
            into.push_back(particle_type{weight, ghostCell, delta, velocity});
        }
    }


    //! the random generator of one ghost cell at one moment: the key does not depend on the patch
    SplitMix64 generator_(Point const& ghostCell, double const time, std::uint64_t const tag,
                          int const level) const
    {
        auto const seed
            = hash_combine(hash_combine(seed_, std::bit_cast<std::uint64_t>(time)), tag);
        return SplitMix64{cell_key(seed, populationKey_, level, ghostCell)};
    }


    /** @brief T12: entrants that start deeper than the reservoir are never drawn. Almost every
     * particle moves less than (|u_n| + 3 v_th,n) dt along the normal. */
    void warnOnceIfEntrantsAreMissed_(daughton::Moments const& ghost, Face const& face,
                                      double const dt)
    {
        if (depthWarningIssued_)
            return;
        auto const normalPressure       = ghost.P[daughton::pairIndex(face.normal, face.normal)];
        double const normalThermalSpeed = std::sqrt(normalPressure / ghost.n);
        double const fastNormalSpeed    = std::abs(ghost.U[face.normal]) + 3. * normalThermalSpeed;
        double const cellsPerStep       = fastNormalSpeed * dt / face.meshSize[face.normal];
        if (!(cellsPerStep > static_cast<double>(reservoirDepth)))
            return;

        depthWarningIssued_ = true;
        std::cerr << "WARNING open boundary, population '" << populationName_
                  << "': (|u_n| + 3 v_th,n) dt / dx = " << cellsPerStep
                  << " cells, beyond the particle ghost width (" << reservoirDepth
                  << "): entrants from beyond the reservoir are missed. Reduce dt.\n";
    }


    // ---------------------------------------------------------------- the reservoirs

    Reservoir* findReservoir_(Face const& face)
    {
        auto const found = std::ranges::find_if(
            reservoirs_, [&](Reservoir const& reservoir) { return reservoir.isFor(face); });
        return found == reservoirs_.end() ? nullptr : &*found;
    }

    Reservoir& reservoirOf_(Face const& face)
    {
        if (auto* reservoir = findReservoir_(face))
            return *reservoir;
        return reservoirs_.emplace_back(Reservoir{face.level, face.ghostBox, {}, {}, {}});
    }

    //! the step is over for this box: nothing is kept until the next StepStart
    void forget_(Face const& face)
    {
        std::erase_if(reservoirs_, [&](Reservoir const& reservoir) { return reservoir.isFor(face); });
    }


    std::shared_ptr<state_type const> state_{};
    std::size_t populationIndex_ = 0;
    std::string populationName_{};
    std::uint32_t nbrParticlesPerCell_ = 0;
    std::uint64_t seed_                = 0; //!< key base, drawn once if the population has no seed
    std::uint64_t populationKey_       = 0; //!< two populations must not get the same particles
    bool depthWarningIssued_           = false;

    std::vector<Reservoir> reservoirs_{}; //!< a few: one per ghost box of this face on this rank

    // initialized here too, so that a const condition can be default-constructed (no state)
    Particles predicted_{};  //!< the predicted copy of a reservoir, kept to reuse its memory
    Particles ghostLayer_{}; //!< the ghost layer, kept to reuse its memory
    interpolator_type interpolator_{};
};
} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PARTICLE_BOUNDARY_CONDITION_OPEN_HPP
