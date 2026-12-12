#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PARTICLE_BOUNDARY_CONDITION_OPEN_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PARTICLE_BOUNDARY_CONDITION_OPEN_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/data/ions/particle_initializers/maxwellian_particle_initializer.hpp"
#include "core/numerics/boundary_condition/ballistic_advance.hpp"
#include "core/numerics/boundary_condition/daughton_injection.hpp"
#include "core/numerics/boundary_condition/open_face_fit.hpp"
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
#include <map>
#include <memory>
#include <optional>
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
 * With a ghost state (an OpenFaceState shared with the other populations of the face), particles
 * leave freely through the face (the updater drops them) and come in from a reservoir PRIVATE to
 * this condition: it is drawn at each step in the particle ghost cells in front of the patch's own
 * cells, from the full-covariance Gaussian of the ghost state, and pushed in a straight line (no
 * E, no B) by the condition itself. levelGhostParticles is never used, and the updater never sees
 * the reservoir.
 *
 *     StepStart         refined level: fit the own band. Draw the reservoir: ppc particles per
 *                       ghost cell, uniform in the cell, weight n_g / ppc, velocity from the
 *                       cell's ghost state
 *     PredictedMoments  deposit a copy of the reservoir advanced by dt, the part of it now inside
 *                       the domain (own cells or a neighbour's), then the ghost layer. The
 *                       particle arrays are not changed
 *     Refill            advance the reservoir by dt: entrants in the own cells become domain
 *                       particles (and are kept), entrants in a neighbour's cells are kept as
 *                       strays, the rest is dropped
 *     Moments           deposit the entrants and the strays (the updater deposited the domain
 *                       before they came in), then the ghost layer. At level creation (dt = 0):
 *                       the ghost layer only
 *     Leavers           hand the strays to the neighbour (patchGhostParticles: the particle
 *                       exchange gives them to its domain), then forget the step
 *
 * Where the ghost state comes from: on the root level, the face table for every ghost cell. On a
 * refined level, a front cell is drawn from the fit of the own face cell it is in front of, taken
 * at StepStart from the patch's own domain particles in its band (heldBandMean, before the push,
 * as the level-0 table is fitted at the start of its step), with the wave {a, cf} of the table's
 * level-0 cell: a sheet resolved by the fine level only keeps its fine profile. The coarse-fine
 * overhang (the coarser level's plasma: no own particle there), and a face cell whose own band has
 * too few particles, take the table's level-0 state.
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
 * On a refined level (the patch strategy gives the same-level neighbours,
 * ParticleBoundaryData::sameLevelNeighbours) the ghost box can also overhang a coarse-fine edge
 * along the face, in front of no same-level patch touching the face: nobody draws there. The
 * patch then also draws this "coarse-fine overhang", so that entrants cross the face obliquely
 * from there and the face node at the end of the patch is complete. Two patches touching the face
 * can share overhang cells (a narrow coarse-fine gap between them, or a corner along a 2D face):
 *  - reservoir: each draws its whole overhang (same keys: the same particles) and admits from it
 *    only the entrants that land in its own cells. An entrant is thus admitted once, by the patch
 *    that owns its cell, however far from the other one it lands (a single drawer could not hand
 *    over a particle beyond its particle ghost width);
 *  - ghost layer: drawn once, by the first of those patches in lexicographic order of their
 *    boxes (the order of the level ghost particles' deposit, core::LevelGhostOwnership), and
 *    deposited by it in its ghost nodes too: the border sums give the shared nodes their part,
 *    as for a level ghost particle.
 * Entrants from the patch's own front that land in a coarse-fine level-ghost cell are dropped
 * (the coarser level holds the plasma there; its split particles are the level ghosts) and
 * counted; those that go past the patch (through a thin patch, or farther than the particle ghost
 * width) into cells no same-level patch can receive from it are dropped, counted and warned about
 * once. On the root level nothing of this applies: the overhang is a same-level neighbour's front,
 * or beyond a physical end.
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
     * @param state the ghost state of the face, shared with its other populations; null: nothing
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

    bool usesLevelGhostStock() const override { return !hasGhostState_(); }

    //! true once the depth warning was given (see the class documentation)
    NO_DISCARD bool depthWarningIssued() const { return depthWarningIssued_; }

    /** @brief The entrants dropped inside the domain on a refined level (never on the root). */
    struct EntrantLosses
    {
        //! from the front of the own cells, landed beside the patch in a coarse-fine
        //! level-ghost cell: expected at such an edge
        std::size_t intoCoarseFineCells = 0;
        //! from the front of the own cells, went past the patch (through a thin one, or farther
        //! than the particle ghost width) into cells it cannot hand to a same-level patch
        std::size_t pastThePatch = 0;
    };
    NO_DISCARD EntrantLosses const& entrantLosses() const { return losses_; }

    void apply(ParticleBoundaryStage const stage, data_type& data, BoundaryLocation const location,
               Box<int, dimension> const& ghostBox, GridLayoutT const& gridLayout,
               double const time, double const dt) override
    {
        if (!hasGhostState_())
        {
            applyWithoutGhostState_(stage, data, ghostBox, gridLayout);
            return;
        }

        Face const face = faceOn_(location, ghostBox, gridLayout, data.sameLevelNeighbours);
        switch (stage)
        {
            case ParticleBoundaryStage::StepStart: {
                auto& reservoir = reservoirOf_(face);
                // the plasma as the step starts, before any push
                reservoir.ownBandFit = ownBandFitOf_(data.domainParticles, face);
                drawReservoir_(reservoir, face, time, dt);
                break;
            }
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

    // everything deposited is within the particle ghost width of the patch, and the primal
    // stencil of a particle in cell c ends at node c + 1 at order 1, c + 2 at orders 2 and 3
    // (Interpolator::computeStartLeftShift): it must end within the field ghost nodes, the last
    // of which is the last domain node (upper cell + 1) + field_ghost_width
    static constexpr int stencilReachAbove = GridLayoutT::options.interp_order == 1 ? 1 : 2;
    static_assert(reservoirDepth + stencilReachAbove <= GridLayoutT::options.field_ghost_width + 1,
                  "a deposit near the face would write beyond the field ghost nodes");

    static constexpr std::uint64_t reservoirTag_  = 0x11;
    static constexpr std::uint64_t ghostLayerTag_ = 0x12;


    using Box_t = Box<int, dimension>;

    /** @brief What the stages need to know of the face, on one patch, in AMR indices. */
    struct Face
    {
        std::size_t normal; //!< 0, 1, 2: x, y, z
        Side side;          //!< Lower: the inside is toward larger indices
        int level;
        Box_t ghostBox;
        Box_t ownCells;
        std::array<double, dimension> meshSize;
        //! the cells on the inner side of the face within the particle ghost width of the patch:
        //! the farthest a stray can be handed over, and a deposit stays in the field ghost nodes
        Box_t reachInside;
        //! refined level: a cell inside the domain that is neither this patch's nor a
        //! same-level neighbour's belongs to the coarser level
        bool knowsCoarseFineCells;
        Box_t frontCells; //!< the ghost cells in front of the own cells (a whole corner box)
        //! refined level: the coarse-fine overhang, where the reservoir is drawn too
        std::vector<Box_t> overhangCells;
        //! refined level: the part of the overhang where this patch draws the ghost layer
        std::vector<Box_t> ghostLayerOverhangCells;
        std::vector<Box_t> neighbourCells; //!< where a stray can land
        //! refined level: the band the patch fits its own face cells from (it touches the face)
        std::optional<OpenFaceBandOnPatch<dimension>> ownBand;

        bool isLower() const { return side == Side::Lower; }

        //! the face cells this patch fits itself (refined level); none on the root level
        std::optional<Box_t> ownFittedFaceCells() const
        {
            return ownBand ? ownBand->heldFaceCells() : std::nullopt;
        }

        //! the own face cell @p ghostCell is in front of; at a physical corner, the end cell
        Point ownFaceCellOf(Point ghostCell) const
        {
            for (std::size_t direction = 0; direction < dimension; ++direction)
                ghostCell[direction] = std::clamp(ghostCell[direction], ownCells.lower[direction],
                                                  ownCells.upper[direction]);
            return ghostCell;
        }

        bool isBeyond(Point const& cell) const
        {
            return isLower() ? cell[normal] < ownCells.lower[normal]
                             : cell[normal] > ownCells.upper[normal];
        }

        //! deeper than the patch along the normal: through it
        bool isPastThePatch(Point const& cell) const
        {
            return isLower() ? cell[normal] > ownCells.upper[normal]
                             : cell[normal] < ownCells.lower[normal];
        }

        bool isTouchedBy(Box_t const& patch) const
        {
            return isLower() ? patch.lower[normal] == ownCells.lower[normal]
                             : patch.upper[normal] == ownCells.upper[normal];
        }

        //! the ghost cells beyond the face in front of @p patch's cells
        Box_t frontOf(Box_t patch) const
        {
            patch.lower[normal] = ghostBox.lower[normal];
            patch.upper[normal] = ghostBox.upper[normal];
            return patch;
        }
    };


    static Face faceOn_(BoundaryLocation const location, Box_t const& ghostBox,
                        GridLayoutT const& layout, std::vector<Box_t> const* sameLevelNeighbours)
    {
        auto const normal  = static_cast<std::size_t>(getDirection(location));
        bool const isLower = getSide(location) == Side::Lower;
        auto const own     = layout.AMRBox();
        Face face{.normal                  = normal,
                  .side                    = getSide(location),
                  .level                   = layout.levelNumber(),
                  .ghostBox                = ghostBox,
                  .ownCells                = own,
                  .meshSize                = layout.meshSize(),
                  .reachInside             = reachInside_(own, normal, isLower),
                  .knowsCoarseFineCells    = sameLevelNeighbours != nullptr,
                  .frontCells              = frontOfOwnCells(ghostBox, own),
                  .overhangCells           = {},
                  .ghostLayerOverhangCells = {},
                  .neighbourCells          = {},
                  .ownBand                 = std::nullopt};

        if (!face.knowsCoarseFineCells)
        {
            // root level: the overhang along the face is a neighbour's front, which it draws
            face.neighbourCells = strayBoxes(ghostBox, own);
            return face;
        }
        // the patch touches the face: along the normal its face layer is the domain's
        auto const& ownCellsAsTheDomain = own;
        face.ownBand = OpenFaceBandOnPatch<dimension>{location, ownCellsAsTheDomain, own};
        auto const neighbours       = inLexicographicOrder_(*sameLevelNeighbours);
        auto const patchesAtTheFace = otherPatchesTouching_(face, neighbours);
        face.overhangCells          = coarseFineOverhang_(face, patchesAtTheFace);
        face.ghostLayerOverhangCells
            = ghostLayerPartOf_(face.overhangCells, face, patchesAtTheFace);
        face.neighbourCells = refinedNeighbourCells_(face, neighbours);
        return face;
    }


    static Box_t reachInside_(Box_t const& own, std::size_t const normal, bool const isLower)
    {
        auto reach = grow(own, reservoirDepth);
        if (isLower)
            reach.lower[normal] = own.lower[normal];
        else
            reach.upper[normal] = own.upper[normal];
        return reach;
    }


    //! sorted, so that the cells drawn (and their order) do not depend on how SAMRAI lists them
    static std::vector<Box_t> inLexicographicOrder_(std::vector<Box_t> boxes)
    {
        std::ranges::sort(boxes, [](Box_t const& first, Box_t const& second) {
            return lexicographicLess(first, second);
        });
        return boxes;
    }


    static std::vector<Box_t> withoutCellsOf_(std::vector<Box_t> const& boxes, Box_t const& hole)
    {
        std::vector<Box_t> rest;
        for (auto const& box : boxes)
            std::ranges::copy(boxMinus(box, hole), std::back_inserter(rest));
        return rest;
    }


    //! the same-level patches touching the face, but this one. A same-level patch with this very
    //! box (a SAMRAI overlap) is not told apart: both draw, as on the root level
    static std::vector<Box_t> otherPatchesTouching_(Face const& face,
                                                    std::vector<Box_t> const& neighbours)
    {
        std::vector<Box_t> patches;
        std::ranges::copy_if(neighbours, std::back_inserter(patches), [&](Box_t const& neighbour) {
            bool const isOverlappingTwin = neighbour == face.ownCells;
            return face.isTouchedBy(neighbour) and !isOverlappingTwin;
        });
        return patches;
    }


    //! refined level: the ghost cells beside the front along the face that are in front of no
    //! same-level patch touching the face (such a patch draws its own front)
    static std::vector<Box_t> coarseFineOverhang_(Face const& face,
                                                  std::vector<Box_t> const& patchesAtTheFace)
    {
        auto overhang = boxMinus(face.ghostBox, face.frontCells);
        for (auto const& patch : patchesAtTheFace)
            overhang = withoutCellsOf_(overhang, face.frontOf(patch));
        return overhang;
    }


    /**
     * @brief Refined level: the overhang cells where this patch draws the ghost layer, those not
     * within the overhang (the particle ghost width) of a patch touching the face that comes
     * first in lexicographic order: that one draws them. The patches touching the face share the
     * index of the face along the normal, so the order compares their positions along the face
     * only, and periodic images agree on it.
     */
    static std::vector<Box_t> ghostLayerPartOf_(std::vector<Box_t> overhang, Face const& face,
                                                std::vector<Box_t> const& patchesAtTheFace)
    {
        for (auto const& patch : patchesAtTheFace)
            if (lexicographicLess(patch, face.ownCells))
                overhang = withoutCellsOf_(overhang, grow(patch, reservoirDepth));
        return overhang;
    }


    //! refined level: the same-level neighbours' cells within reach, on the inner side of the face
    static std::vector<Box_t> refinedNeighbourCells_(Face const& face,
                                                     std::vector<Box_t> const& neighbours)
    {
        std::vector<Box_t> cells;
        for (auto const& neighbour : neighbours)
            if (auto const reachable = neighbour * face.reachInside)
                cells.push_back(*reachable);
        return cells;
    }


    /** @brief Where a particle of the reservoir is after a straight move. */
    enum class Landing { OwnCell, NeighbourCell, CoarseFineCell, PastThePatch, Elsewhere };

    static Landing landingOf_(particle_type const& particle, Face const& face)
    {
        auto const& cell = particle.iCell;
        if (isIn(cell, face.ownCells))
            return Landing::OwnCell;
        if (isIn(cell, face.neighbourCells))
            return Landing::NeighbourCell;
        bool const droppedInsideTheDomain = face.knowsCoarseFineCells and !face.isBeyond(cell);
        if (!droppedInsideTheDomain)
            return Landing::Elsewhere; // beyond the face, or (root) out of the deposit's reach
        if (face.isPastThePatch(cell) or !isIn(cell, face.reachInside))
            return Landing::PastThePatch;
        return Landing::CoarseFineCell;
    }

    //! what this level's patches receive: the patch itself, or a neighbour through the exchange
    static bool isReceived_(Landing const landing)
    {
        return landing == Landing::OwnCell or landing == Landing::NeighbourCell;
    }


    //! refined level: per own face cell (normal index: the face layer), the fit of its own band
    using OwnBandFit = std::map<Point, daughton::Moments>;


    /** @brief One reservoir per ghost box: one condition serves every patch of its face on this
     * rank, and the stages of a step visit the patches one after the other. */
    struct Reservoir
    {
        int level;
        Box<int, dimension> ghostBox;
        Particles particles{}; //!< drawn at StepStart, beyond the face, in front of the own cells
        //! drawn at StepStart in the coarse-fine overhang (refined level): only the entrants that
        //! land in the own cells are this patch's, another patch drew the same particles
        Particles overhangParticles{};
        Particles entrants{};    //!< came into the own cells at Refill
        Particles strays{};      //!< came into a neighbour's cells at Refill
        OwnBandFit ownBandFit{}; //!< refined level: taken at StepStart, read by the step's draws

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
        reservoir.overhangParticles.clear();
        reservoir.entrants.clear();
        reservoir.strays.clear();
        drawReservoirIn_(reservoir.particles, face.frontCells,
                         frontGhostsFrom_(face, reservoir.ownBandFit), face, time, dt);
        for (auto const& cells : face.overhangCells)
            drawReservoirIn_(reservoir.overhangParticles, cells, tableGhostsOf_(face), face, time,
                             dt);
    }

    template<typename GhostOf>
    void drawReservoirIn_(Particles& into, Box_t const& cells, GhostOf const& ghostOf,
                          Face const& face, double const time, double const dt)
    {
        auto const drawOne = [&](Point const& ghostCell, daughton::Moments const& ghost) {
            drawCell_(into, ghostCell, ghost, face,
                      generator_(ghostCell, time, reservoirTag_, face.level));
            warnOnceIfEntrantsAreMissed_(ghost, face, dt);
        };
        forEachDrawableCell_(cells, ghostOf, drawOne);
    }


    //! the predicted push moved copies only: the reservoir stays at the start of the step
    void depositPredictedEntrants_(Reservoir const& reservoir, data_type& data, Face const& face,
                                   GridLayoutT const& layout, double const dt)
    {
        predicted_ = reservoir.particles;
        ballisticAdvance(predicted_, face.meshSize, dt);
        std::erase_if(predicted_, [&](particle_type const& particle) {
            return !isReceived_(landingOf_(particle, face));
        });
        if (!reservoir.overhangParticles.empty()) // refined level only: the root stays as it was
        {
            auto overhang = reservoir.overhangParticles;
            ballisticAdvance(overhang, face.meshSize, dt);
            std::ranges::copy_if(overhang, std::back_inserter(predicted_),
                                 [&](particle_type const& particle) {
                                     return landingOf_(particle, face) == Landing::OwnCell;
                                 });
        }
        interpolator_(predicted_, data.density, data.flux, layout);
    }


    void admitEntrants_(Reservoir& reservoir, data_type& data, Face const& face, double const dt)
    {
        ballisticAdvance(reservoir.particles, face.meshSize, dt);
        for (auto const& particle : reservoir.particles)
        {
            switch (landingOf_(particle, face))
            {
                case Landing::OwnCell: reservoir.entrants.push_back(particle); break;
                case Landing::NeighbourCell: reservoir.strays.push_back(particle); break;
                case Landing::CoarseFineCell: ++losses_.intoCoarseFineCells; break;
                case Landing::PastThePatch: countParticlePastThePatch_(); break;
                case Landing::Elsewhere: break; // still beyond the face: did not come in
            }
        }
        // the overhang's other entrants are another patch's (it drew the same particles) or the
        // coarser level's
        ballisticAdvance(reservoir.overhangParticles, face.meshSize, dt);
        std::ranges::copy_if(reservoir.overhangParticles, std::back_inserter(reservoir.entrants),
                             [&](particle_type const& particle) {
                                 return landingOf_(particle, face) == Landing::OwnCell;
                             });
        reservoir.particles.clear();
        reservoir.overhangParticles.clear();

        data.domainParticles.reserve(data.domainParticles.size() + reservoir.entrants.size());
        for (auto const& entrant : reservoir.entrants)
            data.domainParticles.push_back(entrant);
    }


    //! the updater deposited the domain before the entrants came in, and never sees the strays
    void depositEntrants_(Reservoir& reservoir, data_type& data, GridLayoutT const& layout)
    {
        interpolator_(reservoir.entrants, data.density, data.flux, layout);
        interpolator_(reservoir.strays, data.density, data.flux, layout);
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
        auto const ownBandFit     = ownBandFitOfTheStep_(data, face);
        auto const drawGhostLayer = [&](Point const& ghostCell, daughton::Moments const& ghost) {
            drawCell_(ghostLayer_, ghostCell, ghost, face,
                      generator_(ghostCell, time, ghostLayerTag_, face.level));
        };
        forEachDrawableCell_(face.frontCells, frontGhostsFrom_(face, ownBandFit), drawGhostLayer);
        for (auto const& cells : face.ghostLayerOverhangCells)
            forEachDrawableCell_(cells, tableGhostsOf_(face), drawGhostLayer);
        interpolator_(ghostLayer_, data.density, data.flux, layout);
    }


    // ---------------------------------------------------------------- the draws

    //! calls @p fn(ghostCell, ghostState) for each cell of @p cells where the population is
    //! present in @p ghostOf(ghostCell) (drawableState: a thin one is not drawn, a cold one is,
    //! as a beam)
    template<typename GhostOf, typename Fn>
    void forEachDrawableCell_(Box_t const& cells, GhostOf const& ghostOf, Fn&& fn) const
    {
        for_each_point(cells, [&](auto const& point) {
            Point const ghostCell = point.toArray();
            if (auto const ghost = drawableState(ghostOf(ghostCell)))
                fn(ghostCell, *ghost);
        });
    }


    // ---------------------------------------------------------------- the ghost states

    //! the table's level-0 state: the root level, the coarse-fine overhang (the coarser level's
    //! plasma: no own particle there), and a face cell whose own band is too thin
    daughton::Moments tableGhost_(Face const& face, Point const& ghostCell) const
    {
        return state_->cellGhost(face.level, ghostCell, populationIndex_);
    }

    /**
     * @brief The state a front cell is drawn from: on a refined level the own fit of the face
     * cell it is in front of, with the table's wave; otherwise the table's. A face cell whose own
     * band has too few particles for a state takes the table's: drawing nothing there would
     * drain it.
     */
    daughton::Moments frontGhost_(Face const& face, OwnBandFit const& ownBandFit,
                                  Point const& ghostCell) const
    {
        auto const* ownFit = ownFitOf_(ownBandFit, face.ownFaceCellOf(ghostCell));
        if (ownFit == nullptr)
            return tableGhost_(face, ghostCell);
        auto const wave  = state_->waveOfCell(face.level, ghostCell);
        auto const ghost = populationGhostWith(*ownFit, wave, face.side, face.normal);
        // checked after the wave too: a wave with a < 0 can push a population just above the
        // density floor below it, and then the table's state is drawn, not nothing
        bool const drawsSomething = ghost and drawableState(*ghost);
        return drawsSomething ? *ghost : tableGhost_(face, ghostCell);
    }

    //! the own fit of @p faceCell; null where there is none (the root level has no own fit)
    static daughton::Moments const* ownFitOf_(OwnBandFit const& ownBandFit, Point const& faceCell)
    {
        auto const found = ownBandFit.find(faceCell);
        return found == ownBandFit.end() ? nullptr : &found->second;
    }

    //! the ghost states of the front cells (frontGhost_), as a callable of the ghost cell
    auto frontGhostsFrom_(Face const& face, OwnBandFit const& ownBandFit) const
    {
        return [this, &face, &ownBandFit](Point const& ghostCell) {
            return frontGhost_(face, ownBandFit, ghostCell);
        };
    }

    //! the table's ghost states (tableGhost_), as a callable of the ghost cell
    auto tableGhostsOf_(Face const& face) const
    {
        return [this, &face](Point const& ghostCell) { return tableGhost_(face, ghostCell); };
    }

    /**
     * @brief Refined level: the fit of each own face cell from the patch's own band
     * (heldBandMean), from its domain particles as they are now. Empty on the root level, where
     * the table holds the state.
     */
    OwnBandFit ownBandFitOf_(ParticleArrayT const& domainParticles, Face const& face) const
    {
        OwnBandFit fit;
        auto const faceCells = face.ownFittedFaceCells();
        if (!faceCells)
            return fit;
        for_each_point(*faceCells, [&](auto const& point) {
            auto const faceCell = point.toArray();
            fit.emplace(faceCell, daughton::toMoments(
                                      heldBandMean(domainParticles, *face.ownBand, faceCell)));
        });
        return fit;
    }

    //! the fit taken at StepStart; at level creation (no step, no reservoir), one taken now
    OwnBandFit ownBandFitOfTheStep_(data_type const& data, Face const& face)
    {
        if (auto const* reservoir = findReservoir_(face))
            return reservoir->ownBandFit;
        return ownBandFitOf_(data.domainParticles, face);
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


    //! unexpected: a thin patch, or a dt too long for the particle ghost width
    void countParticlePastThePatch_()
    {
        ++losses_.pastThePatch;
        if (pastThePatchWarningIssued_)
            return;
        pastThePatchWarningIssued_ = true;
        std::cerr << "WARNING open boundary, population '" << populationName_
                  << "': an entrant went past its patch into cells no patch of its level holds "
                     "(a thin patch along the face, or a move longer than the particle ghost "
                     "width): dropped. Further ones are counted silently.\n";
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
        return reservoirs_.emplace_back(Reservoir{.level = face.level, .ghostBox = face.ghostBox});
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
    bool pastThePatchWarningIssued_    = false;
    EntrantLosses losses_{};

    std::vector<Reservoir> reservoirs_{}; //!< a few: one per ghost box of this face on this rank

    // initialized here too, so that a const condition can be default-constructed (no state)
    Particles predicted_{};  //!< the predicted copy of a reservoir, kept to reuse its memory
    Particles ghostLayer_{}; //!< the ghost layer, kept to reuse its memory
    interpolator_type interpolator_{};
};
} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PARTICLE_BOUNDARY_CONDITION_OPEN_HPP
