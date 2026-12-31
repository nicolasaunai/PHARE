#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PARTICLE_BOUNDARY_CONDITION_INFLOW_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PARTICLE_BOUNDARY_CONDITION_INFLOW_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/data/ions/particle_initializers/maxwellian_particle_initializer.hpp"
#include "core/numerics/boundary_condition/face_profile.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition.hpp"
#include "core/numerics/interpolator/interpolator.hpp"
#include "core/numerics/moments/moments.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/utilities/random.hpp"
#include "core/def.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace PHARE::core
{
/**
 * @brief Particle boundary condition for an inflow boundary.
 *
 * Particles of a prescribed plasma are drawn in the ghost cells beyond the boundary (the
 * "stock"), and those that cross it during a push enter the domain.
 *
 * It holds the inflow plasma given by the user (density, bulk velocity, thermal velocity) and,
 * from the population, the number of particles per cell and the random seed. Each quantity of
 * the plasma is a number, or depends on the position and the time (FaceProfile): the stock of a
 * cell, drawn at time t, is the Maxwellian of the plasma at the centre of that cell at t.
 *
 *     PredictedRefill   draw the stock of the new time in the box, in a temp stock (the real one
 *                       must stay at the start of the step for the real push), kept for Refill
 *     PredictedMoments  deposit the temp stock of the ghost cells the patch owns
 *     Refill            empty the box, fill it again (the push left a gap at the far edge, or the
 *                       level is new): with the temp stock if it is for this box and this time,
 *                       else with a new draw
 *     Moments           deposit the stock of the ghost cells the patch owns
 *
 * The two parts of the step match:
 *
 *                       refill                      deposit
 *     push of copies    PredictedRefill → temp      PredictedMoments ← temp
 *     real push         Refill ← temp → stock       Moments ← stock
 *     Leavers           erase the strays: stock particles the real push took into a neighbour's
 *                       cells. The neighbour drew the same particle (same key), and took it into
 *                       its domain or keeps it in its own front; this copy would be counted twice
 *                       if it came back (see strayBoxes)
 *
 * Why a temp stock after the push of copies (domain_only): the real stock is still at the start of
 * the step, so depositing it would mix two times and count twice the particles that came in (the
 * updater already deposited their pushed copies).
 *
 * Why Refill reuses it: draws are keyed by (seed, time, population, cell), and both stages run at
 * the same new time, so a Refill draw would give exactly the particles PredictedRefill drew, in
 * the same order. Drawing is most of the cost of this condition, so it is done once per step.
 */
template<typename ParticleArrayT, typename FieldT, typename GridLayoutT>
class ParticleBoundaryConditionInflow
    : public IParticleBoundaryCondition<ParticleArrayT, FieldT, GridLayoutT>
{
public:
    using Super     = IParticleBoundaryCondition<ParticleArrayT, FieldT, GridLayoutT>;
    using data_type = Super::data_type;

    using profile_type = FaceProfile<Super::dimension>;

    /**
     * @param density inflow density.
     * @param velocity inflow bulk velocity (x, y, z).
     * @param thermalVelocity inflow thermal velocity (x, y, z).
     * @param population the population: name, particles per cell, seed.
     */
    ParticleBoundaryConditionInflow(profile_type const& density,
                                    std::array<profile_type, 3> const& velocity,
                                    std::array<profile_type, 3> const& thermalVelocity,
                                    ParticleBoundaryInfo const& population)
        : density_{density}
        , velocity_{velocity}
        , thermalVelocity_{thermalVelocity}
        , nbrParticlesPerCell_{population.nbrParticlesPerCell}
        , seed_{MaxwellianParticleInitializer<ParticleArrayT, GridLayoutT>::baseSeed(
              population.seed)}
        , populationName_{population.name}
        , populationKey_{fnv1a64(population.name)}
    {
        if (nbrParticlesPerCell_ == 0)
            throw std::runtime_error("Inflow boundary: population '" + population.name
                                     + "' has no particles per cell.");

        refuseMeaninglessUniformValues_();
    }

    //! a uniform plasma: the same Maxwellian in every cell, at every time
    ParticleBoundaryConditionInflow(double const density, std::array<double, 3> const& velocity,
                                    std::array<double, 3> const& thermalVelocity,
                                    ParticleBoundaryInfo const& population)
        : ParticleBoundaryConditionInflow{
              profile_type{density}, uniformProfiles<Super::dimension>(velocity),
              uniformProfiles<Super::dimension>(thermalVelocity), population}
    {
    }

    NO_DISCARD profile_type const& density() const { return density_; }
    NO_DISCARD std::array<profile_type, 3> const& velocity() const { return velocity_; }
    NO_DISCARD std::array<profile_type, 3> const& thermalVelocity() const
    {
        return thermalVelocity_;
    }
    NO_DISCARD std::uint32_t nbrParticlesPerCell() const { return nbrParticlesPerCell_; }

    /** @brief Inflow acts at every stage. */
    bool actsAt(ParticleBoundaryStage const /*stage*/) const override { return true; }

    /** @brief On a refined level the stock is drawn at that level's resolution, beyond the face,
     *  in levelGhostParticles next to the particles split from the coarser level. */
    bool actsOnRefinedLevels() const override { return true; }

    ParticleBoundaryConditionType getType() const override
    {
        return ParticleBoundaryConditionType::Inflow;
    }

    void apply(ParticleBoundaryStage const stage, data_type& data,
               BoundaryLocation const /*location*/, Box<int, Super::dimension> const& ghostBox,
               GridLayoutT const& gridLayout, double const time) override
    {
        auto& stock = data.levelGhostParticles;

        switch (stage)
        {
            case ParticleBoundaryStage::PredictedRefill:
                keepPredictedStock_(ghostBox, gridLayout, time);
                break;
            case ParticleBoundaryStage::PredictedMoments:
                deposit_(predictedStock_(ghostBox, gridLayout, time), data, gridLayout);
                break;
            case ParticleBoundaryStage::Refill: refill_(stock, ghostBox, gridLayout, time); break;
            case ParticleBoundaryStage::Moments:
                deposit_(particlesIn_(stock, ghostBox), data, gridLayout);
                break;
            case ParticleBoundaryStage::Leavers:
                // refined level: the updater keeps no stray (a same-level neighbour's cells are
                // not in the level ghost layer), and a coarse-fine cell there holds split level
                // ghosts that must stay
                if (gridLayout.levelNumber() > 0)
                    break;
                for (auto const& strays : strayBoxes(ghostBox, gridLayout.AMRBox()))
                    stock.erase_in(strays);
                break;
        }
    }

private:
    using particle_type = ParticleArrayT::value_type;
    using interpolator_type
        = Interpolator<Super::dimension, GridLayoutT::options.interp_order>;
    using box_type = Box<int, Super::dimension>;

    //! the real stock is still at the start of the step: the one of @p time is drawn apart
    void keepPredictedStock_(box_type const& box, GridLayoutT const& gridLayout, double const time)
    {
        std::vector<particle_type> particles;
        drawStock_(particles, box, gridLayout, time);
        predictedStocks_.push_back({box, gridLayout.levelNumber(), time, std::move(particles)});
    }

    std::vector<particle_type> const&
    predictedStock_(box_type const& box, GridLayoutT const& gridLayout, double const time) const
    {
        auto const predicted
            = std::ranges::find_if(predictedStocks_, isFor_(box, gridLayout, time));
        if (predicted == predictedStocks_.end())
            throw std::runtime_error(
                "Inflow boundary: PredictedMoments without a PredictedRefill before it.");
        return predicted->particles;
    }

    //! empties the box, for the push left a gap at its far edge, and fills it with the predicted
    //! stock, which is used up, or with a new draw
    void refill_(ParticleArrayT& stock, box_type const& box, GridLayoutT const& gridLayout,
                 double const time)
    {
        stock.erase_in(box); // visits only the cells of the box

        auto const predicted
            = std::ranges::find_if(predictedStocks_, isFor_(box, gridLayout, time));
        if (predicted == predictedStocks_.end())
            return drawStock_(stock, box, gridLayout, time);

        stock.reserve(stock.size() + predicted->particles.size());
        std::ranges::copy(predicted->particles, std::back_inserter(stock));
        predictedStocks_.erase(predicted);
    }

    //! each ghost cell by the patch that owns it: the border sums then count it once
    void deposit_(std::vector<particle_type> const& stock, data_type& data,
                  GridLayoutT const& gridLayout)
    {
        depositOwned(interpolator_, stock, data.density, data.flux, gridLayout,
                     data.ghostOwnership);
    }

    std::vector<particle_type> const& particlesIn_(ParticleArrayT const& stock, box_type const& box)
    {
        stockInBox_.clear();
        stock.export_particles(box, stockInBox_, [](auto const& particle) { return particle; });
        return stockInBox_;
    }

    /** @brief Draw, in every cell of @p box, the Maxwellian of the inflow plasma there at
     * @p time, into @p stock (a ParticleArray or a std::vector of particles).
     *
     * The time is mixed into the key: without it, each Refill would draw exactly the same
     * particles in a cell, and the same pattern would enter at every step. The plasma is that of
     * @p time too: PredictedRefill and Refill of a step run at the same new time, so the kept
     * temp stock is the one a Refill would draw. */
    template<typename Particles>
    void drawStock_(Particles& stock, Box<int, Super::dimension> const& box,
                    GridLayoutT const& gridLayout, double const time) const
    {
        auto const seed = hash_combine(seed_, std::bit_cast<std::uint64_t>(time));
        loadMaxwellianInBox(stock, box, plasmaIn_(box, gridLayout, time), nbrParticlesPerCell_,
                            seed, populationKey_, gridLayout.levelNumber());
    }

    //! the inflow plasma at the centre of each cell of @p box at @p time
    MaxwellianPerCell plasmaIn_(Box<int, Super::dimension> const& box,
                                GridLayoutT const& gridLayout, double const time) const
    {
        auto const centres = cellCentresOf_(box, gridLayout);

        MaxwellianPerCell plasma{.n = density_.at(centres, time), .V = {}, .Vth = {}};
        for (std::size_t c = 0; c < 3; ++c)
        {
            plasma.V[c]   = velocity_[c].at(centres, time);
            plasma.Vth[c] = thermalVelocity_[c].at(centres, time);
        }
        refuseMeaninglessValuesIn_(plasma);
        return plasma;
    }

    //! where the centres of the cells of @p box are, in the order for_each_point visits them
    static typename profile_type::points_type cellCentresOf_(Box<int, Super::dimension> const& box,
                                                             GridLayoutT const& gridLayout)
    {
        return pointsOf(box,
                        [&](auto const& cell) { return gridLayout.cellCenteredCoordinates(cell); });
    }

    /** @brief pyphare refuses these too, but a dict written by hand reaches the constructor
     *  directly: a negative weight or a NaN velocity would run silently. Only the uniform
     *  values (the numbers) are checked here; the values of a function are checked when they are
     * drawn (refuseMeaninglessValuesIn_). */
    void refuseMeaninglessUniformValues_() const
    {
        auto const isFiniteAndPositive
            = [](double const value) { return std::isfinite(value) and value > 0.; };

        if (density_.isUniform() and !isFiniteAndPositive(density_.uniformValue()))
            refuse_("the density must be a finite positive number", density_.uniformValue());
        for (std::size_t c = 0; c < 3; ++c)
        {
            if (velocity_[c].isUniform() and !std::isfinite(velocity_[c].uniformValue()))
                refuse_(velocityRule_(c), velocity_[c].uniformValue());
            if (thermalVelocity_[c].isUniform()
                and !isFiniteAndNotNegative_(thermalVelocity_[c].uniformValue()))
                refuse_(thermalVelocityRule_(c), thermalVelocity_[c].uniformValue());
        }
    }

    /** @brief A user function may return anything: a NaN or a negative density would run
     *  silently. A density of 0 is fine: that cell draws nothing (a face that imposes E needs
     *  another population of the wind there: windChargeVelocity). */
    void refuseMeaninglessValuesIn_(MaxwellianPerCell const& plasma) const
    {
        for (auto const n : plasma.n)
            if (!isFiniteAndNotNegative_(n))
                refuse_("the density must be finite and not negative", n);
        for (std::size_t c = 0; c < 3; ++c)
        {
            for (auto const V : plasma.V[c])
                if (!std::isfinite(V))
                    refuse_(velocityRule_(c), V);
            for (auto const Vth : plasma.Vth[c])
                if (!isFiniteAndNotNegative_(Vth))
                    refuse_(thermalVelocityRule_(c), Vth);
        }
    }

    static bool isFiniteAndNotNegative_(double const value)
    {
        return std::isfinite(value) and value >= 0.;
    }

    static std::string velocityRule_(std::size_t const component)
    {
        return "the velocity must be finite (component " + std::to_string(component) + ")";
    }

    static std::string thermalVelocityRule_(std::size_t const component)
    {
        return "the thermal velocity must be finite and not negative (component "
               + std::to_string(component) + ")";
    }

    [[noreturn]] void refuse_(std::string const& rule, double const value) const
    {
        std::ostringstream message;
        message << "Inflow boundary: population '" << populationName_ << "': " << rule << ", got "
                << value << ".";
        throw std::runtime_error(message.str());
    }

    profile_type density_;
    std::array<profile_type, 3> velocity_;
    std::array<profile_type, 3> thermalVelocity_;
    std::uint32_t nbrParticlesPerCell_;
    std::uint64_t seed_;          //!< key base, drawn once if the population has no seed
    std::string populationName_;  //!< for the error messages
    std::uint64_t populationKey_; //!< two populations must not get the same particles

    //! the particles the Moments stage deposits from, kept between calls to reuse its memory
    std::vector<particle_type> stockInBox_;

    /** Drawn by PredictedRefill, deposited by PredictedMoments, used up by the Refill of the same
     * box at the same time. One condition serves every patch of its face on this rank (and a
     * corner box it rules), so there is one per ghost box. */
    struct PredictedStock
    {
        box_type box;
        int level; // boxes of two levels can have the same indices
        double time;
        std::vector<particle_type> particles;
    };
    std::vector<PredictedStock> predictedStocks_; //!< a few entries, none between two steps

    static auto isFor_(box_type const& box, GridLayoutT const& gridLayout, double const time)
    {
        return [&box, level = gridLayout.levelNumber(), time](PredictedStock const& predicted) {
            return predicted.box == box and predicted.level == level and predicted.time == time;
        };
    }

    interpolator_type interpolator_;
};
} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PARTICLE_BOUNDARY_CONDITION_INFLOW_HPP
