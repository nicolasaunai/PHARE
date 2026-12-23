#ifndef PHARE_FLUID_PARTICLE_INITIALIZER_HPP
#define PHARE_FLUID_PARTICLE_INITIALIZER_HPP

#include <cmath>
#include <memory>
#include <random>
#include <string>
#include <cassert>
#include <cstdint>
#include <functional>
#include <stdexcept>
#include <vector>

#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/models/quantities/hybrid_quantities.hpp"
#include "core/utilities/meta/for_N.hpp"
#include "core/utilities/random.hpp"
#include "core/data/ions/particle_initializers/particle_initializer.hpp"
#include "core/data/particles/particle.hpp"
#include "initializer/data_provider.hpp"
#include "core/utilities/point/point.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/def.hpp"


namespace PHARE::core
{
enum class Basis { Magnetic, Cartesian };


/**
 * @brief Draw a velocity from a Maxwellian of bulk velocity @p V and thermal velocity @p Vth.
 *
 * A component with no thermal velocity (a cold beam) is V exactly: std::normal_distribution
 * requires a standard deviation > 0 (undefined behaviour otherwise), so it is not called then.
 * The other components are drawn as before, one distribution each, so a seeded run with Vth > 0
 * gives the same particles.
 */
template<typename Generator>
void maxwellianVelocity(std::array<double, 3> const& V, std::array<double, 3> const& Vth,
                        Generator& generator, std::array<double, 3>& partVelocity)
{
    for (std::size_t c = 0; c < 3; ++c)
        partVelocity[c] = Vth[c] > 0. ? std::normal_distribution<>(V[c], Vth[c])(generator) : V[c];
}


/** @brief Draw a macro-particle anywhere in the cell @p iCell, from a Maxwellian (bulk velocity
 *  @p V, thermal velocity @p Vth). */
template<std::size_t dim, typename Generator>
Particle<dim> maxwellianParticle(double const weight, std::array<int, dim> const& iCell,
                                 std::array<double, 3> const& V, std::array<double, 3> const& Vth,
                                 Generator& generator)
{
    std::array<double, 3> velocity;
    maxwellianVelocity(V, Vth, generator, velocity);

    ParticleDeltaDistribution<double> deltaDistrib;
    auto const delta = for_N_make_array<dim>([&](auto) { return deltaDistrib(generator); });
    return {weight, iCell, delta, velocity};
}


/**
 * @brief Draw @p nbrParticlesPerCell particles in the cell @p iCell, from a Maxwellian (density
 * @p n, bulk velocity @p V, thermal velocity @p Vth), with the random generator of @p cellKey,
 * and add them to @p particles.
 */
template<typename ParticleArray, std::size_t dim>
void loadMaxwellianInCell(ParticleArray& particles, std::array<int, dim> const& iCell,
                          double const n, std::array<double, 3> const& V,
                          std::array<double, 3> const& Vth, std::uint32_t const nbrParticlesPerCell,
                          std::uint64_t const cellKey)
{
    double const weight = n / nbrParticlesPerCell;
    SplitMix64 randGen{cellKey};

    for (std::uint32_t ipart = 0; ipart < nbrParticlesPerCell; ++ipart)
        particles.emplace_back(maxwellianParticle(weight, iCell, V, Vth, randGen));
}


/**
 * @brief Draw @p nbrParticlesPerCell particles in each cell of @p box, from one uniform
 * Maxwellian (density @p n, bulk velocity @p V, thermal velocity @p Vth), and add them to
 * @p particles.
 *
 * Used by the inflow boundary to fill the ghost box beyond the face. Like
 * MaxwellianParticleInitializer::loadParticles, each cell has its own random generator, keyed by
 * (@p seed, @p populationKey, @p level, global cell index): the particles of a cell do not depend
 * on which patch or MPI rank draws them.
 *
 * @param particles where the new particles are added.
 * @param box the cells to fill, in AMR indices.
 * @param seed the key base. To get new particles at each call, mix the time into it.
 */
template<typename ParticleArray, std::size_t dim>
void loadMaxwellianInBox(ParticleArray& particles, Box<int, dim> const& box, double const n,
                         std::array<double, 3> const& V, std::array<double, 3> const& Vth,
                         std::uint32_t const nbrParticlesPerCell, std::uint64_t const seed,
                         std::uint64_t const populationKey, int const level)
{
    particles.reserve(particles.size() + box.size() * nbrParticlesPerCell);

    for_each_point(box, [&](auto const& point) {
        auto const iCell = for_N_make_array<dim>([&](auto i) { return point[i]; });
        loadMaxwellianInCell(particles, iCell, n, V, Vth, nbrParticlesPerCell,
                             cell_key(seed, populationKey, level, iCell));
    });
}


/** @brief The Maxwellian of each cell of a box: one value per cell, in the order for_each_point
 *  visits the box. */
struct MaxwellianPerCell
{
    std::vector<double> n;
    std::array<std::vector<double>, 3> V;
    std::array<std::vector<double>, 3> Vth;
};

/**
 * @brief Like the loadMaxwellianInBox of one uniform Maxwellian, with the Maxwellian of each cell
 * given by @p maxwellians. A cell gets the same random numbers in both: with the same values in
 * every cell, the particles are the same, bit for bit. A cell with no density draws nothing.
 */
template<typename ParticleArray, std::size_t dim>
void loadMaxwellianInBox(ParticleArray& particles, Box<int, dim> const& box,
                         MaxwellianPerCell const& maxwellians,
                         std::uint32_t const nbrParticlesPerCell, std::uint64_t const seed,
                         std::uint64_t const populationKey, int const level)
{
    auto const& [n, V, Vth] = maxwellians;
    auto const vectorOfCell = [](auto const& components, std::size_t const flatCellIdx) {
        return std::array<double, 3>{components[0][flatCellIdx], components[1][flatCellIdx],
                                     components[2][flatCellIdx]};
    };
    particles.reserve(particles.size() + box.size() * nbrParticlesPerCell);

    std::size_t flatCellIdx = 0; // the place of the cell in the order for_each_point visits
    for_each_point(box, [&](auto const& point) {
        auto const iCell = for_N_make_array<dim>([&](auto i) { return point[i]; });
        if (n[flatCellIdx] > 0.)
            loadMaxwellianInCell(particles, iCell, n[flatCellIdx], vectorOfCell(V, flatCellIdx),
                                 vectorOfCell(Vth, flatCellIdx), nbrParticlesPerCell,
                                 cell_key(seed, populationKey, level, iCell));
        ++flatCellIdx;
    });
}


std::array<double, 3> basisTransform(std::array<std::array<double, 3>, 3> const& basis,
                                     std::array<double, 3> const& vec);

void localMagneticBasis(std::array<double, 3> B, std::array<std::array<double, 3>, 3>& basis);


/** @brief a MaxwellianParticleInitializer is a ParticleInitializer that loads particles from a
 * local Maxwellian distribution given density, bulk velocity and thermal velocity profiles.
 *
 * Each cell draws its particles from its own generator, keyed by (seed, population name, level,
 * global AMR cell index), so a seeded load does not depend on the patch tiling, the number of
 * MPI ranks or the load balancing. Without a seed, the key base is drawn from std::random_device.
 * Seeded values are reproducible for a given standard library only, since the std distributions
 * used to draw positions and velocities are implementation-defined.
 */
template<typename ParticleArray, typename GridLayout>
class MaxwellianParticleInitializer : public ParticleInitializer<ParticleArray, GridLayout>
{
public:
    static constexpr auto dimension = GridLayout::dimension;
    using InputFunction             = initializer::InitFunction<dimension>;

    MaxwellianParticleInitializer(
        InputFunction density, std::array<InputFunction, 3> const& bulkVelocity,
        std::array<InputFunction, 3> const& thermalVelocity,
        std::uint32_t const& nbrParticlesPerCell, std::optional<std::size_t> seed = {},
        Basis const basis                                 = Basis::Cartesian,
        std::array<InputFunction, 3> const& magneticField = {nullptr, nullptr, nullptr},
        double const densityCutOff = 1e-5, std::string const& populationName = "",
        double const over_alloc_factor = .05)
        : density_{density}
        , bulkVelocity_{bulkVelocity}
        , thermalVelocity_{thermalVelocity}
        , magneticField_{magneticField}
        , densityCutOff_{densityCutOff}
        , nbrParticlePerCell_{nbrParticlesPerCell}
        , basis_{basis}
        , rngSeed_{seed}
        , populationKey_{fnv1a64(populationName)}
        , over_alloc_factor_{over_alloc_factor}
    {
        if (!std::isfinite(over_alloc_factor_) or over_alloc_factor_ < 0)
            throw std::runtime_error("over_alloc_factor must be finite and non-negative");
    }


    /**
     * @brief load particles in a ParticleArray in a domain defined by the given layout
     */
    void loadParticles(ParticleArray& particles, GridLayout const& layout) const override;


    virtual ~MaxwellianParticleInitializer() = default;


    NO_DISCARD static std::uint64_t baseSeed(std::optional<std::size_t> const& seed)
    {
        if (seed.has_value())
            return *seed;
        std::random_device randSeed;
        return (std::uint64_t{randSeed()} << 32) ^ std::uint64_t{randSeed()};
    }

private:
    //! number of cells on the outer layer of the box, where incoming particles first land
    //! a box 2 cells or less wide in some direction has no interior, all its cells count
    NO_DISCARD static std::size_t surface_cell_count_(auto const& box)
    {
        std::size_t all = 1, interior = 1;
        for (auto const n : box.shape())
        {
            all *= n;
            interior *= n > 2 ? n - 2 : 0;
        }
        return all - interior;
    }

    using Particle = ParticleArray::value_type;
    InputFunction density_;
    std::array<InputFunction, 3> bulkVelocity_;
    std::array<InputFunction, 3> thermalVelocity_;
    std::array<InputFunction, 3> magneticField_;

    double densityCutOff_ = 1e-5;
    std::uint32_t nbrParticlePerCell_;
    Basis basis_;
    std::optional<std::size_t> rngSeed_;
    std::uint64_t populationKey_;
    double over_alloc_factor_ = .05;
};


class MaxwellianInitFunctions
{
public:
    template<typename Function, typename FunctionArray, typename Basis, typename... Coords>
    MaxwellianInitFunctions(Function& density, FunctionArray& bulkVelocity,
                            FunctionArray& thermalVelocity, FunctionArray& magneticField,
                            Basis const& basis, Coords const&... coords)
        : _n{density(coords...)}

    {
        static_assert(sizeof...(coords) <= 3, "can only provide up to 3 coordinates");
        for (std::uint32_t i = 0; i < 3; i++)
        {
            _V[i]   = bulkVelocity[i](coords...);
            _Vth[i] = thermalVelocity[i](coords...);
        }
        if (basis == Basis::Magnetic)
            for (std::uint32_t i = 0; i < 3; i++)
                _B[i] = magneticField[i](coords...);
    }

    NO_DISCARD std::array<double const*, 3> B() const { return ptrs(_B); }

    NO_DISCARD auto operator()() const { return std::make_tuple(_n->data(), ptrs(_V), ptrs(_Vth)); }

private:
    NO_DISCARD std::array<double const*, 3>
    ptrs(std::array<std::shared_ptr<PHARE::core::Span<double>>, 3> const& v) const
    {
        return {v[0]->data(), v[1]->data(), v[2]->data()};
    }

    std::shared_ptr<PHARE::core::Span<double>> const _n, _ppc;
    std::array<std::shared_ptr<PHARE::core::Span<double>>, 3> _B, _V, _Vth;
};




template<typename ParticleArray, typename GridLayout>
void MaxwellianParticleInitializer<ParticleArray, GridLayout>::loadParticles(
    ParticleArray& particles, GridLayout const& layout) const
{
    auto const icell = [](auto const idx, auto const& indices) {
        return for_N_make_array<dimension>([&](auto i) { return std::get<i>(indices[idx]); });
    };

    auto const deltas = [](auto& pos, auto& gen) {
        return for_N_make_array<dimension>([&](auto) { return pos(gen); });
    };

    // in the following two calls,
    // primal indexes are given here because that's what cellCenteredCoordinates takes

    // indices = std::vector<std::tuple<int, per dim>>
    auto const ndCellIndices = layout.indices(layout.AMRBox());

    // coords = std::tuple<std::vector<double>,  per dim>
    auto cellCoords = layout.indexesToCoordVectors(
        ndCellIndices, QtyCentering::primal, [](auto const& gridLayout, auto const&... indexes) {
            return gridLayout.cellCenteredCoordinates(indexes...);
        });

    auto const fns = std::make_from_tuple<MaxwellianInitFunctions>(std::tuple_cat(
        std::forward_as_tuple(density_, bulkVelocity_, thermalVelocity_, magneticField_, basis_),
        std::apply([](auto const&... coords) { return std::make_tuple(make_span(coords)...); },
                   cellCoords)));

    auto const [n, V, Vth] = fns();
    auto const seed        = baseSeed(rngSeed_);

    auto const expected_size = std::accumulate(n, n + ndCellIndices.size(), std::size_t{0},
                                               [&](auto const& sum, auto const& density_value) {
                                                   return (density_value >= densityCutOff_)
                                                              ? sum + nbrParticlePerCell_
                                                              : sum;
                                               });

    auto const incoming_estimate
        = (surface_cell_count_(layout.AMRBox()) * (nbrParticlePerCell_ * over_alloc_factor_));
    particles.reserve(expected_size + incoming_estimate);

    for (std::size_t flatCellIdx = 0; flatCellIdx < ndCellIndices.size(); ++flatCellIdx)
    {
        if (n[flatCellIdx] < densityCutOff_)
            continue;

        auto const cellWeight = n[flatCellIdx] / nbrParticlePerCell_;
        auto const iCell      = icell(flatCellIdx, ndCellIndices);
        SplitMix64 randGen{cell_key(seed, populationKey_, layout.levelNumber(), iCell)};
        ParticleDeltaDistribution<double> deltaDistrib;
        std::array<double, 3> particleVelocity;
        std::array<std::array<double, 3>, 3> basis;

        if (basis_ == Basis::Magnetic)
        {
            auto const B = fns.B();
            localMagneticBasis({B[0][flatCellIdx], B[1][flatCellIdx], B[2][flatCellIdx]}, basis);
        }

        for (std::uint32_t ipart = 0; ipart < nbrParticlePerCell_; ++ipart)
        {
            maxwellianVelocity({V[0][flatCellIdx], V[1][flatCellIdx], V[2][flatCellIdx]},
                               {Vth[0][flatCellIdx], Vth[1][flatCellIdx], Vth[2][flatCellIdx]}, //
                               randGen, particleVelocity);

            if (basis_ == Basis::Magnetic)
                particleVelocity = basisTransform(basis, particleVelocity);

            particles.emplace_back(
                Particle{cellWeight, iCell, deltas(deltaDistrib, randGen), particleVelocity});
        }
    }
}

} // namespace PHARE::core


#endif
