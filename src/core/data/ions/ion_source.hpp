#ifndef PHARE_CORE_DATA_IONS_ION_SOURCE_HPP
#define PHARE_CORE_DATA_IONS_ION_SOURCE_HPP


#include "core/data/ions/particle_initializers/maxwellian_particle_initializer.hpp"
#include "core/data/particles/particle.hpp"
#include "core/def.hpp"
#include "core/utilities/random.hpp"
#include "core/utilities/span.hpp"

#include "initializer/data_provider.hpp"
#include "initializer/dict_utils.hpp"

#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>


namespace PHARE::core
{
/** @brief The velocities of the ions a source creates: a Maxwellian, the same everywhere. */
struct BirthVelocity
{
    std::array<double, 3> bulk{};
    double thermal = 0.; //!< in each direction, 0: all are born at the bulk velocity
};


/**
 * @brief A volume source of ions of one population: ionised neutrals for instance.
 *
 *     dn/dt + div(n u) = S(x)
 *
 * During a step dt, a cell where the rate is S receives N macro-particles of weight w (the density
 * each one adds to its cell), placed at random in it:
 *
 *     N = floor(S dt / w + U),     U uniform in [0, 1[
 *
 * that is S dt / w on average, with less noise than a Poisson draw. The weight is the same on all
 * levels: the cells of all levels then get as many ions per unit time.
 *
 * The draws of a cell depend on (seed, time, population, level, cell) only: neither on the patches
 * nor on the ranks, and nothing has to be kept for a restart.
 */
template<std::size_t dim>
class IonSource
{
public:
    using Rate   = initializer::InitFunction<dim>;
    using Points = std::array<std::vector<double>, dim>; //!< one vector per direction
    using Cell   = std::array<int, dim>;

    IonSource(Rate rate, BirthVelocity const& birthVelocity, double const weight,
              std::uint64_t const seed, std::string const& populationName)
        : rate_{std::move(rate)}
        , birthVelocity_{birthVelocity}
        , weight_{weight}
        , seed_{hash_combine(seed, sourceSalt_)}
        , populationName_{populationName}
        , populationKey_{fnv1a64(populationName)}
    {
        if (not std::isfinite(weight) or weight <= 0.)
            refuse_("the weight must be finite and > 0, got " + std::to_string(weight));
        if (not std::isfinite(birthVelocity.thermal) or birthVelocity.thermal < 0.)
            refuse_("the thermal velocity must be finite and >= 0, got "
                    + std::to_string(birthVelocity.thermal));
    }

    //! the source in the dict of a population, if any
    NO_DISCARD static std::optional<IonSource> FROM(initializer::PHAREDict const& population)
    {
        if (not population.contains("source"))
            return std::nullopt;

        auto const& source = population["source"];
        BirthVelocity const birthVelocity{
            .bulk    = initializer::parseDimXYZType<double, 3>(source, "velocity"),
            .thermal = source["thermal_velocity"].template to<double>()};

        return IonSource{source["rate"].template to<Rate>(), birthVelocity,
                         source["weight"].template to<double>(), seedOf_(population),
                         population["name"].template to<std::string>()};
    }

    //! S at each of these points. Calls Python
    NO_DISCARD std::vector<double> ratesAt(Points const& points) const
    {
        auto const values = std::apply(
            [&](auto const&... coordinates) { return rate_(make_const_span(coordinates)...); },
            points);
        bool const oneValuePerPoint = values and values->size() == points[0].size();
        if (not oneValuePerPoint)
            refuse_("the rate must give one value per point");

        std::vector<double> const rates(values->begin(), values->end());
        for (auto const rate : rates)
            if (not std::isfinite(rate) or rate < 0.)
                refuse_("the rate must be finite and >= 0, got " + std::to_string(rate));
        return rates;
    }

    /** @brief Calls @p addIon with each macro-particle born in a cell of a level, where the rate is
     *  @p rate, during the step @p dt that ends at @p birthTime. */
    void forEachBirth(Cell const& iCell, int const level, double const rate, double const birthTime,
                      double const dt, auto&& addIon) const
    {
        SplitMix64 random{cell_key(hash_combine(seed_, std::bit_cast<std::uint64_t>(birthTime)),
                                   populationKey_, level, iCell)};

        auto const [V, vth]  = birthVelocity_;
        auto const nbrBirths = nbrBirths_(rate * dt / weight_, random);
        for (std::size_t iBirth = 0; iBirth < nbrBirths; ++iBirth)
            addIon(maxwellianParticle(weight_, iCell, V, {vth, vth, vth}, random));
    }


private:
    // keeps the births apart from the initial load, drawn with the same seed
    static constexpr std::uint64_t sourceSalt_ = fnv1a64("ion source");

    static std::size_t nbrBirths_(double const meanNbrBirths, SplitMix64& random)
    {
        std::uniform_real_distribution<double> uniform{0., 1.};
        return static_cast<std::size_t>(std::floor(meanNbrBirths + uniform(random)));
    }

    // without a seed a restarted run would draw other ions, and each rank its own
    static std::uint64_t seedOf_(initializer::PHAREDict const& population)
    {
        auto const& loading = population["particle_initializer"];
        if (loading.contains("init") and loading["init"].contains("seed"))
            if (auto const seed = loading["init"]["seed"].template to<std::optional<std::size_t>>())
                return *seed;
        throw std::runtime_error("Ion source of population '"
                                 + population["name"].template to<std::string>()
                                 + "': the population needs a seed");
    }

    [[noreturn]] void refuse_(std::string const& reason) const
    {
        throw std::runtime_error("Ion source of population '" + populationName_ + "': " + reason);
    }

    Rate rate_;
    BirthVelocity birthVelocity_;
    double weight_;
    std::uint64_t seed_;
    std::string populationName_;
    std::uint64_t populationKey_;
};

} // namespace PHARE::core


#endif // PHARE_CORE_DATA_IONS_ION_SOURCE_HPP
