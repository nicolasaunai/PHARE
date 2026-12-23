#ifndef PHARE_CORE_DATA_IONS_ION_TALLY_HPP
#define PHARE_CORE_DATA_IONS_ION_TALLY_HPP


#include <array>
#include <cstddef>


namespace PHARE::core
{
/**
 * @brief What was taken from a population (absorbed by the planet), or given to it (created by its
 * source), since the start of the run, on this rank.
 */
struct IonTally
{
    std::size_t particles = 0; //!< macro-particles
    double mass           = 0.;
    std::array<double, 3> momentum{};
    double kineticEnergy = 0.;

    void add(std::array<double, 3> const& velocity, double const particleMass)
    {
        ++particles;
        mass += particleMass;
        for (std::size_t i = 0; i < velocity.size(); ++i)
        {
            momentum[i] += particleMass * velocity[i];
            kineticEnergy += 0.5 * particleMass * velocity[i] * velocity[i];
        }
    }
};

} // namespace PHARE::core


#endif // PHARE_CORE_DATA_IONS_ION_TALLY_HPP
