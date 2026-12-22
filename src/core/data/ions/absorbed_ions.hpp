#ifndef PHARE_CORE_DATA_IONS_ABSORBED_IONS_HPP
#define PHARE_CORE_DATA_IONS_ABSORBED_IONS_HPP


#include <array>
#include <cstddef>


namespace PHARE::core
{
/**
 * @brief What the planet has absorbed of one population since the start of the run, on this rank.
 */
struct AbsorbedIons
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


#endif // PHARE_CORE_DATA_IONS_ABSORBED_IONS_HPP
