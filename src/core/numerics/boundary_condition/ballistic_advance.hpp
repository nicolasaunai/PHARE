#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_BALLISTIC_ADVANCE_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_BALLISTIC_ADVANCE_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <type_traits>
#include <utility>

namespace PHARE::core
{
//! the particle type of a range of particles (a ParticleArray, a std::vector of particles, ...)
template<typename Particles>
using ParticleOf = std::remove_cvref_t<decltype(*std::declval<Particles&>().begin())>;


/**
 * @brief Advance one particle in a straight line for a time @p dt: no force, its velocity is kept.
 *
 * Same convention as the Boris pusher (boris.hpp): the position in cell units is iCell + delta,
 * it moves by v dt / meshSize, and the new iCell is the floor of the new position (so a negative
 * position goes to the cell on its left), delta = position - iCell. The pusher refuses a move of
 * more than 2 cells; a particle that is not pushed by a force has no such limit, and may cross
 * several cells.
 */
template<typename Particle>
void ballisticAdvance(Particle& particle, std::array<double, Particle::dimension> const& meshSize,
                      double const dt)
{
    for (std::size_t direction = 0; direction < Particle::dimension; ++direction)
    {
        double const position
            = particle.delta[direction] + particle.v[direction] * dt / meshSize[direction];
        int cellShift = static_cast<int>(std::floor(position));
        double delta  = position - cellShift;
        // a position just below an integer rounds position - cellShift up to 1: that is the
        // next cell at delta = 0, and delta must stay in [0, 1)
        if (delta >= 1.)
        {
            delta = 0.;
            ++cellShift;
        }
        particle.delta[direction] = delta;
        particle.iCell[direction] += cellShift;
    }
}


/**
 * @brief Advance every particle of @p particles in a straight line for a time @p dt (see the
 * single particle overload).
 *
 * Why: the reservoir of an open face holds particles that feel no field until they enter the
 * domain; they are only moved, never accelerated. Only iCell and delta are written: a container
 * that indexes its particles by cell (ParticleArray's cell map) is not updated.
 */
template<typename Particles>
void ballisticAdvance(Particles& particles,
                      std::array<double, ParticleOf<Particles>::dimension> const& meshSize,
                      double const dt)
{
    std::for_each(particles.begin(), particles.end(),
                  [&](auto& particle) { ballisticAdvance(particle, meshSize, dt); });
}

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_BALLISTIC_ADVANCE_HPP
