#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_RAMP_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_RAMP_HPP

#include "core/def.hpp"

#include <cmath>
#include <numbers>

namespace PHARE::core
{
/**
 * @brief A smooth start of a value driven at a boundary (the E of a driven face, the velocity of
 * the plasma it injects): switched on as a step, the drive would launch a fast front.
 *
 *     factor(t) = 0                                 t <= 0
 *                 sin^2(pi t / (2 duration))        0 < t < duration
 *                 1                                 t >= duration
 *
 * A rise with zero slope at both ends, monotonic. Without a ramp (duration 0, the default) the
 * factor is 1 at every time, t = 0 included: a value times it is the value itself, bit for bit.
 */
struct Ramp
{
    double duration = 0.; //!< 0: no ramp

    NO_DISCARD bool ramps() const { return duration > 0.; }

    NO_DISCARD double factor(double const time) const
    {
        if (!ramps())
            return 1.;
        if (time <= 0.)
            return 0.;
        if (time >= duration)
            return 1.;
        double const rise = std::sin(0.5 * std::numbers::pi * time / duration);
        return rise * rise;
    }
};

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_RAMP_HPP
