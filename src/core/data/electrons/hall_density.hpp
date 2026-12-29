#ifndef PHARE_CORE_DATA_ELECTRONS_HALL_DENSITY_HPP
#define PHARE_CORE_DATA_ELECTRONS_HALL_DENSITY_HPP

#include "core/def.hpp"
#include "core/data/electrons/density_floor.hpp"

#include "initializer/data_provider.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>


namespace PHARE::core
{
/* The density that divides J x B in the Hall term of Ohm's law:
 *
 *     nHall = max(n, n_f, C |B|)       n_f the density floor, B the total magnetic field
 *
 * C |B| is the Hall limiter, off by default (C = 0). It is for a time step that the whistler waves
 * of a strong field or of a tenuous plasma would make unstable. In a uniform plasma the fastest
 * whistler of a mesh has the frequency w = 4 |B| / (n dx^2), in 1D, 2D and 3D, dx the smallest side
 * of a cell. The time scheme is stable for w dt <= 2. With C = 4 dt / dx^2 (hybrid_time_step.py),
 * nHall gives w dt <= 1 on all the refinement levels (dt follows dx^2).
 *
 * That holds in a plasma that is not uniform too, with 2 in place of 1: Ohm divides by nHall on the
 * nodes of B, so that |B| / nHall <= 1 / C on each of them, B reversing or not (ohm.hpp).
 *
 * The price: where nHall > n, the force J x B on the ions is reduced by n / nHall.
 */
class HallDensity
{
public:
    explicit HallDensity(ElectronDensityFloor const& densityFloor = ElectronDensityFloor{},
                         double const limiterCoefficient          = 0.)
        : densityFloor_{densityFloor}
        , C_{limiterCoefficient}
    {
        if (not(C_ >= 0. and std::isfinite(C_)))
            throw std::runtime_error("Hall limiter coefficient must be finite and >= 0, got "
                                     + std::to_string(C_));
    }

    static HallDensity FROM(initializer::PHAREDict const& dict)
    {
        return HallDensity{ElectronDensityFloor::FROM(dict),
                           cppdict::get_value(dict, "hall_limiter_coefficient", 0.)};
    }

    //! the limiter is on
    NO_DISCARD bool dependsOnB() const { return C_ > 0.; }

    //! without the limiter
    NO_DISCARD double operator()(double const n) const { return densityFloor_.floored(n); }

    NO_DISCARD double operator()(double const n, double const normOfB) const
    {
        return std::max(densityFloor_.floored(n), C_ * normOfB);
    }

private:
    ElectronDensityFloor densityFloor_;
    double C_;
};

} // namespace PHARE::core

#endif
