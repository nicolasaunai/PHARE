#ifndef PHARE_CORE_DATA_ELECTRONS_HALL_DENSITY_HPP
#define PHARE_CORE_DATA_ELECTRONS_HALL_DENSITY_HPP

#include "core/def.hpp"
#include "core/data/electrons/density_floor.hpp"

#include "initializer/data_provider.hpp"

#include <algorithm>
#include <cmath>
#include <concepts>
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
 * In a plasma that is not uniform w dt <= 2 (1 in 1D), B reversing or not: Ohm divides by nHall on
 * the nodes of B, so that |B| / nHall <= 1 / C on each of them (ohm.hpp). This is proved on a
 * periodic mesh, n and B frozen during the step: neither at the border of a refined level nor at an
 * open or inflow face.
 *
 * The price: where nHall > n, the ions get the part n / nHall of the force J x B, as if the plasma
 * had an added inertia nHall - n. The Hall term still takes no energy from the field, but the
 * energy of the ions and of the field is not conserved: V the ion velocity, it changes by
 *
 *     sum (Ji - J).E = -sum over the nodes of B of (1 - n / nHall) V.(J x B)
 *
 * What is conserved, in a small motion, is nHall V^2 / 2 + B^2 / 2: ions pushed by the field gain
 * less than it loses, ions that push it lose less than it gains.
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

    //! normOfB() gives |B|, which costs more than the rest: only called when the limiter is on
    NO_DISCARD double operator()(double const n, std::invocable auto const& normOfB) const
    {
        bool const isLimiterOn = C_ > 0.;
        auto const flooredN    = densityFloor_.floored(n);
        return isLimiterOn ? std::max(flooredN, C_ * normOfB()) : flooredN;
    }

private:
    ElectronDensityFloor densityFloor_;
    double C_;
};

} // namespace PHARE::core

#endif
