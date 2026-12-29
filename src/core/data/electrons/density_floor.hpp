#ifndef PHARE_CORE_DATA_ELECTRONS_DENSITY_FLOOR_HPP
#define PHARE_CORE_DATA_ELECTRONS_DENSITY_FLOOR_HPP

#include "initializer/data_provider.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>


namespace PHARE::core
{
/* n_f, the density below which Ohm's law stops dividing by the electron density n.
 *
 * Where ions are few or absent (wake, inside of a planet, expansion into vacuum), J/n and
 * grad(Pe)/n have no bound. Both take n_f as density there: the Hall current (hall_density.hpp) and
 * the pressure term (pressure_term.hpp). The motion of the ions, Ji/n, needs no floor: it is a mean
 * of particle velocities (all ions have a positive charge).
 * A plasma with n >= n_f everywhere does not see it, to the last bit.
 */
class ElectronDensityFloor
{
public:
    static constexpr double defaultValue = 0.05;

    explicit ElectronDensityFloor(double const n_f = defaultValue)
        : n_f_{n_f}
    {
        if (not(n_f > 0. and std::isfinite(n_f)))
            throw std::runtime_error("electron density floor must be finite and > 0, got "
                                     + std::to_string(n_f));
    }

    static ElectronDensityFloor FROM(initializer::PHAREDict const& dict)
    {
        return ElectronDensityFloor{cppdict::get_value(dict, "density_floor", defaultValue)};
    }

    double value() const { return n_f_; }

    // max(n, n_f). A NaN density stays NaN: the floor hides vacuum, not errors
    double floored(double const n) const { return std::max(n, n_f_); }

private:
    double n_f_;
};

} // namespace PHARE::core

#endif
