"""
Ions born from Mercury's exosphere: a published number of ions per second turned into the 'source' of a population.

The neutrals are held by gravity around the planet and ionised by the sunlight. The rate is

    S(r, theta) = S0 cos(theta) exp(-(r - R) / H)      theta < 90 deg, the angle from the Sun
                  0                                    on the night side

R the planet's radius, H the height scale. Its integral around the sphere is the number of ions born per second:

    Q = pi S0 H (R^2 + 2 R H + 2 H^2)

A planet with fewer d_i in its radius keeps H / R and the ions born per unit area and time, measured by the wind's flux
n V. Its shell is thinner in d_i, so S0 is larger in the same proportion. A 2D planet, a cylinder, has the S0 of the
sphere: what is born over its subsolar point is right, its total has no meaning.
"""

from dataclasses import dataclass
from functools import partial
from math import pi

import mercury_units as units
import numpy as np
from mercury_fields import smooth_step, user_function

WIND_IN_SI = units.AIZAWA_2021_CASE_A  # the wind of the runs before it is rounded
MACRO_PARTICLES_PER_CELL = 50  # at the density expected ahead of the planet

# Photo-ionisation of sodium on the day side: 0.9e24 to 4e24 per second (Jasinski et al. 2021, 10.1029/2021GL092980)
SODIUM_IONS_PER_SECOND = 1e24
# Of the sodium that the sunlight frees from the ground, as in RHybrid (after Exner et al. 2020, 10.1029/2019JA027691)
SODIUM_HEIGHT_SCALE_KM = 232.0
# 2 eV in units of m V_A^2, 5 to 20 times the temperature of the neutrals: a numerical choice. The electrons are 11 times
# hotter; with 100 times the density of the ions alternates from node to node (test vacuum_expansion_1d)
BIRTH_TEMPERATURE = 0.03
# The ions present at the start fill the day side up to here and are gone there, in standoff distances: inside the
# magnetopause, so that the wind does not find them on open field lines
START_FULL_UP_TO, START_GONE_AT = 0.85, 0.95


@dataclass(frozen=True)
class Exosphere:
    """The ions of one species that it gives."""

    population: str
    mass: float  # of the ion, in proton masses
    ions_per_second: float  # Q
    height_scale_km: float  # H
    expected_density: float  # ahead of the planet, in n_sw. It only sets the weight of the macro-particles

    def height_scale(self, planet_radius):
        """H in d_i, for a planet of this radius in d_i."""
        return self.height_scale_km / units.MERCURY_RADIUS_KM * planet_radius

    def surface_rate(self, planet_radius):
        """S0 in n_sw Omega_ci, for a planet of this radius in d_i."""
        R, H = units.MERCURY_RADIUS_KM * 1e3, self.height_scale_km * 1e3
        S0_per_m3_s = self.ions_per_second / (pi * H * (R**2 + 2 * R * H + 2 * H**2))
        density_per_time = WIND_IN_SI.n_cm3 * 1e6 / units.PhareUnits.of(WIND_IN_SI).time_s
        thinner_shell = units.mercury_radius_in_di(WIND_IN_SI) / planet_radius
        return S0_per_m3_s / density_per_time * thinner_shell

    def rate(self, planet_radius, *from_centre):
        """S at these distances to the planet's centre, the wind along the first one."""
        distance = np.sqrt(sum(x**2 for x in from_centre))
        cos_from_sun = -from_centre[0] / distance
        height = distance - planet_radius
        falling_off = np.exp(-height / self.height_scale(planet_radius))
        return self.surface_rate(planet_radius) * np.maximum(cos_from_sun, 0.0) * falling_off

    def population_arguments(self, planet, standoff, density_at_start, seed):
        """What ph.MaxwellianFluidModel needs for this population. 'density_at_start': at the subsolar point."""
        vth = (BIRTH_TEMPERATURE / self.mass) ** 0.5

        def density(*from_centre):
            return density_at_start * share_at_start(planet.radius, standoff, *from_centre)

        return {
            "charge": 1,
            "mass": self.mass,
            "density": _around(planet, density) if density_at_start else 0.0,
            **dict.fromkeys(("vthx", "vthy", "vthz"), _around(planet, lambda *at: vth + 0.0 * at[0])),
            "nbr_part_per_cell": MACRO_PARTICLES_PER_CELL,
            "init": {"seed": seed},
            "source": {
                "rate": _around(planet, partial(self.rate, planet.radius)),
                "vth": vth,
                "weight": self.expected_density / MACRO_PARTICLES_PER_CELL,
            },
        }


def share_at_start(planet_radius, standoff, *from_centre):
    """Density over that of the subsolar point: like the rate from the Sun to the terminator, flat along the radius,
    where the ions spread along the field lines, down to 0 before the magnetopause."""
    distance = np.maximum(np.sqrt(sum(x**2 for x in from_centre)), planet_radius)
    cos_from_sun = np.maximum(-from_centre[0] / distance, 0.0)
    towards_magnetopause = (distance / standoff - START_FULL_UP_TO) / (START_GONE_AT - START_FULL_UP_TO)
    return cos_from_sun * (1.0 - smooth_step(towards_magnetopause))


def _around(planet, function):
    """The function of the distances to the planet's centre, as the function of the coordinates that pharein wants."""

    def at(*coordinates):
        return function(*(x - centre for x, centre in zip(coordinates, planet.centre, strict=True)))

    return user_function(planet.ndim, at)


EXOSPHERES = {
    "sodium": Exosphere("sodium", 23.0, SODIUM_IONS_PER_SECOND, SODIUM_HEIGHT_SCALE_KM, 1.0),
    # As many ions as sodium gives, but protons: NOT Mercury, whose exosphere gives 50 to 500 times fewer of them. The
    # density inside is steady 5 times sooner: a test of the source against numbers on paper
    "protons": Exosphere(
        "exospheric_protons", 1.0, SODIUM_IONS_PER_SECOND, SODIUM_HEIGHT_SCALE_KM, 0.2
    ),
}
