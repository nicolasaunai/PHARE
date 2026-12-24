#!/usr/bin/env python3
"""
The ions born around the planet: python3 test_mercury_exosphere.py, a second. Needs pyphare, no compiled module.
"""

import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import mercury_deck as deck
import mercury_units as units
import numpy as np
from mercury_2d import DECK
from mercury_exosphere import EXOSPHERES, SODIUM_IONS_PER_SECOND, WIND_IN_SI
from mercury_parameters import PLANET_RADIUS, SCAN, variant

import pyphare.pharein as ph

SODIUM = EXOSPHERES["sodium"]


def born_around_a_sphere(exosphere, planet_radius):
    """Integral of the rate over the space outside the planet, midpoints in radius and in cos(angle from the Sun)."""
    n = 2000
    thickness = 30 * exosphere.height_scale(planet_radius)
    r = planet_radius + (np.arange(n) + 0.5) * thickness / n
    cos_from_sun = -1 + (np.arange(n) + 0.5) * 2 / n
    r, cos_from_sun = np.meshgrid(r, cos_from_sun, indexing="ij")
    rate = exosphere.rate(planet_radius, -r * cos_from_sun, r * np.sqrt(1 - cos_from_sun**2))
    return np.sum(2 * np.pi * r**2 * rate) * (thickness / n) * (2 / n)


class SodiumTest(unittest.TestCase):
    def test_mercury_gives_the_published_number_of_ions_per_second(self):
        run_units = units.PhareUnits.of(WIND_IN_SI)
        ions_in_a_cubic_di = WIND_IN_SI.n_cm3 * 1e6 * (run_units.length_km * 1e3) ** 3
        born = born_around_a_sphere(SODIUM, units.mercury_radius_in_di(WIND_IN_SI))
        per_second = born * ions_in_a_cubic_di / run_units.time_s
        self.assertAlmostEqual(per_second / SODIUM_IONS_PER_SECOND, 1.0, delta=1e-4)

    def test_a_smaller_planet_gives_as_many_ions_per_unit_area(self):
        def per_unit_area(radius):
            return born_around_a_sphere(SODIUM, radius) / radius**2

        true_planet = per_unit_area(units.mercury_radius_in_di(WIND_IN_SI))
        for radius in (8.0, 15.0):
            self.assertAlmostEqual(per_unit_area(radius) / true_planet, 1.0, delta=1e-10)

    def test_no_light_no_ion(self):
        """Ahead, at the terminator, behind."""
        ahead, terminator, behind = SODIUM.rate(15.0, np.array([-16.0, 0, 16]), np.array([0, 16.0, 0]))
        self.assertAlmostEqual(
            ahead, SODIUM.surface_rate(15.0) * np.exp(-1 / SODIUM.height_scale(15.0)), places=12
        )
        self.assertEqual((terminator, behind), (0.0, 0.0))


class DeckTest(unittest.TestCase):
    def tearDown(self):
        ph.global_vars.sim = None

    def populations_of(self, parameters):
        sim = deck.declare_simulation(parameters, "outputs", "checkpoints")
        return sim.model.model_dict, {d.quantity for d in sim.diagnostics.values()}

    def test_without_exosphere_the_wind_is_alone(self):
        model, quantities = self.populations_of(SCAN)
        self.assertNotIn("sodium", model)
        self.assertFalse(any("created" in quantity for quantity in quantities))

    def test_the_source_is_centred_on_the_planet(self):
        """1 d_i above the subsolar point, and as much behind the planet."""
        parameters = variant(SCAN, exosphere="sodium")
        model, quantities = self.populations_of(parameters)
        x, y = parameters.centre
        above = PLANET_RADIUS + 1.0
        rate = model["sodium"]["source"]["rate"](np.array([x - above, x + above]), np.array([y, y]))
        expected = SODIUM.surface_rate(PLANET_RADIUS) * np.exp(-1 / SODIUM.height_scale(PLANET_RADIUS))
        np.testing.assert_allclose(rate, [expected, 0.0], rtol=1e-12)
        self.assertTrue(any("created" in quantity for quantity in quantities))

    def test_ions_present_at_the_start(self):
        """1.2 n_sw above the subsolar point, half of it at 60 deg from the Sun, none at the magnetopause nor behind."""
        parameters = variant(SCAN, exosphere="sodium", exosphere_at_start=1.2)
        model, _ = self.populations_of(parameters)
        centre, magnetopause = parameters.centre, parameters.standoff
        above = PLANET_RADIUS + 1.0
        x = centre[0] + np.array([-above, -above / 2, -magnetopause, above])
        y = centre[1] + np.array([0.0, above * np.sqrt(3) / 2, 0.0, 0.0])
        density = model["sodium"]["density"](x, y)
        np.testing.assert_allclose(density, [1.2, 0.6, 0.0, 0.0], rtol=1e-12)

    def test_the_command_line_knows_it(self):
        options = deck.parse_arguments(DECK, ["--case", "scan", "--exosphere", "sodium"])
        self.assertEqual(deck.parameters_from(DECK, options).name, "scan_exosphere-sodium")


if __name__ == "__main__":
    unittest.main()
