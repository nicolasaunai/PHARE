#!/usr/bin/env python3
"""
Checks of mercury_reconnection.py on fields whose X points and rates are known on paper.

    python3 test_mercury_reconnection.py     2 s, one core, <repo>/pyphare in the PYTHONPATH
"""

import os
import sys
import tempfile
import unittest
import unittest.mock
from types import SimpleNamespace

os.environ.setdefault("MPLBACKEND", "Agg")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import mercury_reconnection as reconnection
import numpy as np
from made_up_run import MadeUpRun, made_up_run_in_parts
from mercury_parameters import SCAN, WIND, variant
from test_mercury_2d import x_faces, y_faces

from pyphare.pharesee.run import Run

# without a core, as the case 'southward': the dipole of 1673
SOUTHWARD = variant(SCAN, southward_IMF=1.0, has_core=False)
CENTRE = np.array(SOUTHWARD.centre)
DIPOLE = CENTRE + (0.0, 3.0)
STRENGTH = 1400.0
FIELD = 1.6


def dipole_and_uniform_field(x, y, uniform=FIELD):
    """A_z of a southward dipole in a southward field: X points on its equator at sqrt(M / b), on both sides."""
    dx, dy = x - DIPOLE[0], y - DIPOLE[1]
    return STRENGTH * dx / np.maximum(dx**2 + dy**2, 4.0) + uniform * dx


def on_nodes(potential, **arguments):
    x, y = reconnection.nodes(SOUTHWARD)
    return reconnection.FluxFunction(x, y, potential(*np.meshgrid(x, y, indexing="ij"), **arguments))


class FluxFunctionTest(unittest.TestCase):
    def test_from_the_faces_back_to_the_potential(self):
        dx = SOUTHWARD.mesh_size
        x, y = reconnection.nodes(SOUTHWARD)
        A_z = dipole_and_uniform_field(*np.meshgrid(x, y, indexing="ij"))
        Bx, By = np.diff(A_z, axis=1) / dx, -np.diff(A_z, axis=0) / dx
        found = reconnection.flux_function(Bx, By, SOUTHWARD, time=3.0)
        # 0 on the corner of the box at t = 0, then the wind's Ez = V b
        expected = A_z - A_z[0, 0] - WIND.V * 1.0 * 3.0
        np.testing.assert_allclose(found.A_z, expected, atol=1e-9)

    def test_read_from_a_run(self):
        """The start of the made-up run: B along z in the wind, no flux ahead of the front, M / r on the planet."""
        with tempfile.TemporaryDirectory() as directory:
            MadeUpRun(directory, SCAN, shock_distance=62.0)
            flux = reconnection.read_flux_function(Run(directory), SCAN, 1.0)
        self.assertEqual(flux.A_z.shape, (SCAN.cells[0] + 1, SCAN.cells[1] + 1))
        ahead = flux.x < SCAN.start.x_plane - SCAN.start.transition_width
        np.testing.assert_allclose(flux.A_z[ahead], 0.0, atol=1e-3)
        on_planet = flux.at(SCAN.centre[0] - 16.0, SCAN.centre[1] + 3.0)
        M, R0 = SCAN.dipole_strength, SCAN.standoff
        self.assertAlmostEqual(on_planet, -M / 16 + M / (2 * R0 - 16), delta=0.2)


class XPointTest(unittest.TestCase):
    def test_places_and_values(self):
        flux = on_nodes(dipole_and_uniform_field)
        distance = np.sqrt(STRENGTH / FIELD)
        value = 2.0 * np.sqrt(STRENGTH * FIELD)
        day, tail = reconnection.day_x_point(flux, SOUTHWARD), reconnection.tail_x_point(flux, SOUTHWARD)
        for x_point, side in ((day, -1.0), (tail, 1.0)):
            with self.subTest(side=side):
                self.assertLessEqual(abs(x_point.x - DIPOLE[0] - side * distance), 0.5)
                self.assertLessEqual(abs(x_point.y - DIPOLE[1]), 0.5)
                self.assertAlmostEqual(x_point.A_z, side * value, delta=0.02)

    def test_an_island_on_the_magnetopause_is_not_the_x_point(self):
        """An island is a maximum of A_z there. Put on the equator, it leaves one X point on each side of it: the one
        with the lowest A_z, through which more flux has gone, is the one."""
        distance = np.sqrt(STRENGTH / FIELD)

        def with_island(x, y):
            r2 = (x - DIPOLE[0] + distance) ** 2 + (y - DIPOLE[1]) ** 2
            tilt = 0.05 * (y - DIPOLE[1]) * np.exp(-r2 / 200.0)
            return dipole_and_uniform_field(x, y) + 6.0 * np.exp(-r2 / 8.0) + tilt

        x_point = reconnection.day_x_point(on_nodes(with_island), SOUTHWARD)
        self.assertTrue(-9.0 < x_point.y - DIPOLE[1] < -2.0, x_point)

    def test_without_closed_flux_the_x_point_is_on_the_surface(self):
        """Southward field from the wind to the planet: nothing left to open."""
        flux = on_nodes(dipole_and_uniform_field, uniform=20.0)
        x_point = reconnection.day_x_point(flux, SOUTHWARD)
        self.assertLessEqual(np.hypot(x_point.x - CENTRE[0], x_point.y - CENTRE[1]), 15.0 + 1.0)
        self.assertAlmostEqual(reconnection.closed_day_flux(flux, SOUTHWARD), 0.0, delta=1e-9)

    def test_closed_flux_ahead_of_the_planet(self):
        """On the equator of the dipole, from the magnetopause to the surface."""
        flux = on_nodes(dipole_and_uniform_field)
        surface = np.sqrt(15.0**2 - 3.0**2)
        distance = np.sqrt(STRENGTH / FIELD)
        expected = STRENGTH * (1 / surface - 1 / distance) - FIELD * (distance - surface)
        self.assertAlmostEqual(reconnection.closed_day_flux(flux, SOUTHWARD), expected, delta=0.5)


    def test_an_x_point_beyond_the_window_is_on_its_edge(self):
        """A field so weak that the tail closes in the damping layer: 68 d_i behind the dipole, it begins at 57."""
        flux = on_nodes(dipole_and_uniform_field, uniform=0.3)
        self.assertTrue(reconnection.tail_x_point(flux, SOUTHWARD).on_edge)
        self.assertFalse(reconnection.tail_x_point(on_nodes(dipole_and_uniform_field), SOUTHWARD).on_edge)


class RateTest(unittest.TestCase):
    def test_no_rate_from_x_points_on_the_edge(self):
        times = np.arange(5.0)
        weak = [on_nodes(dipole_and_uniform_field, uniform=0.2)] * 5
        history = reconnection.history(times, weak, SOUTHWARD)
        with self.assertRaisesRegex(ValueError, "5 of 5"):
            reconnection.mean_rate(times, history.tail, (0.0, 4.0))

    def test_the_rate_is_the_field_ez_at_the_x_point(self):
        """The whole potential falls at V b = 5: a steady state, both X points have the rate of the wind."""
        times = np.arange(5.0)
        fluxes = [on_nodes(lambda x, y, t=t: dipole_and_uniform_field(x, y) - 5.0 * t) for t in times]
        history = reconnection.history(times, fluxes, SOUTHWARD)
        np.testing.assert_allclose(history.day_rate, 5.0)
        np.testing.assert_allclose(history.tail_rate, 5.0)
        np.testing.assert_allclose(history.open_flux - history.open_flux[0], 0.0, atol=1e-9)

    def test_flux_opened_ahead_and_not_closed_behind(self):
        """Only the day side reconnects, at 2: the open flux grows by that."""
        times = np.arange(5.0)

        def day_side_falls(x, y, t):
            return dipole_and_uniform_field(x, y) - 2.0 * t * (x < CENTRE[0])

        history = reconnection.history(times, [on_nodes(day_side_falls, t=t) for t in times], SOUTHWARD)
        np.testing.assert_allclose(history.day_rate, 2.0)
        np.testing.assert_allclose(history.tail_rate, 0.0, atol=1e-9)
        np.testing.assert_allclose(np.diff(history.open_flux), 2.0)

    def test_mean_rate_over_a_window(self):
        times = np.arange(11.0)
        A_z = -3.0 * times + 0.1 * (-1.0) ** times
        x_points = [reconnection.XPoint(0.0, 0.0, value, on_edge=False) for value in A_z]
        self.assertAlmostEqual(reconnection.mean_rate(times, x_points, (2.0, 8.0)), 3.0, delta=0.05)


class UniformRun:
    """What the budgets read of a run, the same everywhere: n = 1, V = 5 along x, J and E along z. The planet absorbs 3
    per unit time, that nothing makes up for in the box."""

    def _uniform(self, *vector):
        finest_nodes = [2 * cells + 1 for cells in SOUTHWARD.cells]
        fields = {axis: np.full(finest_nodes, value) for axis, value in zip("xyz", vector)}
        return SimpleNamespace(finest=lambda: fields)

    def GetNi(self, _):
        density = SimpleNamespace(data=self._uniform(1.0).finest()["x"])
        return SimpleNamespace(finest=lambda: density)

    def GetVi(self, _):
        return self._uniform(5.0, 0.0, 0.0)

    def GetJ(self, _):
        return self._uniform(0.0, 0.0, 0.1)

    def GetE(self, _):
        return self._uniform(1.0, 1.0, 2.5)

    def GetAbsorbedIons(self, _):
        times = np.arange(5.0)
        return SimpleNamespace(times=times, mass=3.0 * times)


class BudgetTest(unittest.TestCase):
    def test_mass(self):
        contents, residual = reconnection.mass_budget(UniformRun(), SOUTHWARD, np.array([0.0, 1.0, 4.0]))
        np.testing.assert_allclose(contents, SOUTHWARD.cells[0] * SOUTHWARD.cells[1])
        np.testing.assert_allclose(residual, [0.0, 3.0, 12.0], atol=1e-9)

    def test_magnetic_power(self):
        in_planet, outside = reconnection.magnetic_power(UniformRun(), SOUTHWARD, 0.0)
        area = np.prod([cells + 1 for cells in SOUTHWARD.cells])
        self.assertAlmostEqual(in_planet, 0.25 * np.pi * 15.0**2, delta=5.0)
        self.assertAlmostEqual(in_planet + outside, 0.25 * area)


class RestartedRunTest(unittest.TestCase):
    def test_the_history_goes_on_in_what_the_restart_wrote(self):
        no_power = unittest.mock.patch.object(reconnection, "magnetic_power", return_value=(0.0, 0.0))  # it reads E
        with tempfile.TemporaryDirectory() as directory, no_power:
            made_up_run_in_parts(directory, SCAN, shock_distances=(62.0, 50.0))
            found = reconnection.look(directory)
        np.testing.assert_allclose(found.times, np.arange(6.0))


class StartTest(unittest.TestCase):
    def test_the_start_of_the_deck_is_open_behind_the_planet(self):
        """The dipole, its image and the field of the wind: M / r^2 + M / (2 R0 + r)^2 = b."""
        start, dipole = SOUTHWARD.start, SOUTHWARD.dipole
        bx, by, _ = start.magnetic_functions()
        from mercury_fields import centred_curl

        def total(function, component, points):
            B0 = centred_curl(dipole.potential, points, start.mesh_size)
            return function(*points) + B0[component]

        flux = reconnection.flux_function(
            total(bx, 0, x_faces(SOUTHWARD)), total(by, 1, y_faces(SOUTHWARD)), SOUTHWARD, time=0.0
        )
        x_point = reconnection.tail_x_point(flux, SOUTHWARD)
        M, R0 = SOUTHWARD.dipole_strength, SOUTHWARD.standoff
        r = x_point.x - DIPOLE[0]
        # the slope of By there is -2 M / r^3 = 0.04 per cell
        self.assertAlmostEqual(M / r**2 + M / (2 * R0 + r) ** 2, 1.0, delta=0.06)
        day = reconnection.day_x_point(flux, SOUTHWARD)
        self.assertAlmostEqual(CENTRE[0] - day.x, R0, delta=2.0)


if __name__ == "__main__":
    unittest.main()
