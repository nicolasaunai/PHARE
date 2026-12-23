#!/usr/bin/env python3
"""
The electric field in a planet with an interior, as test_planet_interior.py checks it, for a sphere.

Mesh size 1. The field diffuses without ions. The references are those of a sphere in the periodic box of
the test, not in an infinite space.
"""

import unittest

import numpy as np
from ddt import data, ddt

import pyphare.pharein as ph
from pyphare.simulator.simulator import Simulator
from tests.simulator import test_planet_interior as interior

ph.NO_GUI()

S = interior.largest_curl_curl(ndim=3)


def noise(amplitude):
    """A value at random in each cell."""
    return lambda x, y, z: (
        amplitude * np.sin(43758.5453 * np.sin(12.9898 * x + 78.233 * y + 37.719 * z))
    )


def check_decay_of_a_sphere(test, core_fraction):
    """In a medium 10 times more resistive, which the reference knows: 4 times fewer steps than
    with the 40 of the cylinders."""
    radius = 6
    error = interior.decay_rate_error(
        test, radius, core_fraction, interior.SphereMode(), exterior_ratio=10.0
    )
    print(f"SPHERE core {core_fraction}: error on the rate {error:.4f}")
    test.assertLess(
        abs(error), interior.largest_decay_rate_error(radius, core_fraction)
    )


@ddt
class SphereDiffusionTest(interior.PlanetInteriorTest):
    def test_reference_is_the_textbook_one_in_a_large_insulating_box(self):
        """The field left in a sphere of radius a by a uniform one decays in a^2 / (pi^2 eta). With a
        conductor below a / 2, k solves tan(k a / 2) = -k a / 2, from j0(ka) y1(ka/2) = y0(ka) j1(ka/2)."""
        k, _ = interior.SphereMode().solve(0.0, 1.0, 1e-9, 1e4)
        self.assertAlmostEqual(k, np.pi, places=3)
        k, _ = interior.SphereMode().solve(0.5, 1.0, 1e-9, 1e4)
        self.assertAlmostEqual(np.tan(k / 2), -k / 2, places=2)

    def test_field_decays_at_the_rate_of_a_sphere(self):
        check_decay_of_a_sphere(self, core_fraction=0.0)

    @data((1.9, False), (2.1, True))
    def test_the_resistivity_is_limited_as_everywhere(self, case):
        """dt eta_m S < 2 with S = 12 / dx^2, for 8 in 2D."""
        number, grows = case
        sim = self.declare_deck(
            "stability_3d",
            dict(center=(10.0,) * 3, radius=7.0, mantle_resistivity=1.0),
            populations=self.vacuum,
            cells=(20,) * 3,
            time_step=number / S,
            steps=100,
            fields=interior.field_of_potential(
                lambda *x: (noise(1e-6)(*x), noise(1e-6)(*x[::-1]), 0.0 * x[0])
            ),
            dumped_times=[0.0],
        )
        simulator = Simulator(sim).initialize()
        self.advance(simulator, 100)
        nbr_large = sum(
            np.sum(np.abs(B) > 1e-3)
            for _, _, B in self.domain_values(simulator, "EM_B", "z")
        )
        (nbr_large,) = self.sum_over_ranks(sim, nbr_large)
        simulator.reset()
        self.assertEqual(nbr_large > 0, grows)


def equatorial_field_of_sphere(distance, core_radius, box):
    """B on the equator of a perfectly conducting sphere over the mean field: the 1 + a^3/(2 r^3) of
    one sphere, and the others of a simple cubic lattice of side L.

    A sphere in a local field b has the moment m = -2 pi a^3 b. By cubic symmetry b is the mean field less
    2/3 of the mean moment per volume: b = mean / (1 - f), f = 4 pi a^3 / (3 L^3). The next term is the
    potential 2 a^3 b S4 (r^3 + 3 a^7 / (4 r^4)) P3(cos(theta)), S4 = sum of P4 / R^5 over the lattice.
    """
    a, r = core_radius, distance
    S4 = 3.108226 / box**5
    local_field = 1 / (1 - 4 * np.pi * a**3 / (3 * box**3))
    lattice = 3 * a**3 * S4 * (r**2 + 0.75 * a**7 / r**5)
    return local_field * (1 + 0.5 * (a / r) ** 3 + lattice)


class ConductingSphereTest(interior.PlanetInteriorTest):
    def test_field_goes_around_the_core(self):
        """As in 2D: the steady state from a field that starts out of the core. The faces without flux are
        those whose four edges are in the core: they end half a cell before its surface on average. A
        magnetostatic solution on this staircase, without PHARE, gives 0.51 to 0.59 for five radii from
        5 to 11 cells. This place is known to a quarter of a cell, which moves a^3 / (2 r^3) by 3/4 / a of
        itself."""
        box, core_radius, center = 24, 5.0, 12.0
        radius_of_staircase = core_radius - 0.5
        mean_field = 1e-6

        def potential(x, y, z):
            r = interior.distance_to((center,) * 3, (x, y, z))
            progress = np.clip((r - core_radius - 0.5) / 5.0, 0.0, 1.0)
            half_field = 0.5 * mean_field * progress**2 * (3 - 2 * progress)
            return -half_field * (y - center), half_field * (x - center), 0.0 * x

        time_step = 0.95 / S
        slowest_decay = (2 * np.pi / box) ** 2
        steps = round(3 / slowest_decay / time_step)
        sim = self.declare_deck(
            "core_3d",
            dict(
                center=(center,) * 3,
                radius=7.0,
                core_radius=core_radius,
                mantle_resistivity=0.3,
            ),
            populations=self.vacuum,
            cells=(box,) * 3,
            time_step=time_step,
            steps=steps,
            fields=interior.field_of_potential(potential),
            resistivity=1.0,
            dumped_times=[0.0],
        )
        simulator = Simulator(sim).initialize()
        self.advance(simulator, steps)

        sums = np.zeros(4)
        for _, (x, y, z), Bz in self.domain_values(simulator, "EM_B", "z"):
            r = interior.distance_to((center,) * 3, (x, y, z))
            np.testing.assert_array_equal(Bz[r < core_radius - 1.0], 0.0)
            on_equator = (
                (z == center) & (r > 1.2 * core_radius) & (r < 2.2 * core_radius)
            )
            r = r[on_equator]
            expected = equatorial_field_of_sphere(r, radius_of_staircase, box)
            errors = Bz[on_equator] / mean_field - expected
            from_the_surface = (
                0.75 / radius_of_staircase * 0.5 * (radius_of_staircase / r) ** 3
            )
            of_a_cylinder = 1 + (radius_of_staircase / r) ** 2 - expected
            squares = (errors**2, from_the_surface**2, of_a_cylinder**2)
            sums += [r.size, *(np.sum(s) for s in squares)]
        nbr_faces, *squares = self.sum_over_ranks(sim, sums)
        simulator.reset()
        self.assertGreater(nbr_faces, 100)
        rms_error, bound, of_a_cylinder = np.sqrt(np.array(squares) / nbr_faces)
        print(
            f"SPHERE equator: error {rms_error:.4f}, bound {bound:.4f}, cylinder {of_a_cylinder:.3f}"
        )
        self.assertLess(rms_error, bound)
        self.assertGreater(of_a_cylinder, 3 * bound)


if __name__ == "__main__":
    unittest.main()
