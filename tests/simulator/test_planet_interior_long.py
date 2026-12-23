#!/usr/bin/env python3
"""
What test_planet_interior.py checks, with a better resolution or over a longer time.
"""

import unittest

import numpy as np
from ddt import data, ddt

import pyphare.pharein as ph
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator
from tests.simulator import test_planet_interior as interior
from tests.simulator import test_planet_interior_3d as interior_3d
from tests.simulator.test_planet import population, uniform

ph.NO_GUI()


@ddt
class FineMantleDiffusionTest(interior.PlanetInteriorTest):
    @data(*interior.decay_cases)
    def test_field_decays_at_the_rate_of_a_cylinder(self, case):
        """16 cells per radius: the bound is half that of 8 cells."""
        error = interior.decay_rate_error(self, 16, **case)
        self.assertLess(abs(error), interior.largest_decay_rate_error(16, case["core_fraction"]))


class SphereWithACoreTest(interior.PlanetInteriorTest):
    def test_field_decays_at_the_rate_of_a_sphere(self):
        interior_3d.check_decay_of_a_sphere(self, core_fraction=0.5)


@ddt
class SurfaceTest(interior.PlanetInAPlasmaBase):
    def test_hall_term_gives_no_energy_at_the_surface_of_a_core(self):
        """Ions so heavy that they do not move: the noise of B is only carried by whistler waves
        around the core. Were the Hall term cut on the E points of the core, and not on the nodes,
        it would grow at a rate of 0.01 to 0.03."""
        seed = 1e-6
        ions = population(ppc=20, bulk=(0.0, 0.0, 0.0), thermal=0.0, mass=1e8)
        sim = self.wind_deck(
            "energy",
            {**self.disc, "core_radius": self.disc["radius"]},
            populations={"protons": ions},
            fields={
                "bx": uniform(0.5 * np.sqrt(3)),
                "by": uniform(0.5),
                "bz": interior.noise(seed),
            },
            electrons={"Te": 0.0, "hall_limiter": True},
            hyper_resistivity=0.0,
            time_step=0.2,
            steps=3000,
        )
        simulator = Simulator(sim).run()
        largest = max(np.abs(B).max() for _, _, B in self.domain_values(simulator, "EM_B", "z"))
        simulator.reset()
        self.assertLess(largest, 10 * seed)

    @data({"core_radius": 3.3, "mantle_resistivity": 1.0}, {"mantle_resistivity": 1.0})
    def test_wind_does_not_make_the_field_grow_at_a_mantle(self, body):
        self.check_field_in_front_of_the_body(body)


class MagnetosphereTest(interior.PlanetInteriorTest):
    """A dipole in the core, a wind from an inflow face, a refined level over the planet."""

    planet = {
        "center": (28.2, 19.9),
        "radius": 5.3,
        "core_radius": 3.3,
        "mantle_resistivity": 2.0,
    }
    wind_B, wind_speed = (0.0, 0.5, 0.5), 4.0
    dipole_radius = 2.5  # the field of the dipole is uniform inside, a current sheet around

    def dipole_Az(self, x, y):
        """The field at the equator of the planet is 6."""
        X, Y = x - self.planet["center"][0], y - self.planet["center"][1]
        squared = np.maximum(X**2 + Y**2, self.dipole_radius**2)
        return 6.0 * self.planet["radius"] ** 2 * X / squared

    def deck(self, name, steps, dipole_radius=None, **changes):
        """B1 is 0 in the core. The total field is the wind's upstream, before x = 10."""
        self.dipole_radius = dipole_radius or self.dipole_radius
        center, radius = self.planet["center"], self.planet["radius"]

        def smooth_step(s):
            s = np.clip(s, 0.0, 1.0)
            return s**2 * (3 - 2 * s)

        def Az(x, y):
            from_center = np.hypot(x - center[0], y - center[1])
            # two cells away: the refinement of B averages the neighbouring coarse faces
            out_of_core = smooth_step((from_center - self.planet["core_radius"] - 2.0) / 6.0)
            upstream = smooth_step((16.0 - x) / 6.0)
            return -out_of_core * self.wind_B[1] * x - upstream * self.dipole_Az(x, y)

        B1 = interior.in_plane_field(Az)
        B1["bz"] = lambda x, y: self.wind_B[2] * smooth_step((16.0 - x) / 6.0)
        ph.global_vars.sim = None
        sim = self.simulation(
            **{
                "cells": (60, 40),
                "dl": (1.0, 1.0),
                "time_step": 0.05,
                "time_step_nbr": steps,
                "resistivity": 0.0,
                "hyper_resistivity": 0.006,
                "refinement_boxes": {"L0": {"B0": ((20, 12), (36, 27))}},
                "smallest_patch_size": 8,
                "largest_patch_size": 20,
                "domain_boundaries": {
                    "xlower": {
                        "type": "super-magnetofast-hybrid-inflow",
                        "B": tuple(B1.values()),
                        "velocity": (self.wind_speed, 0.0, 0.0),
                        "populations": {"protons": {"density": 1.0, "vth": (0.5,) * 3}},
                    },
                    **{face: {"type": "open"} for face in ("xupper", "ylower", "yupper")},
                },
                "diag_options": {
                    "format": "phareh5",
                    "options": {
                        "dir": f"phare_outputs/planet/{name}",
                        "mode": "overwrite",
                    },
                },
                **changes,
            }
        )
        ph.DipoleExternalField(
            position=center,
            moment=(0.0, -2 * np.pi * 6.0 * radius**2),
            radius=self.dipole_radius,
        )
        ph.Planet(**self.planet)
        ph.MaxwellianFluidModel(
            **B1, protons=population(ppc=20, bulk=(self.wind_speed, 0.0, 0.0), thermal=0.5)
        )
        ph.ElectronModel(closure="isothermal", Te=0.2, hall_limiter=True)
        ph.InfoDiagnostics(quantity="absorbed_ions")
        return sim

    def largest_near_planet(self, simulator):
        """The largest |B1| component within two cells of the planet."""
        largest = 0.0
        for component in "xyz":
            for _, (x, y), B in self.domain_values(simulator, "EM_B1", component):
                self.assertTrue(np.all(np.isfinite(B)))
                r = np.hypot(x - self.planet["center"][0], y - self.planet["center"][1])
                near = np.abs(B[r < self.planet["radius"] + 2.0])
                largest = max(largest, near.max(initial=0.0))
        return largest

    def core_values(self, simulator):
        return [
            B[interior.is_face_in_core(component, nodes, ilvl, self.planet)]
            for component in "xyz"
            for ilvl, nodes, B in self.domain_values(simulator, "EM_B1", component)
        ]

    def test_a_dipole_in_the_core_is_stable_and_out_of_reach_of_the_wind(self):
        # at twice this time step the Hall limiter, stronger, sets the field at the surface: the
        # largest value then goes from 8 to 14 with the seed of the ions, here from 7 to 8.5
        steps = 600
        sim = self.deck("magnetosphere", steps, time_step=0.025)
        simulator = Simulator(sim).initialize()
        largest = []
        for _ in range(steps):
            simulator.advance()
            for B1 in self.core_values(simulator):
                np.testing.assert_array_equal(B1, 0.0)
            largest.append(self.largest_near_planet(simulator))
        simulator.reset()
        self.assertLess(max(largest), 12.0)  # twice the dipole at the surface

        absorbed = Run(self.output_dir(sim)).GetAbsorbedIons("protons")
        self.assertGreater(absorbed.particles[-1], 0)
        self.assertTrue(np.all(np.diff(absorbed.mass) >= 0))


if __name__ == "__main__":
    unittest.main()
