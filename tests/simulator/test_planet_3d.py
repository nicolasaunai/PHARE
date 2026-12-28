#!/usr/bin/env python3
"""
The ions absorbed by a planet that is a ball: what test_planet.py checks for a disc, and the flux of a wind.
"""

import math
import unittest

import numpy as np
from ddt import data, ddt

import pyphare.pharein as ph
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator
from tests.simulator import test_planet as planets

ph.NO_GUI()

cells = (16, 15, 17)
enclosing = ((3, 3, 3), (12, 12, 13))
crossing = ((3, 3, 8), (12, 12, 13))  # the upper half of the planet
all_around = ("ylower", "yupper", "zlower", "zupper")


@ddt
class RefinedBallTest(planets.RefinedPlanetBase):
    @data("enclosing_3d", "crossing_3d")
    def test_flux_on_a_refined_planet(self, name):
        refined = {"enclosing_3d": enclosing, "crossing_3d": crossing}[name]
        self.check_flux(name, self.ball, cells, refined, steps=16, ppc=10)


class BallInAMovingHierarchyTest(planets.PlanetInAMovingHierarchyBase):
    # the fine level disappears three times over the side that faces the wind
    ball = {"center": (10.2, 9.8, 10.3), "radius": 4.3}

    def test_the_planet_stays_empty_when_the_fine_level_moves_and_disappears(self):
        hierarchies, _ = self.run_moving_deck(
            "moving_3d",
            self.slab_density,
            planet=self.ball,
            ppc=10,
            steps=24,
            threshold=0.75,
            cells=(20, 20, 20),
        )
        fine = {str(levels[1:]) for levels in hierarchies}
        self.assertGreater(len(fine), 2)
        self.assert_disappears_over(self.ball, hierarchies)


class BallRestartTest(planets.PlanetRestartBase):
    def test_restarted_run_ends_as_the_uninterrupted_one(self):
        self.check_restart(
            "restart_3d", planet=self.ball, cells=cells, refined=crossing
        )


def ballistic_flux(radius, density, speed, thermal):
    """Ions absorbed per unit time by a ball in a drifting Maxwellian without field: density <|v|>
    pi radius^2, since the ball is convex and shows pi radius^2 to every direction. With
    s = speed / (sqrt(2) thermal), <|v|> = speed ((1 + 1/(2 s^2)) erf(s) + exp(-s^2) / (sqrt(pi) s)):
    twice the thermal speed over sqrt(pi / 2) without drift, `speed` for cold ions."""
    s = speed / (np.sqrt(2) * thermal)
    thermal_factor = (1 + 0.5 / s**2) * math.erf(s) + np.exp(-(s**2)) / (
        np.sqrt(np.pi) * s
    )
    return density * speed * thermal_factor * np.pi * radius**2


class BallInAWindTest(planets.PlanetInAWindBase):
    def test_budget_between_five_inflow_faces_and_an_outflow_face(self):
        """The faces, their edges and their corners all let ions in."""
        self.check_budget(
            "faces_3d",
            planet=self.ball,
            speed=4.0,
            ppc=20,
            steps=20,
            cells=(22, 15, 17),
            wind_sides=all_around,
            smallest_patch_size=6,
            largest_patch_size=11,
        )

    def test_flux_of_a_wind_on_a_ball(self):
        """All the wind that meets the ball, brought by five faces for the time it takes to cross the
        box more than once. The staircase of cells of size h absorbs what a ball does whose radius
        is larger by 0 to h/2: seen across, the corners of the cells stick out of the ball."""
        speed, thermal, ppc, steps, fine_mesh = 5.0, 2.0, 10, 50, 0.5
        sim = self.wind_deck(
            "flux_3d",
            self.ball,
            (0.0, 0.0, 0.0),
            speed,
            thermal,
            ppc,
            steps,
            cells=cells,
            wind_sides=all_around,
            time_step=0.08,
            refinement_boxes={"L0": {"B0": enclosing}},
            smallest_patch_size=6,
            largest_patch_size=12,
        )
        Simulator(sim).run().reset()
        mass = Run(self.output_dir(sim)).GetAbsorbedIons("protons").mass
        renewed = steps // 5
        measured = (mass[-1] - mass[renewed]) / ((steps - renewed) * 0.08)
        noise = planets.standard_deviations * np.sqrt(
            measured / ppc / ((steps - renewed) * 0.08)
        )
        smallest, largest = (
            ballistic_flux(self.ball["radius"] + extra, 1.0, speed, thermal)
            for extra in (0.0, fine_mesh / 2)
        )
        print(
            f"PLANET flux {measured:.1f} between {smallest:.1f} and {largest:.1f}, noise {noise:.1f}"
        )
        self.assertGreater(measured, smallest - noise)
        self.assertLess(measured, largest + noise)


if __name__ == "__main__":
    unittest.main()
