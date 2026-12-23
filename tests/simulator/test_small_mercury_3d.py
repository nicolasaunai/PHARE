#!/usr/bin/env python3
"""
A Mercury of 4 cells of radius in 3D, with all that a run of its magnetosphere puts together.
"""

import unittest

import numpy as np

import pyphare.pharein as ph
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator
from tests.simulator import test_planet_interior as interior
from tests.simulator.test_planet import population

ph.NO_GUI()


class SmallMercuryTest(interior.PlanetInAPlasmaBase):
    """A wind that comes in through five faces and leaves by the sixth, behind a damping layer. A dipole
    in B0, away from the centre of a core in a mantle, all in a refined level. The Hall limiter. Too
    small and too short for a magnetosphere: what is checked holds to round-off or bit for bit."""

    planet = {
        "center": (10.0, 10.0, 10.0),
        "radius": 3.9,
        "core_radius": 2.5,
        "mantle_resistivity": 5.0,
    }
    dipole = dict(position=(10.0, 10.0, 10.6), strength=256.0, radius=1.5)
    IMF = (0.2, 0.4, 0.9)
    speed, thermal = 5.0, 0.6
    time_step = 1 / 128  # exact in binary

    def dipole_field(self, *at):
        """Southward, so strength / r^3 to the north on the equator."""
        x, y, z = (c - c0 for c, c0 in zip(at, self.dipole["position"]))
        r = np.sqrt(x**2 + y**2 + z**2)
        along_r = -3 * self.dipole["strength"] * z / r**5
        return along_r * x, along_r * y, along_r * z + self.dipole["strength"] / r**3

    def field_of_the_wind(self):
        """B1: the IMF, 0 in the core."""

        def potential(*at):
            r = [c - c0 for c, c0 in zip(at, self.planet["center"])]
            distance = interior.distance_to(self.planet["center"], at)
            mantle = self.planet["radius"] - self.planet["core_radius"]
            progress = np.clip(
                (distance - self.planet["core_radius"] - 1) / mantle, 0.0, 1.0
            )
            weight = 0.5 * progress**2 * (3 - 2 * progress)
            return tuple(
                weight * (self.IMF[i - 2] * r[i - 1] - self.IMF[i - 1] * r[i - 2])
                for i in range(3)
            )

        return interior.field_of_potential(potential)

    def wind_through(self, face):
        """The total field is the IMF on the face, but for its normal component, that of B1."""
        normal = "xyz".index(face[0])

        def tangential(component):
            return lambda x, y, z: (
                self.IMF[component] - self.dipole_field(x, y, z)[component]
            )

        return {
            "type": "super-magnetofast-hybrid-inflow",
            "B": tuple(self.IMF[c] if c == normal else tangential(c) for c in range(3)),
            "velocity": (self.speed, 0.0, 0.0),
            "populations": {"protons": {"density": 1.0, "vth": (self.thermal,) * 3}},
        }

    def deck(self, steps, **restart):
        faces = ("xlower", "ylower", "yupper", "zlower", "zupper")
        return self.declare_deck(
            "small_mercury",
            self.planet,
            populations={
                "protons": population(1.0, 10, (self.speed, 0.0, 0.0), self.thermal)
            },
            cells=(24, 20, 20),
            time_step=self.time_step,
            steps=steps,
            fields=self.field_of_the_wind(),
            electrons={"Te": 0.3, "hall_limiter": True},
            hyper_resistivity=0.002,
            hyper_mode="spatial",
            refinement_boxes={"L0": {"B0": ((4, 4, 4), (15, 15, 15))}},
            smallest_patch_size=6,
            largest_patch_size=12,
            domain_boundaries={
                **{face: self.wind_through(face) for face in faces},
                "xupper": {
                    "type": "open",
                    "damping_layer": {"thickness": 5, "eta_max": 5.0},
                },
            },
            restart_options={
                "mode": "overwrite",
                "dir": "phare_outputs/small_mercury_3d/restart_files",
                **restart,
            },
            external_field=self.declare_dipole,
        )

    def declare_dipole(self):
        ph.DipoleExternalField(
            position=self.dipole["position"],
            moment=(0.0, 0.0, -4 * np.pi * self.dipole["strength"]),
            radius=self.dipole["radius"],
        )

    def largest_divergence(self, simulator):
        """Of B1, over the cells of each patch of each level, times the mesh size."""
        components = (self.domain_values(simulator, "EM_B", c) for c in "xyz")
        return max(
            np.abs(
                sum(np.diff(B, axis=axis) for axis, (_, _, B) in enumerate(patch))
            ).max()
            for patch in zip(*components, strict=True)
        )

    def state(self, simulator):
        fields = [
            values
            for quantity in ("EM_E", "EM_B")
            for component in "xyz"
            for _, _, values in self.domain_values(simulator, quantity, component)
        ]
        ions = [
            getattr(self.ions_of(level, "domain", "protons", 3), name)
            for level in self.levels(simulator)
            for name in ("icell", "delta", "v", "weight")
        ]
        return fields + ions

    def test_core_divergence_and_restart(self):
        steps, restarted_at = 8, 4
        restart_time = restarted_at * self.time_step
        sim = self.deck(steps, timestamps=[restart_time])
        simulator = Simulator(sim).initialize()
        self.assertEqual(len(self.levels(simulator)), 2)
        initial = self.core_field(simulator, self.planet)
        nbr_faces = self.sum_over_ranks(
            sim, [sum(key[0] == ilvl for key in initial) for ilvl in (0, 1)]
        )
        self.assertTrue(np.all(nbr_faces > 50))
        for _ in range(steps):
            simulator.advance()
            self.assertEqual(self.core_field(simulator, self.planet), initial)
            self.assertLess(self.largest_divergence(simulator), 1e-12)
        whole = self.state(simulator)
        self.assertTrue(all(np.all(np.isfinite(values)) for values in whole))
        simulator.reset()
        absorbed = Run(self.output_dir(sim)).GetAbsorbedIons("protons")
        self.assertGreater(absorbed.particles[-1], 100)

        sim = self.deck(steps - restarted_at, restart_time=restart_time)
        simulator = Simulator(sim).run()
        again = self.state(simulator)
        simulator.reset()
        counters = Run(self.output_dir(sim)).GetAbsorbedIons("protons")
        self.assertEqual(len(whole), len(again))
        for expected, found in zip([*whole, *absorbed], [*again, *counters]):
            np.testing.assert_array_equal(found, expected[-len(found) :])


if __name__ == "__main__":
    unittest.main()
