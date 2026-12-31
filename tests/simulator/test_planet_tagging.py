#!/usr/bin/env python3
"""
Refinement by tagging around a planet with a core or a mantle: the refined levels cover it.

The rule is written here again, on the cells: those within MARGIN cells of one that holds a point of
the planet are all under the next level, up to the last one, at any time.
"""

import unittest

import numpy as np
from ddt import data, ddt

import pyphare.pharein as ph
from pyphare.simulator.simulator import Simulator
from tests.simulator import test_planet_interior as interior
from tests.simulator.test_planet import population, refinement_ratio, uniform

ph.NO_GUI()

MARGIN = 2


def cells_near_planet(shape, mesh_size, planet, margin):
    """Mask of the cells whose box, grown by margin cells, holds a point of the planet."""
    squared_distance = np.zeros(shape)
    for direction, center in enumerate(planet["center"]):
        cell = np.arange(shape[direction])
        nearest = np.clip(center, (cell - margin) * mesh_size, (cell + 1 + margin) * mesh_size)
        along = [1] * len(shape)
        along[direction] = -1
        squared_distance += ((nearest - center) ** 2).reshape(along)
    return squared_distance <= planet["radius"] ** 2


def mean_over_coarse_cells(values):
    """Each coarse cell holds 2 x 2 fine ones."""
    nx, ny = values.shape
    return values.reshape(nx // 2, 2, ny // 2, 2).mean(axis=(1, 3))


def lohner_on(component, threshold, magnitude, **others):
    quantity = {component: {"threshold": threshold, "ref_magnitude": magnitude}}
    return {"method": "lohner-per-direction", "quantities": quantity, **others}


class TaggedPlanetTest(interior.PlanetInAPlasmaBase):
    planet = {
        "center": (17.2, 9.9),
        "radius": 3.3,
        "core_radius": 1.8,
        "mantle_resistivity": 1.0,
    }

    def tagged_deck(self, name, planet=None, tagging=None, **deck):
        """A slab of Bz goes over the planet with the wind, and the tags follow it."""
        return self.wind_deck(
            name,
            planet,
            **{
                "cells": (40, 20),
                "populations": {"protons": population(0.5, 10, (6.0, 0.0, 0.0), 0.1)},
                "refinement": "tagging",
                "max_nbr_levels": 3,
                "tagging": {**lohner_on("Bz", 0.3, 0.05), **(tagging or {})},
                "largest_patch_size": 12,
                **deck,
            },
        )

    def level_values(self, simulator, component, ilvl):
        """This component of B on a level, over the ranks, and the mask of the points the level has.
        A point has the index of its cell; on a face, of the cell above."""
        shape = [refinement_ratio**ilvl * n + 1 for n in simulator.simulation.cells]
        values, copies = np.zeros(shape), np.zeros(shape)
        for level, nodes, B in self.domain_values(simulator, "EM_B", component):
            if level == ilvl:
                index = np.floor(np.array(nodes) * refinement_ratio**ilvl + 1e-9).astype(int)
                values[tuple(index)] = B
                copies[tuple(index)] = 1
        over_ranks = self.sum_over_ranks(simulator.simulation, np.stack([values, copies]))
        total, copies = over_ranks.reshape(2, *shape)
        return total / np.maximum(copies, 1), copies > 0

    def level_masks(self, simulator):
        """For each refined level, the cells of the coarser one that it covers: Bz is at the centre of
        the cells in 2D, on their faces along z in 3D, whose last one is the face of the domain."""
        nbr_levels = simulator.data_wrangler().getNumberOfLevels()
        every_other = (slice(None, -1, refinement_ratio),) * simulator.simulation.ndim
        return [
            self.level_values(simulator, "z", ilvl)[1][every_other]
            for ilvl in range(1, nbr_levels)
        ]

    def core_field(self, simulator):
        """B on the faces in the core, level by level."""
        fields = []
        for ilvl in range(simulator.data_wrangler().getNumberOfLevels()):
            for component in "xyz":
                B, exists = self.level_values(simulator, component, ilvl)
                centre = {"x": (0.0, 0.5), "y": (0.5, 0.0), "z": (0.5, 0.5)}[component]
                nodes = [
                    (np.arange(n) + shift) / refinement_ratio**ilvl
                    for n, shift in zip(B.shape, centre)
                ]
                faces = np.meshgrid(*nodes, indexing="ij")
                in_core = interior.is_face_in_core(component, faces, ilvl, self.planet)
                self.assertTrue(np.all(exists[in_core]))
                fields.append(B[in_core])
        return np.concatenate(fields)

    def assert_levels_cover(self, simulator, planet, nbr_levels=3, margin=MARGIN):
        masks = self.level_masks(simulator)
        when = f"at t={simulator.currentTime()}"
        self.assertEqual(len(masks), nbr_levels - 1, f"refined levels {when}")
        for coarser, refined in enumerate(masks):
            near = cells_near_planet(refined.shape, refinement_ratio**-coarser, planet, margin)
            missing = (near & ~refined).sum()
            self.assertEqual(missing, 0, f"cells of level {coarser} near the planet {when}")
        return masks


# no cell beyond the rectangle of the tags: neither buffer nor tile
TIGHT = {"tag_buffer": 0, "clustering": "berger"}


@ddt
class LevelsCoverThePlanetTest(TaggedPlanetTest):
    @data(
        {},
        {"regrid": "always"},
        TIGHT,
        {**TIGHT, "tagging": {"denoise": 9}},
        {**TIGHT, "nesting_buffer": 3},
    )
    def test_no_border_near_the_planet_and_the_core_never_changes(self, options):
        """While the slab goes over it. The core is that of every level, bit for bit."""
        steps = 10
        name = "_".join(options) or "default"
        sim = self.tagged_deck(f"round_{name}", steps=steps, fields=self.slab_fields(), **options)
        margin = max(MARGIN, options.get("nesting_buffer", 1))
        simulator = Simulator(sim).initialize()
        layouts = [self.assert_levels_cover(simulator, self.planet, margin=margin)]
        core = self.core_field(simulator)
        for _ in range(steps):
            simulator.advance()
            layouts.append(self.assert_levels_cover(simulator, self.planet, margin=margin))
            np.testing.assert_array_equal(self.core_field(simulator), core)
        simulator.reset()
        level_1 = [masks[0] for masks in layouts]
        self.assertFalse(level_1[0].all(), "level 1 has a border")
        if "tagging" not in options:  # with 'denoise' 9 the planet alone is refined
            self.assertGreater(len({mask.tobytes() for mask in level_1}), 1, "level 1 moves")

    @staticmethod
    def slab_fields():
        def curl_of_potential(x, y):
            return 0.02 * np.sin(2 * np.pi * x / 10) * np.sin(2 * np.pi * y / 20)

        return {
            "bx": lambda x, y: 0.2 + curl_of_potential(x, y + 0.5) - curl_of_potential(x, y - 0.5),
            "by": lambda x, y: curl_of_potential(x - 0.5, y) - curl_of_potential(x + 0.5, y),
            "bz": lambda x, y: 0.2 * np.exp(-(((x - 6.0) / 2.0) ** 2)),
        }

    def restartable_deck(self, name, planet, steps, **restart):
        files = {"mode": "overwrite", "dir": f"phare_outputs/planet_tagging/{name}_files"}
        return self.tagged_deck(
            name,
            planet,
            steps=steps,
            fields=self.slab_fields(),
            time_step=0.125,  # exact in binary: the times reached are the sums of the steps
            max_nbr_levels=2,
            restart_options={**files, **restart},
        )

    def test_after_a_restart(self):
        first = Simulator(self.restartable_deck("restart", self.planet, 2, timestamps=[0.25]))
        core = self.core_field(first.initialize())
        first.run().reset()
        sim = self.restartable_deck("restart", self.planet, 4, restart_time=0.25)
        restarted = Simulator(sim).initialize()
        for step in range(5):
            if step > 0:
                restarted.advance()
            self.assert_levels_cover(restarted, self.planet, nbr_levels=2)
            np.testing.assert_array_equal(self.core_field(restarted), core)
        restarted.reset()

    def test_a_planet_added_at_a_restart_is_covered_at_the_first_regrid(self):
        """SAMRAI offers one every 2 steps of level 0."""
        absorber = {name: self.planet[name] for name in ("center", "radius")}
        Simulator(self.restartable_deck("added", absorber, 2, timestamps=[0.25])).run().reset()
        sim = self.restartable_deck("added", self.planet, 4, restart_time=0.25)
        restarted = Simulator(sim).initialize()
        near = cells_near_planet(sim.cells, 1.0, self.planet, MARGIN)
        in_the_file = self.level_masks(restarted)
        self.assertFalse(any(refined[near].all() for refined in in_the_file))
        self.advance(restarted, 2)
        self.assert_levels_cover(restarted, self.planet, nbr_levels=2)
        restarted.reset()

    def test_in_3d(self):
        ball = {"center": (10.2, 9.9, 10.1), "radius": 4.3, "mantle_resistivity": 1.0}
        sim = self.declare_deck(
            "round_3d",
            ball,
            populations={"protons": population(1.0, 2)},
            cells=(20, 20, 20),
            steps=1,
            electrons={"Te": 0.0, "hall_limiter": True},
            refinement="tagging",
            max_nbr_levels=2,
            smallest_patch_size=6,
            largest_patch_size=12,
        )
        simulator = Simulator(sim).initialize()
        self.assert_levels_cover(simulator, ball, nbr_levels=2)
        simulator.reset()


class SurfaceTest(TaggedPlanetTest):
    def test_ions_next_to_the_mantle_feel_no_friction(self):
        """As its namesake on one level: ions at rest, a field too weak to push them. A band of Bx
        asks for a level whose border would cross the planet at y = 10 or so. A new level starts from
        the electric field of the coarser one, and holds its eta_m J for a part of its first step: one
        whole step of friction is allowed. A border across the mantle gives that of the 40 steps."""
        amplitude, wavenumber, width = 1e-6, 2 * np.pi / 10, 1.5
        steps, fine_step = 10, 0.1 / refinement_ratio**2

        def band(x, y):
            return amplitude * np.exp(-(((y - 14.0) / width) ** 2))

        largest_J = amplitude * (wavenumber + np.sqrt(2 / np.e) / width)
        sim = self.tagged_deck(
            "friction",
            steps=steps,
            populations={"protons": population(1.0, 20, (0.0, 0.0, 0.0), 0.0)},
            fields={
                "bx": band,
                "by": uniform(0.0),
                "bz": lambda x, y: amplitude * np.sin(wavenumber * x),
            },
            electrons={"Te": 0.0, "hall_limiter": True},
            hyper_resistivity=0.0,
            max_nbr_levels=2,
            tagging=lohner_on("Bx", 0.3, 0.5 * amplitude),
        )
        simulator = Simulator(sim).run()
        (refined,) = self.level_masks(simulator)
        largest = 0.0
        for ilvl, level in enumerate(self.levels(simulator)):
            ions = self.ions_of(level, "domain", "protons", 2)
            speeds = np.abs(ions.v).max(axis=1)
            if ilvl == 0:
                under_the_fine_level = refined[tuple(ions.icell.T)]
                speeds = speeds[~under_the_fine_level]
            largest = np.maximum(largest, np.max(speeds, initial=0.0))  # keeps a NaN
        simulator.reset()
        self.assertFalse(refined.all())
        self.assertLess(largest, self.planet["mantle_resistivity"] * largest_J * fine_step)

    centred_planet = {**TaggedPlanetTest.planet, "center": (15.2, 14.9)}

    def diffusing_field(self, name, steps, **refinement):
        """Bz of the two levels at every step. No ion: the field only diffuses."""
        sim = self.wind_deck(
            name,
            self.centred_planet,
            cells=(30, 30),
            populations=self.vacuum,
            fields=interior.out_of_plane_field(
                lambda x, y: 1e-6 * np.sin(2 * np.pi * x / 15) * np.cos(2 * np.pi * y / 15)
            ),
            electrons={"Te": 0.0, "hall_limiter": True},
            resistivity=4.0,
            hyper_resistivity=0.0,
            time_step=0.95 / (4.0 * interior.S),
            steps=steps,
            **refinement,
        )
        simulator = Simulator(sim).initialize()
        history = []
        for _ in range(steps):
            simulator.advance()
            fields = [self.level_values(simulator, "z", ilvl) for ilvl in (0, 1)]
            history.append([(Bz[:-1, :-1], exists[:-1, :-1]) for Bz, exists in fields])
        simulator.reset()
        return history

    def test_the_field_at_the_surface_is_that_of_a_fine_mesh_everywhere(self):
        """dBz/dt = div(eta grad Bz): the difference of two solutions is the largest on the border of
        the region where both hold, or at the start (maximum principle). The region is the refined
        level, that the threshold leaves with the planet alone, the start is the same."""
        steps = 100
        tagged = self.diffusing_field(
            "diffusion_tagged",
            steps,
            refinement="tagging",
            max_nbr_levels=2,
            tagging=lohner_on("Bz", 10.0, 1e-6),
        )
        large_box = {"L0": {"B0": ((1, 1), (28, 28))}}
        fine = self.diffusing_field("diffusion_fine", steps, refinement_boxes=large_box)
        on_the_border, inside = 0.0, 0.0
        for (tagged_level_0, tagged_level_1), (_, fine_level_1) in zip(tagged, fine):
            (coarse_Bz, _), (fine_Bz, is_refined), (reference_Bz, _) = (
                tagged_level_0,
                tagged_level_1,
                fine_level_1,
            )
            is_covered = is_refined[::2, ::2]
            next_to_covered = np.any(
                [np.roll(is_covered, shift, axis) for shift in (-1, 1) for axis in (0, 1)], axis=0
            )
            error = np.abs(coarse_Bz - mean_over_coarse_cells(reference_Bz))
            on_the_border = np.maximum(on_the_border, error[next_to_covered & ~is_covered].max())
            near = cells_near_planet(is_refined.shape, 0.5, self.centred_planet, MARGIN)
            inside = np.maximum(inside, np.abs(fine_Bz - reference_Bz)[near].max())
        self.assertLess(inside, on_the_border)


if __name__ == "__main__":
    unittest.main()
