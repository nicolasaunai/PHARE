#!/usr/bin/env python3
"""
The ions absorbed by a planet (ph.Planet).

The decks are ballistic: with B = 0, no resistivity and cold electrons (Te = 0) the current, the
pressure gradient and -Ve x B are 0, so E = 0 exactly and the ions move along straight lines.

An ion is absorbed at the end of the step that brings it into the set S of the cells whose centre
is in the planet. An ion outside of S at the start is thus absorbed within N steps if and only if
x0 + j v dt is in S for some j in 1..N. On one level the test replays this rule on the initial
macro-particles: what the planet absorbs is known one by one. On several levels it is known on
average, from the same rule applied to random ions of the same Maxwellian; the noise is that of the
number of coarse macro-particles absorbed (the ions split from the same one are not independent).
"""

import math
import os
import unittest

import numpy as np
from ddt import data, ddt

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator, startMPI
from tests.simulator import SimulatorTest

ph.NO_GUI()

refinement_ratio = 2
standard_deviations = 4


def uniform(value):
    return lambda *x: value + 0.0 * x[0]


def population(density=1.0, ppc=100, bulk=(2.0, 0.3, 0.0), thermal=1.0, mass=1):
    return {
        "mass": mass,
        "charge": 1,
        "density": density if callable(density) else uniform(density),
        **{f"vbulk{c}": uniform(v) for c, v in zip("xyz", bulk)},
        **{f"vth{c}": uniform(thermal) for c in "xyz"},
        "nbr_part_per_cell": ppc,
        "init": {"seed": int(os.environ.get("SEED", 1337))},
    }


def cells_in_planet(icell, ilvl, planet):
    """The rule, on the cells of the level ilvl of a mesh of size 1."""
    position = (np.asarray(icell) + 0.5) / refinement_ratio**ilvl
    return ((position - planet["center"]) ** 2).sum(axis=-1) <= planet["radius"] ** 2


class Ions:
    """Macro-particles of one level, moved as the pusher does without field: two half steps, each
    one leaves the position in a cell between 0 and 1."""

    def __init__(self, icell, delta, v, weight):
        self.icell, self.delta, self.v, self.weight = icell, delta, v, weight

    def push(self, dt_over_dx, cells):
        for _ in range(2):
            moved = self.delta + 0.5 * dt_over_dx * self.v[:, : len(cells)]
            crossed = np.floor(moved).astype(int)
            self.delta = moved - crossed
            self.icell = self.icell + crossed
        self.icell = np.mod(self.icell, cells)

    def split_off(self, chosen):
        """Removes the chosen ones, and gives them."""
        taken = Ions(*(a[chosen] for a in (self.icell, self.delta, self.v, self.weight)))
        self.__init__(*(a[~chosen] for a in (self.icell, self.delta, self.v, self.weight)))
        return taken

    def totals(self, mass):
        m = mass * self.weight
        return (
            len(m),
            m.sum(),
            (m[:, None] * self.v).sum(axis=0),
            0.5 * (m * (self.v**2).sum(axis=1)).sum(),
        )


def assert_totals(absorbed, expected, rtol, i=-1):
    particles, mass, momentum, energy = expected
    np.testing.assert_equal(absorbed.particles[i], particles)
    np.testing.assert_allclose(absorbed.mass[i], mass, rtol=rtol)
    # a component of the momentum may cancel
    np.testing.assert_allclose(
        absorbed.momentum[i], momentum, rtol=0, atol=rtol * np.abs(momentum).max()
    )
    np.testing.assert_allclose(absorbed.kinetic_energy[i], energy, rtol=rtol)


class PlanetTest(SimulatorTest):
    """Mesh size 1 on level 0, density 1."""

    disc = {"center": (15.2, 14.9), "radius": 5.3}
    ball = {"center": (8.1, 7.8, 8.3), "radius": 3.4}

    def tearDown(self):
        super().tearDown()
        ph.global_vars.sim = None

    def declare_deck(
        self,
        name,
        planet,
        populations=None,
        cells=(40, 30),
        steps=40,
        fields=None,
        electrons=None,
        load_balancer=None,
        dumped_times=None,
        external_field=None,
        **simulation,
    ):
        """external_field: a function that declares it."""
        ph.global_vars.sim = None
        sim = self.simulation(
            **{
                "cells": cells,
                "dl": (1.0,) * len(cells),
                "time_step": 0.1,
                "time_step_nbr": steps,
                "resistivity": 0.0,
                "hyper_resistivity": 0.0,
                "diag_options": {
                    "format": "phareh5",
                    "options": {
                        "dir": f"phare_outputs/planet/{name}",
                        "mode": "overwrite",
                    },
                },
                **simulation,
            }
        )
        if planet is not None:
            ph.Planet(**planet)
        if external_field is not None:
            external_field()
        fields = fields or {c: uniform(0.0) for c in ("bx", "by", "bz")}
        ph.MaxwellianFluidModel(**fields, **(populations or {"protons": population()}))
        ph.ElectronModel(closure="isothermal", **(electrons or {"Te": 0.0}))
        if load_balancer:
            ph.LoadBalancer(**load_balancer)
        if planet is not None:
            times = {} if dumped_times is None else {"write_timestamps": dumped_times}
            ph.InfoDiagnostics(quantity="absorbed_ions", **times)
        return sim

    @staticmethod
    def output_dir(sim):
        return sim.diag_options["options"]["dir"]

    # ------------------------------------------------------------------ live state

    @staticmethod
    def levels(simulator):
        wrangler = simulator.data_wrangler()
        return [
            wrangler.getPatchLevel(ilvl) for ilvl in range(wrangler.getNumberOfLevels())
        ]

    @staticmethod
    def patches_of(level, array, pop):
        """Empty on a rank without patch on the level, which has no entry for the population."""
        return level.getParticles(pop).get(pop, {}).get(array, [])

    @staticmethod
    def ions_of(level, array, pop, ndim):
        """The macro-particles of this rank on a level."""
        patches = [p.data for p in PlanetTest.patches_of(level, array, pop)]

        def joined(name, *shape):
            arrays = [np.array(getattr(p, name)).reshape(-1, *shape) for p in patches]
            return np.concatenate(arrays or [np.zeros((0, *shape))])

        return Ions(
            joined("iCell", ndim).astype(int),
            joined("delta", ndim),
            joined("v", 3),
            joined("weight"),
        )

    def assert_planet_is_empty(self, simulator, planet, pops=("protons",)):
        """Counted over the ranks: were one to fail alone, the other would wait for it forever."""
        ndim = len(planet["center"])
        inside = [
            cells_in_planet(self.ions_of(level, array, pop, ndim).icell, ilvl, planet).sum()
            for ilvl, level in enumerate(self.levels(simulator))
            for pop in pops
            for array in ("domain", "levelGhost")
        ]
        np.testing.assert_array_equal(
            self.sum_over_ranks(simulator.simulation, inside),
            0,
            f"per level, population, (domain, levelGhost) at t={simulator.currentTime()}",
        )

    def sum_over_ranks(self, sim, *values):
        """No mpi4py: through files."""
        path = f"{self.output_dir(sim)}/rank{{}}.npy"
        np.save(path.format(cpp.mpi_rank()), np.concatenate([np.ravel(v) for v in values]))
        cpp.mpi_barrier()
        total = sum(np.load(path.format(rank)) for rank in range(cpp.mpi_size()))
        cpp.mpi_barrier()
        return total

    def total_of(self, sim, totals):
        particles, mass, *momentum, energy = self.sum_over_ranks(sim, *totals)
        return int(particles), mass, np.array(momentum), energy

    def assert_no_density_deep_inside(self, run, time, planet, covered=None):
        """The density of a node is given by the ions of the 2^d cells around it, at order 1:
        exactly 0 if all are in the planet. covered: a box (lower, upper) of level 0 cells under a
        finer level, whose nodes hold the coarsened density."""
        checked = {}
        for ilvl, level in run.GetN(time, "protons").levels(time).items():
            checked[ilvl] = 0
            for patch in level.patches:
                (density,) = patch.patch_datas.values()
                nodes = np.stack(density.meshgrid(), axis=-1)
                index = np.rint(nodes * refinement_ratio**ilvl).astype(int)
                corners = np.stack(np.meshgrid(*[(-1, 0)] * index.shape[-1]), axis=-1)
                inside = np.all(
                    [
                        cells_in_planet(index + corner, ilvl, planet)
                        for corner in corners.reshape(-1, index.shape[-1])
                    ],
                    axis=0,
                )
                if covered is not None and ilvl == 0:
                    lower, upper = np.array(covered)
                    inside &= ~np.all((index >= lower) & (index <= upper + 1), axis=-1)
                checked[ilvl] += inside.sum()
                np.testing.assert_array_equal(np.asarray(density.dataset[:])[inside], 0.0)
        return checked


@ddt
class OneLevelReplayTest(PlanetTest):
    """Every absorbed macro-particle is known from the initial ones. On 2 ranks the patches are
    others, with the same result: all of them are found by the same replay."""

    @data(
        dict(planet=PlanetTest.disc),
        dict(planet={"center": (10.0, 10.0), "radius": 5.0}),  # cell centres on the surface
        dict(planet={"center": (5.1, 4.9), "radius": 2.7}),  # in one patch, thus on one rank
        dict(
            planet=PlanetTest.ball,
            cells=(16, 15, 17),
            ppc=20,
            steps=20,
        ),
    )
    def test_absorbs_the_ions_that_reach_it(self, case):
        planet, steps = case["planet"], case.get("steps", 40)
        cells = case.get("cells", (40, 30))
        ndim, ppc = len(cells), case.get("ppc", 50)
        masses = {"protons": 1, "alphas": 4}
        sim = self.declare_deck(
            f"replay_{ndim}d_{planet['radius']}",
            planet,
            populations={
                "protons": population(ppc=ppc),
                "alphas": population(0.2, ppc, (-1.0, 1.0, 0.5), 0.5, masses["alphas"]),
            },
            cells=cells,
            steps=steps,
            smallest_patch_size=6,
            largest_patch_size=10,
        )
        simulator = Simulator(sim)
        simulator.initialize()

        def live_ions():
            level = self.levels(simulator)[0]
            return {pop: self.ions_of(level, "domain", pop, ndim) for pop in masses}

        ions = live_ions()
        initial = {
            pop: self.total_of(sim, ions[pop].totals(m)) for pop, m in masses.items()
        }
        nbr_cells = np.prod(cells)
        nbr_in_planet = cells_in_planet(
            np.stack(np.meshgrid(*map(np.arange, cells), indexing="ij"), axis=-1), 0, planet
        ).sum()
        for pop in masses:  # all the cells but those of the planet were loaded
            self.assertEqual(initial[pop][0], ppc * (nbr_cells - nbr_in_planet))
        self.assert_planet_is_empty(simulator, planet, masses)

        absorbed = {
            pop: {"particles": 0, "mass": 0, "momentum": 0, "energy": 0} for pop in masses
        }
        for _ in range(steps):
            simulator.advance()
            self.assert_planet_is_empty(simulator, planet, masses)
            for pop, m in masses.items():
                ions[pop].push(0.1, cells)
                reached = ions[pop].split_off(cells_in_planet(ions[pop].icell, 0, planet))
                for key, value in zip(absorbed[pop], reached.totals(m)):
                    absorbed[pop][key] = absorbed[pop][key] + value
        final = {
            pop: self.total_of(sim, i.totals(masses[pop])) for pop, i in live_ions().items()
        }
        simulator.reset()

        run = Run(self.output_dir(sim))
        for pop in masses:
            counted = run.GetAbsorbedIons(pop)
            self.assertEqual(len(counted.times), steps + 1)
            self.assertEqual(counted.particles[0], 0)
            expected = self.total_of(sim, absorbed[pop].values())
            self.assertGreater(expected[0], 1000)
            assert_totals(counted, expected, rtol=1e-12)
            # the box is periodic: what is missing was absorbed
            budget = [before - after for before, after in zip(initial[pop], final[pop])]
            assert_totals(counted, budget, rtol=1e-11)


@ddt
class RefinedPlanetTest(PlanetTest):
    enclosing = ((5, 5), (25, 25))
    crossing = ((5, 15), (25, 25))  # the upper half of the planet, up to its y = 14.9
    cases = {
        "enclosing": dict(planet=PlanetTest.disc, cells=(40, 30), refined=enclosing, steps=40, ppc=50),
        "crossing": dict(planet=PlanetTest.disc, cells=(40, 30), refined=crossing, steps=40, ppc=50),
        "enclosing_3d": dict(
            planet=PlanetTest.ball,
            cells=(16, 15, 17),
            refined=((3, 3, 3), (12, 12, 13)),
            steps=16,
            ppc=10,
        ),
        "crossing_3d": dict(
            planet=PlanetTest.ball,
            cells=(16, 15, 17),
            refined=((3, 3, 8), (12, 12, 13)),
            steps=16,
            ppc=10,
        ),
    }

    def expected_mass(self, planet, cells, refined, steps, bulk=(2.0, 0.3, 0.0), thermal=1.0):
        """Mass absorbed at each coarse step by the rule on random ions: that of the fine cells,
        checked at the fine steps, in the refined box, that of the coarse ones elsewhere. As in the
        run, each cell starts with the same number of ions."""
        rng = np.random.default_rng(12)
        ndim, dt = len(cells), 0.1
        per_cell = {2: 400, 3: 60}[ndim]  # their noise is well below that of the run
        corners = np.stack(np.meshgrid(*map(np.arange, cells)), axis=-1).reshape(-1, ndim)
        position = np.repeat(corners, per_cell, axis=0) + rng.random(
            (len(corners) * per_cell, ndim)
        )
        velocity = np.array(bulk[:ndim]) + thermal * rng.standard_normal(position.shape)
        lower, upper = np.array(refined[0]), np.array(refined[1]) + 1

        def in_planet(x, on_coarse_step):
            is_refined = np.all((x >= lower) & (x < upper), axis=1)
            fine = cells_in_planet(np.floor(2 * x).astype(int), 1, planet)
            coarse = cells_in_planet(np.floor(x).astype(int), 0, planet)
            return np.where(is_refined, fine, coarse & on_coarse_step)

        absorbed = np.zeros(steps + 1)
        substeps = refinement_ratio**2
        for substep in range(steps * substeps + 1):
            step, is_last = divmod(substep, substeps)
            if substep > 0:
                position = np.mod(position + velocity * dt / substeps, cells)
            reached = in_planet(position, is_last == 0)
            absorbed[step + (is_last > 0)] += reached.sum()
            position, velocity = position[~reached], velocity[~reached]
        absorbed[0] = 0  # never loaded
        return absorbed.cumsum() / per_cell

    @data(*cases)
    def test_flux_on_a_refined_planet(self, name):
        planet, cells, refined, steps, ppc = self.cases[name].values()
        end = steps * 0.1
        sim = self.declare_deck(
            f"refined_{name}",
            planet,
            populations={"protons": population(ppc=ppc)},
            cells=cells,
            steps=steps,
            refinement_boxes={"L0": {"B0": refined}},
            smallest_patch_size=6,
            largest_patch_size=11,
        )
        ph.FluidDiagnostics(
            quantity="density", write_timestamps=[0, end], population_name="protons"
        )
        simulator = Simulator(sim)
        simulator.initialize()
        self.assertEqual(len(self.levels(simulator)), 2)
        self.assert_planet_is_empty(simulator, planet)
        for _ in range(steps):
            simulator.advance()
            self.assert_planet_is_empty(simulator, planet)
        simulator.reset()

        run = Run(self.output_dir(sim))
        for time in (0, end):
            checked = self.assert_no_density_deep_inside(run, time, planet, refined)
            self.assertGreater(checked[1], 0)
            self.assertEqual(checked[0] > 0, name.startswith("crossing"))

        # the fine ions were split from coarse ones already out of the planet: a layer of one cell
        # misses some of them at the start, and is renewed by the wind
        renewed = steps // 4

        def after_renewal(mass):
            return mass[-1] - mass[renewed]

        mass = after_renewal(run.GetAbsorbedIons("protons").mass)
        expected = after_renewal(self.expected_mass(planet, cells, refined, steps))
        noise = np.sqrt(expected / ppc)
        print(f"PLANET {name}: absorbed {mass:.3f} expected {expected:.3f} noise {noise:.3f}")
        self.assertLess(abs(mass - expected), standard_deviations * noise)


class PlanetInAMovingHierarchyTest(PlanetTest):
    """A magnetised and dense slab in the wind, refined by tagging: the fine patches move over the
    planet with it."""

    @staticmethod
    def slab(x, y):
        return np.exp(-(((x - 6.0) / 2.0) ** 2))

    @staticmethod
    def slab_density(x, y):
        return 0.2 + PlanetInAMovingHierarchyTest.slab(x, y)

    @staticmethod
    def slab_field(x, y):
        return 0.1 * PlanetInAMovingHierarchyTest.slab(x, y)

    @staticmethod
    def half_empty_density(x, y):
        return np.where(x < 20, 1.0, 0.0)

    @staticmethod
    def patches_on_this_rank(level):
        patches = PlanetTest.patches_of(level, "domain", "protons")
        return sorted(tuple(patch.lower) for patch in patches)

    def run_moving_deck(
        self, name, density, steps=30, wind=None, Bz=None, threshold=0.3, max_nbr_levels=2, **deck
    ):
        wind = wind or {"vbulkx": uniform(4.0), "vbulky": uniform(0.0)}
        sim = self.declare_deck(
            name,
            self.disc,
            populations={
                "protons": {**population(density, 50, thermal=0.1), **wind}
            },
            fields={"bx": uniform(0.0), "by": uniform(0.0), "bz": Bz or self.slab_field},
            electrons={"Te": 0.0, "hall_limiter": True},  # the wake is empty
            steps=steps,
            refinement="tagging",
            max_nbr_levels=max_nbr_levels,
            tagging={
                "method": "lohner-per-direction",
                "quantities": {"Bz": {"threshold": threshold, "ref_magnitude": 0.05}},
            },
            nesting_buffer=1,
            clustering="tile",
            tag_buffer="1",
            smallest_patch_size=10,
            largest_patch_size=10,
            **deck,
        )
        simulator = Simulator(sim)
        simulator.initialize()
        hierarchies = []
        for step in range(steps + 1):
            if step > 0:
                simulator.advance()
            self.assert_planet_is_empty(simulator, self.disc)
            hierarchies.append(
                [self.patches_on_this_rank(level) for level in self.levels(simulator)]
            )
        simulator.reset()
        return hierarchies, Run(self.output_dir(sim)).GetAbsorbedIons("protons").mass

    def test_the_planet_stays_empty_when_the_fine_level_moves(self):
        hierarchies, _ = self.run_moving_deck("moving", self.slab_density)
        fine = {str(levels[1:]) for levels in hierarchies}
        self.assertGreater(len(fine), 2)

    @staticmethod
    def converging_wind(x, y):
        """Steepens the wide slab it carries: its gradient of -0.6 brings the ions together at
        t = 1.6, around x = 9, next to the planet."""
        return 3.0 - 4.0 * np.sin(2 * np.pi * (x - 4.0) / 40)

    @staticmethod
    def wide_slab_field(x, y):
        return 0.1 * np.exp(-(((x - 4.0) / 6.0) ** 2))

    def test_ions_are_counted_once_when_the_first_fine_level_appears(self):
        """The solver of level 0 is not told of a regrid then: there was no level to replace. What
        is absorbed just after is compared with the same run without refinement. The wind along y
        feeds the planet all the time."""
        runs = {
            max_nbr_levels: self.run_moving_deck(
                f"appearing_{max_nbr_levels}",
                uniform(1.0),
                wind={"vbulkx": self.converging_wind, "vbulky": uniform(6.0)},
                Bz=self.wide_slab_field,
                threshold=0.8,
                max_nbr_levels=max_nbr_levels,
                steps=30,
            )
            for max_nbr_levels in (1, 2)
        }
        nbr_levels = [len(levels) for levels in runs[2][0]]
        appears = nbr_levels.index(2)
        self.assertGreater(appears, 1)
        # the level is created at the end of the step `appears`, used from the next one
        mass, expected = (
            absorbed[appears + 3] - absorbed[appears] for _, absorbed in (runs[2], runs[1])
        )
        noise = np.sqrt((mass + expected) / 50)
        missing = self.mass_missing_at_creation()
        print(
            f"PLANET appearing at {appears}: {mass:.3f} expected {expected:.3f} noise {noise:.3f}, "
            f"missing at most {missing}"
        )
        self.assertLess(mass - expected, standard_deviations * noise)
        self.assertLess(expected - mass, standard_deviations * noise + missing)

    def mass_missing_at_creation(self):
        """Not counted when a level is created over the whole side of the planet facing the wind
        along y, at density 1: the area where the coarse and the fine staircases differ. The fine
        cells in the coarse one only have no coarse ion to be split, and the ions split into the
        fine one are removed."""
        fine_cells = np.stack(np.meshgrid(np.arange(80), np.arange(60)), axis=-1)
        fine = cells_in_planet(fine_cells, 1, self.disc)
        coarse = cells_in_planet(fine_cells // refinement_ratio, 0, self.disc)
        facing = (fine_cells[..., 1] + 0.5) / refinement_ratio < self.disc["center"][1]
        return ((fine != coarse) & facing).sum() / refinement_ratio**2

    def test_the_planet_stays_empty_when_patches_change_owner(self):
        startMPI()
        if cpp.mpi_size() == 1:
            self.skipTest("needs two ranks to exchange patches")
        hierarchies, _ = self.run_moving_deck(
            "rebalanced",
            self.half_empty_density,
            load_balancer=dict(mode="nppc", tol=0.01, on_init=False, every=2),
        )
        self.assertGreater(len({str(levels[0]) for levels in hierarchies}), 1)


@ddt
class PlanetRestartTest(PlanetTest):
    def run_to(self, name, planet, steps, refined=RefinedPlanetTest.crossing, **deck):
        """The live ions of this rank and the counters at the end."""
        sim = self.declare_deck(
            name,
            planet,
            steps=steps,
            refinement_boxes={"L0": {"B0": refined}},
            smallest_patch_size=6,
            largest_patch_size=11,
            populations={"protons": population(ppc=20)},
            time_step=0.125,  # exact in binary: the times reached are the sums of the steps
            **deck,
        )
        simulator = Simulator(sim).run()
        ions = [
            self.ions_of(level, "domain", "protons", sim.ndim)
            for level in self.levels(simulator)
        ]
        simulator.reset()
        return ions, sim

    @data(
        dict(planet=PlanetTest.disc),
        dict(
            planet=PlanetTest.ball,
            cells=(16, 15, 17),
            refined=RefinedPlanetTest.cases["crossing_3d"]["refined"],
        ),
    )
    def test_restarted_run_ends_as_the_uninterrupted_one(self, case):
        steps, restarted_at = 20, 1.25
        # its own directory: other test files restart at the same times, maybe at the same moment
        options = {"mode": "overwrite", "dir": "phare_outputs/planet/restart_files"}
        whole, sim = self.run_to(
            "restart",
            steps=steps,
            restart_options={**options, "timestamps": [restarted_at]},
            **case,
        )
        whole_counters = Run(self.output_dir(sim)).GetAbsorbedIons("protons")
        again, sim = self.run_to(
            "restart",
            steps=steps - 10,
            restart_options={**options, "restart_time": restarted_at},
            **case,
        )
        counters = Run(self.output_dir(sim)).GetAbsorbedIons("protons")

        self.assertGreater(counters.particles[0], 0)
        self.assertEqual(counters.times[0], restarted_at)
        for restarted, uninterrupted in zip(counters, whole_counters):
            np.testing.assert_array_equal(restarted, uninterrupted[-len(restarted) :])
        self.assertEqual(len(whole), len(again))
        for expected, found in zip(whole, again):
            for name in ("icell", "delta", "v", "weight"):
                np.testing.assert_array_equal(getattr(found, name), getattr(expected, name))

    def test_planet_added_at_a_restart_absorbs_what_it_covers(self):
        options = {"mode": "overwrite", "dir": "phare_outputs/planet/added_files"}
        self.run_to(
            "added", None, 2, restart_options={**options, "timestamps": [0.25]}
        )
        ions, sim = self.run_to(
            "added", self.disc, 1, restart_options={**options, "restart_time": 0.25}
        )
        for ilvl, level_ions in enumerate(ions):
            self.assertEqual(cells_in_planet(level_ions.icell, ilvl, self.disc).sum(), 0)
        counters = Run(self.output_dir(sim)).GetAbsorbedIons("protons")
        self.assertEqual(counters.particles[0], 0)
        # those it covers, and those a wind of velocity 2 brings in one step
        covered = np.pi * self.disc["radius"] ** 2
        self.assertGreater(counters.mass[-1], 0.9 * covered)
        self.assertLess(counters.mass[-1], 1.2 * covered)


def ballistic_flux(radius, density, speed, thermal):
    """Ions absorbed per unit time by a ball in a drifting Maxwellian without field: density <|v|>
    pi radius^2, since the ball is convex and shows pi radius^2 to every direction. With
    s = speed / (sqrt(2) thermal), <|v|> = speed ((1 + 1/(2 s^2)) erf(s) + exp(-s^2) / (sqrt(pi) s)):
    twice the thermal speed over sqrt(pi / 2) without drift, `speed` for cold ions."""
    s = speed / (np.sqrt(2) * thermal)
    thermal_factor = (1 + 0.5 / s**2) * math.erf(s) + np.exp(-(s**2)) / (np.sqrt(np.pi) * s)
    return density * speed * thermal_factor * np.pi * radius**2


@ddt
class PlanetInAWindTest(PlanetTest):
    all_around = ("ylower", "yupper", "zlower", "zupper")

    def wind_deck(
        self, name, planet, B, speed, thermal, ppc, steps, cells=(60, 30), wind_sides=(), **deck
    ):
        wind = {
            "type": "super-magnetofast-hybrid-inflow",
            "B": B,
            "velocity": (speed, 0.0, 0.0),
            "populations": {"protons": {"density": 1.0, "vth": (thermal,) * 3}},
        }
        return self.declare_deck(
            name,
            planet,
            **{
                "populations": {"protons": population(1.0, ppc, (speed, 0.0, 0.0), thermal)},
                "cells": cells,
                "steps": steps,
                "smallest_patch_size": 10,
                "largest_patch_size": 20,
                "fields": {c: uniform(b) for c, b in zip(("bx", "by", "bz"), B)},
                "domain_boundaries": {
                    "xlower": wind,
                    "xupper": {"type": "open"},
                    **dict.fromkeys(wind_sides, wind),
                },
                **deck,
            },
        )

    @staticmethod
    def rates_through_faces(cells, case, thermal=0.3):
        """Mass that crosses pairs of faces per unit time, in and out: the wind through both x faces,
        thermal / sqrt(2 pi) each way through the others."""
        volume = np.prod(cells)
        yield 2 * case["speed"] * volume / cells[0]
        if case.get("wind_sides"):
            for across in cells[1:]:
                yield 4 * thermal / np.sqrt(2 * np.pi) * volume / across

    @data(
        dict(planet=PlanetTest.disc, speed=4.0, ppc=50, steps=70),
        # in 3D the faces, their edges and their corners all let ions in
        dict(
            planet=PlanetTest.ball,
            speed=4.0,
            ppc=20,
            steps=20,
            cells=(22, 15, 17),
            wind_sides=all_around,
            smallest_patch_size=6,
            largest_patch_size=11,
        ),
    )
    def test_budget_between_an_inflow_and_an_outflow_face(self, case):
        """The same wind with and without the planet: the faces bring in the same ions, and take out
        the same ones as long as no ion that met the planet had the time to reach a face. What is
        missing at the end was removed at the start or absorbed."""
        deck = dict(case)
        planet = deck.pop("planet")
        contents = {}
        for name, body in (("planet", planet), ("no_planet", None)):
            sim = self.wind_deck(f"faces_{name}", body, (0.0, 0.0, 0.0), thermal=0.3, **deck)
            simulator = Simulator(sim).initialize()

            def content():
                ions = self.ions_of(self.levels(simulator)[0], "domain", "protons", sim.ndim)
                return self.total_of(sim, ions.totals(1))

            before = content()
            simulator.run()
            contents[name] = (before, content())
            simulator.reset()
            if body is not None:
                absorbed = Run(self.output_dir(sim)).GetAbsorbedIons("protons")

        (start, end), (free_start, free_end) = contents["planet"], contents["no_planet"]
        # without planet the wind stays as it is: each ion that comes in or leaves counts for one at random
        crossed = sum(self.rates_through_faces(sim.cells, case)) * case["steps"] * 0.1
        noise = np.sqrt(crossed / case["ppc"])
        print(f"PLANET none: mass {free_start[1]:.1f} to {free_end[1]:.1f}, noise {noise:.1f}")
        self.assertLess(abs(free_end[1] - free_start[1]), standard_deviations * noise)

        never_loaded = [free - kept for free, kept in zip(free_start, start)]
        missing = [free - kept for free, kept in zip(free_end, end)]
        expected = [m - n for m, n in zip(missing, never_loaded)]
        self.assertGreater(expected[0], 5_000)
        assert_totals(absorbed, expected, rtol=1e-11)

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
            cells=(16, 15, 17),
            wind_sides=self.all_around,
            time_step=0.08,
            refinement_boxes={"L0": {"B0": RefinedPlanetTest.cases["enclosing_3d"]["refined"]}},
            smallest_patch_size=6,
            largest_patch_size=12,
        )
        Simulator(sim).run().reset()
        mass = Run(self.output_dir(sim)).GetAbsorbedIons("protons").mass
        renewed = steps // 5
        measured = (mass[-1] - mass[renewed]) / ((steps - renewed) * 0.08)
        noise = standard_deviations * np.sqrt(measured / ppc / ((steps - renewed) * 0.08))
        smallest, largest = (
            ballistic_flux(self.ball["radius"] + extra, 1.0, speed, thermal)
            for extra in (0.0, fine_mesh / 2)
        )
        print(f"PLANET flux {measured:.1f} between {smallest:.1f} and {largest:.1f}, noise {noise:.1f}")
        self.assertGreater(measured, smallest - noise)
        self.assertLess(measured, largest + noise)

    def test_void_in_the_wake(self):
        """A cold and fast wind, magnetised, with the Hall limiter: nothing behind the planet,
        nowhere a NaN."""
        ph.global_vars.sim = None
        end = 7.0
        sim = self.wind_deck(
            "wake",
            self.disc,
            (0.0, 0.0, 0.1),
            4.0,
            0.1,
            ppc=50,
            steps=70,
            electrons={"Te": 0.01, "hall_limiter": True},
        )
        ph.FluidDiagnostics(
            quantity="density", write_timestamps=[end], population_name="protons"
        )
        ph.FluidDiagnostics(quantity="bulkVelocity", write_timestamps=[end])
        for quantity in ("E", "B"):
            ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=[end])
        Simulator(sim).run().reset()

        run = Run(self.output_dir(sim))
        for hierarchy in (run.GetB(end), run.GetE(end), run.GetVi(end)):
            for patch in hierarchy.level(0, end).patches:
                for field in patch.patch_datas.values():
                    self.assertTrue(np.all(np.isfinite(field[patch.box])))
        behind = []
        for patch in run.GetN(end, "protons").level(0, end).patches:
            (density,) = patch.patch_datas.values()
            x, y = density.meshgrid()
            in_shadow = (x > 21.5) & (x < 26) & (np.abs(y - self.disc["center"][1]) < 2.5)
            values = np.asarray(density.dataset[:])
            self.assertTrue(np.all(np.isfinite(values)))
            behind.append(values[in_shadow])
        behind = np.concatenate(behind)
        self.assertGreater(behind.size, 10)
        self.assertLess(behind.max(), 0.02)


if __name__ == "__main__":
    unittest.main()
