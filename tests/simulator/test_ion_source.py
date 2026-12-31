#!/usr/bin/env python3
"""
The ions that the "source" of a population creates: dn/dt + div(n u) = S(x).

Each step ends with the births of S dt per unit volume, at random places in the cells. The number of
births of a cell is S dt / w on average, w the weight of a macro-particle; it is chosen whole where
the noise of this number would hide what is tested (its law is tested in test_updater_births.cpp).
"""

import unittest

import numpy as np

import pyphare.pharein as ph
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator
from tests.simulator import test_planet as planets

ph.NO_GUI()

uniform = planets.uniform


def born_population(source, mass=1, density=0.0, **moments):
    return {
        **planets.population(density, ppc=20, mass=mass, **moments),
        "source": source,
    }


class IonSourceTest(planets.PlanetTest):
    def declare_source_deck(self, name, populations, planet=None, **deck):
        sim = self.declare_deck(
            f"source_{name}", planet, populations=populations, **deck
        )
        if sim.model.has_ion_source():
            ph.InfoDiagnostics(quantity="created_ions")
        return sim

    def created(self, sim, pop):
        return Run(self.output_dir(sim)).GetCreatedIons(pop)

    def assert_same_state(self, expected, found):
        self.assertEqual(len(expected), len(found))
        for expected_values, found_values in zip(expected, found):
            np.testing.assert_array_equal(found_values, expected_values)

    def state(self, simulator, pops):
        """What this rank holds: the ions, the total density and the fields of each level."""
        ndim = simulator.simulation.ndim
        ions = [
            getattr(self.ions_of(level, "domain", pop, ndim), name)
            for level in self.levels(simulator)
            for pop in pops
            for name in ("icell", "delta", "v", "weight")
        ]
        fields = [
            np.array(patch.data)
            for level in self.levels(simulator)
            for patches in (
                level.getDensity(),
                *(getattr(level, f"get{field}{c}")() for field in "EB" for c in "xyz"),
            )
            for patch in patches
        ]
        return ions + fields


class IonsFlyingAcrossARefinedLevelTest(IonSourceTest):
    """1D, no field. All ions are born at the velocity V along x, everywhere, and leave through the
    open faces. Without E they fly at V: at the end of a step, the last ions born at each place
    have not moved and those before them have moved by V dt, so once the first ions have left

        n(x) = S (x / V + dt / 2),        dt the time step of the level.

    The ions that a refined level (dt / 4) gets from the coarse one follow n = S x / V at its
    border, on average over its sub-steps: its line is 3/8 S dt below that of the coarse level.

    Past the refined level, the coarse ions come from it: they are redrawn from the fine ones near
    its border. k coarse steps after their last redraw, k births have been added to them,

        n(x) = S ((x - k V dt) / V + dt / 8) + k S dt = S (x / V + dt / 8),

    the line of the refined level goes on."""

    length, time_step = 40, 0.1
    V = 5.0  # half a coarse cell per step
    births_per_step = 40  # in a coarse cell; a fine one has a quarter at each sub-step
    weight = 1 / 128  # exact in binary, as V: the totals of many ions have no round-off
    refined = (14, 25)
    S = births_per_step * weight / time_step

    def nodes_and_density(self, simulator, ilvl):
        for patch in self.levels(simulator)[ilvl].getPopDensities().get("ions", []):
            ghosts = patch.nGhosts
            density = np.array(patch.data)[ghosts:-ghosts]
            first_node = int(patch.lower[0])
            nodes = np.arange(first_node, first_node + len(density))
            yield nodes / planets.refinement_ratio**ilvl, density

    def offset_from_line(self, simulator, ilvl, lower, upper):
        """(n / S - x / V) / dt on average over the nodes from lower to upper."""
        total = np.zeros(2)
        for x, density in self.nodes_and_density(simulator, ilvl):
            inside = (x >= lower) & (x <= upper)
            offset = (density[inside] / self.S - x[inside] / self.V) / self.time_step
            total += offset.sum(), inside.sum()
        offset, nbr_nodes = self.sum_over_ranks(simulator.simulation, total)
        return offset / nbr_nodes

    def noise(self, ilvl, lower, upper, nbr_times):
        """Of this average, one standard deviation. The number of births is fixed: only those of
        the cells that the ends of the region cut are in it or out of it at random, 1/6 per ion on
        average over the steps since their birth, at each of the two ends. They cut a cell for two
        steps: half of the times are independent. An ion counts in ions of level 0 per node."""
        nbr_ages = upper / (self.V * self.time_step)
        variance = nbr_ages * self.births_per_step / 3
        nbr_cells = upper - lower
        return np.sqrt(variance / (nbr_times / 2)) / (nbr_cells * self.births_per_step)

    def test_density_is_a_line_on_each_level(self):
        crossing_steps = round(self.length / (self.V * self.time_step))
        nbr_times = 160
        steps = crossing_steps + nbr_times
        sim = self.declare_source_deck(
            "line",
            {
                "ions": born_population(
                    {
                        "rate": self.S,
                        "vth": 0.0,
                        "weight": self.weight,
                        "velocity": (self.V, 0.0, 0.0),
                    }
                )
            },
            cells=(self.length,),
            steps=steps,
            time_step=self.time_step,
            refinement_boxes={"L0": {"B0": [(self.refined[0],), (self.refined[1],)]}},
            domain_boundaries={"xlower": {"type": "open"}, "xupper": {"type": "open"}},
        )
        simulator = Simulator(sim).initialize()
        for _ in range(crossing_steps):
            simulator.advance()

        # level, region, offset. Two cells away from the faces and the borders
        regions = [
            (0, (2, self.refined[0] - 2), 1 / 2),
            (1, (self.refined[0] + 2, self.refined[1] - 1), 1 / 8),
            (0, (self.refined[1] + 3, self.length - 2), 1 / 8),
        ]
        offsets = []
        for _ in range(nbr_times):
            simulator.advance()
            offsets.append(
                [
                    self.offset_from_line(simulator, ilvl, *ends)
                    for ilvl, ends, _ in regions
                ]
            )
        simulator.reset()

        for (ilvl, ends, expected), offset in zip(regions, np.mean(offsets, axis=0)):
            noise = self.noise(ilvl, *ends, nbr_times)
            print(
                f"SOURCE line L{ilvl} {ends}: {offset:.4f} dt expected {expected} noise {noise:.4f}"
            )
            self.assertLess(abs(offset - expected), planets.standard_deviations * noise)
            self.assertLess(planets.standard_deviations * noise, 1 / 8)

        # each place is counted on one level
        created = self.created(sim, "ions")
        mass = self.S * self.length * self.time_step * steps
        np.testing.assert_allclose(created.mass[-1], mass, rtol=1e-12)
        np.testing.assert_allclose(
            created.momentum[-1], [mass * self.V, 0, 0], rtol=1e-12
        )


class BirthsAtOpenFacesAndInMovingLevelsTest(IonSourceTest):
    def test_the_nodes_of_open_faces_have_the_density_of_the_others(self):
        """1D, no field: nothing moves, n = S t everywhere. An open face doubles what the ions of its
        only cell give to its node: the ions must be born before that, or half of the births of the
        step would be missing from that node. One step only: at the next one the older ions are
        deposited again, which would hide the error."""
        nbr_births, time_step = 2000, 0.1
        weight = 1 / 128
        sim = self.declare_source_deck(
            "open_faces",
            {
                "ions": born_population(
                    {
                        "rate": nbr_births * weight / time_step,
                        "vth": 0.0,
                        "weight": weight,
                    }
                )
            },
            cells=(40,),
            steps=1,
            time_step=time_step,
            refinement_boxes={"L0": {"B0": [(0,), (11,)]}},  # against the lower face
            domain_boundaries={"xlower": {"type": "open"}, "xupper": {"type": "open"}},
        )
        simulator = Simulator(sim).run()
        # a face node: 2 w times the sum of (1 - distance), uniform in [0, 1]
        noise = 1 / np.sqrt(3 * nbr_births)
        nbr_face_nodes = 0
        for ilvl, level in enumerate(self.levels(simulator)):
            faces = (0, 40 * planets.refinement_ratio**ilvl)
            for patch in level.getPopDensities().get("ions", []):
                density = np.array(patch.data)[patch.nGhosts : -patch.nGhosts]
                nodes = int(patch.lower[0]) + np.arange(len(density))
                at_faces = density[np.isin(nodes, faces)] / (nbr_births * weight)
                nbr_face_nodes += len(at_faces)
                self.assertTrue(
                    np.all(np.abs(at_faces - 1) < planets.standard_deviations * noise),
                    f"n / (S t) = {at_faces} on the faces of level {ilvl}, noise {noise}",
                )
        (nbr_face_nodes,) = self.sum_over_ranks(sim, [nbr_face_nodes])
        self.assertEqual(nbr_face_nodes, 3)  # both on level 0, one on level 1
        simulator.reset()

    def test_each_place_is_counted_once_when_the_levels_move(self):
        """Refined by tagging: a level goes away and comes back. The number of births is whole on
        each level (8 per step in a coarse cell, 2 per sub-step in a fine one): the mass created is
        that of the rate at each time, to round-off."""
        slab = planets.PlanetInAMovingHierarchyTest
        cells, time_step, mass = (40, 30), 0.1, 4
        weight = 2.0**-20  # so light that the new ions do not disturb the plasma
        rate = 8 * weight / time_step
        sim = self.declare_source_deck(
            "moving",
            {
                "protons": {
                    **planets.population(slab.slab_density, 30, thermal=0.1),
                    "vbulkx": uniform(4.0),
                    "vbulky": uniform(0.0),
                },
                "born": born_population(
                    {"rate": rate, "vth": 0.1, "weight": weight}, mass=mass
                ),
            },
            cells=cells,
            steps=10,
            time_step=time_step,
            fields={"bx": uniform(0.0), "by": uniform(0.0), "bz": slab.slab_field},
            electrons={"Te": 0.0, "hall_limiter": True},
            refinement="tagging",
            max_nbr_levels=2,
            tagging={
                "method": "lohner-per-direction",
                "quantities": {"Bz": {"threshold": 0.3, "ref_magnitude": 0.05}},
            },
            nesting_buffer=1,
            clustering="tile",
            tag_buffer="1",
            smallest_patch_size=10,
            largest_patch_size=10,
            regrid="always",
        )
        simulator = Simulator(sim).initialize()
        nbr_levels = []
        for _ in range(10):
            simulator.advance()
            nbr_levels.append(len(self.levels(simulator)))
        simulator.reset()

        disappeared_at = nbr_levels.index(1)
        self.assertIn(2, nbr_levels[:disappeared_at])
        self.assertIn(2, nbr_levels[disappeared_at:])
        created = self.created(sim, "born")
        np.testing.assert_allclose(
            created.mass, mass * rate * np.prod(cells) * created.times, rtol=1e-12
        )


def picked_up(S, mass, V, end, steps=2000):
    """The velocities (vx + i vy) of a wind of density 1 and of the ions born at rest in it at the
    rate S, B = 1 along z. All is uniform: E = -ue x B, ue = (u + G) / (1 + S t), with G the flux
    of the new ions, du/dt = -i (u - ue), and dG/dt = -i (G - S t ue) / m: a birth at rest adds
    nothing to G. So u + m G stays at V, and one equation is left (Runge-Kutta 4)."""

    def acceleration(t, u):
        G = (V - u) / mass
        return -1j * (u - (u + G) / (1 + S * t))

    dt, u = end / steps, complex(V)
    for t in np.arange(steps) * dt:
        k1 = acceleration(t, u)
        k2 = acceleration(t + dt / 2, u + dt / 2 * k1)
        k3 = acceleration(t + dt / 2, u + dt / 2 * k2)
        k4 = acceleration(t + dt, u + dt * k3)
        u += dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return u, (V - u) / mass / (S * end)


class PickUpTest(IonSourceTest):
    """1D, periodic, one level. Ions born at rest in a wind across B are accelerated by its electric
    field and slow it down. The electric field of time n is made by the moments of time n: it must
    push the ions that made it, and only them, for the forces on all the ions to add up to 0."""

    S, V, end = 0.01, 1.0, 20.0
    weight = S * 0.01  # a new ion per cell every 0.01: a whole number at each step

    def run_pick_up(self, mass, time_step):
        sim = self.declare_deck(
            f"source_pick_up_{mass}_{time_step}",
            planet=None,
            populations={
                "wind": planets.population(1.0, 1000, (self.V, 0.0, 0.0), 0.1),
                "born": born_population(
                    {
                        "rate": self.S,
                        "vth": 0.0,
                        "weight": self.weight,
                    },
                    mass=mass,
                ),
            },
            cells=(20,),
            dl=(0.5,),
            time_step=time_step,
            steps=round(self.end / time_step),
            fields={"bx": uniform(0.0), "by": uniform(0.0), "bz": uniform(1.0)},
            electrons={"Te": 0.05},
        )
        simulator = Simulator(sim).initialize()

        def flux_and_density(pop):
            """Per unit length of the box, over the ranks."""
            (level,) = self.levels(simulator)
            ions = self.ions_of(level, "domain", pop, 1)
            flux = (
                ions.weight @ (ions.v[:, 0] + 1j * ions.v[:, 1]) if len(ions.v) else 0j
            )
            total = self.sum_over_ranks(sim, [flux.real, flux.imag, ions.weight.sum()])
            return complex(*total[:2]) / sim.cells[0], total[2] / sim.cells[0]

        start, _ = flux_and_density("wind")
        simulator.run()
        (wind, wind_density), (born, born_density) = map(
            flux_and_density, ("wind", "born")
        )
        simulator.reset()
        np.testing.assert_allclose(born_density, self.S * self.end, rtol=1e-9)
        momentum_change = abs(wind + mass * born - start)
        return wind / wind_density, born / born_density, momentum_change

    def changes_of_momentum(self, mass):
        """With a time step of 0.02 and 0.01. The velocities are checked on the way: the mean of the
        wind at the start is off by 0.1 / sqrt(2 10^4 ions) = 7e-4 (4 standard deviations: 3e-3), and
        the births put at the end of the steps are late by dt / 2 (under 1e-3)."""
        wind_expected, born_expected = picked_up(self.S, mass, self.V, self.end)
        for time_step in (0.02, 0.01):
            wind, born, change = self.run_pick_up(mass, time_step)
            print(
                f"SOURCE pick-up m {mass} dt {time_step}: wind {wind:.4f} expected"
                f" {wind_expected:.4f}, born {born:.4f} expected {born_expected:.4f},"
                f" momentum change {change:.1e}"
            )
            self.assertLess(abs(wind - wind_expected), 5e-3)
            self.assertLess(abs(born - born_expected), 5e-3)
            yield change

    def test_momentum_is_constant_when_all_ions_have_the_same_mass(self):
        """To round-off for a uniform plasma. The noise of the particles is left: 4e-6 at most with
        100 per cell and 4e-7 with 1000, on 3 seeds, whatever the time step. Births before the pushes
        would give 1.8e-3."""
        for change in self.changes_of_momentum(mass=1):
            self.assertLess(change, 1e-5)

    def test_momentum_is_constant_to_second_order_with_heavier_ions(self):
        """2.9e-5 and 7.2e-6 for a uniform plasma. Births before the pushes would give 1.5e-3 and
        half of it."""
        change, with_half_the_step = self.changes_of_momentum(mass=4)
        self.assertLess(change, 1e-4)
        self.assertLess(3 * with_half_the_step, change)


class DepositTest(IonSourceTest):
    def test_moments_are_those_of_all_the_ions(self):
        """2D, periodic, order 1, several patches: births in the cells at their borders, shared
        nodes. The density and the flux that Ohm's law reads after a step are the sums over all the
        ions of all the patches, computed again here."""
        cells = (20, 10)
        sim = self.declare_source_deck(
            "deposit",
            {
                "protons": planets.population(),
                "born": born_population(
                    {
                        "rate": lambda x, y: 0.1 * (1 + np.sin(2 * np.pi * x / 20)),
                        "vth": 0.5,
                        "weight": 0.002,
                        "velocity": (1.0, -2.0, 0.5),
                    }
                ),
            },
            cells=cells,
            steps=3,
            smallest_patch_size=10,
            largest_patch_size=10,
        )
        simulator = Simulator(sim).run()
        (level,) = self.levels(simulator)

        def deposit(ions, carried):
            """weight * carried, on the nodes of the periodic box."""
            on_nodes = np.zeros(cells)
            for corner in np.ndindex(2, 2):
                shape = np.prod(np.where(corner, ions.delta, 1 - ions.delta), axis=1)
                nodes = np.mod(ions.icell + corner, cells)
                np.add.at(on_nodes, tuple(nodes.T), ions.weight * carried * shape)
            return self.sum_over_ranks(sim, on_nodes).reshape(cells)

        nbr_compared = 0
        for pop in ("protons", "born"):
            ions = self.ions_of(level, "domain", pop, 2)
            fluxes = level.getPopFluxes().get(pop, {})
            in_memory = [level.getPopDensities().get(pop, [])]
            in_memory += [fluxes.get(f"{pop}_flux_{c}", []) for c in "xyz"]
            for patches, carried in zip(in_memory, [np.ones(len(ions.v)), *ions.v.T]):
                expected = deposit(ions, carried)
                self.assertGreater(np.abs(expected).max(), 0.01)
                for patch in patches:
                    ghosts = patch.nGhosts
                    lower, upper = np.array(patch.lower), np.array(patch.upper)
                    nodes = np.ix_(
                        *(
                            np.arange(a, b + 2, dtype=int) % n
                            for a, b, n in zip(lower, upper, cells)
                        )
                    )
                    values = np.array(patch.data).reshape(
                        upper - lower + 2 + 2 * ghosts
                    )
                    np.testing.assert_allclose(
                        values[ghosts:-ghosts, ghosts:-ghosts],
                        expected[nodes],
                        atol=1e-12,
                    )
                    nbr_compared += 1
        (nbr_compared,) = self.sum_over_ranks(sim, [nbr_compared])
        self.assertEqual(nbr_compared, 2 * 4 * 2)  # populations, moments, patches
        simulator.reset()


class BesideAPlanetTest(IonSourceTest):
    planet = planets.PlanetTest.disc
    time_step = 0.0625  # exact in binary: the times reached are the sums of the steps

    @staticmethod
    def exosphere(x, y):
        """Around the planet, and in it: no ion is born there."""
        center, radius = (
            BesideAPlanetTest.planet["center"],
            BesideAPlanetTest.planet["radius"],
        )
        distance = np.hypot(x - center[0], y - center[1])
        return 0.5 * np.exp(-(distance - radius) / 3)

    def populations(self, **replaced):
        source = {"rate": self.exosphere, "vth": 0.3, "weight": 0.03, **replaced}
        return {
            "protons": planets.population(ppc=20),
            "sodium": born_population(source, mass=23),
        }

    def test_what_is_created_is_absorbed_or_still_there(self):
        """One level, periodic: exact."""
        sim = self.declare_source_deck(
            "budget", self.populations(), self.planet, steps=30
        )
        simulator = Simulator(sim).initialize()
        for _ in range(30):
            simulator.advance()
            self.assert_planet_is_empty(simulator, self.planet, ("protons", "sodium"))
        ions = self.ions_of(self.levels(simulator)[0], "domain", "sodium", 2)
        content = self.total_of(sim, ions.totals(23))
        simulator.reset()

        created = self.created(sim, "sodium")
        absorbed = Run(self.output_dir(sim)).GetAbsorbedIons("sodium")
        self.assertGreater(absorbed.particles[-1], 100)
        # E changes the momentum and the energy
        self.assertEqual(created.particles[-1] - absorbed.particles[-1], content[0])
        np.testing.assert_allclose(
            created.mass[-1] - absorbed.mass[-1], content[1], rtol=1e-11
        )
        self.assertEqual(self.created(sim, "protons").particles[-1], 0)

    def magnetised_deck(self, name, populations, steps, **deck):
        """Two levels, the border of the finer one crosses the planet and the source."""
        return self.declare_source_deck(
            name,
            populations,
            self.planet,
            steps=steps,
            time_step=self.time_step,
            refinement_boxes={"L0": {"B0": planets.RefinedPlanetTest.crossing}},
            smallest_patch_size=6,
            largest_patch_size=11,
            fields={"bx": uniform(0.0), "by": uniform(0.0), "bz": uniform(0.3)},
            electrons={"Te": 0.1, "hall_limiter": True},
            **deck,
        )

    def run_magnetised(self, *args, **deck):
        sim = self.magnetised_deck(*args, **deck)
        simulator = Simulator(sim).run()
        state = self.state(simulator, ("protons", "sodium"))
        simulator.reset()
        return state, sim

    def test_restarted_run_ends_as_the_uninterrupted_one(self):
        steps, restarted_after = 16, 8
        restarted_at = restarted_after * self.time_step
        options = {
            "mode": "overwrite",
            "dir": "phare_outputs/planet/source_restart_files",
        }
        whole, sim = self.run_magnetised(
            "restart",
            self.populations(),
            steps,
            restart_options={**options, "timestamps": [restarted_at]},
        )
        whole_created = self.created(sim, "sodium")
        again, sim = self.run_magnetised(
            "restart",
            self.populations(),
            steps - restarted_after,
            restart_options={**options, "restart_time": restarted_at},
        )
        created = self.created(sim, "sodium")

        self.assert_same_state(whole, again)
        self.assertEqual(created.times[0], restarted_at)
        self.assertGreater(created.particles[0], 100)
        for restarted, uninterrupted in zip(created, whole_created):
            np.testing.assert_array_equal(restarted, uninterrupted[-len(restarted) :])

    def test_a_rate_of_0_changes_nothing(self):
        """Compared with the same populations without source: a second population alone changes the
        round-off."""
        with_source, sim = self.run_magnetised("rate_0", self.populations(rate=0.0), 8)
        self.assertEqual(self.created(sim, "sodium").particles[-1], 0)

        populations = self.populations()
        del populations["sodium"]["source"]
        without_source, _ = self.run_magnetised("rate_0", populations, 8)
        self.assert_same_state(with_source, without_source)


if __name__ == "__main__":
    unittest.main()
