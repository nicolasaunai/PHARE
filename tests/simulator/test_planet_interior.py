#!/usr/bin/env python3
"""
The electric field in a planet with an interior: ph.Planet(core_radius=, mantle_resistivity=).

    mantle   E = eta_m J + pressure term        core   E = 0

Without ions the field only diffuses: dB/dt = -curl(eta J). The Hall term is quadratic in B, so a
field of 1e-6 has none, and the references are those of a cylinder in a much more resistive medium.
The mesh size is 1 on level 0, the boxes are periodic: the mean field stays the same.
"""

import unittest
from collections.abc import Callable
from dataclasses import astuple, dataclass
from functools import partial
from itertools import product

import numpy as np
from ddt import data, ddt

import pyphare.pharein as ph
from pyphare.pharesee.hierarchy import hierarchy_from
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator
from tests.simulator.test_planet import (
    PlanetTest,
    population,
    refinement_ratio,
    uniform,
)

ph.NO_GUI()



def largest_curl_curl(ndim):
    """Sum of 4/dx^2 on level 0, S: eta S dt < 2 for a stable run."""
    return 4.0 * ndim


S = largest_curl_curl(ndim=2)


def distance_to(center, nodes):
    return np.sqrt(sum((x - c) ** 2 for x, c in zip(nodes, center)))


def noise(amplitude):
    """A value at random in each cell."""
    return lambda x, y: amplitude * np.sin(43758.5453 * (np.sin(12.9898 * x + 78.233 * y)))


def in_plane_field(Az):
    """The discrete curl of Az: div B is 0 on the mesh of level 0."""
    return {
        "bx": lambda x, y: Az(x, y + 0.5) - Az(x, y - 0.5),
        "by": lambda x, y: Az(x - 0.5, y) - Az(x + 0.5, y),
        "bz": uniform(0.0),
    }


def field_of_potential(A):
    """The same in 3D, A(x, y, z) giving the three components."""

    def difference(component, direction, *at):
        half_cell = 0.5 * np.eye(3)[direction]
        ahead, behind = (A(*(x + side * h for x, h in zip(at, half_cell))) for side in (1, -1))
        return ahead[component] - behind[component]

    def curl(component):
        following, last = (component + 1) % 3, (component + 2) % 3
        return lambda x, y, z: (
            difference(last, following, x, y, z) - difference(following, last, x, y, z)
        )

    return {f"b{name}": curl(component) for component, name in enumerate("xyz")}


def out_of_plane_field(Bz):
    return {"bx": uniform(0.0), "by": uniform(0.0), "bz": Bz}


class PlanetInteriorTest(PlanetTest):
    vacuum = {"protons": population(0.0)}

    def advance(self, simulator, nbr_steps):
        for _ in range(nbr_steps):
            simulator.advance()

    @staticmethod
    def domain_values(simulator, quantity, component):
        """Yields the level, the nodes and the values (in double precision) of each patch, without
        its ghosts."""
        name = f"{quantity}_{component}"
        hierarchy = hierarchy_from(simulator=simulator, qty=name)
        for ilvl, level in hierarchy.levels().items():
            for patch in level.patches:
                (field,) = patch.patch_datas.values()
                ghosts = field.ghosts_nbr
                domain = tuple(slice(g, -g) for g in ghosts)
                nodes = [axis[domain] for axis in field.meshgrid()]
                yield ilvl, nodes, np.array(field.dataset[:])[domain]


@dataclass(frozen=True)
class RadialFunctions:
    """The two solutions of the diffusion equation in the shape of a body, and their derivatives."""

    regular: Callable
    regular_derivative: Callable
    singular: Callable
    singular_derivative: Callable

    @classmethod
    def of_cylinder(cls, order):
        from scipy.special import jv, jvp, yv, yvp

        return cls(*(partial(function, order) for function in (jv, jvp, yv, yvp)))

    @classmethod
    def of_sphere(cls, order):
        from scipy.special import spherical_jn, spherical_yn

        return cls(
            partial(spherical_jn, order),
            partial(spherical_jn, order, derivative=True),
            partial(spherical_yn, order),
            partial(spherical_yn, order, derivative=True),
        )


def slowest_mode(functions, core_radius, radius, resistivity_ratio, outer_radius, in_plane):
    """The slowest decaying mode of a body in a medium 1/resistivity_ratio times more resistive, which
    ends at outer_radius. in_plane: F is the potential, 0 on the core and at outer_radius. Otherwise
    it is Bz, whose flux does not cross them. Both F and the tangential E are continuous at `radius`.
    Returns k, of the rate k^2 resistivity, and F.
    """
    from scipy.optimize import brentq

    J, dJ, Y, dY = astuple(functions)

    def zero_at(r0, k):
        """The combination for which E_z = 0 (F = 0) or E_theta = 0 (F' = 0)"""
        regular, singular = (J, Y) if in_plane else (dJ, dY)
        a, c = singular(k * r0), -regular(k * r0)
        return (
            lambda r: a * J(k * r) + c * Y(k * r),
            lambda r: k * (a * dJ(k * r) + c * dY(k * r)),
        )

    def solutions(k):
        inside = (
            zero_at(core_radius, k)
            if core_radius
            else (lambda r: J(k * r), lambda r: k * dJ(k * r))
        )
        return inside, zero_at(outer_radius, k * np.sqrt(resistivity_ratio))

    def mismatch(k):
        (F, dF), (G, dG) = solutions(k)
        flux_ratio = 1.0 if in_plane else 1.0 / resistivity_ratio
        return dF(radius) * G(radius) - flux_ratio * dG(radius) * F(radius)

    ks = np.linspace(0.5, 8.0, 2000) / radius
    values = np.array([mismatch(k) for k in ks])
    first = np.flatnonzero(values[:-1] * values[1:] < 0)[0]
    k = brentq(mismatch, ks[first], ks[first + 1])

    (F, _), (G, _) = solutions(k)
    scale = F(radius) / G(radius)

    def profile(r):
        inner = np.clip(r, core_radius or 1e-9, radius)
        outer = np.clip(r, radius, outer_radius)
        # a constant beyond outer_radius, and in the core: Bz cannot enter it, B is 0 there
        return np.where(r <= radius, F(inner), scale * G(outer)) * (r > core_radius)

    return k, profile


@dataclass(frozen=True)
class CylinderMode:
    """F(r) = Bz, or F(r) cos(theta) = Az. The square box is replaced by the disc of the same area: no
    flux of Bz leaves it, Az is 0 on it (the mode is odd). With no core, an infinite box and
    resistivity_ratio = 0, it is J0(k radius) = 0 for both."""

    in_plane: bool
    ndim = 2

    @property
    def components(self):
        return "xy" if self.in_plane else "z"

    def solve(self, core_radius, radius, resistivity_ratio, box):
        functions = RadialFunctions.of_cylinder(order=1 if self.in_plane else 0)
        same_area = box / np.sqrt(np.pi)
        return slowest_mode(
            functions, core_radius, radius, resistivity_ratio, same_area, self.in_plane
        )

    def fields(self, profile, center, amplitude):
        def mode(x, y):
            X, Y = x - center, y - center
            r = np.hypot(X, Y)
            return amplitude * profile(r) * (X / np.maximum(r, 1e-9) if self.in_plane else 1.0)

        return in_plane_field(mode) if self.in_plane else out_of_plane_field(mode)


@dataclass(frozen=True)
class SphereMode:
    """F(r) sin(theta) = A_phi, what a uniform field along z leaves in a sphere: B is along z at the
    centre. The box is replaced by the ball of the same volume, with F = 0 on it: the mean field of a
    ball is F on its border, and the mode has none. With no core, an infinite box and
    resistivity_ratio = 0, it is j0(k radius) = 0: k = pi / radius."""

    ndim = 3
    components = "xyz"

    def solve(self, core_radius, radius, resistivity_ratio, box):
        same_volume = box * (3 / (4 * np.pi)) ** (1 / 3)
        return slowest_mode(
            RadialFunctions.of_sphere(order=1),
            core_radius,
            radius,
            resistivity_ratio,
            same_volume,
            in_plane=True,
        )

    def fields(self, profile, center, amplitude):
        def potential(x, y, z):
            X, Y, Z = x - center, y - center, z - center
            r = np.maximum(np.sqrt(X**2 + Y**2 + Z**2), 1e-9)
            F_over_r = amplitude * profile(r) / r
            return -Y * F_over_r, X * F_over_r, 0.0 * X

        return field_of_potential(potential)


def nodes_of_one_patch_only(component, ndim):
    """All but the last node of a patch along the direction of this component of B: the next patch has
    it too, and the sums would depend on the patches."""
    return tuple(slice(-1) if axis == component else slice(None) for axis in "xyz"[:ndim])


def decay_rate_error(test, radius, core_fraction, mode, exterior_ratio=40.0):
    """Relative error on the decay rate of the slowest mode, `radius` cells in the body."""
    box = 4 * radius
    core_radius = core_fraction * radius
    center = (0.5 * box,) * mode.ndim
    k, profile = mode.solve(core_radius, radius, 1 / exterior_ratio, box)
    mantle_resistivity = 1.0
    rate = mantle_resistivity * k**2

    resistivity = exterior_ratio * mantle_resistivity
    time_step = 0.95 / (resistivity * largest_curl_curl(mode.ndim))
    steps_before, steps_measured = (round(x / rate / time_step) for x in (0.3, 0.6))
    core = {"core_radius": core_radius} if core_radius else {}
    sim = test.declare_deck(
        f"diffusion_{mode.ndim}d_{radius}",  # two test files may run this at the same time
        dict(
            center=center,
            radius=radius,
            mantle_resistivity=mantle_resistivity,
            **core,
        ),
        populations=test.vacuum,
        cells=(box,) * mode.ndim,
        time_step=time_step,
        steps=steps_before + steps_measured,
        fields=mode.fields(profile, 0.5 * box, amplitude=1e-6),
        resistivity=resistivity,
        dumped_times=[0.0],
    )
    simulator = Simulator(sim).initialize()

    def amplitude():
        """B is uniform at the end, but in the core, where it does not change."""
        variance = 0.0
        for component in mode.components:
            moments = np.zeros(3)
            own_nodes = nodes_of_one_patch_only(component, mode.ndim)
            for _, nodes, field in test.domain_values(simulator, "EM_B", component):
                out_of_core = distance_to(center, nodes) > core_radius
                values = field[own_nodes][out_of_core[own_nodes]]
                moments += [np.sum(values**power) for power in range(3)]
            number, total, squares = test.sum_over_ranks(sim, moments)
            variance += squares / number - (total / number) ** 2
        return np.sqrt(variance)

    test.advance(simulator, steps_before)
    amplitude_at_start = amplitude()
    test.advance(simulator, steps_measured)
    measured = np.log(amplitude_at_start / amplitude()) / (steps_measured * time_step)
    simulator.reset()
    return measured / rate - 1


def largest_decay_rate_error(radius, core_fraction):
    """The rate goes as 1/thickness^2 of the mantle. The staircases that bound it are at their mean
    place within a quarter of a cell each."""
    nbr_surfaces = 2 if core_fraction else 1
    return 2 * 0.25 * nbr_surfaces / (radius * (1 - core_fraction))


decay_cases = (
    dict(core_fraction=0.0, mode=CylinderMode(in_plane=False)),
    dict(core_fraction=0.0, mode=CylinderMode(in_plane=True)),
    dict(core_fraction=0.5, mode=CylinderMode(in_plane=False)),
    dict(core_fraction=0.5, mode=CylinderMode(in_plane=True)),
)


@ddt
class MantleDiffusionTest(PlanetInteriorTest):
    def test_reference_is_the_textbook_one_in_a_large_insulating_box(self):
        for in_plane in (True, False):
            k, _ = CylinderMode(in_plane).solve(0.0, 1.0, 1e-9, 1e4)
            self.assertAlmostEqual(k**2, 5.7832, places=3)
            k, _ = CylinderMode(in_plane).solve(0.5, 1.0, 1e-9, 1e4)
            self.assertAlmostEqual(k**2, 12.8739, places=3)

    @data(*decay_cases)
    def test_field_decays_at_the_rate_of_a_cylinder(self, case):
        """8 cells per radius. With 16: test_planet_interior_long.py"""
        error = decay_rate_error(self, 8, **case)
        self.assertLess(abs(error), largest_decay_rate_error(8, case["core_fraction"]))

    @data((1.9, False), (2.1, True))
    def test_the_resistivity_is_limited_as_everywhere(self, case):
        """dt eta_m S < 2, without anything out of the mantle."""
        number, grows = case
        sim = self.declare_deck(
            "stability",
            dict(center=(16.0, 16.0), radius=8.0, mantle_resistivity=1.0),
            populations=self.vacuum,
            cells=(32, 32),
            time_step=number / S,
            steps=100,
            fields=out_of_plane_field(noise(1e-6)),
            dumped_times=[0.0],
        )
        simulator = Simulator(sim).initialize()
        self.advance(simulator, 100)
        nbr_large = sum(
            np.sum(np.abs(B) > 1e-3) for _, _, B in self.domain_values(simulator, "EM_B", "z")
        )
        (nbr_large,) = self.sum_over_ranks(sim, nbr_large)
        simulator.reset()
        self.assertEqual(nbr_large > 0, grows)


def equatorial_field(distance, core_radius, box):
    """B along the equator of a perfectly conducting cylinder over the mean field: the
    1 + a^2/r^2 of one cylinder, the images of a square lattice (Rayleigh), S4 the lattice sum."""
    s = distance / core_radius
    L = box / core_radius
    S4 = 3.151212 / L**4
    return (1 + s**-2 + 3 * S4 * (s**2 + s**-4)) / (1 - np.pi / L**2)


class ConductingCoreTest(PlanetInteriorTest):
    def test_field_goes_around_the_core(self):
        """Steady state: no current but on the core, whatever the resistivities. The field starts
        out of the core, with a current all around it."""
        box, core_radius, center = 60, 10.0, 30.0
        mean_field = 1e-6

        def Az(x, y):
            r = np.hypot(x - center, y - center)
            progress = np.clip((r - core_radius - 0.5) / 10.0, 0.0, 1.0)
            return mean_field * (y - center) * progress**2 * (3 - 2 * progress)

        time_step = 0.95 / S
        slowest_decay = (2 * np.pi / box) ** 2
        steps = round(5 / slowest_decay / time_step)
        sim = self.declare_deck(
            "core",
            dict(
                center=(center, center),
                radius=14.0,
                core_radius=core_radius,
                mantle_resistivity=0.3,
            ),
            populations=self.vacuum,
            cells=(box, box),
            time_step=time_step,
            steps=steps,
            fields=in_plane_field(Az),
            resistivity=1.0,
            dumped_times=[0.0],
        )
        simulator = Simulator(sim).initialize()
        self.advance(simulator, steps)

        nbr_errors, squares = 0, 0.0
        for _, (x, y), Bx in self.domain_values(simulator, "EM_B", "x"):
            r = np.hypot(x - center, y - center)
            inside = r < core_radius - 0.5
            np.testing.assert_array_equal(Bx[inside], 0.0)
            on_equator = (x == center) & (r > 1.2 * core_radius) & (r < 2.5 * core_radius)
            expected = mean_field * equatorial_field(r[on_equator], core_radius, box)
            errors = Bx[on_equator] / expected - 1
            nbr_errors += errors.size
            squares += np.sum(errors**2)
        nbr_errors, squares = self.sum_over_ranks(sim, nbr_errors, squares)
        simulator.reset()
        self.assertGreater(nbr_errors, 20)
        self.assertLess(np.sqrt(squares / nbr_errors), 0.03)


def is_face_in_core(component, nodes, ilvl, planet):
    """The face of a component of B lies in the core: its corners do."""
    half_cell = 0.5 / refinement_ratio**ilvl
    offsets = [(0.0,) if name == component else (-half_cell, half_cell) for name in "xyz"]
    corners = [
        distance_to(planet["center"], [x + dx for x, dx in zip(nodes, offset)])
        for offset in product(*offsets[: len(nodes)])
    ]
    return np.max(corners, axis=0) <= planet["core_radius"]


class PlanetInAPlasmaBase(PlanetInteriorTest):
    planet = {
        **PlanetTest.disc,
        "core_radius": 3.3,
        "mantle_resistivity": 1.0,
    }
    boxes = {
        "enclosing": {"L0": {"B0": ((7, 7), (23, 22))}},
        "crossing": {"L0": {"B0": ((5, 15), (25, 25))}},
        "three_levels": {
            "L0": {"B0": ((6, 6), (25, 24))},
            "L1": {"B0": ((17, 17), (44, 43))},
        },
    }

    def core_field(self, simulator, planet):
        """B on the faces in the core, by level, component and position."""
        faces = {}
        for component in "xyz":
            for ilvl, nodes, B in self.domain_values(simulator, "EM_B", component):
                inside = is_face_in_core(component, nodes, ilvl, planet)
                for *position, value in zip(*(n[inside] for n in nodes), B[inside]):
                    faces[(ilvl, component, *position)] = value
        return faces

    def wind_deck(self, name, planet=None, **deck):
        """A magnetized wind. B is not uniform in the core: J, E of the coarse level and the
        gradients are not 0 around it."""

        def Az(x, y):
            return 0.5 * y + 0.4 * np.sin(2 * np.pi * x / 10) * np.cos(2 * np.pi * y / 15)

        return self.declare_deck(
            name,
            planet or self.planet,
            **{
                "populations": {"protons": population(ppc=20)},
                "time_step": 0.1,
                "fields": {
                    **in_plane_field(Az),
                    "bz": lambda x, y: 0.3 * np.cos(2 * np.pi * x / 20),
                },
                "electrons": {"Te": 0.2, "hall_limiter": True},
                "hyper_resistivity": 0.0005,
                "smallest_patch_size": 6,
                "largest_patch_size": 12,
                **deck,
            },
        )

    def check_field_in_front_of_the_body(self, interior):
        """At rest, it holds the pressure of the wind at most. Were the electrons not stopped on the
        nodes next to the body, the field would pass ten times that in front of a core, and end the
        run. The hyper-resistivity is above what the whistler waves of this time step ask for
        (0.006)."""
        speed, thermal, Te, wind_B = 2.0, 1.0, 0.2, (0.0, 0.5, 0.35)
        pressure = speed**2 + thermal**2 + Te + np.dot(wind_B, wind_B) / 2
        steps = 400
        sim = self.wind_deck(
            "pile_up",
            {**self.disc, **interior},
            populations={"protons": population(ppc=100, bulk=(speed, 0.0, 0.0), thermal=thermal)},
            fields=dict(zip(("bx", "by", "bz"), map(uniform, wind_B))),
            electrons={"Te": Te, "hall_limiter": True},
            hyper_resistivity=0.02,
            time_step=0.025,
            steps=steps,
        )
        simulator = Simulator(sim).initialize()
        largest = 0.0
        for _ in range(steps):
            simulator.advance()
            for component in "xyz":
                for _, _, B in self.domain_values(simulator, "EM_B", component):
                    largest = np.maximum(largest, np.abs(B).max())  # keeps a NaN
        simulator.reset()
        self.assertLess(largest, 2 * np.sqrt(2 * pressure))


@ddt
class PlanetInAPlasmaTest(PlanetInAPlasmaBase):
    @data("enclosing", "crossing", "three_levels", None)
    def test_field_of_the_core_never_changes(self, box):
        """On every level, bit for bit. The 'crossing' box has its border in the core: the planet is then
        all core, since such a border is refused with a mantle."""
        planet = {**self.disc, "core_radius": 5.3} if box == "crossing" else self.planet
        refinement = {"refinement_boxes": self.boxes[box]} if box else {}
        steps = 20 if box == "three_levels" else 60
        sim = self.wind_deck(f"frozen_{box}", planet, steps=steps, **refinement)
        simulator = Simulator(sim).initialize()
        initial = self.core_field(simulator, planet)
        nbr_levels = 1 + len(self.boxes[box]) if box else 1
        nbr_faces = [sum(key[0] == i for key in initial) for i in range(nbr_levels)]
        self.assertTrue(np.all(self.sum_over_ranks(sim, nbr_faces) > 50))
        for _ in range(steps):
            simulator.advance()
            self.assertEqual(self.core_field(simulator, planet), initial)
        simulator.reset()

    def test_what_is_absorbed_is_what_the_box_loses(self):
        sim = self.wind_deck("budget", steps=60)
        simulator = Simulator(sim).initialize()

        def content():
            ions = self.ions_of(self.levels(simulator)[0], "domain", "protons", 2)
            return self.total_of(sim, ions.totals(1))[:2]

        start = content()
        simulator.run()
        end = content()
        simulator.reset()
        absorbed = Run(self.output_dir(sim)).GetAbsorbedIons("protons")
        self.assertGreater(absorbed.particles[-1], 1000)
        self.assertEqual(absorbed.particles[-1], start[0] - end[0])
        np.testing.assert_allclose(absorbed.mass[-1], start[1] - end[1], rtol=1e-11)

    def largest_change_of_velocity(self, populations, **deck):
        """populations: their bulk velocity along x, for cold ions."""
        sim = self.wind_deck(
            "friction",
            populations={
                name: population(1 / len(populations), 20, (speed, 0.0, 0.0), 0.0)
                for name, speed in populations.items()
            },
            electrons={"Te": 0.0, "hall_limiter": True},
            hyper_resistivity=0.0,
            steps=10,
            **deck,
        )
        simulator = Simulator(sim).run()
        largest = max(
            np.abs(self.ions_of(level, "domain", name, 2).v - (speed, 0.0, 0.0)).max()
            for level in self.levels(simulator)
            for name, speed in populations.items()
        )
        simulator.reset()
        return largest

    @data(
        dict(resistivity=0.0, names=("protons",)),
        dict(resistivity=0.1, names=("protons",)),
        dict(resistivity=0.1, names=("protons", "others")),
    )
    def test_ions_next_to_the_mantle_feel_no_friction(self, case):
        """Ions at rest in a field of 1e-6 whose current is in the mantle and the plasma: they feel
        J x B / n, of the order of 1e-12. The friction eta J, 1e-6 or 1e-7, must not reach them."""
        amplitude = 1e-6
        largest = self.largest_change_of_velocity(
            dict.fromkeys(case["names"], 0.0),
            fields=out_of_plane_field(lambda x, y: amplitude * np.sin(2 * np.pi * x / 10)),
            resistivity=case["resistivity"],
        )
        self.assertLess(largest, 1e-4 * amplitude)

    def test_populations_exchange_no_momentum_through_the_mantle(self):
        """Without field and with a perfectly conducting plasma, two beams ignore each other."""
        largest = self.largest_change_of_velocity(
            {"protons": 0.5, "others": -0.5},
            fields={f"b{c}": uniform(0.0) for c in "xyz"},
        )
        self.assertLess(largest, 1e-14)

    def test_wind_does_not_make_the_field_grow_at_a_core(self):
        """With a mantle: test_planet_interior_long.py"""
        self.check_field_in_front_of_the_body({"core_radius": 5.3})

    def test_a_mantle_can_be_added_at_a_restart(self):
        """The ion push with friction needs fields that the restart file does not have."""

        def run(planet, steps, **restart):
            sim = self.wind_deck(
                "added_mantle",
                planet,
                steps=steps,
                time_step=0.125,
                restart_options={
                    "mode": "overwrite",
                    "dir": "phare_outputs/planet_interior/added_mantle_files",
                    **restart,
                },
            )
            simulator = Simulator(sim).run()
            for component in "xyz":
                for _, _, E in self.domain_values(simulator, "EM_E", component):
                    self.assertTrue(np.all(np.isfinite(E)))
            simulator.reset()

        run(self.disc, 2, timestamps=[0.25])
        run(self.planet, 4, restart_time=0.25)

    def test_restarted_run_ends_as_the_uninterrupted_one(self):
        def state_after(steps, **restart):
            sim = self.wind_deck(
                "restart",
                steps=steps,
                time_step=0.125,  # exact in binary
                refinement_boxes=self.boxes["enclosing"],
                restart_options={
                    "mode": "overwrite",
                    "dir": "phare_outputs/planet_interior/restart_files",
                    **restart,
                },
            )
            simulator = Simulator(sim).run()
            state = [
                field
                for quantity in ("EM_E", "EM_B")
                for component in "xyz"
                for _, _, field in self.domain_values(simulator, quantity, component)
            ]
            simulator.reset()
            return state

        whole = state_after(20, timestamps=[1.25])
        again = state_after(10, restart_time=1.25)
        self.assertEqual(len(whole), len(again))
        for expected, found in zip(whole, again):
            np.testing.assert_array_equal(found, expected)


if __name__ == "__main__":
    unittest.main()
