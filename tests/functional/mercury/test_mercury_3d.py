#!/usr/bin/env python3
"""
Checks of the 3D deck that need no run: python3 test_mercury_3d.py, a minute, one core.

Needs pyphare in the PYTHONPATH (<repo>/pyphare), no compiled module. What the 3D runs share with the 2D ones is
checked in test_mercury_2d.py and test_mercury_python.py.
"""

import os
import sys
import tempfile
import unittest
import warnings
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

os.environ.setdefault("MPLBACKEND", "Agg")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import mercury_3d_look as look
import mercury_analysis as analysis
import mercury_deck as deck
import mercury_level_edges as level_edges
import mercury_references as references
import mercury_units as units
import numpy as np
from made_up_run import MadeUpRun
from mercury_3d import DECK
from mercury_budget import BudgetError
from mercury_budget_3d import Budget3D
from mercury_fields import MagnetosphereSides, centred_curl
from mercury_parameters_3d import CASES, SMALL3D, SMALL3D_SOUTH, SMALL3D_SPIRAL, SMOKE3D, Block, variant

import pyphare.pharein as ph
from pyphare.pharein.hybrid_time_step import dissipation_number_range
from pyphare.pharesee.run import Run

ROUND_OFF = 1e-10  # of fields of order 1 to 50, divided by cells of 1
RADIUS, CORE, OFFSET = 8.0, 6.4, 1.6
M = 10.0 * RADIUS**3


def yee_faces(parameters, component, x_cells):
    """Where B_component is on level 0, for a slab of cells along x: a mesh of (x, y, z)."""
    dx = parameters.mesh_size
    first_cells = (np.arange(*x_cells), *(np.arange(cells) for cells in parameters.cells[1:]))
    axes = [
        dx * (np.append(cells, cells[-1] + 1) if direction == component else cells + 0.5)
        for direction, cells in enumerate(first_cells)
    ]
    return np.meshgrid(*axes, indexing="ij")


def B0(parameters, points):
    """The discrete curl PHARE makes on level 0."""
    return centred_curl(parameters.dipole.potential, points, (parameters.mesh_size,) * 3)


def values(functions, points):
    return np.array([function(*points) for function in functions])


class ParametersTest(unittest.TestCase):
    def test_the_planet_is_case_a_of_aizawa(self):
        """200 nT over 20 nT, R_M^3 = 512: M = 5120."""
        self.assertAlmostEqual(SMALL3D.dipole_strength, 5120.0)
        self.assertEqual((SMALL3D.planet.core_radius, SMALL3D.planet.dipole_north_offset), (CORE, OFFSET))
        wind = units.NormalisedWind.of(units.AIZAWA_2021_CASE_A)
        self.assertAlmostEqual(SMALL3D.standoff, 11.36, places=2)
        self.assertAlmostEqual(wind.V, 5.0, delta=0.05)

    def test_standoff_is_the_pressure_balance_with_the_induced_dipole(self):
        """2 (M + N) / R0^3 holds the ram pressure, sqrt(2) V. N = H a^3 / 2, H the image's field at the planet."""
        R0 = SMALL3D.standoff
        image_at_the_planet = M / (2.0 * R0) ** 3
        induced = 0.5 * image_at_the_planet * CORE**3
        self.assertAlmostEqual(2.0 * (M + induced) / R0**3, np.sqrt(2.0) * 5.0, places=9)
        without = replace(SMALL3D, has_core=False).standoff
        self.assertAlmostEqual(2.0 * M / without**3, np.sqrt(2.0) * 5.0, places=9)

    def test_the_two_cases_differ_by_the_field_of_the_wind_alone(self):
        self.assertEqual((SMALL3D.IMF, SMALL3D_SOUTH.IMF), ((0.0, 0.0, 1.0), (0.0, 0.0, -1.0)))
        self.assertEqual(replace(SMALL3D_SOUTH, name="small3d", IMF_north=1.0), SMALL3D)
        self.assertEqual(SMALL3D_SPIRAL.IMF, (0.8, -0.6, 0.0))

    def test_a_field_of_another_strength_is_refused(self):
        with self.assertRaisesRegex(ValueError, "strength"):
            replace(SMALL3D, IMF_north=0.5)

    def test_box_and_level(self):
        """The upstream corner of level 1: 26 d_i ahead of the centre (36, 64, 64), 25 to the side, 23 south."""
        self.assertEqual(SMALL3D.cells, (80, 128, 128))
        first, second = SMALL3D.refinement_boxes(1)
        self.assertEqual((first, second), (((10, 39, 41), (38, 88, 90)), ((39, 36, 38), (48, 91, 93))))
        self.assertEqual(SMALL3D.nbr_cells(1), 8 * (29 * 50 * 50 + 10 * 56 * 56))

    def test_level_1_holds_the_planet_with_its_margin(self):
        first, *_, last = SMALL3D.refined_boxes(1)
        self.assertLessEqual(max(first.lower), -13.0)
        self.assertGreaterEqual(min(*first.upper[1:], *last.upper), 13.0)

    def test_every_side_is_cut_in_patches(self):
        """Pieces between the smallest patch, 10, and the largest one."""
        for case in CASES.values():
            level_1 = [
                2 * (last - first + 1) for box in case.refinement_boxes(1) for first, last in zip(*box)
            ]
            for cells in (*case.cells, *level_1):
                with self.subTest(case.name, cells=cells):
                    pieces = -(-cells // case.largest_patch)
                    self.assertGreaterEqual(cells // pieces, deck.SMALLEST_PATCH)

    def test_the_start_can_stand_elsewhere(self):
        farther = variant(SMALL3D, start_front_factor=1.25)
        self.assertAlmostEqual(36.0 - farther.start.x_plane, 1.25 * SMALL3D.standoff)
        self.assertEqual(farther.name, "small3d_start_front_factor-1.25")
        Budget3D(farther).check()


class LevelEdge3DTest(unittest.TestCase):
    BOX = (Block(-20, 30, 10, -10, 12),)

    def plane(self, position, normal):
        return level_edges.Front("plane", np.array([position], dtype=float), np.array([normal], dtype=float))

    def test_each_side_of_a_block_is_a_border(self):
        for position, normal in (
            ((-22, 0, 0), (1, 0, 0)), ((32, 0, 0), (1, 0, 0)), ((0, -12, 0), (0, 1, 0)), ((0, 12, 0), (0, 1, 0)),
            ((0, 0, -12), (0, 0, 1)), ((0, 0, 14), (0, 0, 1)),
        ):  # fmt: skip
            with self.subTest(position):
                self.assertAlmostEqual(level_edges.cells_to_front(self.plane(position, normal), self.BOX, 0.5), 4.0)

    def test_distance_to_a_corner(self):
        """2, 3 and 6 away from it."""
        beyond_the_corner = self.plane((-22, 13, 18), (1, 0, 0))
        self.assertAlmostEqual(level_edges.cells_to_front(beyond_the_corner, self.BOX, 1.0), 7.0)

    def test_a_border_across_the_front_is_not_counted(self):
        on_the_north_side = self.plane((0, 0, 12), (1, 0, 0))
        self.assertAlmostEqual(level_edges.cells_to_front(on_the_north_side, self.BOX, 1.0), 20.0)

    def test_what_two_blocks_share_is_not_a_border(self):
        """The second one is narrower: its first side is inside the level, the ring around it is a border."""
        blocks = (Block(-20, 0, 10, -10, 10), Block(0, 30, 5, -5, 5))
        in_the_middle, on_the_ring = self.plane((0, 0, 0), (1, 0, 0)), self.plane((0, 7, 0), (1, 0, 0))
        self.assertAlmostEqual(level_edges.cells_to_front(in_the_middle, blocks, 1.0), 5.0)
        self.assertAlmostEqual(level_edges.cells_to_front(on_the_ring, blocks, 1.0), 0.0)

    def test_the_area_of_the_borders(self):
        def area(blocks):
            sizes = [np.subtract(border.upper, border.lower) for border in level_edges.borders(blocks)]
            return sum(np.prod(size[size > 0]) for size in sizes)

        self.assertAlmostEqual(area(self.BOX), 2 * (50 * 20 + 50 * 22 + 20 * 22))
        nose_and_body = (Block(-20, 0, 5, -5, 5), Block(0, 30, 10, -10, 10))
        self.assertAlmostEqual(area(nose_and_body), 2 * 20**2 + 4 * 20 * 10 + 4 * 30 * 20)

    def test_front_of_revolution(self):
        """A cone of 45 degrees around the line (y, z) = (1, 2)."""
        cone = level_edges.Front.of_revolution("cone", [(0.0, 0.0), (10.0, 10.0)], (1.0, 2.0))
        x, y, z = cone.points.T
        np.testing.assert_allclose(np.hypot(y - 1.0, z - 2.0), x, atol=1e-12)
        self.assertAlmostEqual(np.max(z), 12.0)
        np.testing.assert_allclose(np.abs(cone.normals[:, 0]), np.sqrt(0.5))
        np.testing.assert_allclose(np.linalg.norm(cone.normals, axis=1), 1.0)
        radial = (cone.normals[:, 1] * (y - 1.0) + cone.normals[:, 2] * (z - 2.0)) * cone.normals[:, 0]
        self.assertTrue(np.all(radial <= 1e-12))  # the normal is across the surface, outwards ahead

    def test_angle_where_a_cone_leaves_a_block(self):
        """30 degrees between the cone and its axis: 30 between its normal and that of a side, 60 with the last border."""
        opening = np.radians(30.0)
        leaves_by_the_sides = [(0.0, 0.0), (40.0 * np.cos(opening), 40.0 * np.sin(opening))]
        cone = level_edges.Front.of_revolution("cone", leaves_by_the_sides, (0.0, 1.0))
        self.assertAlmostEqual(level_edges.angle_where_it_crosses(cone, self.BOX), 30.0, places=6)
        wide = (Block(-20, 30, 40, -40, 40),)
        self.assertAlmostEqual(level_edges.angle_where_it_crosses(cone, wide), 60.0, places=6)
        self.assertTrue(np.isnan(level_edges.angle_where_it_crosses(cone, (Block(-20, 60, 40, -40, 40),))))

    def test_shapes_have_their_nose_where_it_is_asked(self):
        shapes = references.PublishedFronts3D
        for shape in (shapes.magnetopause, shapes.bow_shock):
            nose, *_ = shape(12.0)
            np.testing.assert_allclose(nose, (-12.0, 0.0), atol=1e-12)
        # flaring 0.5: sqrt(2) times farther at the terminator, a cylinder of radius 2 far behind
        x, r = shapes.magnetopause(1.0).T
        self.assertAlmostEqual(np.interp(0.0, x, r), np.sqrt(2.0), places=4)
        self.assertAlmostEqual(r[-1], 2.0, delta=0.03)
        # on the conic, distance to the focus / distance to the directrix is the eccentricity: a hyperbola
        x, r = shapes.bow_shock(shapes.BOW_SHOCK_FOCUS + 2.75 * 1.04 / 2.04).T
        to_directrix = x + 0.5 + 2.75
        np.testing.assert_allclose(np.hypot(x + 0.5, r) / to_directrix, 1.04)


class Budget3DTest(unittest.TestCase):
    def test_every_case_passes(self):
        for case in CASES.values():
            with self.subTest(case.name):
                Budget3D(case).check()

    def test_dissipation_number(self):
        """S = 12 / dx^2, dt = 0.004 dx^2. Mantle 8 S dt = 0.384. An empty cell where |B| = 39.9 has 400 nu = 1:
        S^2 dt = 0.576. The layer: 15 S dt = 0.72, and 31 nu S^2 dt at |B| = 3."""
        budget = Budget3D(SMALL3D)
        for level in range(2):
            self.assertAlmostEqual(budget.dissipation_number(39.9, level), 0.384 + 0.576, places=12)
        self.assertAlmostEqual(budget.dissipation_in_the_layer, 0.72 + 31 * 0.0025 * 0.576, places=12)

    def test_strongest_field_of_the_surface(self):
        """At the north pole, 6.4 from the dipole: 2 M / 6.4^3 = 39.1 southward. The IMF adds or removes some more than
        1, squeezed by the core: the southward one adds."""
        pole = 2.0 * M / 6.4**3
        north, south = (Budget3D(case).largest_surface_field for case in (SMALL3D, SMALL3D_SOUTH))
        self.assertAlmostEqual(0.5 * (north + south), pole, delta=0.5)
        self.assertTrue(pole + 0.5 < south < pole + 2.0, south)

    def test_hyper_resistivity_holds_the_noise_of_a_level_edge(self):
        self.assertAlmostEqual(Budget3D(SMALL3D).hyper_resistivity_margin, 0.0025 / 0.0018)

    def test_mantle_diffusion_time(self):
        """Nearly a quarter wave in 1.6 d_i: 4 L^2 / (pi^2 eta) = 0.130."""
        quarter_wave = 4.0 * 1.6**2 / (np.pi**2 * 8.0)
        self.assertTrue(0.8 * quarter_wave < Budget3D(SMALL3D).mantle_diffusion_time < quarter_wave)

    def test_limiter_radius(self):
        """Where M / r^3 + M / (8 R0^3) = n / C."""
        r = Budget3D(SMALL3D).limiter_radius(0.2)
        self.assertAlmostEqual(M / r**3 + M / (8.0 * SMALL3D.standoff**3), 0.2 / 0.016)

    def test_broken_budgets_are_refused(self):
        for changes, message in (
            ({"mantle_resistivity_factor": 1.25}, "dissipation number"),
            ({"hyper_resistivity_factor": 1.2}, "dissipation number"),
            ({"hyper_resistivity_factor": 0.7}, "hyper-resistivity"),
            ({"half_width": 50.0}, "side faces"),
            ({"upstream": 27.0}, "inflow face"),
            ({"downstream": 29.0}, "damping layer"),
            ({"run_length": 15.0}, "to stand in 2D"),
            ({"max_core_hours": 100.0}, "core-hours"),
            ({"smallest_shock_crossing": 50.0}, "a side of level 1 may hold the bow shock at 17.0"),
            ({"dipole_strength_factor": 1.4}, "may hold the magnetopause"),
            ({"dipole_strength_factor": 0.6}, "the start needs more than 10.0"),
        ):
            with self.subTest(message), self.assertRaisesRegex(BudgetError, message):
                Budget3D(replace(SMALL3D, **changes)).check()

    def test_a_layer_too_resistive_is_refused(self):
        class ResistiveLayer(type(SMALL3D)):
            OUTFLOW_LAYER_RESISTIVITY = 21.0

        with self.assertRaisesRegex(BudgetError, "in the damping layer"):
            Budget3D(ResistiveLayer("resistive layer")).check()

    def test_distances_to_the_fronts(self):
        """By hand. Magnetopauses: r = R / cos(angle / 2), to the downstream edges of the sides, 28 from the axis 13 behind,
        and 24.6 (south) 3 behind. Noses: from the upstream border at 26."""
        cells = Budget3D(SMALL3D).cells_to_fronts(1)
        angle = np.radians(np.linspace(0, 170, 100000))
        for R in (11.36, 11.36 * 1.0915):
            r = R / np.cos(0.5 * angle)
            to_edges = [
                np.hypot(-r * np.cos(angle) - behind, r * np.sin(angle) - from_axis)
                for behind, from_axis in ((13.0, 26.0 + OFFSET), (3.0, 23.0 + OFFSET))
            ]
            self.assertAlmostEqual(cells.pop(f"magnetopause at {R:.1f}"), np.min(to_edges), delta=0.05)
        self.assertEqual(len(cells), 3)
        for (front, distance), nose in zip(cells.items(), (1.99, 2.12, 2.6), strict=True):
            with self.subTest(front):
                self.assertAlmostEqual(distance, 26.0 - 8.0 * nose, delta=0.01)

    def test_angle_of_the_shock_at_the_sides(self):
        """Slope of the conic x^2 + r^2 = e^2 (x + p)^2, x being the distance behind its focus. The farther from the axis,
        the flatter: the side that counts is the north one, 27 - 1.6 from the axis of the dipole."""
        p = 2.75 * (2.12 * RADIUS) / (0.5 + 2.75 * 1.04 / 2.04)
        r = 27.0 - OFFSET + level_edges.CROSSING
        a, b, c = 1.04**2 - 1.0, 2.0 * 1.04**2 * p, 1.04**2 * p**2 - r**2
        behind_focus = (-b + np.sqrt(b**2 - 4 * a * c)) / (2 * a)
        dr_dx = (1.04**2 * (behind_focus + p) - behind_focus) / r
        expected = np.degrees(np.arctan(dr_dx))
        crossings = Budget3D(SMALL3D).shock_crossings(1)
        self.assertAlmostEqual(crossings["bow shock at 17.0"], expected, delta=0.1)

    def test_two_boxes_that_would_not_do(self):
        """Sides that the shock crosses well hold the magnetopause. The other box is three times larger."""
        shock = level_edges.bow_shocks_3d(SMALL3D)[1]
        magnetopause, *_ = level_edges.slow_fronts_3d(SMALL3D)
        near_the_nose = (Block(-26, 13, 20, -19, 22),)
        self.assertGreater(level_edges.angle_where_it_crosses(shock, near_the_nose), 50.0)
        self.assertLess(level_edges.cells_to_front(magnetopause, near_the_nose, 1.0), 2.0)
        shock_out_downstream = (Block(-26, 13, 45, -44, 47),)
        self.assertGreater(level_edges.angle_where_it_crosses(shock, shock_out_downstream), 50.0)

    def test_mean_density(self):
        """In a box ahead of the shock 1; in the sheath the jump; in the planet nothing."""
        budget = Budget3D(SMALL3D)
        jump = references.perpendicular_shock_compression(5.0, 0.65, 0.65)
        for lower, upper, expected in (
            ((-36, -5, -5), (-25, 5, 5), 1.0),
            ((-15, -2, 0), (-13, 2, 3), jump),
            ((-3, -3, -3), (3, 3, 3), 0.0),
            ((14, -5, -5), (20, 5, 5), 0.2),
        ):
            self.assertAlmostEqual(budget._mean_density_in(lower, upper), expected)

    def test_cost(self):
        """Counted by hand for one step of level 0, with the measured 0.38 and 14.3 us, 180 and 5000 bytes."""
        budget = Budget3D(SMALL3D)
        coarse, fine = 80 * 128 * 128, 8 * (29 * 50 * 50 + 10 * 56 * 56)
        coarse_ions, fine_ions = 40 * budget.mean_density(0) * coarse, 40 * budget.mean_density(1) * fine
        seconds = 0.38e-6 * (coarse_ions + 4 * fine_ions) + 14.3e-6 * (coarse + 4 * fine)
        no_wait, waiting = budget.core_hours
        self.assertAlmostEqual(no_wait, seconds * 15000 / 3600)
        self.assertAlmostEqual(waiting / no_wait, 1.76 / 1.3)
        self.assertAlmostEqual(budget.memory_GB, 180e-9 * (coarse_ions + fine_ions) + 5e-6 * (coarse + fine))


class StartTest(unittest.TestCase):
    def test_no_divergence_on_level_0(self):
        """Slabs along x: ahead of the plane, across it, through the planet, behind."""
        for case in CASES.values():
            nx, dx = case.cells[0], case.mesh_size
            planet_at = round(case.centre[0] / dx)
            for first in (0, planet_at - 7, planet_at - 2, nx - 4):
                with self.subTest(case.name, first=first):
                    slab = (first, first + 4)
                    functions = case.start.magnetic_functions()
                    div = sum(
                        np.diff(functions[c](*yee_faces(case, c, slab)), axis=c) / dx for c in range(3)
                    )
                    self.assertLess(np.max(np.abs(div)), ROUND_OFF)

    def test_total_field_and_plasma_are_the_winds_on_the_five_prescribed_faces(self):
        rng = np.random.default_rng(11)
        for case in CASES.values():
            lengths = np.array(case.cells) * case.mesh_size
            for location in ("xlower", "ylower", "yupper", "zlower", "zupper"):
                with self.subTest(case.name, face=location):
                    points = rng.uniform(0.0, lengths[:, None], (3, 4000))
                    normal = "xyz".index(location[0])
                    points[normal] = 0.0 if location.endswith("lower") else lengths[normal]
                    total = values(case.start.magnetic_functions(), points) + B0(case, points)
                    np.testing.assert_allclose(total, np.outer(case.IMF, np.ones(4000)), atol=ROUND_OFF)
                    on_face = values(case.start.inflow_face_functions(location), points)
                    np.testing.assert_allclose(on_face, total - B0(case, points), atol=ROUND_OFF)
                    np.testing.assert_allclose(case.start.density_function()(*points), 1.0)
                    np.testing.assert_allclose(case.start.velocity_functions()[0](*points), 5.0)

    def test_nothing_in_the_core(self):
        rng = np.random.default_rng(12)
        for case in CASES.values():
            directions = rng.normal(size=(3, 3000))
            directions /= np.linalg.norm(directions, axis=0)
            deepest = CORE - 0.5 * np.sqrt(3.0) * case.mesh_size
            points = np.array(case.centre)[:, None] + directions * rng.uniform(0.0, deepest, 3000)
            self.assertEqual(np.max(np.abs(values(case.start.magnetic_functions(), points))), 0.0)

    def test_the_wind_adds_its_field_and_no_current(self):
        """North minus south, out of the planet: twice the field of the wind, everywhere."""
        rng = np.random.default_rng(13)
        points = rng.uniform(0.0, np.array(SMALL3D.cells)[:, None], (3, 20000))
        from_centre = np.linalg.norm(points - np.array(SMALL3D.centre)[:, None], axis=0)
        points = points[:, from_centre > RADIUS + 1.0]
        north, south = (values(case.start.magnetic_functions(), points) for case in (SMALL3D, SMALL3D_SOUTH))
        expected = np.outer((0.0, 0.0, 2.0), np.ones(points.shape[1]))
        np.testing.assert_allclose(north - south, expected, atol=ROUND_OFF)

    def test_the_field_at_the_magnetopause(self):
        """Behind the front, on the equator of the dipole: the dipole, its image, the wind."""
        x_centre, y_centre, z_centre = SMALL3D.centre
        distance = SMALL3D.standoff - 2.0
        point = np.array([[x_centre - distance], [y_centre], [z_centre + OFFSET]])
        total = values(SMALL3D.start.magnetic_functions(), point) + B0(SMALL3D, point)
        expected = M / distance**3 + M / (SMALL3D.standoff + 2.0) ** 3 + 1.0
        self.assertAlmostEqual(total[2, 0], expected, delta=0.01 * expected)

    def test_sides_end_the_magnetosphere_along_y_and_z(self):
        """Exact against discrete, in the sides, corners included: second order."""
        sides = SMALL3D.start.sides
        self.assertEqual(sides.outer, 60.0)
        rng = np.random.default_rng(14)
        across = rng.uniform(sides.inner, sides.outer, (2, 3000)) * rng.choice((-1.0, 1.0), (2, 3000))
        points = np.array([rng.uniform(20.0, 75.0, 3000), *(across + 64.0)])
        exact = values(replace(SMALL3D.start, mesh_size=None).magnetic_functions(), points)

        def error(mesh):
            start = replace(SMALL3D.start, mesh_size=(mesh,) * 3)
            return np.max(np.abs(values(start.magnetic_functions(), points) - exact))

        self.assertAlmostEqual(np.log2(error(0.4) / error(0.2)), 2.0, delta=0.2)

    def test_weight_gradient(self):
        sides, step = MagnetosphereSides(inner=10.0, outer=20.0), 1e-5
        y, z = np.array([13.0, -17.0, 5.0, 12.0]), np.array([-11.0, 14.0, 18.0, 25.0])
        by_differences = (
            (sides.weight(y + step, z) - sides.weight(y - step, z)) / (2 * step),
            (sides.weight(y, z + step) - sides.weight(y, z - step)) / (2 * step),
        )
        np.testing.assert_allclose(sides.weight_gradient(y, z), by_differences, atol=1e-9)


class SimulationTest(unittest.TestCase):
    """pharein takes every deck. Its dictionary is not written: that needs the compiled dictator."""

    def tearDown(self):
        ph.global_vars.sim = None

    def declare(self, parameters):
        ph.global_vars.sim = None
        with tempfile.TemporaryDirectory() as directory, warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            sim = deck.declare_simulation(parameters, Path(directory), Path(directory) / "checkpoints")
        return sim, [str(warning.message) for warning in caught]

    def test_pharein_takes_every_run(self):
        for case in CASES.values():
            with self.subTest(case.name):
                sim, warned = self.declare(case)
                self.assertEqual((sim.ndim, sim.max_nbr_levels, sim.refined_particle_nbr), (3, 2, 6))
                self.assertEqual(sim.time_stepper.time_step_nbr, case.nbr_steps)
                self.assertAlmostEqual(sim.electrons.hall_limiter_coefficient, 0.016)
                types = {location: face.type for location, face in sim.domain_boundaries.items()}
                self.assertEqual(types.pop("xupper"), "open")
                self.assertEqual(set(types), {"xlower", "ylower", "yupper", "zlower", "zupper"})
                self.assertEqual(set(types.values()), {"super-magnetofast-hybrid-inflow"})
                expected = ("open faces", "damping layer at 'xupper': η = 15")
                self.assertEqual(len(warned), len(expected), warned)
                for message, topic in zip(sorted(warned, reverse=True), expected):
                    self.assertIn(topic, message)

    def test_dissipation_against_pharein(self):
        """The mantle's, in the initial state, is the largest: its cells are full where B is strong."""
        sim, _ = self.declare(SMOKE3D)
        smallest, largest = dissipation_number_range(sim)
        budget = Budget3D(SMOKE3D)
        self.assertAlmostEqual(smallest, 0.384)
        self.assertLess(largest, budget.dissipation_number(budget.largest_surface_field))

    def test_every_diagnostic_is_registered(self):
        sim, _ = self.declare(SMALL3D)
        quantities = {diagnostic.quantity for diagnostic in sim.diagnostics.values()}
        self.assertEqual(
            quantities, {"/EM_E", "/EM_B1", "/ions/charge_density", "/ions/bulkVelocity", "/absorbed_ions"}
        )


class CommandLineTest(unittest.TestCase):
    def parameters(self, *arguments):
        return deck.parameters_from(DECK, deck.parse_arguments(DECK, arguments))

    def test_cases_and_options(self):
        for name, case in CASES.items():
            self.assertEqual(self.parameters("--case", name), case)
        no_level = self.parameters("--case", "small3d", "--no-fine-level", "--start-front-factor", "1.25")
        self.assertEqual((no_level.nbr_levels, no_level.start_front_factor), (1, 1.25))
        Budget3D(no_level).check()

    def test_parameters_are_read_back(self):
        for case in CASES.values():
            with tempfile.TemporaryDirectory() as directory:
                deck.save_parameters(case, Path(directory))
                self.assertEqual(DECK.load_parameters(directory), case)


# ------------------------------------------------------------------------------- the analysis


class RaysTest(unittest.TestCase):
    def test_a_plane_field_is_read_exactly(self):
        x, y = np.linspace(-10.0, 5.0, 31), np.linspace(-8.0, 8.0, 33)
        plane = np.add.outer(2.0 * x, 3.0 * y)
        angles, distances = np.radians([0.0, 90.0, 30.0]), np.array([1.0, 4.0])
        read = analysis.on_rays(x, y, np.array([plane, -plane]), (1.0, 0.5), angles, distances)
        expected = [
            [2.0 * (1.0 - r * np.cos(a)) + 3.0 * (0.5 + r * np.sin(a)) for r in distances] for a in angles
        ]
        np.testing.assert_allclose(read, [expected, np.negative(expected)])

    def test_flux_of_a_dipole(self):
        """Integral of M / r^3 r dr = M (1 / inner - 1 / outer), between the points of the profile."""
        r = np.arange(6.0, 14.0, 0.01)
        flux = analysis.flux_through_sector(r, 5120.0 / r**3, 0.5, 6.403, 11.507)
        self.assertAlmostEqual(flux, 0.5 * 5120.0 * (1 / 6.403 - 1 / 11.507), places=2)


class LookTest(unittest.TestCase):
    """mercury_3d_look.py through pharesee's own reader, on the start of the deck in a smaller box."""

    shock_distance = 20.0
    run_parameters = replace(SMALL3D, downstream=36.0, half_width=40.0, upstream=30.0)

    @classmethod
    def setUpClass(cls):
        directory = tempfile.TemporaryDirectory()
        cls.addClassCleanup(directory.cleanup)
        cls.path = Path(directory.name)
        MadeUpRun(cls.path, cls.run_parameters, cls.shock_distance, compress_field=False)
        cls.history = look.equatorial_history(Run(str(cls.path)), cls.run_parameters, [0.0, 1.0, 2.0, 3.0])

    def test_boundaries_are_planes(self):
        """At distance / cos(angle) in a sector: the shock, and the sheet of the start to a cell of level 1."""
        for sector, angle in enumerate(look.SECTORS):
            with self.subTest(degrees=np.degrees(angle)):
                shock = look.bow_shock(self.history, sector, (0.0, 3.0))
                magnetopause = look.magnetopause(self.history, self.run_parameters, sector, (0.0, 3.0))
                self.assertAlmostEqual(shock.distance * np.cos(angle), self.shock_distance, delta=0.25)
                self.assertAlmostEqual(magnetopause.distance * np.cos(angle), SMALL3D.standoff, delta=0.5)
                self.assertAlmostEqual(magnetopause.drift, 0.0)

    def test_flux_ahead_of_the_planet(self):
        """Of the dipole from the core on. Of its image and of the wind from the centre on: the core keeps their flux
        out. On the smooth front the dipoles are read at X, 0.31 d_i behind the middle of a front of 4."""
        R0, half_opening = SMALL3D.standoff, 0.5 * len(look.SECTORS) * look.SECTOR_OPENING
        angles = np.linspace(-half_opening, half_opening, 2001)
        total = 0.0
        for angle in angles:
            r = np.linspace(0.0, (R0 - 0.3125) / np.cos(angle), 1000)
            to_image = np.hypot(2.0 * R0 - r * np.cos(angle), r * np.sin(angle))
            of_dipole = M * (1.0 / np.sqrt(CORE**2 - OFFSET**2) - 1.0 / r[-1])
            of_image = np.trapezoid(M / to_image**3 * r, r)
            of_wind = 0.5 * (R0 / np.cos(angle)) ** 2
            total += of_dipole + of_image + of_wind
        expected = total * (angles[1] - angles[0])
        flux = look.dayside_flux(self.history, self.run_parameters, (0.0, 3.0))
        self.assertAlmostEqual(flux, expected, delta=0.02 * expected)

    def test_whole_script(self):
        look.look(self.path, window=(0.0, 3.0))
        self.assertTrue((self.path / "look" / "maps.png").exists())

    def test_a_window_without_dumps_is_refused(self):
        with self.assertRaisesRegex(ValueError, "t = 0 to 3"):
            look.look(self.path, window=(2.0, 4.0))


class RestartedRunTest(unittest.TestCase):
    """Dumps at 0, 1, 2, 3, killed; restarted from 2, dumps at 2, 3, 4, 5 with a shock elsewhere; a last part without
    any dump yet."""

    def test_each_time_is_read_in_the_last_part_that_has_it(self):
        class Restart(MadeUpRun):
            times = (2.0, 3.0, 4.0, 5.0)

        small = replace(SMOKE3D, half_width=36.0)
        with tempfile.TemporaryDirectory() as directory:
            MadeUpRun(directory, small, shock_distance=20.0)
            Restart(Path(directory) / "from_2", small, shock_distance=16.0)
            (Path(directory) / "from_5").mkdir()
            run = look.RunInParts(directory)
            np.testing.assert_allclose(run.times, np.arange(6.0))
            history = look.equatorial_history(run, small, run.times)
        for window, expected in (((0.0, 1.0), 20.0), ((2.0, 5.0), 16.0)):
            shock = look.bow_shock(history, look.NOSE, window)
            self.assertAlmostEqual(shock.distance, expected, delta=0.5)


class MagnetopauseFinderTest(unittest.TestCase):
    """Smooth profiles along a ray, the shock at 17, the density falling to 0.1 where the current of the magnetopause is."""

    r = np.arange(6.2, 30.0, 0.25)

    def find(self, magnetopause, sheath_current, density_inside=0.1):
        in_sheath = 0.5 * (1.0 + np.tanh(17.0 - self.r)) * 0.5 * (1.0 + np.tanh(self.r - magnetopause))
        inside = 0.5 * (1.0 + np.tanh(magnetopause - self.r))
        n = 1.0 + 1.62 * in_sheath + (density_inside - 1.0) * inside
        J = 1.0 / np.cosh(self.r - magnetopause) ** 2 + sheath_current / np.cosh((self.r - 15.0) / 0.7) ** 2
        return analysis.magnetopause_at_density_drop(self.r, n, J, shock=17.0, surface=8.34)

    def test_a_sheath_with_more_current(self):
        self.assertAlmostEqual(self.find(magnetopause=11.4, sheath_current=1.5), 11.4, delta=0.1)

    def test_an_eroded_magnetopause(self):
        self.assertAlmostEqual(self.find(magnetopause=9.3, sheath_current=0.2), 9.3, delta=0.1)

    def test_no_magnetopause(self):
        with self.assertRaisesRegex(ValueError, "stays above"):
            self.find(magnetopause=11.4, sheath_current=0.2, density_inside=1.5)

    def test_a_current_that_grows_to_the_surface(self):
        with self.assertRaisesRegex(ValueError, "not at the density drop"):
            r, n = self.r, np.where(self.r < 10.0, 0.1, 2.6)
            analysis.magnetopause_at_density_drop(r, n, 1.0 / r, shock=17.0, surface=8.34)


class ShockAroundTheAxis:
    """The density alone, 2.6 within 'distance_towards' an angle from the line through the dipole, 1 beyond."""

    def __init__(self, parameters, distance_towards):
        self.parameters, self.distance_towards = parameters, distance_towards

    def GetNi(self, _):
        return SimpleNamespace(finest=self.finest)

    def finest(self, box):
        x = np.array(box["x"])
        y, z = (np.arange(0.0, 2.0 * self.parameters.domain.half_width + 0.1, 0.5),) * 2
        _, y_dipole, z_dipole = self.parameters.dipole.position
        from_axis = np.meshgrid(y - y_dipole, z - z_dipole, indexing="ij")
        distance, angle = np.hypot(*from_axis), np.arctan2(*from_axis[::-1])
        density = np.where(distance < self.distance_towards(angle), 2.6, 1.0)
        return DensityGrid(x, y, z, np.broadcast_to(density, (x.size, *density.shape)))


class DensityGrid(SimpleNamespace):
    names = ("rho",)

    def __init__(self, x, y, z, data):
        super().__init__(x=x, y=y, z=z, data=data)

    def __getitem__(self, _):
        return self.data


class ShockRoundTheAxisTest(unittest.TestCase):
    def test_a_shock_held_by_the_sides_of_the_level(self):
        """25 d_i from the axis towards the corners, 23 towards the middle of the sides."""

        def distance_towards(angle):
            return 24.0 - np.cos(4.0 * angle)

        run = ShockAroundTheAxis(SMALL3D, distance_towards)
        for angles, expected in ((look.TOWARDS_THE_SIDES, 23.0), (look.TOWARDS_THE_CORNERS, 25.0)):
            found = look.shock_from_axis(run, SMALL3D, [0.0, 1.0], angles)
            np.testing.assert_allclose(found, expected, atol=0.5)


if __name__ == "__main__":
    unittest.main()
