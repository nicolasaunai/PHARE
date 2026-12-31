#!/usr/bin/env python3
"""
Checks of the 2D deck that need no run: python3 test_mercury_2d.py, a few seconds, one core.

Needs pyphare in the PYTHONPATH (<repo>/pyphare), no compiled module. What only a run can show is
listed in README.md, "To check at the first run".
"""

import contextlib
import io
import os
import shutil
import sys
import tempfile
import unittest
import warnings
from dataclasses import replace
from itertools import pairwise
from pathlib import Path
from unittest import mock

os.environ.setdefault("MPLBACKEND", "Agg")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import derive_bow_shock_2d as gas
import mercury_2d_borders as borders
import mercury_2d_look as look
import mercury_deck as deck
import mercury_level_edges as level_edges
import mercury_references as references
import numpy as np
from made_up_run import MadeUpRun, made_up_run_in_parts
from mercury_2d import DECK
from mercury_budget import Budget, BudgetError
from mercury_fields import MagnetosphereSides
from mercury_parameters import (
    BANDS,
    CASES,
    DENSITY_AT_REST,
    DENSITY_FLOOR,
    PLANET_MARGIN_CELLS,
    PLANET_RADIUS,
    SCAN,
    SHOWCASE,
    SOUTHWARD,
    STAIRCASES,
    TAG_BUFFER,
    WIND,
    Stair,
    variant,
)
from mercury_run_in_parts import RunInParts

import pyphare.pharein as ph
from pyphare.pharein.hybrid_time_step import dissipation_number_range
from pyphare.pharesee.run import Run

ROUND_OFF = 1e-10  # of fields of order 1 to 50, divided by cells of 1

# the scans of milestone M6
SCANS = (
    SCAN,
    variant(SCAN, has_core=False),
    variant(SCAN, refined_regions=(), measures_bow_shock=False),
    variant(SCAN, mantle_resistivity_factor=0.5),
    variant(SCAN, mantle_resistivity_factor=1.5),
    variant(SCAN, half_width_factor=1.25),
    variant(SCAN, time_step_factor=0.5, max_core_hours=200.0),
    variant(SCAN, dipole_strength_factor=0.7),
    variant(SCAN, dipole_strength_factor=1.4, max_core_hours=150.0),
    variant(
        SCAN, dipole_strength_factor=2.8, hyper_resistivity_factor=0.5, max_core_hours=350.0
    ),
)
ALL_RUNS = (*CASES.values(), *SCANS[1:])
RUNS_IN_BOXES = [run for run in ALL_RUNS if not run.nbr_band_levels]


def x_faces(parameters):
    """Where Bx is on level 0: open mesh of (x, y)."""
    (nx, ny), dx = parameters.cells, parameters.mesh_size
    return np.meshgrid(np.arange(nx + 1) * dx, (np.arange(ny) + 0.5) * dx, indexing="ij")


def y_faces(parameters):
    (nx, ny), dx = parameters.cells, parameters.mesh_size
    return np.meshgrid((np.arange(nx) + 0.5) * dx, np.arange(ny + 1) * dx, indexing="ij")


def cell_centres(parameters):
    (nx, ny), dx = parameters.cells, parameters.mesh_size
    return np.meshgrid((np.arange(nx) + 0.5) * dx, (np.arange(ny) + 0.5) * dx, indexing="ij")


def distance_to_planet(parameters, x, y):
    return np.hypot(x - parameters.centre[0], y - parameters.centre[1])


def every_staircase():
    """(level, stairs)"""
    return [item for layout in STAIRCASES.values() for item in layout.items()]


class BudgetTest(unittest.TestCase):
    def test_every_run_of_the_plan_passes(self):
        for parameters in ALL_RUNS:
            with self.subTest(parameters.name):
                Budget(parameters).check()

    def test_dissipation_number(self):
        """eta S dt = 15 * 8 * 0.004 = 0.48. The hyper-resistivity of an empty cell where |B| = 9.9
        is nu (9.9 / 0.1 + 1) = 100 nu = 1: S^2 dt = 0.256. The same on all levels."""
        budget = Budget(SHOWCASE)
        for level in range(3):
            self.assertAlmostEqual(budget.dissipation_number(9.9, level), 0.48 + 0.256, places=12)
        self.assertAlmostEqual(budget.dissipation_number(budget.largest_field_in_budget), 1.0)

    def test_the_damping_layer_counts_as_the_mantle(self):
        """With half the resistivity in the mantle, the largest one is the layer's."""
        self.assertEqual(Budget(variant(SCAN, mantle_resistivity_factor=0.5)).largest_resistivity, 15.0)
        self.assertEqual(Budget(variant(SCAN, mantle_resistivity_factor=1.5)).largest_resistivity, 22.5)

    def test_hyper_resistivity_holds_the_noise_at_a_level_edge(self):
        """0.0006 (B / n_H) dx^2 on each level, for all B and n: void, limiter on or off. The worst point
        is n = n_floor, B = n_floor / C, where the limiter comes on: the smallest nu gives there
        1 + C (n_floor + 0.1) / n_floor = 1 + 3 C times what is needed."""
        densities = np.r_[0.0, np.geomspace(1e-4, 20.0, 400), DENSITY_FLOOR]
        for case in (*CASES.values(), variant(SCAN, time_step_factor=0.5)):
            smallest = references.smallest_hyper_resistivity(case.mesh_size, DENSITY_FLOOR)
            C = case.limiter_constant
            fields = np.r_[np.geomspace(1e-3, 60.0, 400), DENSITY_FLOOR / C]
            B, n = np.meshgrid(fields, densities)
            n_H = np.maximum(np.maximum(n, DENSITY_FLOOR), C * B)
            for level in range(case.nbr_levels):
                applied = references.spatial_hyper_resistivity_factor(B, n) * smallest / 4**level
                needed = 0.0006 * B / n_H * case.mesh_size_of(level) ** 2
                with self.subTest(case.name, level=level):
                    self.assertAlmostEqual(np.min(applied / needed), 1.0 + 3.0 * C, places=9)
            self.assertAlmostEqual(Budget(case).hyper_resistivity_margin, 0.01 / 0.0018)

    def test_whistler_numbers(self):
        budget = Budget(SCAN)
        self.assertAlmostEqual(budget.whistler_number(1.0, 1.0, limited=False), 0.016)
        self.assertAlmostEqual(budget.whistler_number(10.0, 0.0, limited=True), 1.0)

    def test_limiter_radius_is_where_the_field_reaches_the_density(self):
        budget = Budget(SCAN)
        n = 0.3
        r = budget.limiter_radius(n)
        M, R0 = SCAN.dipole_strength, SCAN.standoff
        self.assertLess(r, R0)
        self.assertAlmostEqual(SCAN.limiter_constant * M * (1 / r**2 + 0.557 / R0**2), n)

    def test_limiter_is_off_at_the_start_and_at_the_magnetopause(self):
        """At t = 0 the plasma is denser than C |B| at the surface already. Just inside the
        subsolar magnetopause |B| = sqrt(2) V, so the limiter acts below n = 0.11 there."""
        budget = Budget(SCAN)
        self.assertLess(SCAN.limiter_constant * budget.largest_surface_field, DENSITY_AT_REST)
        self.assertAlmostEqual(
            SCAN.limiter_constant * references.ram_pressure_field(WIND.V), 0.113, 3
        )

    def test_broken_budgets_are_refused(self):
        for changes, message in (
            ({"mantle_resistivity_factor": 2.0}, "dissipation number"),
            ({"hyper_resistivity_factor": 2.2}, "dissipation number"),
            ({"hyper_resistivity_factor": 0.17}, "hyper-resistivity"),
            ({"half_width_factor": 0.8}, "side faces"),
            ({"upstream_length": 1.7}, "inflow face"),  # 37 d_i, the nose stands at 38.9
            ({"run_length": 20.0}, "settling times"),
            ({"max_core_hours": 10.0}, "core-hours"),
            ({"downstream_length": 1.8}, "damping layer"),
        ):
            with self.subTest(message), self.assertRaisesRegex(BudgetError, message):
                Budget(replace(SCAN, **changes)).check()

    def test_a_dipole_too_weak_for_the_start_is_a_broken_budget(self):
        with self.assertRaisesRegex(BudgetError, "the start needs more than 17.0"):
            Budget(variant(SCAN, dipole_strength_factor=0.5))
        Budget(variant(SCAN, dipole_strength_factor=0.7)).check()

    def test_a_shock_on_a_coarse_mesh_is_refused(self):
        with self.assertRaisesRegex(BudgetError, "bow shock is on a mesh of 2"):
            Budget(replace(SCAN, mesh_size=2.0)).check()
        self.assertEqual(Budget(SCAN).mesh_at_the_nose, 1.0)
        self.assertEqual(Budget(SHOWCASE).mesh_at_the_nose, 1.0)
        with mock.patch.dict(STAIRCASES["staircase"], {1: (Stair(-45, 55, -42, 42),)}):
            self.assertEqual(Budget(SHOWCASE).mesh_at_the_nose, 0.5)

    def test_cost_of_the_showcase(self):
        """Counted by hand for one step of level 0, density 1.3 on it and 0.75 on the others."""
        cell_steps = 154 * 522 + 4 * SHOWCASE.nbr_cells(1) + 16 * SHOWCASE.nbr_cells(2)
        ions = 50 * (1.3 * 154 * 522 + 0.75 * (cell_steps - 154 * 522))
        seconds = ions * 0.31e-6 + cell_steps * 26e-6
        budget = Budget(SHOWCASE)
        self.assertAlmostEqual(budget.core_hours[0], seconds * SHOWCASE.nbr_steps / 3600)

    def test_gap_before_the_damping_layer(self):
        """The layer begins 57 d_i behind the planet."""
        for case, gap in ((SHOWCASE, 2.0), (SCAN, 37.0), (variant(SCAN, refined_regions=()), 42.0)):
            with self.subTest(case.name):
                self.assertAlmostEqual(Budget(case).gap_before_outflow_layer, gap)

    def test_cost_of_the_stopped_base_run(self):
        """Same levels as now, 16 ranks, 6460 s for 16640 steps: 28.7 core-hours."""
        measured = 28.7 * SCAN.nbr_steps / 16640
        lowest, highest = Budget(SCAN).core_hours
        self.assertTrue(0.9 * lowest < measured < 1.1 * highest, (lowest, measured, highest))


def straight_front(x, y, degrees):
    """100 d_i long, through (x, y), its normal turned by 'degrees' from the wind's direction."""
    angle = np.radians(degrees)
    half = 50.0 * np.array((-np.sin(angle), np.cos(angle)))
    return level_edges.Front.along("front", [np.array((x, y)) - half, np.array((x, y)) + half])


class SouthwardFieldTest(unittest.TestCase):
    """A part of the wind's field in the plane, against the planet's at its equator."""

    def test_the_wind_keeps_its_mach_number(self):
        self.assertEqual(SCAN.IMF, (0.0, 0.0, 1.0))
        self.assertEqual(variant(SCAN, southward_IMF=1.0).IMF, (0.0, -1.0, 0.0))
        np.testing.assert_allclose(SOUTHWARD.IMF, (0.0, -0.5, np.sqrt(0.75)))
        self.assertEqual(variant(SCAN, IMF_along_wind=-1.0).IMF, (-1.0, 0.0, 0.0))
        with self.assertRaisesRegex(ValueError, "strength"):
            variant(SCAN, IMF_along_wind=0.9, southward_IMF=0.9)

    def test_a_northward_field_is_refused(self):
        for value in (-0.1, 1.1):
            with self.subTest(value), self.assertRaisesRegex(ValueError, "between 0 and 1.*northward"):
                variant(SCAN, southward_IMF=value)

    def test_a_conducting_core_is_refused_for_longer_than_the_closed_flux_ahead_of_it_lasts(self):
        """From the core, at 12, to the front at R0. A_z is -M / 12 on the core. On the front the dipole and its image
        cancel, and what the taper asks to be 0 at the planet's centre is left: -M / (2 R0) - b R0. The flux is 75 for
        b = 0.5, and the wind brings V b = 2.5 per unit time."""
        with_core = replace(SOUTHWARD, has_core=True)
        M, R0, b = with_core.dipole_strength, with_core.standoff, 0.5
        flux = M / 12 - M / (2 * R0) - b * R0
        lasts = Budget(with_core).time_to_open_the_day_side
        self.assertAlmostEqual(lasts, flux / 2.5, delta=0.03 * lasts)  # the front is not a step
        with self.assertRaisesRegex(BudgetError, "core.*no steady state.*--no-core"):
            Budget(with_core).check()
        in_R0_over_V = lasts * WIND.V / with_core.standoff
        Budget(replace(with_core, run_length=0.9 * in_R0_over_V)).check()

    def test_a_field_out_of_the_plane_opens_nothing(self):
        self.assertEqual(Budget(SCAN).time_to_open_the_day_side, np.inf)

    def test_level_1_leaves_room_for_a_magnetopause_that_moves_in(self):
        """Steps along the tail, inside the magnetopause measured without reconnection and clear of it, are too near to
        a smaller one."""
        Budget(SOUTHWARD).check()
        fronts = Budget(SOUTHWARD).cells_to_fronts(1)
        self.assertIn(level_edges.ERODED_MAGNETOPAUSE, fronts)
        self.assertNotIn(level_edges.ERODED_MAGNETOPAUSE, Budget(SHOWCASE).cells_to_fronts(1))
        *ahead_and_around, tail = SOUTHWARD.stairs(1)
        wider_tail = (*ahead_and_around, replace(tail, south=-20, north=26))
        with mock.patch.dict(STAIRCASES["long staircase"], {1: wider_tail}):
            broken = Budget(SOUTHWARD).broken()
            self.assertTrue(any("may hold the eroded magnetopause" in budget for budget in broken), broken)
            self.assertFalse(any("may hold the magnetopause" in budget for budget in broken), broken)

    def test_the_shock_stays_under_the_side_faces_of_a_longer_box(self):
        """160 d_i from the axis 77 d_i behind the planet, then 0.82 per d_i."""
        self.assertAlmostEqual(Budget(SCAN).measured_shock_height_at_outflow, 160.0, delta=0.5)
        height = Budget(SOUTHWARD).measured_shock_height_at_outflow
        self.assertAlmostEqual(height, 160.0 + 0.82 * 76.0, delta=1.0)
        self.assertLess(height, SOUTHWARD.domain.half_width - 30.0)

    def test_the_tail_has_room_before_the_damping_layer(self):
        self.assertGreater(Budget(SOUTHWARD).gap_before_outflow_layer, 20.0)
        self.assertGreater(SOUTHWARD.stairs(1)[-1].ends, 100.0)


class LevelEdgeTest(unittest.TestCase):
    """No border of a refined level parallel to a slow front within 5 cells of the coarser level."""

    BOX = (Stair(-20, 30, -10, 10),)

    def test_distance_to_a_border_on_either_side_of_it(self):
        for x in (-23.0, -17.0):
            with self.subTest(x=x):
                front = straight_front(x, 0.0, 0.0)
                self.assertAlmostEqual(level_edges.cells_to_front(front, self.BOX, 1.0), 3.0)
                self.assertAlmostEqual(level_edges.cells_to_front(front, self.BOX, 0.5), 6.0)

    def test_each_side_of_a_level_is_a_border(self):
        """Fronts 2 d_i outside the box, along each side."""
        for x, y, degrees in ((-22, 0, 0), (32, 0, 0), (5, -12, 90), (5, 12, 90)):
            with self.subTest(x=x, y=y):
                front = straight_front(x, y, degrees)
                self.assertAlmostEqual(level_edges.cells_to_front(front, self.BOX, 1.0), 2.0)

    def test_a_front_goes_through_borders_that_lie_across_it(self):
        """Through the south and north sides, 25 d_i from the two others, which are parallel to it."""
        through_the_middle = straight_front(5.0, 0.0, 0.0)
        self.assertAlmostEqual(level_edges.cells_to_front(through_the_middle, self.BOX, 1.0), 25.0)

    def test_parallel_means_less_than_50_degrees(self):
        """A front through the middle of the upstream side, tilted."""
        for degrees, held in ((49.0, True), (-49.0, True), (51.0, False), (-51.0, False)):
            with self.subTest(degrees=degrees):
                cells = level_edges.cells_to_front(
                    straight_front(-20.0, 0.0, degrees), (Stair(-20, 30, -40, 40),), 1.0
                )
                self.assertEqual(cells < 0.1, held)

    def test_a_front_that_passes_a_corner(self):
        """3 d_i ahead of the upstream side but 4 above its end: 5 d_i away from the corner."""
        above_the_corner = level_edges.Front(
            "front", np.array([(-23.0, 14.0)]), np.array([(-1.0, 0.0)])
        )
        self.assertAlmostEqual(level_edges.cells_to_front(above_the_corner, self.BOX, 1.0), 5.0)

    def test_what_two_stairs_share_is_not_a_border(self):
        """A front on the seam: the level is there on both sides. Where a step sticks out, it is a border."""
        on_the_seam = level_edges.Front.along("front", [(0.0, -9.0), (0.0, 9.0)])
        same_height = (Stair(-20, 0, -10, 10), Stair(0, 30, -10, 10))
        self.assertAlmostEqual(level_edges.cells_to_front(on_the_seam, same_height, 1.0), 20.0)
        for step in (Stair(0, 30, -10, 15), Stair(0, 30, -15, 10), Stair(0, 30, -10, 5)):
            with self.subTest(step):
                ends = sorted((10, step.north) if step.north != 10 else (step.south, -10))
                on_the_step = level_edges.Front.along("front", [(0.0, ends[0]), (0.0, ends[1])])
                cells = level_edges.cells_to_front(on_the_step, (same_height[0], step), 1.0)
                self.assertAlmostEqual(cells, 0.0)

    def test_against_the_runs_with_an_edge_ahead_of_the_nose(self):
        """The nose only. scan3: held at 33. edge_27: went through. edge_45: as without any edge. 42 was not run:
        3 d_i ahead of the place where the shock stands."""
        _, *shocks = level_edges.slow_fronts(SCAN)
        for edge, clear in ((27, True), (33, False), (42, False), (45, True)):
            with self.subTest(edge=edge):
                box = (Stair(-edge, 20, -10, 16),)
                cells = min(level_edges.cells_to_front(shock, box, 1.0) for shock in shocks)
                self.assertEqual(cells >= level_edges.NEAREST_BORDER_CELLS, clear)

    def test_the_showcase_is_clear_of_every_front(self):
        budget = Budget(SHOWCASE)
        for level in (1, 2):
            for front, cells in budget.cells_to_fronts(level).items():
                with self.subTest(front, level=level):
                    self.assertGreater(cells, 5.0)

    def test_stairs_that_forget_that_the_dipole_is_north_of_the_centre(self):
        """The first trial of these stairs: a step of level 2 on the magnetopause, one of level 1 a cell from it."""
        first_trial = {
            1: (Stair(-26, -20, -12, 12), Stair(-20, -9, -26, 26), Stair(-9, 55, -42, 42)),
            2: (Stair(-24, -19, -10, 10), Stair(-19, -7, -20, 20), Stair(-7, 18, -29, 29), Stair(18, 43, -8, 8)),
        }  # fmt: skip
        with mock.patch.dict(STAIRCASES["staircase"], first_trial):
            budget = Budget(SHOWCASE)
            self.assertLess(budget.cells_to_fronts(1)["magnetopause"], 1.5)
            self.assertLess(budget.cells_to_fronts(2)["magnetopause"], 0.5)
            with self.assertRaisesRegex(BudgetError, "border of level 2 may hold the magnetopause"):
                budget.check()

    def test_the_stairs_are_for_one_dipole_strength(self):
        for factor, front in ((1.4, "magnetopause"), (0.9, "nose of the bow shock on its way out")):
            broken = Budget(variant(SHOWCASE, dipole_strength_factor=factor)).broken()
            with self.subTest(factor):
                self.assertTrue(any(f"may hold the {front}" in budget for budget in broken), broken)

    def test_the_box_of_scan_holds_the_shock_and_says_so(self):
        """Its budget is shown and accepted; without the exemption it is refused."""
        self.assertAlmostEqual(
            Budget(SCAN).cells_to_fronts(1)[level_edges.NOSE_ON_ITS_WAY_OUT], 33.0 - 32.3
        )
        self.assertIn("0.7 (nose of the bow shock on its way out); 5 wanted", Budget(SCAN).table())
        with self.assertRaisesRegex(BudgetError, "level 1 may hold the nose of the bow shock"):
            Budget(replace(SCAN, borders_may_hold_fronts=False)).check()

    def test_the_fronts_grow_with_the_standoff_around_the_dipole(self):
        """At twice the standoff every point is twice as far from the dipole, which stays 3 d_i north."""
        larger = variant(SCAN, dipole_strength_factor=2.8)
        size = larger.standoff / SCAN.standoff
        self.assertGreater(size, 1.5)
        for front, grown in zip(
            level_edges.slow_fronts(SCAN), level_edges.slow_fronts(larger), strict=True
        ):
            with self.subTest(front.name):
                begin, end = (points[[0, -1]] - (0.0, 3.0) for points in (front.points, grown.points))
                np.testing.assert_allclose(end, size * begin)
        *_, nose = level_edges.slow_fronts(larger)
        self.assertAlmostEqual(nose.points[0][1], 3.0)

    def test_without_the_steady_shock_the_magnetopause_is_still_checked(self):
        with self.assertRaisesRegex(BudgetError, "may hold the magnetopause"):
            Budget(
                variant(SHOWCASE, measures_bow_shock=False, dipole_strength_factor=1.4)
            ).check()

    def test_measured_fronts(self):
        """The tables against the numbers stated beside them."""
        measured = references.MeasuredFronts2D
        x, y = np.array(measured.MAGNETOPAUSE).T
        ahead = x < -3.4  # up to 70 degrees from the wind
        radius = np.hypot(x[ahead], y[ahead] - SCAN.planet.dipole_north_offset)
        self.assertAlmostEqual(np.mean(radius), 20.5, delta=0.1)
        self.assertAlmostEqual(np.std(radius), 1.1, delta=0.1)
        self.assertIn(measured.SUBSOLAR_MAGNETOPAUSE, measured.MAGNETOPAUSE)
        self.assertEqual(measured.DIPOLE, (0.0, SCAN.planet.dipole_north_offset))
        self.assertEqual(min(measured.BOW_SHOCK)[0], -measured.BOW_SHOCK_NOSE)
        # the shock is an arch without kinks, to 1 d_i
        steps_ahead = -np.diff(np.array(measured.BOW_SHOCK)[:, 0])
        self.assertTrue(np.all(np.diff(steps_ahead) < 1.0), steps_ahead)
        self.assertAlmostEqual(measured.STANDOFF, SCAN.standoff)
        self.assertAlmostEqual(measured.BOW_SHOCK_NOSE / measured.STANDOFF, 1.79, places=2)


class BordersInTheDumpsTest(unittest.TestCase):
    """mercury_2d_borders on circles round a dipole at (80, 60): density 3 within 40 d_i, field in the plane within 20."""

    DIPOLE = np.array((80.0, 60.0))

    def frame(self, shock=40.0, magnetopause=20.0):
        x, y = np.arange(0.0, 161.0, 0.5), np.arange(-20.0, 141.0, 0.5)
        distance = np.hypot(*np.meshgrid(x - self.DIPOLE[0], y - self.DIPOLE[1], indexing="ij"))
        inside = (distance < magnetopause).astype(float)
        B = np.array([5.0 * inside, 0.0 * inside, 1.0 - inside])
        return look.Frame(0.0, x, y, 1.0 + 2.0 * (distance < shock), B, B, B, B)

    def test_fronts_are_found(self):
        for front, radius in zip(borders.fronts_on_rays(self.frame(), self.DIPOLE), (40.0, 20.0), strict=True):
            np.testing.assert_allclose(front.distances, radius, atol=0.5)

    def test_distance_to_the_parallel_border_only(self):
        """A square of 24 d_i: 4 from the magnetopause ahead of the dipole, where the side is parallel to it."""
        _, magnetopause = borders.fronts_on_rays(self.frame(), self.DIPOLE)
        everywhere = np.ones_like(borders.ANGLES, dtype=bool)
        front = borders.as_front(magnetopause, np.zeros(2), everywhere)
        sides = list(level_edges.borders([Stair(-24.0, 24.0, -24.0, 24.0)]))
        cells = borders.cells_to_borders(front, sides, coarse_mesh=0.5)
        ahead = borders.ANGLES == 0.0
        self.assertAlmostEqual(cells[ahead][0], 4.0 / 0.5, delta=1.0)
        self.assertTrue(np.all(cells[~ahead] > cells[ahead][0] - 0.5))

    def test_a_front_that_moves_fast_is_not_slow(self):
        (shock, magnetopause), (later_shock, later_magnetopause) = (
            borders.fronts_on_rays(self.frame(shock), self.DIPOLE) for shock in (40.0, 42.0)
        )
        self.assertFalse(np.any(borders.is_slow(shock, later_shock, elapsed=2.0)))
        self.assertTrue(np.all(borders.is_slow(shock, later_shock, elapsed=4.0)))
        self.assertTrue(np.all(borders.is_slow(magnetopause, later_magnetopause, elapsed=2.0)))


class GeometryTest(unittest.TestCase):
    def test_refined_levels_hold_the_planet_with_its_margin(self):
        for parameters in RUNS_IN_BOXES:
            for level in range(1, parameters.nbr_levels):
                with self.subTest(parameters.name, level=level):
                    margin = PLANET_MARGIN_CELLS * parameters.mesh_size_of(level)
                    stairs = parameters.stairs(level)
                    self.assertTrue(any(s.begins <= 0 <= s.ends and s.south < 0 < s.north for s in stairs))
                    nearest = min(b.distances_to(np.zeros((1, 2)))[0] for b in level_edges.borders(stairs))
                    self.assertGreaterEqual(nearest, PLANET_RADIUS + margin)

    def test_stairs_touch_and_end_on_whole_cells(self):
        for level, stairs in every_staircase():
            for stair in stairs:
                edges = np.array((stair.begins, stair.ends, stair.south, stair.north))
                cells = edges / SHOWCASE.mesh_size_of(level - 1)
                np.testing.assert_array_equal(cells, np.round(cells))
            for stair, following in pairwise(stairs):
                self.assertEqual(stair.ends, following.begins)
                self.assertLess(max(stair.south, following.south), min(stair.north, following.north))

    def test_boxes_are_where_the_stairs_are(self):
        """The nose of level 2: 24 to 19 d_i ahead of the centre, (77, 261); cells of 0.5, last one included."""
        self.assertEqual(SHOWCASE.refinement_boxes(2)[0], ((106, 498), (115, 555)))
        for level in (1, 2):
            area = sum((s.ends - s.begins) * (s.north - s.south) for s in STAIRCASES["staircase"][level])
            self.assertEqual(SHOWCASE.nbr_cells(level), area / SHOWCASE.mesh_size_of(level) ** 2)

    def test_unknown_region(self):
        with self.assertRaisesRegex(ValueError, "unknown region"):
            replace(SCAN, refined_regions=("bow shock",)).stairs(1)

    def test_level_1_is_inside_the_domain(self):
        """That a finer level is inside the coarser one is for pharein to say: SimulationTest."""
        for parameters in RUNS_IN_BOXES:
            if parameters.nbr_levels > 1:
                with self.subTest(parameters.name):
                    lower, upper = np.array(parameters.refinement_boxes(1)).transpose(1, 0, 2)
                    self.assertTrue(np.all(lower > 0) and np.all(upper < np.array(parameters.cells) - 1))

    def test_the_inflow_face_is_far_from_the_shock(self):
        self.assertGreater(SCAN.domain.upstream, 1.9 * Budget(SCAN).standing_nose)
        farthest_of_the_gas = max(references.BowShock2D.NOSE) * SCAN.standoff
        self.assertGreater(SCAN.domain.upstream, 1.2 * farthest_of_the_gas)

    def test_the_damping_layer_is_clear_of_the_planet_and_of_level_1(self):
        for parameters in ALL_RUNS:
            with self.subTest(parameters.name):
                layer_begins = (
                    parameters.cells[0] - parameters.outflow_layer_cells
                ) * parameters.mesh_size
                if parameters.refined_regions:
                    _, (last_refined_cell, _) = parameters.refinement_boxes(1)[-1]
                    level_1_ends = (last_refined_cell + 1) * parameters.mesh_size
                    self.assertGreater(layer_begins, level_1_ends)
                self.assertGreater(layer_begins, parameters.centre[0] + PLANET_RADIUS)

    def test_bands_stay_out_of_the_damping_layer(self):
        """Behind the last tag: the buffer, and one tile of the clustering, 8 cells too."""
        last_tag = max(ends for _, (ends, _) in (BANDS.magnetopause_band_region, BANDS.shock_band_region))
        level_1_ends = last_tag + 2 * TAG_BUFFER * BANDS.mesh_size
        self.assertLess(level_1_ends, (BANDS.cells[0] - BANDS.outflow_layer_cells) * BANDS.mesh_size)

    def test_dipole_clamp_is_strictly_in_the_core(self):
        for parameters in ALL_RUNS:
            with self.subTest(parameters.name):
                reach = parameters.planet.dipole_north_offset + parameters.dipole.uniform_radius
                gap = parameters.planet.core_radius - reach
                self.assertGreaterEqual(gap / parameters.mesh_size_of(parameters.nbr_levels - 1), 3)

    def test_strengths_of_the_readme(self):
        self.assertAlmostEqual(SCAN.dipole_strength, 1430, delta=0.5)
        self.assertAlmostEqual(variant(SCAN, has_core=False).dipole_strength, 1673, delta=0.5)
        for parameters in (SCAN, variant(SCAN, has_core=False)):
            self.assertAlmostEqual(parameters.standoff, 1.45 * PLANET_RADIUS, places=9)

    def test_standoff_with_core_is_the_fixed_point_of_the_induced_moment(self):
        M, a, R = 2000.0, 12.0, 20.0
        for _ in range(200):
            seen = references.strength_with_induced_moment(M, a, R, 2, 0.557)
            R = references.standoff_distance(seen, 5.0, 2, 2.0)
        self.assertAlmostEqual(references.standoff_with_core(M, 5.0, a, 0.557, 2.0), R, places=9)

    def test_dumps_are_on_the_time_steps(self):
        for parameters in ALL_RUNS:
            steps = np.array(parameters.dump_times) / parameters.time_step
            np.testing.assert_allclose(steps, np.round(steps), atol=1e-6)
            self.assertAlmostEqual(parameters.dump_times[-1], parameters.final_time)
            self.assertAlmostEqual(parameters.restart_times[-1], parameters.final_time)
            self.assertTrue(set(parameters.restart_times) <= set(parameters.dump_times))

    def test_first_dumps_of_smoke(self):
        """Every 0.05, the time step being 0.016: 3 steps. Then the regular dumps, 62 steps apart."""
        times = CASES["smoke"].dump_times
        np.testing.assert_allclose(times[:3], (0.0, 0.048, 0.096))
        np.testing.assert_allclose(np.diff(times[-3:]), 0.992)
        self.assertTrue(np.all(np.diff(times) > 0))


class StartOnTheDecksMeshTest(unittest.TestCase):
    def test_no_divergence_on_level_0(self):
        for parameters in (*CASES.values(), SCANS[-1]):
            with self.subTest(parameters.name):
                bx, by, _ = parameters.start.magnetic_functions()
                div = np.diff(bx(*x_faces(parameters)), axis=0) + np.diff(
                    by(*y_faces(parameters)), axis=1
                )
                self.assertLess(np.max(np.abs(div)) / parameters.mesh_size, ROUND_OFF)

    def test_nothing_in_the_core(self):
        """B1 is a difference over one cell: 0 half a cell inside the core."""
        for parameters in CASES.values():
            for component, points in zip(
                parameters.start.magnetic_functions(),
                (x_faces(parameters), y_faces(parameters), cell_centres(parameters)),
            ):
                r = distance_to_planet(parameters, *points)
                inside = r < parameters.planet.core_radius - 0.5 * parameters.mesh_size
                self.assertGreater(np.count_nonzero(inside), 0)
                np.testing.assert_array_equal(component(*points)[inside], 0.0)

    def test_no_field_crosses_the_plane(self):
        """The normal field left on it, over the field just behind it, sqrt(2) V: the middle of
        the smooth front is where the plane is, the field is 0 at its upstream edge."""
        start = SCAN.start
        _, y = x_faces(SCAN)
        y = y[0]
        upstream_edge = start.x_plane - 0.5 * start.transition_width - SCAN.mesh_size
        x = np.full_like(y, upstream_edge)
        Bx = start.magnetic_functions()[0](x, y) + SCAN_B0(x, y)[0]
        self.assertLess(np.max(np.abs(Bx)), ROUND_OFF)

    def test_total_field_and_plasma_are_the_winds_on_the_prescribed_faces(self):
        """Tangential E = -V x B is then uniform along each face: nothing moves the normal field."""
        for field in ({}, {"southward_IMF": 0.5}, {"southward_IMF": 1.0}, {"IMF_along_wind": 0.8, "southward_IMF": 0.6}):
            parameters = with_the_box_of_scan(**field)
            self.check_prescribed_faces(parameters.start, parameters.IMF)

    def check_prescribed_faces(self, start, IMF):
        _, length_y = (cells * SCAN.mesh_size for cells in SCAN.cells)
        along_x = (np.arange(SCAN.cells[0]) + 0.5) * SCAN.mesh_size
        along_y = (np.arange(SCAN.cells[1]) + 0.5) * SCAN.mesh_size
        faces = {
            "xlower": (0.0 * along_y, along_y),
            "ylower": (along_x, 0.0 * along_x),
            "yupper": (along_x, 0.0 * along_x + length_y),
        }
        for location, points in faces.items():
            with self.subTest(location, IMF=IMF):
                B1 = np.array([b(*points) for b in start.magnetic_functions()])
                total = B1 + SCAN_B0(*points)
                np.testing.assert_allclose(
                    total, np.outer(IMF, np.ones(points[0].size)), atol=ROUND_OFF
                )
                on_face = np.array([b(*points) for b in start.inflow_face_functions(location)])
                np.testing.assert_allclose(on_face, total - SCAN_B0(*points), atol=ROUND_OFF)
                np.testing.assert_allclose(start.density_function()(*points), 1.0)
                np.testing.assert_allclose(start.velocity_functions()[0](*points), WIND.V)

    def test_without_sides_the_normal_field_of_a_side_face_grows(self):
        """Why the start has sides. Ez = -V By imposed on the face with the By of the start gives
        dBy/dt = -V dBy/dx, constant in time: over the run it would exceed the IMF."""
        start = replace(SCAN.start, sides=None)
        x = np.linspace(0.0, SCAN.cells[0] * SCAN.mesh_size, 400)
        y = 0.0 * x
        By = start.magnetic_functions()[1](x, y) + SCAN_B0(x, y)[1]
        growth = WIND.V * np.max(np.abs(np.gradient(By, x))) * SCAN.final_time
        self.assertGreater(growth, 1.0)

    def test_sides_leave_the_magnetosphere_alone(self):
        """Up to 'inner', B1 is that of the start without sides."""
        x, y = cell_centres(SCAN)
        inside = np.abs(y - SCAN.centre[1]) < SCAN.start.sides.inner - SCAN.mesh_size
        without = replace(SCAN.start, sides=None)
        for confined, infinite in zip(
            SCAN.start.magnetic_functions(), without.magnetic_functions()
        ):
            np.testing.assert_allclose(
                confined(x, y)[inside], infinite(x, y)[inside], atol=ROUND_OFF
            )

    def test_exact_start_with_sides_is_the_limit_of_the_discrete_one(self):
        """The analytic curl and the difference of the potential agree to second order."""
        rng = np.random.default_rng(7)
        x = rng.uniform(1.0, SCAN.cells[0] - 1.0, 4000)
        y = rng.uniform(1.0, SCAN.cells[1] - 1.0, 4000)
        exact = np.array(
            [b(x, y) for b in replace(SCAN.start, mesh_size=None).magnetic_functions()]
        )

        def error(mesh):
            start = replace(SCAN.start, mesh_size=(mesh, mesh))
            return np.max(np.abs([b(x, y) for b in start.magnetic_functions()] - exact))

        self.assertAlmostEqual(np.log2(error(0.1) / error(0.05)), 2.0, delta=0.2)

    def test_a_southward_field_is_added_everywhere_outside_the_planet(self):
        """It makes no current: the start is the one without it, plus a uniform field."""
        southward = with_the_box_of_scan(southward_IMF=1.0).start
        without = replace(southward, wind=replace(southward.wind, IMF=(0.0, 0.0, 0.0)))
        for points, component, added in ((x_faces(SCAN), 0, 0.0), (y_faces(SCAN), 1, -1.0)):
            outside = distance_to_planet(SCAN, *points) > PLANET_RADIUS + SCAN.mesh_size
            difference = southward.magnetic_functions()[component](*points)
            difference = difference - without.magnetic_functions()[component](*points)
            np.testing.assert_allclose(difference[outside], added, atol=ROUND_OFF)

    def test_a_southward_field_adds_nothing_to_the_strongest_mantle(self):
        """The taper squeezes it between the core and the surface, against the field of the image."""
        surface = [Budget(with_the_box_of_scan(southward_IMF=b)).largest_surface_field for b in (0.0, 0.5, 1.0)]
        self.assertLess(max(surface[1:]), surface[0] + 1.0)

    def test_sides_out_of_order_are_refused(self):
        with self.assertRaises(ValueError):
            MagnetosphereSides(inner=10.0, outer=5.0)

    def test_signs(self):
        """Southward dipole: the field on the dayside equator points north, and is about twice
        the dipole's at the magnetopause."""
        x_subsolar = SCAN.centre[0] - SCAN.standoff + SCAN.start.transition_width
        point = np.array([x_subsolar]), np.array([SCAN.centre[1] + SCAN.planet.dipole_north_offset])
        By = SCAN.start.magnetic_functions()[1](*point) + SCAN_B0(*point)[1]
        distance = SCAN.standoff - SCAN.start.transition_width
        dipole_alone = SCAN.dipole_strength / distance**2
        self.assertTrue(1.0 < By[0] / dipole_alone < 2.0)


def with_the_box_of_scan(**changes):
    """No budget asked for."""
    return replace(SCAN, **changes)


def SCAN_B0(x, y):
    """The discrete curl PHARE makes on level 0 of the scan deck."""
    from mercury_fields import centred_curl

    return centred_curl(SCAN.dipole.potential, (x, y), (SCAN.mesh_size,) * 2)


class BowShockTest(unittest.TestCase):
    def test_numbers_of_the_references(self):
        """A mesh three times coarser gives the steady shock within 2 %, and the lag stated at
        SETTLING_TIME. The nose is there before the flanks."""
        for i, shape in enumerate(("circle", "open")):
            with self.subTest(shape):
                run = gas.flow_past(shape, gas.fast_mach(), 72.0, along=40, away=35)
                nose = references.BowShock2D.NOSE[i]
                height = references.BowShock2D.HEIGHT_DOWNSTREAM[i]
                steady_height = run.shock_height(references.BowShock2D.DOWNSTREAM)
                self.assertAlmostEqual(run.nose_distances[-1], nose, delta=0.02 * nose)
                self.assertAlmostEqual(steady_height, height, delta=0.02 * height)
                lagging = run.nose_distance(references.BowShock2D.SETTLING_TIME)
                self.assertAlmostEqual(lagging, run.nose_distances[-1], delta=0.035 * nose)

    def test_solver_against_the_measured_shock_of_a_cylinder(self):
        """gamma = 1.4: 1 + 0.386 exp(4.67 / M^2) = 1.56 (Billig 1967, a fit of measurements)."""
        mach = gas.fast_mach()
        run = gas.flow_past("circle", mach, 24.0, along=60, away=60, gamma=1.4)
        measured = 1.0 + 0.386 * np.exp(4.67 / mach**2)
        self.assertAlmostEqual(run.nose_distances[-1], measured, delta=0.03 * measured)

    def test_compression_on_the_axis_is_the_shock_relation_of_the_gas(self):
        """r = 3 M^2 / (2 + M^2) for gamma = 2: 2.59, against 2.62 with isothermal electrons."""
        mach = gas.fast_mach()
        self.assertAlmostEqual(3 * mach**2 / (2 + mach**2), 2.59, places=2)
        self.assertAlmostEqual(
            references.perpendicular_shock_compression(5.0, 0.65, 0.65), 2.62, places=2
        )


class SimulationTest(unittest.TestCase):
    """pharein takes every deck. Its dictionary is not written: that needs the compiled dictator."""

    def tearDown(self):
        ph.global_vars.sim = None

    def declare(self, parameters, **restart):
        ph.global_vars.sim = None
        with (
            tempfile.TemporaryDirectory() as directory,
            warnings.catch_warnings(record=True) as caught,
        ):
            warnings.simplefilter("always")
            outputs = Path(directory)
            sim = deck.declare_simulation(parameters, outputs, outputs / "checkpoints", **restart)
        return sim, [str(warning.message) for warning in caught]

    def test_pharein_takes_every_run(self):
        for parameters in ALL_RUNS:
            with self.subTest(parameters.name):
                sim, warned = self.declare(parameters)
                self.assertEqual(sim.time_stepper.time_step_nbr, parameters.nbr_steps)
                self.assertAlmostEqual(sim.time_stepper.time_step, parameters.time_step)
                self.assertEqual(sim.max_nbr_levels, parameters.nbr_levels)
                self.assertAlmostEqual(
                    sim.electrons.hall_limiter_coefficient, parameters.limiter_constant
                )
                # The outflow face, and the resistivity of its layer: eta dt / dx^2 = 0.06, above the
                # 0.003 of pharein's warning, under the 0.24 found stable at milestone M0
                expected = ("open faces", "damping layer at 'xupper': η = 15")
                self.assertEqual(len(warned), len(expected), warned)
                for message, topic in zip(sorted(warned, reverse=True), expected):
                    self.assertIn(topic, message)

    def test_every_diagnostic_is_registered(self):
        """pharein prints the error of a refused diagnostic and goes on without it."""
        sim, _ = self.declare(SCAN)
        quantities = {diagnostic.quantity for diagnostic in sim.diagnostics.values()}
        self.assertEqual(
            quantities,
            {
                "/EM_E", "/EM_B", "/EM_B1", "/ions/charge_density", "/ions/bulkVelocity",
                "/absorbed_ions",
            },
        )  # fmt: skip
        sim, _ = self.declare(variant(SCAN, dump_particles=True))
        self.assertEqual(len(sim.diagnostics), 7)

    def test_patch_sizes(self):
        sim, _ = self.declare(variant(SHOWCASE, largest_patch=12))
        np.testing.assert_array_equal(sim.smallest_patch_size, 10)
        np.testing.assert_array_equal(sim.largest_patch_size, 12)

    def test_the_stairs_of_the_showcase_are_the_boxes_of_the_run(self):
        sim, _ = self.declare(SHOWCASE)
        for level in (1, 2):
            cells = sum(box.nCells() for box in sim.refinement_boxes[f"L{level - 1}"])
            self.assertEqual(4 * cells, SHOWCASE.nbr_cells(level))

    def test_bands(self):
        sim, _ = self.declare(BANDS)
        self.assertEqual((sim.refinement, sim.max_nbr_levels, sim.regrid), ("tagging", 3, "auto"))
        self.assertGreaterEqual(sim.regrid_margin, level_edges.NEAREST_BORDER_CELLS)
        nose = np.array(BANDS.centre) - (Budget(BANDS).standing_nose, 0.0)
        region = sim.tagging.regions["Bz"]
        self.assertTrue(np.all(np.less(region.lower, nose)) and np.all(np.less(nose, region.upper)))
        self.assertEqual(sim.tagging.finest_levels, {"Bz": 1})
        self.assertEqual(self.declare(variant(BANDS, nbr_band_levels=3))[0].max_nbr_levels, 4)

    def test_shock_of_the_start_leaves_level_2_while_it_is_fast(self):
        """Ahead of the dipole the last tag of the magnetopause is 22 d_i away at most, and the shock is fast as far as 27."""
        last_tag, fast_within, cells_of_a_tile = 22.0, 27.0, 8
        level_1_mesh = BANDS.mesh_size_of(1)
        tile = cells_of_a_tile * level_1_mesh
        dipole = BANDS.dipole.position[0]
        level_2_begins = tile * np.floor((dipole - last_tag - TAG_BUFFER * level_1_mesh) / tile)
        self.assertLess(dipole - level_2_begins, fast_within)

    def test_boxes_and_bands_do_not_mix(self):
        with self.assertRaisesRegex(ValueError, "boxes or bands"):
            variant(SHOWCASE, nbr_band_levels=1)

    def test_damping_layer(self):
        for parameters, cells in ((SCAN, 20), (CASES["smoke"], 10)):
            sim, _ = self.declare(parameters)
            self.assertEqual(
                sim.domain_boundaries["xupper"].damping_layer,
                {"thickness": cells, "eta_max": 15.0, "nu_max": 0.0},
            )

    def test_dissipation_against_pharein(self):
        """pharein takes the larger of the mantle's number and of the hyper-resistivity's, with the B and
        n of the start. The budget adds them, for a cell that has lost its ions: the stricter."""
        for parameters in CASES.values():
            sim, _ = self.declare(parameters)
            np.testing.assert_allclose(dissipation_number_range(sim), 0.48)
            # without the mantle's: the hyper-resistivity's
            sim, _ = self.declare(replace(parameters, mantle_resistivity_factor=1e-9))
            in_the_wind = 0.00256 * references.spatial_hyper_resistivity_factor(1.0, 1.0)
            _, at_the_surface = dissipation_number_range(sim)
            budget = Budget(parameters)
            bound = budget.dissipation_number(budget.largest_surface_field) - 0.48
            self.assertTrue(10 * in_the_wind < at_the_surface < bound, (at_the_surface, bound))

    def test_planet(self):
        sim, _ = self.declare(SCAN)
        self.assertEqual((sim.planet.core_radius, sim.planet.mantle_resistivity), (12.0, 15.0))
        sim, _ = self.declare(variant(SCAN, has_core=False))
        self.assertIsNone(sim.planet.core_radius)

    def test_open_side_faces(self):
        sim, _ = self.declare(variant(SCAN, side_faces="open"))
        self.assertEqual(sim.domain_boundaries["ylower"].type, "open")


# ----------------------------------------------------------------- the analysis, on a made-up run


class LookTest(unittest.TestCase):
    """mercury_2d_look.py through pharesee's own reader."""

    shock_distance = 62.0

    @classmethod
    def setUpClass(cls):
        directory = tempfile.TemporaryDirectory()
        cls.addClassCleanup(directory.cleanup)
        cls.path = Path(directory.name)
        MadeUpRun(cls.path, SCAN, shock_distance=cls.shock_distance)
        cls.run_ = Run(str(cls.path))
        cls.times = np.array(MadeUpRun.times)

    def test_boundaries(self):
        history = look.subsolar_history(self.run_, SCAN, self.times)
        shock, magnetopause = look.boundaries(history, SCAN, (0.0, 3.0))
        self.assertAlmostEqual(shock.distance, self.shock_distance, delta=0.1)
        # the middle of the sheet of the start, to a cell of level 1
        self.assertAlmostEqual(magnetopause.distance, SCAN.standoff, delta=0.5)
        self.assertAlmostEqual(magnetopause.drift, 0.0)

    def test_absorbed_flux(self):
        self.assertAlmostEqual(look.absorbed_flux(self.run_, (0.0, 3.0)), 0.2)

    def test_total_field_and_planet(self):
        frame = look.read_frame(self.run_, 3.0)
        at_dipole_equator = np.argmin(np.abs(frame.y - SCAN.centre[1] - 3.0))
        at_surface = np.argmin(np.abs(frame.x - SCAN.centre[0] - 16.0))
        self.assertGreater(frame.B[1, at_surface, at_dipole_equator], 5.0)
        self.assertEqual(frame.n.shape, frame.J[0].shape)
        planet_area = (
            np.count_nonzero(~look.outside_planet(SCAN, frame)) * SCAN.mesh_size_of(1) ** 2
        )
        self.assertAlmostEqual(planet_area, np.pi * PLANET_RADIUS**2, delta=5.0)

    def test_limiter_does_nothing_at_the_start(self):
        """Budget says so on the surface; here on every node."""
        frame = look.read_frame(self.run_, 0.0)
        self.assertFalse(look.limiter_map(SCAN, frame).any())
        self.assertEqual(look.lost_force(SCAN, frame), 0.0)

    def test_whole_script(self):
        look.look(self.path, window=(0.0, 3.0), movie=True)
        pictures = self.path / "look"
        self.assertTrue((pictures / "maps.png").exists() and (pictures / "subsolar.png").exists())
        self.assertEqual(len(list((pictures / "movie").glob("*.png"))), len(MadeUpRun.times))
        if keep := os.environ.get("MERCURY_KEEP_PICTURES"):
            shutil.copytree(pictures, keep, dirs_exist_ok=True)


class RestartedRunTest(unittest.TestCase):
    """The scripts read a run and what '--restart' added to it, each time in the last part that has it."""

    @classmethod
    def setUpClass(cls):
        directory = tempfile.TemporaryDirectory()
        cls.addClassCleanup(directory.cleanup)
        cls.path = Path(directory.name)
        made_up_run_in_parts(cls.path, SCAN, shock_distances=(62.0, 50.0))

    def test_first_look(self):
        with contextlib.redirect_stdout(io.StringIO()) as printed:
            look.look(self.path)
        self.assertIn("t = 3.75 to 5,", printed.getvalue())  # the last quarter of the two parts

    def test_the_shock_moves_at_the_restart(self):
        run = RunInParts(self.path)
        history = look.subsolar_history(run, SCAN, run.times)
        for window, expected in (((0.0, 1.0), 62.0), ((2.0, 5.0), 50.0)):
            shock, _ = look.boundaries(history, SCAN, window)
            self.assertAlmostEqual(shock.distance, expected, delta=0.1)

    def test_what_the_planet_absorbs_goes_on(self):
        absorbed = RunInParts(self.path).GetAbsorbedIons("protons")
        np.testing.assert_allclose(absorbed.times, np.arange(6.0))
        np.testing.assert_allclose(absorbed.mass, MadeUpRun.absorbed_per_time * absorbed.times)
        self.assertEqual(absorbed.momentum.shape, (6, 3))

    def test_borders(self):
        with contextlib.redirect_stdout(io.StringIO()):
            seen = borders.look(self.path, (0.0, np.inf), every=1)
        for dumps in seen.values():
            self.assertEqual([time for time, _, _ in dumps], [0.0, 1.0, 2.0, 3.0, 4.0, 5.0])


class CommandLineTest(unittest.TestCase):
    def parameters(self, *arguments):
        return deck.parameters_from(DECK, deck.parse_arguments(DECK, arguments))

    def test_options(self):
        parameters = self.parameters(
            "--case", "scan", "--no-core", "--dipole-strength-factor", "1.4", "--no-fine-level"
        )
        self.assertFalse(parameters.has_core)
        self.assertEqual(parameters.nbr_levels, 1)
        self.assertEqual(
            parameters.name,
            "scan_dipole_strength_factor-1.4_has_core-False_refined_regions-none",
        )

    def test_the_finest_level_of_the_showcase_can_be_dropped(self):
        for case in ("showcase", "bands"):
            self.assertEqual(self.parameters("--case", case, "--no-fine-level").nbr_levels, 2)

    def test_patches_for_more_ranks(self):
        parameters = self.parameters("--case", "showcase", "--largest-patch", "12")
        self.assertEqual((SHOWCASE.largest_patch, parameters.largest_patch), (40, 12))
        self.assertEqual(parameters.stairs(2), SHOWCASE.stairs(2))

    def test_southward_field(self):
        parameters = self.parameters("--case", "southward", "--southward-IMF", "1")
        self.assertEqual(parameters.IMF, (0.0, -1.0, 0.0))
        self.assertEqual(parameters.name, "southward_southward_IMF-1")

    def test_the_case_alone_is_the_case(self):
        for name, case in CASES.items():
            self.assertEqual(self.parameters("--case", name), case)

    def test_parameters_are_read_back(self):
        for parameters in ALL_RUNS:
            with tempfile.TemporaryDirectory() as directory:
                deck.save_parameters(parameters, Path(directory))
                self.assertEqual(DECK.load_parameters(directory), parameters)

    def test_a_directory_holds_one_run(self):
        with tempfile.TemporaryDirectory() as directory:
            outputs = Path(directory)
            deck.refuse_to_mix_runs(outputs)
            deck.save_parameters(SCAN, outputs)
            with self.assertRaises(FileExistsError):
                deck.refuse_to_mix_runs(outputs)

    def test_checkpoints_after_the_restart_only(self):
        options = deck.restart_options(SCAN, Path("x"), restart_time=SCAN.restart_times[1])
        self.assertEqual(options["timestamps"], SCAN.restart_times[2:])


if __name__ == "__main__":
    unittest.main()
