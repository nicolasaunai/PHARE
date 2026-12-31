#!/usr/bin/env python3
"""
Checks of the Mercury Python helpers: sympy and numpy, no compiled PHARE module.

    python3 tests/functional/mercury/test_mercury_python.py

Each formula is checked against something that does not use it: sympy expressions written apart
(derive_start_field.py), eigenvalues of finite-difference matrices, an integrated shock profile,
values computed by hand.
"""

# ruff: noqa: E402
import os

# one core only: the eigenvalue tests would otherwise take the whole machine
for threads in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[threads] = "1"

import importlib.util
import inspect
import unittest
import unittest.mock
from math import cos, pi, sin, sqrt

import mercury_analysis as analysis
import mercury_fields as fields
import mercury_references as references
import mercury_units as units
import numpy as np

# not in requirements.txt
needs_sympy = unittest.skipUnless(importlib.util.find_spec("sympy"), "sympy is not installed")

RADIUS = 15.0
CORE_RADIUS = 12.0
NORTH_OFFSET = 3.0
STANDOFF = 21.75
TRANSITION = 2.0
IMF = (0.3, -0.5, 0.8)
WIND_SPEED = 5.0
CENTRE = {2: (50.0, 40.0), 3: (50.0, 40.0, 45.0)}
STRENGTH = {2: 1480.0, 3: 10.0 * RADIUS**3}


def make_start(ndim, mesh_size=None, IMF=IMF, wind_density=1.0, sides=None):
    planet = fields.Planet(CENTRE[ndim], RADIUS, CORE_RADIUS, NORTH_OFFSET)
    return fields.ImageDipoleStart(
        planet=planet,
        dipole=fields.planet_dipole(planet, STRENGTH[ndim], uniform_radius=0.5 * CORE_RADIUS),
        wind=fields.Wind(V=WIND_SPEED, IMF=IMF, density=wind_density),
        x_plane=CENTRE[ndim][0] - STANDOFF,
        transition_width=TRANSITION,
        density_at_rest=0.1,
        mesh_size=mesh_size,
        sides=sides,
    )


def points_around(ndim, n, x_range, rng, transverse_range=(-35.0, 35.0)):
    """Random points relative to the planet's centre, shape (ndim, n)."""
    x = rng.uniform(*x_range, n)
    return np.array([x, *rng.uniform(*transverse_range, (ndim - 1, n))])


def absolute(ndim, relative_points):
    return relative_points + np.array(CENTRE[ndim])[:, None]


def evaluate(functions, coordinates):
    return np.array([function(*coordinates) for function in functions])


def face_centres(component, lower, cells, mesh_size):
    """Coordinates of the faces that carry B_component on a Yee mesh."""
    axes = [
        low + dx * (np.arange(n + 1) if direction == component else np.arange(n) + 0.5)
        for direction, (low, n, dx) in enumerate(zip(lower, cells, mesh_size))
    ]
    return np.meshgrid(*axes, indexing="ij")


def yee_divergence(functions, lower, cells, mesh_size):
    """The discrete div B in every cell of the box."""
    return sum(
        np.diff(functions[c](*face_centres(c, lower, cells, mesh_size)), axis=c) / dx
        for c, dx in enumerate(mesh_size)
    )


class UnitsTest(unittest.TestCase):
    """Aizawa case (a): n = 30 cm-3, V = 400 km/s, B = 20 nT, Tp = Te = 21.5 eV."""

    def setUp(self):
        self.wind = units.AIZAWA_2021_CASE_A
        self.phare = units.PhareUnits.of(self.wind)
        self.normalised = units.NormalisedWind.of(self.wind)

    def test_units_match_the_textbook_numbers(self):
        # NRL formulary: V_A = 21.8 B[nT] / sqrt(n) km/s, d_i = 228 / sqrt(n) km,
        # Omega_ci = 0.0958 B[nT] rad/s
        self.assertAlmostEqual(self.phare.velocity_km_s, 21.8 * 20 / sqrt(30), delta=0.1)
        self.assertAlmostEqual(self.phare.length_km, 228 / sqrt(30), delta=0.1)
        self.assertAlmostEqual(self.phare.time_s, 1 / (0.0958 * 20), delta=0.001)

    def test_dimensionless_numbers_of_the_case(self):
        self.assertAlmostEqual(self.normalised.M_A, 5.02, places=2)
        # beta = n k T / (B^2 / 2 mu0) = 30e6 * 21.5 * 1.602e-19 / 1.592e-10 Pa
        self.assertAlmostEqual(self.normalised.beta_i, 0.649, places=3)
        self.assertEqual(self.normalised.beta_i, self.normalised.beta_e)
        self.assertAlmostEqual(self.normalised.fast_mach(), 3.48, places=2)
        self.assertAlmostEqual(self.normalised.ion_vth, sqrt(0.649 / 2), places=3)

    def test_fast_mach_adds_both_temperatures(self):
        wind = units.NormalisedWind(V=6.0, Ti=0.2, Te=1.0)
        self.assertAlmostEqual(wind.fast_mach(gamma=5 / 3), 6.0 / sqrt(3.0))

    def test_planet_of_the_case(self):
        self.assertAlmostEqual(units.mercury_radius_in_di(self.wind), 58.7, places=1)
        B_eq = units.equatorial_surface_field(self.wind, units.DIPOLE_AIZAWA_2021_NT)
        self.assertEqual(B_eq, 10.0)

    def test_scaled_planet_keeps_the_proportions(self):
        planet = units.ScaledPlanet(radius=15.0)
        self.assertAlmostEqual(planet.core_radius, 12.0)
        self.assertAlmostEqual(planet.dipole_north_offset, 3.0)

    def test_resistivity_unit(self):
        # mu0 V_A d_i = 1.2566e-6 * 7.965e4 * 4.157e4
        self.assertAlmostEqual(self.phare.resistivity_ohm_m, 4161, delta=2)


class DipoleTest(unittest.TestCase):
    def dipole(self, ndim):
        return make_start(ndim).dipole

    def equator(self, ndim, distance):
        x, *transverse = self.dipole(ndim).position
        return [np.array([c]) for c in (x - distance, *transverse)]

    def test_potential_is_the_one_of_the_cpp_updater(self):
        """A literal copy of ExternalFieldUpdaterDipole::potential, inside and outside 'radius'."""

        def cpp_potential(ndim, r, moment, radius):
            r_squared = max(sum(c * c for c in r), radius * radius)
            if ndim == 2:
                factor = 1.0 / (2.0 * pi)
                return [0, 0, factor * (moment[0] * r[1] - moment[1] * r[0]) / r_squared]
            factor = 1.0 / (4.0 * pi)
            following = [((i + 1) % 3, (i + 2) % 3) for i in range(3)]
            return [
                factor * (moment[j] * r[k] - moment[k] * r[j]) / (r_squared * sqrt(r_squared))
                for j, k in following
            ]

        rng = np.random.default_rng(1)
        for ndim in (2, 3):
            dipole = self.dipole(ndim)
            for r in rng.uniform(-12, 12, (20, ndim)):
                point = [np.array([c + c0]) for c, c0 in zip(r, dipole.position)]
                expected = cpp_potential(ndim, r, dipole.moment, dipole.uniform_radius)
                np.testing.assert_allclose(dipole.potential(*point)[:, 0], expected, rtol=1e-12)

    def test_equatorial_field_points_north_with_the_asked_strength(self):
        for ndim in (2, 3):
            north = ndim - 1
            B = self.dipole(ndim).field(*self.equator(ndim, distance=RADIUS))[:, 0]
            expected = np.zeros(3)
            expected[north] = STRENGTH[ndim] / RADIUS**ndim
            np.testing.assert_allclose(B, expected, atol=1e-13)
        self.assertAlmostEqual(expected[2], 10.0)  # dipole_strength(10, R, 3) = 10 R^3

    def test_strength_and_moment(self):
        self.assertAlmostEqual(fields.dipole_strength(10.0, 15.0, 2), 2250.0)
        self.assertAlmostEqual(fields.dipole_strength(10.0, 15.0, 3), 33750.0)
        np.testing.assert_allclose(fields.phare_moment(1480.0, 2), (0, -9299.114), rtol=1e-6)
        np.testing.assert_allclose(fields.phare_moment(33750.0, 3), (0, 0, -424115.0), rtol=1e-6)

    def test_field_is_the_curl_of_the_potential_and_has_no_curl(self):
        rng = np.random.default_rng(2)
        step = 1e-3
        for ndim in (2, 3):
            dipole = self.dipole(ndim)
            directions = rng.normal(size=(ndim, 200))
            directions /= np.linalg.norm(directions, axis=0)
            distances = np.concatenate([rng.uniform(1, 5.9, 100), rng.uniform(6.1, 40, 100)])
            points = directions * distances + np.array(dipole.position)[:, None]
            B = dipole.field(*points)
            scale = np.max(np.linalg.norm(B, axis=0))

            curl_A = fields.centred_curl(dipole.potential, points, (step,) * ndim)
            np.testing.assert_allclose(curl_A, B, atol=1e-6 * scale)
            curl_B = fields.centred_curl(dipole.field, points, (step,) * ndim)
            self.assertLess(np.max(np.abs(curl_B)), 1e-6 * scale)

    def test_uniform_part_must_stay_in_the_core(self):
        planet = fields.Planet(CENTRE[2], RADIUS, CORE_RADIUS, NORTH_OFFSET)
        fields.planet_dipole(planet, 1.0, uniform_radius=9.0)
        for uniform_radius in (0.0, 9.1):
            with self.assertRaises(ValueError):
                fields.planet_dipole(planet, 1.0, uniform_radius)


class ImageDipoleStartTest(unittest.TestCase):
    @needs_sympy
    def test_sympy_identities(self):
        import derive_start_field as derivation

        derivation.prove_identities()

    @needs_sympy
    def test_field_matches_sympy_in_every_region(self):
        import derive_start_field as derivation

        rng = np.random.default_rng(3)
        sides = fields.MagnetosphereSides(inner=35.0, outer=50.0)
        for ndim in (2, 3):
            start = make_start(ndim)
            start_with_sides = make_start(ndim, sides=sides)
            dipole_and_planet = (
                STRENGTH[ndim], STANDOFF, TRANSITION, NORTH_OFFSET, CORE_RADIUS, RADIUS, sides.inner, sides.outer
            )  # fmt: skip
            directions = rng.normal(size=(ndim, 200))
            directions /= np.linalg.norm(directions, axis=0)
            in_mantle = directions * rng.uniform(CORE_RADIUS, RADIUS, 200)
            half = 0.5 * TRANSITION
            region_points = {
                "upstream": points_around(ndim, 200, (-28.0, -STANDOFF - half), rng),
                "transition": points_around(ndim, 200, (-STANDOFF - half, -STANDOFF + half), rng),
                "downstream": points_around(ndim, 200, (RADIUS, 60.0), rng),
                "mantle": in_mantle,
                "sides": points_around(ndim, 200, (RADIUS, 60.0), rng, (sides.inner, sides.outer)),
            }
            for region, points in region_points.items():
                with self.subTest(ndim=ndim, region=region):
                    xyz = (*points, np.zeros(200))[:3]
                    here = start_with_sides if region == "sides" else start
                    components = derivation.start_field(ndim, region)(*xyz, *dipole_and_planet, *IMF)
                    expected = [np.broadcast_to(component, 200) for component in components]
                    B1 = evaluate(here.magnetic_functions(), absolute(ndim, points))
                    scale = np.max(np.abs(expected))
                    np.testing.assert_allclose(B1, expected, atol=1e-10 * scale)

    def test_total_field_upstream_is_the_imf(self):
        rng = np.random.default_rng(4)
        for ndim in (2, 3):
            points = absolute(ndim, points_around(ndim, 500, (-40.0, -STANDOFF - 1.5), rng))
            for mesh_size in (None, (0.5,) * ndim):
                start = make_start(ndim, mesh_size)
                B0 = (
                    start.dipole.field(*points)
                    if mesh_size is None
                    else fields.centred_curl(start.dipole.potential, points, mesh_size)
                )
                total = evaluate(start.magnetic_functions(), points) + B0
                np.testing.assert_allclose(total, np.tile(IMF, (500, 1)).T, atol=1e-11)

    def test_the_field_of_the_wind_goes_through_the_front(self):
        """Except, in 2D, its part out of the plane."""
        for ndim, added in ((2, (0.3, -0.5, 0.0)), (3, (0.3, -0.5, 0.8))):
            rng = np.random.default_rng(8)
            behind = absolute(ndim, points_around(ndim, 500, (RADIUS + 1.0, 40.0), rng))
            with_IMF, without = (
                evaluate(make_start(ndim, IMF=field).magnetic_functions(), behind)
                for field in (IMF, (0.0, 0.0, 0.0))
            )
            np.testing.assert_allclose(with_IMF - without, np.tile(added, (500, 1)).T, atol=1e-11)

    def test_no_field_crosses_the_plane_and_the_dipole_is_doubled_behind_it(self):
        for ndim in (2, 3):
            start = make_start(ndim, IMF=(0.0, 0.0, 0.0))
            behind = [np.array([c]) for c in start.dipole.position]
            behind[0][:] = start.x_plane + 0.5 * TRANSITION
            total = evaluate(start.magnetic_functions(), behind) + start.dipole.field(*behind)
            distance = STANDOFF - 0.5 * TRANSITION
            image_distance = STANDOFF + 0.5 * TRANSITION
            M = STRENGTH[ndim]
            self.assertAlmostEqual(
                total[ndim - 1, 0], M / distance**ndim + M / image_distance**ndim, places=10
            )
            self.assertAlmostEqual(total[0, 0], 0.0, places=10)

    def test_no_field_in_the_core(self):
        rng = np.random.default_rng(5)
        for ndim in (2, 3):
            directions = rng.normal(size=(ndim, 500))
            directions /= np.linalg.norm(directions, axis=0)
            for mesh_size in (None, (0.25,) * ndim):
                deepest = CORE_RADIUS - (0 if mesh_size is None else 0.125 * sqrt(ndim))
                points = absolute(ndim, directions * rng.uniform(0, deepest, 500))
                B1 = evaluate(make_start(ndim, mesh_size).magnetic_functions(), points)
                self.assertEqual(np.max(np.abs(B1)), 0.0)

    def test_discrete_curl_start_has_no_divergence(self):
        sides = fields.MagnetosphereSides(inner=16.0, outer=22.0)
        for mesh_size in ((0.25, 0.25), (0.25, 0.5), (1.0, 0.5, 1.25)):
            ndim = len(mesh_size)
            functions = make_start(ndim, mesh_size, sides=sides).magnetic_functions()
            lower = [c - 25.0 for c in CENTRE[ndim]]
            cells = [int(50 / dx) for dx in mesh_size]
            div_B1 = yee_divergence(functions, lower, cells, mesh_size)
            self.assertLess(np.max(np.abs(div_B1)), 1e-10)

    def test_analytic_start_has_a_divergence_at_truncation_level(self):
        """Second order almost everywhere, first order at least where the smooth step ends."""
        functions = make_start(2).magnetic_functions()
        lower = [c - 25.0 for c in CENTRE[2]]
        mesh_sizes = (0.5, 0.25, 0.125)
        divergences = [
            np.abs(yee_divergence(functions, lower, [int(50 / dx)] * 2, (dx, dx)))
            for dx in mesh_sizes
        ]
        worst = [np.max(div) for div in divergences]
        mean = [np.mean(div) for div in divergences]
        self.assertGreater(worst[-1], 1e-6)  # the test sees something
        self.assertGreater(0.5 * np.log2(worst[0] / worst[2]), 0.85)
        self.assertGreater(0.5 * np.log2(mean[0] / mean[2]), 1.8)

    def test_discrete_start_converges_to_the_exact_one(self):
        """The deck uses the discrete one: same field everywhere, at second order."""
        rng = np.random.default_rng(8)
        for ndim in (2, 3):
            points = absolute(ndim, points_around(ndim, 5000, (-28.0, 40.0), rng, (-20.0, 20.0)))
            exact = evaluate(make_start(ndim).magnetic_functions(), points)
            coarse, fine = (
                np.max(
                    np.abs(evaluate(make_start(ndim, mesh).magnetic_functions(), points) - exact)
                )
                for mesh in ((0.1, 0.08, 0.1)[:ndim], (0.05, 0.04, 0.05)[:ndim])
            )
            self.assertLess(fine, 5e-3)
            self.assertGreater(np.log2(coarse / fine), 1.7)

    def test_plasma(self):
        for ndim in (2, 3):
            start = make_start(ndim, wind_density=2.0)
            centre = CENTRE[ndim]
            x = np.array([0.0, start.x_plane, centre[0]])
            coordinates = (x, *(np.full(3, c) for c in centre[1:]))
            Vx, Vy, Vz = evaluate(start.velocity_functions(), coordinates)
            np.testing.assert_allclose(Vx, [WIND_SPEED, 0.5 * WIND_SPEED, 0.0], atol=1e-12)
            self.assertFalse(np.any(Vy) or np.any(Vz))
            n = start.density_function()(*coordinates)
            np.testing.assert_allclose(n, [2.0, 1.05, 0.1], atol=1e-12)

    def test_the_field_of_a_face_is_computed_once_per_set_of_points(self):
        points_asked = []

        def field(x, y):
            points_asked.append(x.shape)
            return np.stack([x, y, x + y])

        remembered = fields._remembered(field)
        here, there = np.array([1.0, 2.0]), np.array([3.0, 5.0])
        for x, y in ((here, there), (there, here), (here, there), (here[:, None], there[:, None])):
            np.testing.assert_array_equal(remembered(x, y), np.stack([x, y, x + y]))
        self.assertEqual(points_asked, [(2,), (2,), (2, 1)])
        with self.assertRaises(ValueError):
            remembered(here, there)[0] = 0.0

    def test_the_faces_remember(self):
        """The B of a deck is asked for many times at the same nodes."""
        for ndim in (2, 3):
            face = make_start(ndim, mesh_size=(0.5,) * ndim).inflow_face_functions("ylower")
            points = absolute(ndim, points_around(ndim, 50, (-28.0, 40.0), np.random.default_rng(0)))
            first = [np.array(B(*points)) for B in face]
            with unittest.mock.patch.object(fields, "centred_curl", side_effect=AssertionError):
                for B, expected in zip(face, first, strict=True):
                    np.testing.assert_array_equal(B(*points), expected)

    def test_faces_agree_with_the_start(self):
        rng = np.random.default_rng(6)
        for ndim, mesh_size in ((2, None), (2, (0.5, 0.5)), (3, None)):
            start = make_start(ndim, mesh_size)
            xlower = absolute(ndim, points_around(ndim, 100, (-50.0, -50.0), rng))
            at_start = evaluate(start.magnetic_functions(), xlower)
            on_face = evaluate(start.inflow_face_functions("xlower"), xlower)
            np.testing.assert_allclose(on_face, at_start, atol=1e-11)

            anywhere = absolute(ndim, points_around(ndim, 100, (20.0, 60.0), rng))
            on_side = evaluate(start.inflow_face_functions("ylower"), anywhere)
            initial = evaluate(start.magnetic_functions(), anywhere)
            np.testing.assert_array_equal(on_side[1], initial[1])
            B0 = (
                start.dipole.field(*anywhere)
                if mesh_size is None
                else fields.centred_curl(start.dipole.potential, anywhere, mesh_size)
            )
            np.testing.assert_allclose((on_side + B0)[0], IMF[0], atol=1e-11)
            np.testing.assert_allclose((on_side + B0)[2], IMF[2], atol=1e-11)

    def test_functions_have_the_signature_pharein_reads(self):
        for ndim, names in ((2, ["x", "y"]), (3, ["x", "y", "z"])):
            start = make_start(ndim)
            functions = (
                *start.magnetic_functions(),
                *start.velocity_functions(),
                start.density_function(),
                *start.inflow_face_functions("xlower"),
            )
            for function in functions:
                self.assertEqual(list(inspect.signature(function).parameters), names)
                self.assertEqual(function(*np.ones((ndim, 7))).shape, (7,))

    def test_refuses_a_plane_that_touches_the_planet_or_the_inflow_face(self):
        planet = fields.Planet(CENTRE[2], RADIUS, CORE_RADIUS)
        dipole = fields.planet_dipole(planet, 1.0, 1.0)
        for x_plane in (CENTRE[2][0] - RADIUS, 0.9):
            with self.assertRaises(ValueError):
                fields.ImageDipoleStart(planet, dipole, fields.Wind(5.0, IMF), x_plane, 2.0, 0.1)


def radial_diffusion_matrix(inner, outer, ndim, n=150):
    """-(r^(1-d) (r^(d-1) f)')' at the nodes of a uniform radial mesh: f = 0 on the inner radius,
    no current sheet on the outer one, where the field continues as f ~ 1 / r^(d-1)."""
    h = (outer - inner) / (n + 0.5)
    r = inner + h * np.arange(1, n + 1)
    r_half = inner + h * (np.arange(n + 1) + 0.5)
    weight = r ** (ndim - 1)
    matrix = np.zeros((n, n))
    for node in range(n):
        below, above = r_half[node] ** (1 - ndim), r_half[node + 1] ** (1 - ndim)
        if node == n - 1:
            above = 0.0
        matrix[node, node] = (below + above) * weight[node]
        if node > 0:
            matrix[node, node - 1] = -below * weight[node - 1]
        if node < n - 1:
            matrix[node, node + 1] = -above * weight[node + 1]
    return r, matrix / h**2


class PlanetInteriorReferencesTest(unittest.TestCase):
    def test_textbook_wavenumbers(self):
        for ndim, k2 in ((2, 5.783186), (3, pi**2)):
            time = references.diffusion_decay_time(1.0, 1.0, ndim)
            self.assertAlmostEqual(1.0 / time, k2, places=5)

    def test_decay_time_matches_the_finite_difference_eigenvalue(self):
        eta, R = 15.0, 15.0
        for ndim in (2, 3):
            for core_radius in (0.0, 3.0, 7.5, 12.0, 14.0):
                with self.subTest(ndim=ndim, core_radius=core_radius):
                    _, matrix = radial_diffusion_matrix(core_radius, R, ndim)
                    slowest = np.min(np.linalg.eigvals(matrix).real)
                    time = references.diffusion_decay_time(R, eta, ndim, core_radius)
                    self.assertAlmostEqual(time * eta * slowest, 1.0, delta=2e-3)

    def test_thin_mantle_is_a_quarter_wave(self):
        L = 0.01
        for ndim in (2, 3):
            time = references.diffusion_decay_time(1.0, 1.0, ndim, core_radius=1.0 - L)
            self.assertAlmostEqual(time / (4 * L**2 / pi**2), 1.0, delta=0.02)

    def test_conductor_in_a_uniform_field(self):
        """Solve the radial equation: f = f_ext + something falling as 1 / r^(d-1)."""
        core, far = 1.0, 6.0
        for ndim in (2, 3):
            r, matrix = radial_diffusion_matrix(core, far, ndim, n=1500)
            h = r[1] - r[0]
            # B_ext = 1 is f_ext = r / (d - 1): (r^(1-d) (r^(d-1) f_ext)') = d / (d - 1) at 'far'
            source = np.zeros(r.size)
            source[-1] = ndim / (ndim - 1) / h
            f = np.linalg.solve(matrix, source)
            rf = r ** (ndim - 2) * f
            r_half = 0.5 * (r[1:] + r[:-1])
            B_equator = np.diff(rf) / h / r_half ** (ndim - 2)
            expected = references.conducting_core_equatorial_amplification(r_half, core, ndim)
            np.testing.assert_allclose(B_equator, expected, atol=2e-3)


class StandoffTest(unittest.TestCase):
    def test_pressure_balance_at_the_standoff(self):
        """The dipole of mercury_fields, doubled by a plane boundary, holds the wind there."""
        V = 5.0
        for ndim in (2, 3):
            strength = references.strength_for_standoff(STANDOFF, V, ndim, coefficient=2.0)
            planet = fields.Planet(CENTRE[ndim], RADIUS, CORE_RADIUS)
            dipole = fields.planet_dipole(planet, strength, 6.0)
            x, *transverse = planet.centre
            nose = [np.array([c]) for c in (x - STANDOFF, *transverse)]
            B_inside = 2.0 * np.linalg.norm(dipole.field(*nose))
            self.assertAlmostEqual(0.5 * B_inside**2, V**2, places=8)
            R_mp = references.standoff_distance(strength, V, ndim, coefficient=2.0)
            self.assertAlmostEqual(R_mp, STANDOFF)

    def test_a_denser_wind_pushes_as_a_faster_one(self):
        """n V^2 is what counts: 4 times the density is twice the speed."""
        for formula in (references.standoff_distance, references.strength_for_standoff):
            self.assertAlmostEqual(formula(20.0, 5.0, 2, 2.0, n=4.0), formula(20.0, 10.0, 2, 2.0))

    def test_numbers_of_the_plan(self):
        # R_M = 15, R_mp = 1.45 R_M, M_A = 5, C = 2: 21.75^2 * 7.0711 / 2
        M = references.strength_for_standoff(21.75, 5.0, 2, coefficient=2.0)
        self.assertAlmostEqual(M, 1672.5, places=1)

    def test_induced_moment_with_a_plane_magnetopause(self):
        """The core sees the image's field and answers as the conductor of the reference above."""
        for ndim in (2, 3):
            strength = STRENGTH[ndim]
            planet = fields.Planet(CENTRE[ndim], RADIUS, CORE_RADIUS)
            start = fields.ImageDipoleStart(
                planet, fields.planet_dipole(planet, strength, 6.0),
                fields.Wind(5.0, (0, 0, 0)), CENTRE[ndim][0] - STANDOFF, TRANSITION, 0.1,
            )  # fmt: skip
            centre = [np.array([c]) for c in planet.centre]
            H = start._image.field(*centre)[ndim - 1, 0]
            distance = 30.0
            added_at_equator = H * (
                references.conducting_core_equatorial_amplification(distance, CORE_RADIUS, ndim) - 1
            )
            seen = references.strength_with_induced_moment(
                strength, CORE_RADIUS, STANDOFF, ndim, cavity_field=1.0 / 2**ndim
            )
            self.assertAlmostEqual(seen / (strength + added_at_equator * distance**ndim), 1.0)


def shock_profile_compression(M_A, beta_i, beta_e, gamma_i, steps=20000):
    """Compression reached by the steady profile of a viscous shock: the ions are heated by
    compression and by viscosity, d p/dx u + gamma p du/dx = (gamma - 1) mu (du/dx)^2, and
    mu du/dx is what momentum lacks to be conserved. No energy equation is used."""
    Ti, Te = 0.5 * beta_i, 0.5 * beta_e

    def pressure_and_ram(u, p):
        n = M_A / u
        return M_A * u + p + n * Te + 0.5 * n**2

    upstream = pressure_and_ram(M_A, Ti)

    def viscous_stress(u, p):
        return pressure_and_ram(u, p) - upstream

    def dp_du(u, p):
        return (-gamma_i * p + (gamma_i - 1.0) * viscous_stress(u, p)) / u

    u, p, du = M_A, Ti, -M_A / steps
    for _ in range(steps):
        k1 = dp_du(u, p)
        k2 = dp_du(u + 0.5 * du, p + 0.5 * du * k1)
        p += du * k2
        u += du
        if viscous_stress(u, p) >= 0.0:  # the velocity stops decreasing: downstream reached
            return M_A / u
    raise AssertionError("the profile never reaches a downstream state")


class PlasmaReferencesTest(unittest.TestCase):
    def test_shock_compression_matches_an_integrated_profile(self):
        for M_A, beta_i, beta_e, gamma_i in (
            (5.0, 0.65, 0.65, 2.0),
            (5.0, 0.65, 0.65, 5 / 3),
            (3.0, 0.3, 1.0, 2.0),
        ):
            with self.subTest(M_A=M_A, gamma_i=gamma_i):
                formula = references.perpendicular_shock_compression(M_A, beta_i, beta_e, gamma_i)
                profile = shock_profile_compression(M_A, beta_i, beta_e, gamma_i)
                self.assertAlmostEqual(formula, profile, delta=2e-3)

    def test_shock_numbers_of_the_plan(self):
        self.assertAlmostEqual(
            references.perpendicular_shock_compression(5.0, 0.65, 0.65), 2.62, delta=0.005
        )
        with self.assertRaises(ValueError):
            references.perpendicular_shock_compression(1.3, 0.65, 0.65)

    def test_strong_cold_shock_limit(self):
        for gamma_i in (5 / 3, 2.0):
            r = references.perpendicular_shock_compression(1e4, 1e-3, 1e-3, gamma_i)
            self.assertAlmostEqual(r, (gamma_i + 1) / (gamma_i - 1), places=3)

    def test_fan_solves_the_cold_ion_equations(self):
        Te, t = 0.4, 7.0
        x = np.linspace(-0.9 * sqrt(Te) * t, 15.0, 200)
        d = 1e-4

        def fan(x, t):
            return references.isothermal_fan(x, t, Te, n0=3.0)

        _, u, E = fan(x, t)
        dn_dt = (fan(x, t + d)[0] - fan(x, t - d)[0]) / (2 * d)
        du_dt = (fan(x, t + d)[1] - fan(x, t - d)[1]) / (2 * d)
        flux_ahead, flux_behind = (np.prod(fan(x + s, t)[:2], axis=0) for s in (d, -d))
        du_dx = (fan(x + d, t)[1] - fan(x - d, t)[1]) / (2 * d)
        dlnn_dx = (np.log(fan(x + d, t)[0]) - np.log(fan(x - d, t)[0])) / (2 * d)
        np.testing.assert_allclose(dn_dt + (flux_ahead - flux_behind) / (2 * d), 0, atol=1e-7)
        np.testing.assert_allclose(du_dt + u * du_dx, E, atol=1e-7)
        np.testing.assert_allclose(E, -Te * dlnn_dx, atol=1e-7)

    def test_fan_keeps_the_mass_and_joins_the_plasma_at_rest(self):
        Te, t = 0.4, 7.0
        c_s = sqrt(Te)
        x = np.linspace(-2 * c_s * t, 30 * c_s * t, 200001)
        n, u, _ = references.isothermal_fan(x, t, Te)
        mass = np.sum(0.5 * (n[1:] + n[:-1])) * (x[1] - x[0])
        self.assertAlmostEqual(mass, 2 * c_s * t, places=5)
        n, u, _ = references.isothermal_fan(-c_s * t * (1 - 1e-12), t, Te, n0=3.0)
        self.assertAlmostEqual(float(n), 3.0)
        self.assertAlmostEqual(float(u), 0.0)
        at_rest = references.isothermal_fan(-2 * c_s * t, t, Te, n0=3.0)
        self.assertEqual([float(value) for value in at_rest], [3.0, 0.0, 0.0])


def periodic_difference(field, direction, side, mesh_size):
    """d/dx on a periodic mesh: from faces to edges (side 1), or back (side -1)."""
    axis = field.ndim - 3 + direction
    return (field - np.roll(field, side, axis)) * side / mesh_size[direction]


def yee_curl(F, side, mesh_size=(1.0, 1.0, 1.0)):
    return np.stack(
        [
            periodic_difference(F[(c + 2) % 3], (c + 1) % 3, side, mesh_size)
            - periodic_difference(F[(c + 1) % 3], (c + 2) % 3, side, mesh_size)
            for c in range(3)
        ]
    )


def largest_eigenvalue_of_faraday(electric_field, shape, mesh_size=(1.0, 1.0, 1.0)):
    """|lambda| max of dB/dt = -curl E(J), J = curl B, as a matrix over a periodic Yee mesh."""
    unknowns = 3 * int(np.prod(shape))
    basis = np.moveaxis(np.eye(unknowns).reshape(unknowns, 3, *shape), 1, 0)
    J = yee_curl(basis, 1, mesh_size)
    dB_dt = -yee_curl(electric_field(J), -1, mesh_size)
    return np.max(np.abs(np.linalg.eigvals(np.moveaxis(dB_dt, 0, 1).reshape(unknowns, -1))))


def hall_electric_field(B0):
    """J x B0 with PHARE's averages: J from edges to nodes, then from nodes to the edges of E."""

    def edge_to_node(J_c, component):
        return 0.5 * (J_c + np.roll(J_c, 1, J_c.ndim - 3 + component))

    def node_to_edge(J_c, component):
        return 0.5 * (J_c + np.roll(J_c, -1, J_c.ndim - 3 + component))

    def E(J):
        J_nodes = [edge_to_node(J[c], c) for c in range(3)]
        J_cross_B = [
            J_nodes[(c + 1) % 3] * B0[(c + 2) % 3] - J_nodes[(c + 2) % 3] * B0[(c + 1) % 3]
            for c in range(3)
        ]
        return np.stack([node_to_edge(J_cross_B[c], c) for c in range(3)])

    return E


class StabilityTest(unittest.TestCase):
    MESHES = ((12, 1, 1), (8, 8, 1), (4, 4, 4))  # 1D, 2D, 3D
    STRETCHED = (1.0, 1.25, 2.0)

    def test_largest_whistler_eigenvalue_does_not_depend_on_the_dimension(self):
        directions = [(1, 0, 0), (0, 0, 1), (cos(0.7), sin(0.7), 0), (0.6, 0.48, 0.64)]
        for shape in self.MESHES:
            for mesh_size in ((1.0, 1.0, 1.0), self.STRETCHED):
                omega = [
                    largest_eigenvalue_of_faraday(hall_electric_field(B0), shape, mesh_size)
                    for B0 in directions
                ]
                self.assertAlmostEqual(
                    max(omega), references.whistler_number(1.0, 1.0, 1.0, mesh_size)
                )
        self.assertAlmostEqual(references.hall_limiter_constant(1.0, self.STRETCHED), 4.0)

    def test_largest_diffusion_eigenvalue(self):
        eta = 0.7
        for ndim, shape in enumerate(self.MESHES, start=1):
            measured = largest_eigenvalue_of_faraday(lambda J: eta * J, shape, self.STRETCHED)
            self.assertAlmostEqual(
                measured, references.diffusion_number(eta, 0.0, 1.0, self.STRETCHED[:ndim])
            )

    def test_largest_hyper_diffusion_eigenvalue(self):
        def minus_laplacian(J):
            return yee_curl(yee_curl(J, side=-1), side=1)  # div J = 0

        measured = largest_eigenvalue_of_faraday(minus_laplacian, self.MESHES[1])
        self.assertAlmostEqual(measured, references.diffusion_number(0.0, 1.0, 1.0, (1.0, 1.0)))

    def test_spatial_hyper_resistivity_factor(self):
        # ohm.hpp: b / (n + 0.1) + 1
        self.assertAlmostEqual(references.spatial_hyper_resistivity_factor(B=10.0, n=0.1), 51.0)

    def test_amplification_is_the_one_of_two_averaging_passes(self):
        for z in (0.3j, -0.8, -0.4 + 1.1j):
            y = 1.0
            for _ in range(2):  # predictor 1, predictor 2
                predicted = 1.0 + z * y
                y = 0.5 * (1.0 + predicted)
            corrected = 1.0 + z * y
            self.assertAlmostEqual(references.predictor_corrector_amplification(z), corrected)

    def test_boundary_is_two_and_the_budget_is_safe_for_any_mix(self):
        def growth(z):
            return abs(references.predictor_corrector_amplification(z))

        for axis in (1j, -1.0):
            self.assertLessEqual(growth(0.99 * references.STABILITY_BOUNDARY * axis), 1.0)
            self.assertGreater(growth(1.01 * references.STABILITY_BOUNDARY * axis), 1.0)
        budget = np.linspace(0.0, references.STABILITY_BUDGET, 201)
        damping, whistler = np.meshgrid(budget, budget)
        worst = np.max(growth(-damping + 1j * whistler))
        self.assertLessEqual(worst, 1.0 + 1e-12)

    def test_limiter_brings_the_whistler_to_the_budget(self):
        dt, dx, B = 2.5e-4, 0.25, 7.0
        C = references.hall_limiter_constant(dt, dx)
        self.assertAlmostEqual(C, 0.016)
        n_hall = analysis.hall_density(1e-6, B, C, n_floor=0.0)
        self.assertAlmostEqual(references.whistler_number(B, n_hall, dt, dx), 1.0)

    def test_largest_resistivity(self):
        dt, mesh = 2.5e-4, (0.25, 0.25)
        self.assertAlmostEqual(references.largest_resistivity(dt, mesh), 31.25)
        eta = references.largest_resistivity(dt, mesh, hyper_resistivity=0.01)
        self.assertAlmostEqual(references.diffusion_number(eta, 0.01, dt, mesh), 1.0)
        self.assertEqual(references.largest_resistivity(dt, mesh, hyper_resistivity=1.0), 0.0)


class AnalysisTest(unittest.TestCase):
    X_CENTRE, X_SHOCK, X_MAGNETOPAUSE = 100.0, 65.0, 78.25
    COMPRESSION = 2.62

    def noisy_run(self, shock_speed=0.0):
        """20 dumps: a density jump, a current layer at the shock, one at the magnetopause, a
        stronger one at the surface; 10 % noise everywhere."""
        rng = np.random.default_rng(7)
        times = np.linspace(100.0, 200.0, 20)
        x = np.arange(20.0, 85.0, 0.25)
        x_shock = self.X_SHOCK + shock_speed * (times[:, None] - 150.0)
        sheath = 0.5 * (1 + np.tanh(x - x_shock)) * 0.5 * (1 - np.tanh(x - self.X_MAGNETOPAUSE))
        n = 1.0 + (self.COMPRESSION - 1.0) * sheath
        J = (
            1.0 * np.exp(-((x - x_shock) ** 2))
            + 2.0 * np.exp(-((x - self.X_MAGNETOPAUSE) ** 2) / 2.0)
            + 5.0 * np.exp(-((x - 85.0) ** 2))
        )
        return (
            times,
            x,
            n * (1 + 0.1 * rng.standard_normal(n.shape)),
            J + 0.1 * np.abs(rng.standard_normal(J.shape)),
        )

    def boundaries(self, run, window=(100.0, 200.0)):
        return analysis.subsolar_boundaries(
            *run,
            window=window,
            x_centre=self.X_CENTRE,
            planet_radius=15.0,
            expected_compression=self.COMPRESSION,
            margin=3.0,
        )

    def test_finders_on_a_steady_noisy_profile(self):
        shock, magnetopause = self.boundaries(self.noisy_run())
        self.assertAlmostEqual(shock.distance, 35.0, delta=0.15)
        self.assertAlmostEqual(magnetopause.distance, 21.75, delta=0.15)
        self.assertLess(abs(shock.drift), 0.2)
        self.assertLess(abs(magnetopause.drift), 0.3)

    def test_drift_of_a_shock_that_leaves(self):
        shock, _ = self.boundaries(self.noisy_run(shock_speed=-0.04))
        # the two halves are 53 apart on average, at 0.04: 2.1, the distance grows. The noise
        # moves the position in each half by about 0.2
        self.assertAlmostEqual(shock.drift, 2.1, delta=0.5)

    def test_magnetopause_between_two_points(self):
        x = np.arange(0.0, 20.0, 0.5)
        J = 3.0 - (x - 10.15) ** 2
        found = analysis.magnetopause_position(x, J, x_shock=5.0, x_surface=15.0, margin=1.0)
        self.assertAlmostEqual(found, 10.15)

    def test_shock_threshold_scales_with_the_wind(self):
        x = np.array([0.0, 1.0, 2.0, 3.0])
        n = np.array([2.0, 2.0, 6.0, 6.0])
        # half-jump of a compression 3 in a wind of density 2: n = 4
        self.assertAlmostEqual(analysis.bow_shock_position(x, n, 2.0, 3.0), 1.5)

    def test_finders_refuse_profiles_without_a_boundary(self):
        x = np.arange(0.0, 50.0, 0.5)
        with self.assertRaises(ValueError):
            analysis.bow_shock_position(x, np.ones_like(x), 1.0, 2.62)
        with self.assertRaises(ValueError):
            analysis.magnetopause_position(x, x, x_shock=10.0, x_surface=40.0, margin=1.0)

    def test_limiter_map_and_lost_force(self):
        C, n_floor = 0.016, 0.05
        n = np.array([1.0, 0.1, 0.01, 0.0])
        B = np.array([[0.0] * 4, [0.0] * 4, [1.0, 12.5, 1.0, 1.0]])
        J = np.array([[1.0, 1.0, 2.0, 3.0], [0.0] * 4, [5.0] * 4])  # J_z is along B: no force
        np.testing.assert_allclose(
            analysis.hall_density(n, np.linalg.norm(B, axis=0), C, n_floor), [1.0, 0.2, 0.05, 0.05]
        )
        np.testing.assert_array_equal(
            analysis.limiter_active(n, np.linalg.norm(B, axis=0), C, n_floor),
            [False, True, True, True],
        )
        # forces 1, 12.5, 2, 3; lost 0, 1/2, 4/5, all
        lost = (6.25 + 1.6 + 3.0) / 18.5
        self.assertAlmostEqual(analysis.lost_JxB_fraction(n, J, B, C, n_floor), lost)
        region = np.array([True, True, False, False])
        self.assertAlmostEqual(analysis.lost_JxB_fraction(n, J, B, C, n_floor, region), 6.25 / 13.5)

    def test_box_content_and_flux_of_known_fields(self):
        # over [0, 2] x [0, 3]: integral of x y = 9, flux of (x^2 y, y) = 4 * 9/2 + 3 * 2
        dx, dy = 0.02, 0.05
        x, y = np.meshgrid(np.linspace(0, 2, 101), np.linspace(0, 3, 61), indexing="ij")
        self.assertAlmostEqual(analysis.box_content(x * y, (dx, dy)), 9.0)
        self.assertAlmostEqual(analysis.outward_flux((x**2 * y, y), (dx, dy)), 24.0)

    def test_budget_of_a_blob_leaving_the_box(self):
        dx, V = 0.1, (1.0, 0.4)
        axis = np.arange(-4.0, 4.0 + 0.5 * dx, dx)
        x, y = np.meshgrid(axis, axis, indexing="ij")
        times = np.arange(0.0, 6.0, 0.05)
        blobs = [np.exp(-((x - V[0] * t) ** 2) - (y - V[1] * t) ** 2) for t in times]
        contents = [analysis.box_content(n, (dx, dx)) for n in blobs]
        fluxes = [analysis.outward_flux((n * V[0], n * V[1]), (dx, dx)) for n in blobs]
        self.assertLess(contents[-1], 0.1 * contents[0])
        residual = analysis.budget_residual(times, contents, fluxes)
        self.assertLess(np.max(np.abs(residual)), 2e-3 * contents[0])

    def test_budget_counts_what_the_planet_absorbed(self):
        times = np.array([0.0, 1.0, 2.0])
        residual = analysis.budget_residual(
            times,
            contents=[10.0, 7.0, 5.0],
            outward_fluxes=[2.0, 2.0, 0.0],
            absorbed=[3.0, 4.0, 5.0],
        )
        np.testing.assert_allclose(residual, 0.0, atol=1e-14)


if __name__ == "__main__":
    unittest.main()
