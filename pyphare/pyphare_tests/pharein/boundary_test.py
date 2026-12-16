import unittest
import warnings

from pyphare.pharein import boundary


class TestBoundaryStructural(unittest.TestCase):
    def test_default_all_periodic(self):
        periodicities, resolved = boundary.resolve_boundaries(2)
        self.assertEqual([True, True], periodicities)
        for loc in ("xlower", "xupper", "ylower", "yupper"):
            self.assertIsInstance(resolved[loc], boundary.NoneBoundary)
            self.assertEqual("none", resolved[loc].type)

    def test_one_given_location_makes_direction_physical(self):
        periodicities, resolved = boundary.resolve_boundaries(
            2,
            domain_boundaries={"xlower": {"type": "open"}, "xupper": {"type": "open"}},
            model_options=["MHDModel"],
        )
        self.assertEqual([False, True], periodicities)
        self.assertIsInstance(resolved["ylower"], boundary.NoneBoundary)

    def test_missing_opposite_location_raises(self):
        for given in ("xlower", "xupper"):
            with self.assertRaises(ValueError):
                boundary.resolve_boundaries(
                    2,
                    domain_boundaries={given: {"type": "open"}},
                    model_options=["MHDModel"],
                )

    def test_none_type_rejected(self):
        with self.assertRaises(ValueError):
            boundary.resolve_boundaries(
                2,
                domain_boundaries={"xlower": {"type": "none"}, "xupper": {"type": "open"}},
                model_options=["MHDModel"],
            )

    def test_missing_type_raises(self):
        with self.assertRaises(KeyError):
            boundary.resolve_boundaries(
                2,
                domain_boundaries={"xlower": {}, "xupper": {"type": "open"}},
                model_options=["MHDModel"],
            )

    def test_open_and_reflective_supported_by_hybrid_model(self):
        periodicities, resolved = boundary.resolve_boundaries(
            2,
            domain_boundaries={
                "xlower": {"type": "open"},
                "xupper": {"type": "reflective"},
            },
            model_options=["HybridModel"],
        )
        self.assertEqual([False, True], periodicities)
        self.assertIsInstance(resolved["xlower"], boundary.OpenBoundary)
        self.assertIsInstance(resolved["xupper"], boundary.ReflectiveBoundary)

    def test_super_magnetofast_inflow_rejected_by_hybrid_model(self):
        with self.assertRaises(ValueError):
            boundary.resolve_boundaries(
                1,
                domain_boundaries={
                    "xlower": {
                        "type": "super-magnetofast-inflow",
                        "velocity": 2.0,
                        "density": 1.0,
                        "pressure": 1.0,
                        "B": [0.5, 1.0, 0.0],
                    },
                    "xupper": {"type": "open"},
                },
                model_options=["HybridModel"],
            )

    def test_hybrid_inflow_rejected_by_mhd_model(self):
        with self.assertRaises(ValueError):
            boundary.resolve_boundaries(
                1,
                domain_boundaries={
                    "xlower": self._hybrid_inflow(),
                    "xupper": {"type": "open"},
                },
                model_options=["MHDModel"],
            )

    def _hybrid_inflow(self, **overrides):
        bc = {
            "type": "super-magnetofast-hybrid-inflow",
            "velocity": 2.0,
            "B": [1.0, 0.0, 0.0],
            "populations": {"protons": {"density": 1.0, "vth": [0.3, 0.3, 0.3]}},
        }
        bc.update(overrides)
        return bc

    def _resolve_hybrid(self, bc):
        return boundary.resolve_boundaries(
            1,
            domain_boundaries={"xlower": bc, "xupper": {"type": "open"}},
            model_options=["HybridModel"],
        )[1]

    def test_hybrid_inflow_resolved(self):
        resolved = self._resolve_hybrid(self._hybrid_inflow())
        bc = resolved["xlower"]
        self.assertIsInstance(bc, boundary.SuperMagnetofastHybridInflowBoundary)
        self.assertEqual((2.0, 0.0, 0.0), bc.velocity)
        self.assertEqual((1.0, 0.0, 0.0), bc.B)
        protons = bc.populations["protons"]
        self.assertEqual(1.0, protons["density"])
        self.assertEqual((2.0, 0.0, 0.0), protons["velocity"])  # face velocity by default
        self.assertEqual((0.3, 0.3, 0.3), protons["vth"])

    def _without_face_velocity(self, pops):
        bc = self._hybrid_inflow(populations=pops)
        del bc["velocity"]
        return bc

    def test_hybrid_inflow_population_velocity(self):
        # no face velocity, one velocity per population
        pops = {
            "protons": {"density": 1.0, "vth": [0.3, 0.3, 0.3], "velocity": 2.0},
            "alpha": {"density": 0.04, "vth": [0.1, 0.1, 0.1], "velocity": 2.2},
        }
        bc = self._resolve_hybrid(self._without_face_velocity(pops))["xlower"]
        self.assertIsNone(bc.velocity)
        self.assertEqual((2.0, 0.0, 0.0), bc.populations["protons"]["velocity"])
        self.assertEqual((2.2, 0.0, 0.0), bc.populations["alpha"]["velocity"])

    def test_hybrid_inflow_face_and_population_velocity_rejected(self):
        pops = {
            "protons": {"density": 1.0, "vth": [0.3, 0.3, 0.3], "velocity": 2.0},
            "alpha": {"density": 0.04, "vth": [0.1, 0.1, 0.1], "velocity": 2.2},
        }
        with self.assertRaises(ValueError):
            self._resolve_hybrid(self._hybrid_inflow(populations=pops))

    def test_hybrid_inflow_face_velocity_and_one_population_velocity_rejected(self):
        pops = {
            "protons": {"density": 1.0, "vth": [0.3, 0.3, 0.3]},
            "alpha": {"density": 0.04, "vth": [0.1, 0.1, 0.1], "velocity": 2.2},
        }
        with self.assertRaises(ValueError):
            self._resolve_hybrid(self._hybrid_inflow(populations=pops))

    def test_hybrid_inflow_some_population_velocities_missing_rejected(self):
        pops = {
            "protons": {"density": 1.0, "vth": [0.3, 0.3, 0.3]},
            "alpha": {"density": 0.04, "vth": [0.1, 0.1, 0.1], "velocity": 2.2},
        }
        with self.assertRaises(ValueError):
            self._resolve_hybrid(self._without_face_velocity(pops))

    def test_hybrid_inflow_no_velocity_at_all_rejected(self):
        pops = {"protons": {"density": 1.0, "vth": [0.3, 0.3, 0.3]}}
        with self.assertRaises(ValueError):
            self._resolve_hybrid(self._without_face_velocity(pops))

    def test_hybrid_inflow_requires_populations(self):
        bc = self._hybrid_inflow()
        del bc["populations"]
        with self.assertRaises(KeyError):
            self._resolve_hybrid(bc)

    def test_hybrid_inflow_empty_populations_rejected(self):
        with self.assertRaises(ValueError):
            self._resolve_hybrid(self._hybrid_inflow(populations={}))

    def test_hybrid_inflow_requires_vth(self):
        pops = {"protons": {"density": 1.0}}
        with self.assertRaises(KeyError):
            self._resolve_hybrid(self._hybrid_inflow(populations=pops))

    def test_hybrid_inflow_unknown_population_key_rejected(self):
        pops = {"protons": {"density": 1.0, "vth": [0.3, 0.3, 0.3], "temperature": 1.0}}
        with self.assertRaises(ValueError):
            self._resolve_hybrid(self._hybrid_inflow(populations=pops))

    def test_hybrid_inflow_negative_vth_rejected(self):
        pops = {"protons": {"density": 1.0, "vth": [0.3, -0.1, 0.3]}}
        with self.assertRaises(ValueError):
            self._resolve_hybrid(self._hybrid_inflow(populations=pops))

    def test_hybrid_inflow_population_velocity_must_enter(self):
        pops = {"protons": {"density": 1.0, "vth": [0.3, 0.3, 0.3], "velocity": -1.0}}
        with self.assertRaisesRegex(ValueError, "must not point out of the box"):
            self._resolve_hybrid(self._without_face_velocity(pops))

    def test_hybrid_inflow_velocity_must_enter(self):
        with self.assertRaises(ValueError):
            self._resolve_hybrid(self._hybrid_inflow(velocity=[-1.0, 0.0, 0.0]))

    def test_unknown_location_rejected(self):
        with self.assertRaises(ValueError):
            boundary.resolve_boundaries(
                2,
                domain_boundaries={"not_a_location": {"type": "open"}},
                model_options=["MHDModel"],
            )

    def test_location_beyond_dimension_rejected(self):
        with self.assertRaises(ValueError):
            boundary.resolve_boundaries(
                1,
                domain_boundaries={"ylower": {"type": "open"}, "yupper": {"type": "open"}},
                model_options=["MHDModel"],
            )

    def test_open_and_reflective_resolve(self):
        _, resolved = boundary.resolve_boundaries(
            2,
            domain_boundaries={"xlower": {"type": "open"}, "xupper": {"type": "reflective"}},
            model_options=["MHDModel"],
        )
        self.assertIsInstance(resolved["xlower"], boundary.OpenBoundary)
        self.assertIsInstance(resolved["xupper"], boundary.ReflectiveBoundary)


class TestInflowOutflowData(unittest.TestCase):
    def _resolve(self, **bcs):
        return boundary.resolve_boundaries(
            2,
            domain_boundaries=bcs,
            model_options=["MHDModel"],
        )[1]

    def test_inflow_velocity_scalar_normalized_signed(self):
        resolved = self._resolve(
            xlower={
                "type": "super-magnetofast-inflow",
                "velocity": 2.0,
                "density": 1.0,
                "pressure": 1.0,
                "B": [0.5, 1.0, 0.0],
            },
            xupper={"type": "open"},
        )
        self.assertEqual((2.0, 0.0, 0.0), resolved["xlower"].velocity)

    def _inflow(self, velocity):
        return {
            "type": "super-magnetofast-inflow",
            "velocity": velocity,
            "density": 1.0,
            "pressure": 1.0,
            "B": [0.5, 1.0, 0.0],
        }

    def _resolve_inflow_at(self, location, velocity):
        opposite = location[0] + ("upper" if location.endswith("lower") else "lower")
        return self._resolve(
            **{location: self._inflow(velocity), opposite: {"type": "open"}}
        )

    def test_inflow_velocity_scalar_at_upper_points_inward(self):
        resolved = self._resolve_inflow_at("xupper", 2.0)
        self.assertEqual((-2.0, 0.0, 0.0), resolved["xupper"].velocity)

    def test_inflow_inward_velocity_vector_accepted(self):
        for location, velocity in (
            ("xlower", (2.0, 0.5, 0.0)),
            ("xupper", (-2.0, 0.5, 0.0)),
            ("ylower", (0.5, 2.0, 0.0)),
            ("yupper", (0.5, -2.0, 0.0)),
        ):
            with self.subTest(location=location, velocity=velocity):
                resolved = self._resolve_inflow_at(location, list(velocity))
                self.assertEqual(velocity, resolved[location].velocity)

    def test_inflow_outward_velocity_rejected(self):
        for location, velocity in (
            ("xlower", -2.0),
            ("xupper", -2.0),
            ("xlower", [-2.0, 0.0, 0.0]),
            ("xupper", [2.0, 0.0, 0.0]),
            ("ylower", [0.0, -2.0, 0.0]),
            ("yupper", [0.0, 2.0, 0.0]),
        ):
            with (
                self.subTest(location=location, velocity=velocity),
                self.assertRaises(ValueError),
            ):
                self._resolve_inflow_at(location, velocity)

    def test_inflow_tangential_velocity_rejected(self):
        for velocity in (0.0, [0.0, 2.0, 0.0]):
            with self.subTest(velocity=velocity), self.assertRaises(ValueError):
                self._resolve_inflow_at("xlower", velocity)

    def test_inflow_scalar_B_rejected(self):
        with self.assertRaises((TypeError, ValueError)):
            self._resolve(
                xlower={
                    "type": "super-magnetofast-inflow",
                    "velocity": 2.0,
                    "density": 1.0,
                    "pressure": 1.0,
                    "B": 0.5,
                },
                xupper={"type": "open"},
            )

    def test_inflow_missing_parameter_raises_keyerror(self):
        with self.assertRaises(KeyError):
            self._resolve(
                xlower={
                    "type": "super-magnetofast-inflow",
                    "velocity": 2.0,
                    "density": 1.0,
                    "B": [0.5, 1.0, 0.0],
                },
                xupper={"type": "open"},
            )

    def test_inflow_unknown_parameter_rejected(self):
        with self.assertRaises(ValueError):
            self._resolve(
                xlower={
                    "type": "super-magnetofast-inflow",
                    "velocity": 2.0,
                    "density": 1.0,
                    "pressure": 1.0,
                    "B": [0.5, 1.0, 0.0],
                    "temperature": 1.0,
                },
                xupper={"type": "open"},
            )

    def test_callable_inflow_value_rejected(self):
        with self.assertRaises(ValueError):
            self._resolve(
                xlower={
                    "type": "super-magnetofast-inflow",
                    "velocity": 2.0,
                    "density": 1.0,
                    "pressure": 1.0,
                    "B": [lambda x, y, t: 0.5, 1.0, 0.0],
                },
                xupper={"type": "open"},
            )

    def test_parameter_rejected_on_parameterless_type(self):
        with self.assertRaises(ValueError):
            self._resolve(
                xlower={"type": "open", "density": 1.0},
                xupper={"type": "open"},
            )


class TestSuperMagnetofastHybridInflowInputs(unittest.TestCase):
    """What a user may give a super-magnetofast-hybrid-inflow face (decisions of 2026-11-23).

    normal velocity of the wind   V_n > 0   a wind
                                  V_n = 0   a thermal source (only the thermal motion enters)
                                  V_n < 0   refused: the wind must not point out of the box
    """

    faces = ("xlower", "xupper", "ylower", "yupper")

    def _opposite(self, location):
        return location[0] + ("upper" if location.endswith("lower") else "lower")

    def _resolve(self, location, **bc_overrides):
        bc = {
            "type": "super-magnetofast-hybrid-inflow",
            "velocity": 1.0,
            "B": [1.0, 0.0, 0.0],
            "populations": {"protons": {"density": 1.0, "vth": [0.3, 0.3, 0.3]}},
        }
        bc.update(bc_overrides)
        return boundary.resolve_boundaries(
            2,
            domain_boundaries={location: bc, self._opposite(location): {"type": "open"}},
            model_options=["HybridModel"],
        )[1][location]

    def _velocity(self, location, normal, along):
        v = [0.0, 0.0, 0.0]
        axis = "xyz".index(location[0])
        v[axis] = normal
        v[1 - axis] = along
        return v

    def test_scalar_velocity_points_inward_on_every_face(self):
        for location in self.faces:
            with self.subTest(location=location):
                bc = self._resolve(location, velocity=2.0)
                sign = 1.0 if location.endswith("lower") else -1.0
                self.assertEqual(sign * 2.0, bc.velocity["xyz".index(location[0])])

    def test_zero_normal_velocity_is_a_thermal_source(self):
        for location in self.faces:
            for velocity in (0.0, self._velocity(location, 0.0, 0.0), self._velocity(location, 0.0, 0.7)):
                with self.subTest(location=location, velocity=velocity):
                    bc = self._resolve(location, velocity=velocity)
                    self.assertEqual(0.0, bc.velocity["xyz".index(location[0])])

    def test_zero_population_velocity_accepted(self):
        pops = {"protons": {"density": 1.0, "vth": [0.3, 0.3, 0.3], "velocity": [0.0, 0.5, 0.0]}}
        bc = self._resolve("xlower", velocity=None, populations=pops)
        self.assertEqual((0.0, 0.5, 0.0), bc.populations["protons"]["velocity"])

    def test_outward_velocity_rejected_on_every_face(self):
        for location in self.faces:
            outward = self._velocity(location, -0.1 if location.endswith("lower") else 0.1, 0.0)
            with self.subTest(location=location, velocity=outward):
                with self.assertRaisesRegex(ValueError, "must not point out of the box"):
                    self._resolve(location, velocity=outward)
                with self.assertRaisesRegex(ValueError, "must not point out of the box"):
                    self._resolve(location, velocity=-1.0)  # a negative scalar
                pops = {"protons": {"density": 1.0, "vth": [0.3] * 3, "velocity": outward}}
                with self.assertRaisesRegex(ValueError, "must not point out of the box"):
                    self._resolve(location, velocity=None, populations=pops)

    def test_super_magnetofast_inflow_still_needs_an_entering_velocity(self):
        # MHD: unchanged, the wind must enter
        for velocity in (0.0, [0.0, 1.0, 0.0]):
            with self.subTest(velocity=velocity):
                with self.assertRaises(ValueError):
                    boundary.resolve_boundaries(
                        1,
                        domain_boundaries={
                            "xlower": {
                                "type": "super-magnetofast-inflow",
                                "velocity": velocity,
                                "density": 1.0,
                                "pressure": 1.0,
                                "B": [1.0, 0.0, 0.0],
                            },
                            "xupper": {"type": "open"},
                        },
                        model_options=["MHDModel"],
                    )

    def test_missing_density_rejected(self):
        with self.assertRaisesRegex(KeyError, "density"):
            self._resolve("xlower", populations={"protons": {"vth": [0.3] * 3}})

    def test_density_must_be_positive_and_finite(self):
        for density in (0.0, -1.0, float("nan"), float("inf"), "1.0"):
            with self.subTest(density=density):
                with self.assertRaises(ValueError):
                    self._resolve(
                        "xlower", populations={"protons": {"density": density, "vth": [0.3] * 3}}
                    )

    def test_cold_wind_accepted(self):
        bc = self._resolve("xlower", populations={"protons": {"density": 1.0, "vth": [0.0] * 3}})
        self.assertEqual((0.0, 0.0, 0.0), bc.populations["protons"]["vth"])

    def test_vth_must_be_finite(self):
        for vth in ([0.3, float("nan"), 0.3], [0.3, float("inf"), 0.3], [0.3, 0.3]):
            with self.subTest(vth=vth):
                with self.assertRaises(ValueError):
                    self._resolve("xlower", populations={"protons": {"density": 1.0, "vth": vth}})


class TestInflowFunctions(unittest.TestCase):
    """A super-magnetofast-hybrid-inflow quantity is a number or a function of the coordinates,
    optionally followed by the time."""

    def _resolve(self, location="xlower", **bc_overrides):
        bc = {
            "type": "super-magnetofast-hybrid-inflow",
            "velocity": 1.0,
            "B": [1.0, 0.0, 0.0],
            "populations": {"protons": {"density": 1.0, "vth": [0.3, 0.3, 0.3]}},
        }
        bc.update(bc_overrides)
        opposite = location[0] + ("upper" if location.endswith("lower") else "lower")
        return boundary.resolve_boundaries(
            2,
            domain_boundaries={location: bc, opposite: {"type": "open"}},
            model_options=["HybridModel"],
        )[1][location]

    # The plasma of the face may vary along the face and in time: a quantity is a number, or a
    # function of the coordinates, optionally followed by the time.
    def test_a_quantity_may_be_a_function_of_the_coordinates_and_the_time(self):
        import numpy as np

        bc = self._resolve(
            velocity=[lambda x, y, t: 1.0 + np.sin(t) * y, 0.0, 0.0],
            B=[1.0, 0.0, lambda x, y: 2.0],
            populations={
                "protons": {
                    "density": lambda x, y: 1 + y.astype(int),
                    "vth": [0.3, lambda x, y, t: 0.1 * t, 0.3],
                }
            },
        )
        x, y = np.zeros(3), np.array([0.5, 1.5, 2.5])

        # C++ calls every function with the coordinates and the time, and reads floats
        density = bc.populations["protons"]["density"](x, y, 7.0)
        np.testing.assert_array_equal([1.0, 2.0, 3.0], density)  # f(x, y): any time
        self.assertEqual(np.float64, density.dtype)
        np.testing.assert_allclose(1.0 + np.sin(2.0) * y, bc.velocity[0](x, y, 2.0))
        # a function that returns a number gives it at every point
        np.testing.assert_array_equal([2.0] * 3, bc.B[2](x, y, 0.0))
        np.testing.assert_allclose([0.4] * 3, bc.populations["protons"]["vth"][1](x, y, 4.0))
        # the numbers stay numbers
        self.assertEqual(0.0, bc.velocity[1])
        self.assertEqual(1.0, bc.B[0])
        # the face velocity is that of the population
        self.assertIs(bc.velocity, bc.populations["protons"]["velocity"])

    def test_a_function_takes_the_coordinates_and_optionally_the_time(self):
        for bad in (lambda x: 1.0, lambda x, y, t, extra: 1.0, lambda *coordinates: 1.0):
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, "coordinate"):
                self._resolve(B=[1.0, 0.0, bad])

    def test_an_argument_with_a_default_is_not_taken_for_the_time(self):
        import functools

        import numpy as np

        def scaled(x, y, amplitude):
            return amplitude + 0 * y

        x, y = np.zeros(2), np.ones(2)
        for bz in (lambda x, y, amplitude=0.3: amplitude + 0 * y, functools.partial(scaled, amplitude=0.3)):
            with self.subTest(bz=bz):
                bc = self._resolve(B=[1.0, 0.0, bz])
                np.testing.assert_array_equal([0.3, 0.3], bc.B[2](x, y, 7.0))

    def test_a_normal_velocity_given_as_a_function_must_enter_too(self):
        def check(location, face_type, normal_speed):
            velocity = [0.0, 0.0, 0.0]
            velocity["xy".index(location[0])] = normal_speed
            bc = self._resolve(location, type=face_type, velocity=velocity)
            boundary.check_function_winds_enter({location: bc}, cells=[20, 20], dl=[0.1, 0.1])

        inflow = "super-magnetofast-hybrid-inflow"
        check("xlower", inflow, lambda x, y: 1.0 + y)  # enters everywhere
        check("yupper", inflow, lambda x, y: -1.0 - x)
        with self.assertRaisesRegex(ValueError, "xlower.*protons|protons.*xlower"):
            check("xlower", inflow, lambda x, y: 1.0 - y)  # leaves for y > 1
        with self.assertRaisesRegex(ValueError, "yupper"):
            check("yupper", inflow, lambda x, y: 1.0)

    def test_populate_dict_writes_a_function_as_a_function_of_space_and_time(self):
        class Recorder:
            def __init__(self):
                self.values, self.functions = {}, {}

            def add_enum_int(self, path, enum, member):
                self.values[path] = member

            def add_double(self, path, val):
                self.values[path] = val

            add_bool = add_double

            def add_space_time_function(self, ndim, path, fn):
                self.functions[path] = (ndim, fn)

        bc = self._resolve(
            B=[1.0, 0.0, lambda x, y: 2.0],
            populations={
                "protons": {"density": lambda x, y, t: 1.0 + t, "vth": [0.3] * 3}
            },
        )
        dp = Recorder()
        bc.populate_dict(dp, "bc", 2)

        self.assertEqual(
            {"bc/B/z", "bc/populations/protons/density"}, set(dp.functions)
        )
        ndim, density = dp.functions["bc/populations/protons/density"]
        self.assertEqual(2, ndim)
        self.assertIs(bc.populations["protons"]["density"], density)
        self.assertEqual(1.0, dp.values["bc/B/x"])  # the numbers are written as before
        self.assertNotIn("bc/B/z", dp.values)


class TestGhostLayerCrossing(unittest.TestCase):
    """A particle must not cross more than the particle ghost layer in one step
    (decision of 2026-11-23: a warning, the run goes on with a too low flux).

        (|V_n| + 3 vth_n) dt  <=  w dx        w: 1 cell at order 1, 2 at orders 2 and 3
    """

    def test_particle_ghost_width(self):
        self.assertEqual(1, boundary.particle_ghost_width(1))
        self.assertEqual(2, boundary.particle_ghost_width(2))
        self.assertEqual(2, boundary.particle_ghost_width(3))

    def _check(self, speed, vth, interp_order=1):
        return boundary.warn_if_particles_cross_the_ghost_layer(
            location="xlower",
            population="protons",
            normal_speed=speed,
            normal_vth=vth,
            time_step=0.01,
            dl=0.1,
            interp_order=interp_order,
        )

    def test_no_warning_below_the_limit(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            self.assertFalse(self._check(5.0, 1.0))  # (5 + 3) 0.01 = 0.08 <= 0.1
            self.assertFalse(self._check(-5.0, 1.0))  # the sign of V_n does not matter
            self.assertFalse(self._check(15.0, 1.0, interp_order=2))  # 0.18 <= 0.2

    def test_warning_names_the_face_the_population_the_value_and_the_limit(self):
        with self.assertWarns(UserWarning) as caught:
            self.assertTrue(self._check(9.0, 1.0))  # 0.12 > 0.1
        message = str(caught.warning)
        for part in ("xlower", "protons", "0.12", "0.1", "too low"):
            self.assertIn(part, message)


class TestSuperMagnetofastHybridInflowSimulationChecks(unittest.TestCase):
    """Checks that need the whole Simulation: time step, mesh, interpolation order."""

    def setUp(self):
        from pyphare.pharein import global_vars

        global_vars.sim = None

    def tearDown(self):
        from pyphare.pharein import global_vars

        global_vars.sim = None

    def _simulation(self, velocity, vth, time_step=0.01, interp_order=1):
        from pyphare.pharein import simulation

        return simulation.Simulation(
            time_step=time_step,
            final_time=10 * time_step,
            cells=(20, 20),
            dl=(0.1, 0.1),
            interp_order=interp_order,
            domain_boundaries={
                "xlower": {
                    "type": "super-magnetofast-hybrid-inflow",
                    "velocity": velocity,
                    "B": [1.0, 0.0, 0.0],
                    "populations": {"protons": {"density": 1.0, "vth": [vth] * 3}},
                },
                "xupper": {"type": "open"},
            },
        )

    def test_a_too_fast_wind_warns_at_setup(self):
        with self.assertWarnsRegex(UserWarning, "xlower.*protons"):
            self._simulation(velocity=9.0, vth=1.0)

    def test_a_slow_wind_does_not_warn(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            warnings.filterwarnings("ignore", message="hybrid open faces")
            self._simulation(velocity=5.0, vth=1.0)


class TestBoundaryTypeEnum(unittest.TestCase):
    def test_every_type_maps_to_a_cpp_enum_member(self):
        from pyphare.cpp import cpp_etc_lib

        members = cpp_etc_lib().BoundaryType.__members__
        for boundary_type in boundary._type_to_class:
            self.assertIn(boundary.boundary_type_enum_member(boundary_type), members)


def _sim(boundaries):
    """What the layer functions read of a Simulation: 40 x 32 cells of 0.2 x 0.5."""
    from types import SimpleNamespace

    return SimpleNamespace(domain_boundaries=boundaries, cells=(40, 32), dl=(0.2, 0.5))


class TestDampingLayer(unittest.TestCase):
    """'damping_layer' of a hybrid open face: Ohm's law raises η and ν near the face."""

    @staticmethod
    def _resolve(layer, model="HybridModel", location="xupper"):
        other = "xlower" if location == "xupper" else "xupper"
        return boundary.resolve_boundaries(
            2,
            domain_boundaries={
                location: {"type": "open", "damping_layer": layer},
                other: {"type": "open"},
            },
            model_options=[model],
        )[1]

    def test_open_face_takes_a_layer_and_fills_the_defaults(self):
        resolved = self._resolve({"thickness": 10, "nu_max": 0.1})
        self.assertEqual(
            {"thickness": 10, "eta_max": 0.0, "nu_max": 0.1},
            resolved["xupper"].damping_layer,
        )
        self.assertIsNone(resolved["xlower"].damping_layer)

    def test_layer_rejected_by_mhd_model(self):
        with self.assertRaises(ValueError):
            self._resolve({"thickness": 10, "eta_max": 0.1}, model="MHDModel")

    def test_bad_layers_rejected(self):
        bad = [
            ({"eta_max": 0.1}, KeyError),  # no thickness
            ({"thickness": 0, "eta_max": 0.1}, ValueError),
            ({"thickness": 2.5, "eta_max": 0.1}, ValueError),  # whole cells only
            ({"thickness": True, "eta_max": 0.1}, ValueError),
            ({"thickness": 4, "eta_max": -0.1}, ValueError),
            ({"thickness": 4, "nu_max": float("inf")}, ValueError),
            ({"thickness": 4}, ValueError),  # damps nothing
            ({"thickness": 4, "eta_max": 0.1, "factor": 10}, ValueError),  # unknown key
            ([4, 0.1], TypeError),
        ]
        for layer, error in bad:
            with self.subTest(layer=layer):
                with self.assertRaises(error):
                    self._resolve(layer)

    def test_layers_for_ohm_are_lengths_from_the_domain_origin(self):
        resolved = self._resolve({"thickness": 10, "eta_max": 0.2, "nu_max": 0.3})
        resolved["xlower"] = boundary.OpenBoundary(
            damping_layer={"thickness": 4, "nu_max": 0.5}, location="xlower"
        )
        sim = _sim(resolved)
        layers = sorted(boundary.damping_layers(sim), key=lambda l: l["lower"])
        upper, lower = layers
        self.assertEqual(
            {
                "direction": 0,
                "lower": False,
                "face": 8.0,
                "thickness": 2.0,
                "eta_max": 0.2,
                "nu_max": 0.3,
            },
            upper,
        )
        self.assertEqual(
            {
                "direction": 0,
                "lower": True,
                "face": 0.0,
                "thickness": 0.8,
                "eta_max": 0.0,
                "nu_max": 0.5,
            },
            lower,
        )

    def test_layer_thicker_than_the_domain_rejected(self):
        resolved = self._resolve({"thickness": 50, "eta_max": 0.2})
        sim = _sim(resolved)
        with self.assertRaises(ValueError):
            boundary.damping_layers(sim)

    def test_unstable_layer_warns(self):
        def warned(layer, dt, dl, eta=0.0, nu=0.01):
            resolved = self._resolve(layer)
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                out = boundary.warn_if_damping_layer_unstable(resolved, dt, dl, eta, nu)
            self.assertEqual(
                out, any("damping layer at 'xupper'" in str(w.message) for w in caught)
            )
            return out

        # ν: dx 0.2, dt 0.005, 2D: 0.1 * 0.005 * 200² = 20 > 2
        self.assertTrue(warned({"thickness": 10, "nu_max": 0.09}, 0.005, [0.2, 0.2]))
        # ν: dx 1, dt 0.1 (Daughton T6): 0.1 * 0.1 * 8² = 0.64, fine
        self.assertFalse(warned({"thickness": 5, "nu_max": 0.09}, 0.1, [1.0, 1.0]))
        # η: the run that blew up in 40 iterations: 0.5 * 0.005 / 0.04 = 0.0625 > 0.003
        self.assertTrue(warned({"thickness": 10, "eta_max": 0.5}, 0.005, [0.2, 0.2]))
        # η: the stable layer run of kaa: 0.05 * 0.005 / 0.04 = 0.00625 > 0.003 (conservative)
        self.assertTrue(warned({"thickness": 10, "eta_max": 0.05}, 0.005, [0.2, 0.2]))
        # η: 0.5 at dt 0.0001: 0.00125, fine
        self.assertFalse(warned({"thickness": 10, "eta_max": 0.5}, 0.0001, [0.2, 0.2]))

    def test_hybrid_open_faces_warn_once_for_super_fast_outflow(self):
        def warned(resolved, model_options):
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                out = boundary.warn_hybrid_open_faces_need_super_fast_outflow(
                    resolved, model_options
                )
            messages = [str(w.message) for w in caught if "fast speed" in str(w.message)]
            self.assertEqual(len(messages), int(out))
            return messages

        two_open = self._resolve({"thickness": 4, "eta_max": 0.1})
        two_open["xlower"] = boundary.OpenBoundary(location="xlower")
        messages = warned(two_open, ["HybridModel"])
        self.assertEqual(1, len(messages))
        self.assertIn("'xlower'", messages[0])
        self.assertIn("'xupper'", messages[0])
        self.assertEqual(1, len(warned(two_open, ["MHDModel", "HybridModel"])))
        self.assertEqual([], warned(two_open, ["MHDModel"]))
        _, periodic = boundary.resolve_boundaries(2)
        self.assertEqual([], warned(periodic, ["HybridModel"]))

    def _two_layers(self, lower_cells, upper_cells):
        resolved = self._resolve({"thickness": upper_cells, "nu_max": 0.1})
        resolved["xlower"] = boundary.OpenBoundary(
            damping_layer={"thickness": lower_cells, "nu_max": 0.1}, location="xlower"
        )
        return resolved

    def test_overlapping_layers_of_opposite_faces_rejected(self):
        # 40 cells along x: 25 + 20 overlap
        with self.assertRaisesRegex(ValueError, "'xlower'.*'xupper'.*overlap"):
            boundary.check_damping_layers(self._two_layers(25, 20), (40, 32))

    def test_layers_that_meet_or_leave_a_gap_accepted(self):
        for lower_cells, upper_cells in ((20, 20), (10, 10)):
            with self.subTest(lower=lower_cells, upper=upper_cells):
                boundary.check_damping_layers(self._two_layers(lower_cells, upper_cells), (40, 32))


class TestMaskLayer(unittest.TestCase):
    """'mask_layer' of a hybrid inflow face: the tangential B - B0 is damped near the face."""

    @staticmethod
    def _resolve(layer, location="xlower", btype="super-magnetofast-hybrid-inflow"):
        other = "xupper" if location == "xlower" else "xlower"
        bc = {"type": btype, "mask_layer": layer}
        if btype == "super-magnetofast-hybrid-inflow":
            bc.update(
                velocity=0.5,
                B=[1.0, 0.2, -0.3],
                populations={"protons": {"density": 1.0, "vth": [0.3, 0.3, 0.3]}},
            )
        return boundary.resolve_boundaries(
            2,
            domain_boundaries={location: bc, other: {"type": "open"}},
            model_options=["HybridModel"],
        )[1]

    def test_inflow_face_takes_a_layer_and_fills_the_strength(self):
        resolved = self._resolve({"thickness": 25})
        self.assertEqual(
            {"thickness": 25, "strength": 0.01, "ions": False}, resolved["xlower"].mask_layer
        )
        resolved = self._resolve({"thickness": 25, "strength": 0.05})
        self.assertEqual(0.05, resolved["xlower"].mask_layer["strength"])

    def test_no_layer_by_default(self):
        resolved = boundary.resolve_boundaries(
            2,
            domain_boundaries={
                "xlower": {
                    "type": "super-magnetofast-hybrid-inflow",
                    "velocity": 0.5,
                    "B": [1.0, 0.0, 0.0],
                    "populations": {"protons": {"density": 1.0, "vth": [0.3, 0.3, 0.3]}},
                },
                "xupper": {"type": "open"},
            },
            model_options=["HybridModel"],
        )[1]
        self.assertIsNone(resolved["xlower"].mask_layer)

    def test_other_faces_refuse_the_key(self):
        for btype in ("open", "reflective"):
            with self.subTest(btype=btype):
                with self.assertRaises(ValueError):
                    self._resolve({"thickness": 10}, btype=btype)

    def test_bad_layers_rejected(self):
        bad = [
            ({"strength": 0.01}, KeyError),  # no thickness
            ({"thickness": 0}, ValueError),
            ({"thickness": 2.5}, ValueError),  # whole cells only
            ({"thickness": True}, ValueError),
            ({"thickness": 4, "strength": 0.0}, ValueError),  # masks nothing
            ({"thickness": 4, "strength": 1.5}, ValueError),  # F < 0
            ({"thickness": 4, "strength": float("nan")}, ValueError),
            ({"thickness": 4, "strength": True}, ValueError),
            ({"thickness": 4, "r": 0.1}, ValueError),  # unknown key
            ({"thickness": 4, "ions": 1}, ValueError),  # True or False only
            ([4, 0.01], TypeError),
        ]
        for layer, error in bad:
            with self.subTest(layer=layer):
                with self.assertRaises(error):
                    self._resolve(layer)

    def test_layers_for_the_solver_carry_lengths_and_b0(self):
        resolved = self._resolve({"thickness": 10, "strength": 0.02}, location="xupper")
        sim = _sim(resolved)
        self.assertEqual(
            [
                {
                    "direction": 0,
                    "lower": False,
                    "face": 8.0,
                    "thickness": 2.0,
                    "strength": 0.02,
                    "B0": (1.0, 0.2, -0.3),
                    "winds": {},
                }
            ],
            boundary.mask_layers(sim),
        )

    def test_a_layer_that_masks_the_ions_carries_the_wind_of_each_population(self):
        resolved = self._resolve({"thickness": 10, "ions": True})
        sim = _sim(resolved)
        (layer,) = boundary.mask_layers(sim)
        (pop,) = resolved["xlower"].populations.values()
        self.assertEqual(
            {"protons": {"density": pop["density"], "velocity": tuple(pop["velocity"])}},
            layer["winds"],
        )

    def test_a_face_given_as_functions_gives_its_functions_to_the_mask(self):
        import numpy as np

        resolved = boundary.resolve_boundaries(
            2,
            domain_boundaries={
                "xlower": {
                    "type": "super-magnetofast-hybrid-inflow",
                    "velocity": 0.5,
                    "B": [1.0, lambda x, y: 0.2 + y, 0.0],
                    "populations": {
                        "protons": {"density": lambda x, y, t: 1.0 + t, "vth": [0.3] * 3}
                    },
                    "mask_layer": {"thickness": 5, "ions": True},
                },
                "xupper": {"type": "open"},
            },
            model_options=["HybridModel"],
        )[1]
        (layer,) = boundary.mask_layers(_sim(resolved))
        x, y = np.zeros(2), np.array([0.5, 1.0])
        np.testing.assert_allclose([0.7, 1.2], layer["B0"][1](x, y, 3.0))
        self.assertEqual(1.0, layer["B0"][0])
        np.testing.assert_allclose([4.0, 4.0], layer["winds"]["protons"]["density"](x, y, 3.0))

    def test_layer_thicker_than_the_domain_rejected(self):
        resolved = self._resolve({"thickness": 50})
        sim = _sim(resolved)
        with self.assertRaises(ValueError):
            boundary.mask_layers(sim)


if __name__ == "__main__":
    unittest.main()
