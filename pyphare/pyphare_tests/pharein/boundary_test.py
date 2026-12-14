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


class TestPrescribedHybridFaceInputs(unittest.TestCase):
    """A prescribed-hybrid-face takes the keys of super-magnetofast-hybrid-inflow, plus the
    flags fixed_B and fixed_E (bools, default False). Its wind may point out of the box."""

    faces = TestSuperMagnetofastHybridInflowInputs.faces

    def _resolve(self, location="xlower", **bc_overrides):
        bc = {
            "type": "prescribed-hybrid-face",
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

    def _outward(self, location, speed=0.1):
        v = [0.0, 0.0, 0.0]
        v["xyz".index(location[0])] = -speed if location.endswith("lower") else speed
        return v

    def test_defaults(self):
        bc = self._resolve()
        self.assertIsInstance(bc, boundary.PrescribedHybridFaceBoundary)
        self.assertFalse(bc.fixed_B)
        self.assertFalse(bc.fixed_E)

    def test_outward_wind_accepted_on_every_face(self):
        for location in self.faces:
            outward = self._outward(location)
            with self.subTest(location=location):
                self.assertEqual(tuple(outward), self._resolve(location, velocity=outward).velocity)
                pops = {"protons": {"density": 1.0, "vth": [0.3] * 3, "velocity": outward}}
                bc = self._resolve(location, velocity=None, populations=pops)
                self.assertEqual(tuple(outward), bc.populations["protons"]["velocity"])

    def test_the_inflow_type_still_refuses_an_outward_wind(self):
        with self.assertRaisesRegex(ValueError, "must not point out of the box"):
            self._resolve(
                type="super-magnetofast-hybrid-inflow", velocity=self._outward("xlower")
            )

    def test_flags_are_bools(self):
        bc = self._resolve(fixed_B=True, fixed_E=True)
        self.assertTrue(bc.fixed_B)
        self.assertTrue(bc.fixed_E)
        for key in ("fixed_B", "fixed_E"):
            for bad in (1, 0, "yes", None):
                with self.subTest(key=key, bad=bad), self.assertRaises(TypeError):
                    self._resolve(**{key: bad})

    def test_populate_dict_writes_the_flags(self):
        class Recorder:
            def __init__(self):
                self.values = {}

            def add_enum_int(self, path, enum, member):
                self.values[path] = member

            def add_double(self, path, val):
                self.values[path] = val

            def add_bool(self, path, val):
                self.values[path] = val

        for fixed_B, fixed_E in ((False, False), (False, True), (True, False), (True, True)):
            with self.subTest(fixed_B=fixed_B, fixed_E=fixed_E):
                dp = Recorder()
                self._resolve(fixed_B=fixed_B, fixed_E=fixed_E).populate_dict(dp, "bc", 2)
                self.assertEqual("prescribed_hybrid_face", dp.values["bc/type"])
                self.assertIs(fixed_B, dp.values["bc/fixed_B"])
                self.assertIs(fixed_E, dp.values["bc/fixed_E"])
                self.assertEqual(1.0, dp.values["bc/B/x"])
                self.assertEqual(1.0, dp.values["bc/populations/protons/density"])

    def test_ghost_layer_warning_with_an_outward_or_zero_wind(self):
        def check(velocity):
            bc = self._resolve(velocity=velocity)
            boundary.check_ghost_layer_crossing(
                {"xlower": bc},
                time_step=0.01,
                cells=[20, 20],
                dl=[0.1, 0.1],
                interp_order=1,
            )

        with self.assertWarnsRegex(UserWarning, "xlower.*protons"):
            check(self._outward("xlower", speed=10.0))  # (10 + 3 x 0.3) 0.01 > 0.1
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            check(self._outward("xlower", speed=5.0))  # (5 + 0.9) 0.01 <= 0.1
            check(0.0)
            # a function is read where it is largest on the face (y < 2): 5 here
            check([lambda x, y: -5.0 - 5.0 * (y > 3.0), 0.0, 0.0])
        with self.assertWarnsRegex(UserWarning, "xlower.*protons"):
            check([lambda x, y: -5.0 - 5.0 * (y > 1.0), 0.0, 0.0])  # 10 for 1 < y < 2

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
        # a prescribed face lets a known plasma out
        check("xlower", "prescribed-hybrid-face", lambda x, y: 1.0 - y)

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
            self._simulation(velocity=5.0, vth=1.0)


class TestDaughtonOpenInputs(unittest.TestCase):
    """What a user may give a daughton-open face (2026-12-02: the paper's two filters only, B
    divergence-free Neumann or, with 'B', Dirichlet)."""

    def _resolve(self, location="xlower", **bc_overrides):
        bc = {"type": "daughton-open", "populations": ["protons"]}
        bc.update(bc_overrides)
        opposite = location[0] + ("upper" if location.endswith("lower") else "lower")
        return boundary.resolve_boundaries(
            2,
            domain_boundaries={location: bc, opposite: {"type": "open"}},
            model_options=["HybridModel"],
        )[1][location]

    def test_defaults(self):
        bc = self._resolve()
        self.assertIsInstance(bc, boundary.DaughtonOpenBoundary)
        self.assertEqual(["protons"], bc.populations)
        self.assertEqual(1.0, bc.tau_R)
        self.assertFalse(bc.space_filter)
        self.assertFalse(bc.time_filter)
        self.assertIsNone(bc.B)

    def test_filter_switches_are_bools(self):
        self.assertTrue(self._resolve(space_filter=True, time_filter=True).time_filter)
        for key in ("space_filter", "time_filter"):
            for bad in (1, "yes", None):
                with self.subTest(key=key, bad=bad), self.assertRaises(TypeError):
                    self._resolve(**{key: bad})

    def test_hybrid_only(self):
        with self.assertRaises(ValueError):
            boundary.resolve_boundaries(
                2,
                domain_boundaries={
                    "xlower": {"type": "daughton-open", "populations": ["protons"]},
                    "xupper": {"type": "open"},
                },
                model_options=["MHDModel"],
            )

    def test_populations_is_a_list_of_names(self):
        self.assertEqual(["protons", "alpha"], self._resolve(populations=("protons", "alpha")).populations)
        for bad in ("protons", [], [1], ["protons", "protons"], {"protons": {}}):
            with self.subTest(populations=bad), self.assertRaises((ValueError, TypeError)):
                self._resolve(populations=bad)

    def test_tau_R(self):
        self.assertEqual(0.0, self._resolve(tau_R=0).tau_R)  # no time filter
        self.assertEqual(2.5, self._resolve(tau_R=2.5).tau_R)
        for bad in (-1.0, float("nan"), float("inf"), True, "1"):
            with self.subTest(tau_R=bad), self.assertRaises((ValueError, TypeError)):
                self._resolve(tau_R=bad)

    def test_the_given_b(self):
        self.assertEqual((1.0, 0.0, 0.5), self._resolve(B=[1.0, 0.0, 0.5]).B)
        for bad in ([1.0, 0.0], [True, 0.0, 0.0], "B"):
            with self.subTest(B=bad), self.assertRaises((ValueError, TypeError)) as err:
                self._resolve(B=bad)
            self.assertIn("daughton-open", str(err.exception))

    def test_refuses_the_removed_keys(self):
        # removed on 2026-12-02: pull, frozen, test switches, relaxed ghost B, damping layer
        for key, val in (
            ("tau_T", 5.0),
            ("frozen", True),
            ("no_inward_drift", True),
            ("inject", False),
            ("B_relax", {"a": 0.2}),
            ("damping_layer", {"thickness": 5, "nu_max": 0.09}),
        ):
            with self.subTest(key=key), self.assertRaises((ValueError, TypeError)):
                self._resolve(**{key: val})

    def test_populate_dict_writes_what_cpp_reads(self):
        class Recorder:
            def __init__(self):
                self.values = {}

            def add_enum_int(self, path, enum, member):
                self.values[path] = member

            def add_double(self, path, val):
                self.values[path] = val

            def add_bool(self, path, val):
                self.values[path] = val

            def add_string(self, path, val):
                self.values[path] = val

            def add_vector_string(self, path, val):
                self.values[path] = list(val)

        for B in (None, [0.0, 0.0, 0.0]):
            with self.subTest(B=B):
                dp = Recorder()
                self._resolve(tau_R=0.5, B=B).populate_dict(dp, "bc", 2)
                self.assertEqual("daughton_open", dp.values["bc/type"])
                self.assertEqual(["protons"], dp.values["bc/populations"])
                self.assertEqual(0.5, dp.values["bc/tau_R"])
                self.assertEqual(False, dp.values["bc/space_filter"])  # filters off by default
                self.assertEqual(False, dp.values["bc/time_filter"])
                self.assertEqual(B is not None, "bc/B/x" in dp.values)
                if B is not None:
                    self.assertEqual("constant", dp.values["bc/B_extrapolation"])


class TestBoundaryTypeEnum(unittest.TestCase):
    def test_every_type_maps_to_a_cpp_enum_member(self):
        from pyphare.cpp import cpp_etc_lib

        members = cpp_etc_lib().BoundaryType.__members__
        for boundary_type in boundary._type_to_class:
            self.assertIn(boundary.boundary_type_enum_member(boundary_type), members)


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
        from types import SimpleNamespace

        resolved = self._resolve({"thickness": 10, "eta_max": 0.2, "nu_max": 0.3})
        resolved["xlower"] = boundary.OpenBoundary(
            damping_layer={"thickness": 4, "nu_max": 0.5}, location="xlower"
        )
        sim = SimpleNamespace(domain_boundaries=resolved, cells=(40, 32), dl=(0.2, 0.5))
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
        from types import SimpleNamespace

        resolved = self._resolve({"thickness": 50, "eta_max": 0.2})
        sim = SimpleNamespace(domain_boundaries=resolved, cells=(40, 32), dl=(0.2, 0.5))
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


class _Recorder:
    """What populate_dict writes, by path."""

    def __init__(self):
        self.values = {}

    def add_enum_int(self, path, enum, member):
        self.values[path] = member

    def add_double(self, path, val):
        self.values[path] = val

    def add_bool(self, path, val):
        self.values[path] = val

    def add_int(self, path, val):
        self.values[path] = val


class TestOpenFaceGhostState(unittest.TestCase):
    """The ghost state options of a hybrid open face (IMPL_SPEC_v1, task T9):

    stiffness       >= 0, default 0 (the fit alone, no wave)
    total_pressure  > 0, required when stiffness > 0
    max_amplitude   0 < a_max < 1, default 0.2
    wave_memory     >= 0, default 0; only with reference_inside = 0
    reference_inside  whole number of cells >= 0, default 8
    (fit_memory is gone: the fitted plasma has no time filter)
    """

    @staticmethod
    def _resolve(model="HybridModel", **keys):
        return boundary.resolve_boundaries(
            2,
            domain_boundaries={
                "xlower": {"type": "open", **keys},
                "xupper": {"type": "open"},
            },
            model_options=[model] if isinstance(model, str) else model,
        )[1]["xlower"]

    def test_defaults(self):
        bc = self._resolve()
        self.assertEqual(0.0, bc.stiffness)
        self.assertIsNone(bc.total_pressure)
        self.assertEqual(0.2, bc.max_amplitude)
        self.assertEqual(0.0, bc.wave_memory)
        self.assertEqual(8, bc.reference_inside)

    def test_given_values_are_kept_as_floats(self):
        bc = self._resolve(
            stiffness=1,
            total_pressure=2,
            max_amplitude=0.1,
            wave_memory=4,
            reference_inside=0,
        )
        self.assertEqual(
            (1.0, 2.0, 0.1, 4.0),
            (
                bc.stiffness,
                bc.total_pressure,
                bc.max_amplitude,
                bc.wave_memory,
            ),
        )
        self.assertIsInstance(bc.stiffness, float)
        self.assertIsInstance(bc.wave_memory, float)

    def test_the_reference_is_read_a_whole_number_of_cells_inside(self):
        self.assertEqual(4, self._resolve(reference_inside=4).reference_inside)
        self.assertIsInstance(self._resolve(reference_inside=4.0).reference_inside, int)
        for bad in (-1, 2.5, True, "8", float("nan"), float("inf")):
            with (
                self.subTest(reference_inside=bad),
                self.assertRaisesRegex(ValueError, "reference_inside"),
            ):
                self._resolve(reference_inside=bad)

    def test_a_remembered_reference_is_not_read_inside(self):
        with self.assertRaisesRegex(ValueError, "reference_inside"):
            self._resolve(wave_memory=4.0)  # the default reads the reference inside
        self.assertEqual(
            4.0, self._resolve(wave_memory=4.0, reference_inside=0).wave_memory
        )
        # the pull towards a total pressure goes with both
        self._resolve(stiffness=0.5, total_pressure=1.5)
        self._resolve(stiffness=0.5, total_pressure=1.5, reference_inside=0)

    def test_bad_values_rejected(self):
        nan, inf = float("nan"), float("inf")
        bad = [
            ("stiffness", -0.1),
            ("stiffness", nan),
            ("stiffness", inf),
            ("stiffness", True),
            ("stiffness", "1"),
            ("max_amplitude", 0.0),
            ("max_amplitude", 1.0),
            ("max_amplitude", 1.5),
            ("max_amplitude", -0.1),
            ("max_amplitude", nan),
            ("wave_memory", -1.0),
            ("wave_memory", nan),
            ("wave_memory", inf),
            ("total_pressure", 0.0),
            ("total_pressure", -1.0),
            ("total_pressure", inf),
        ]
        for key, val in bad:
            with (
                self.subTest(key=key, val=val),
                self.assertRaisesRegex(ValueError, key),
            ):
                self._resolve(**{key: val})

    def test_fit_memory_is_an_unknown_key(self):
        with self.assertRaisesRegex(ValueError, "does not take"):
            self._resolve(fit_memory=1.0)

    def test_a_stiff_face_needs_a_total_pressure(self):
        with self.assertRaisesRegex(ValueError, "total_pressure"):
            self._resolve(stiffness=0.5)
        self.assertEqual(
            1.5, self._resolve(stiffness=0.5, total_pressure=1.5).total_pressure
        )
        self.assertEqual(
            0.0, self._resolve(stiffness=0.0).stiffness
        )  # no reference needed

    def test_populate_dict_writes_what_cpp_reads(self):
        dp = _Recorder()
        self._resolve(
            stiffness=0.5, total_pressure=1.5, wave_memory=8.0, reference_inside=0
        ).populate_dict(dp, "bc", 2)
        self.assertEqual(
            {
                "bc/type": "open",
                "bc/stiffness": 0.5,
                "bc/total_pressure": 1.5,
                "bc/max_amplitude": 0.2,
                "bc/wave_memory": 8.0,
                "bc/reference_inside": 0,
            },
            dp.values,
        )

    def test_populate_dict_without_total_pressure_leaves_it_out(self):
        dp = _Recorder()
        self._resolve().populate_dict(dp, "bc", 2)
        self.assertNotIn("bc/total_pressure", dp.values)
        self.assertEqual(0.0, dp.values["bc/stiffness"])
        self.assertEqual(0.0, dp.values["bc/wave_memory"])
        self.assertEqual(8, dp.values["bc/reference_inside"])
        self.assertIsInstance(dp.values["bc/reference_inside"], int)

    def test_the_damping_layer_is_still_taken(self):
        bc = self._resolve(
            stiffness=0.5,
            total_pressure=1.5,
            damping_layer={"thickness": 10, "nu_max": 0.1},
        )
        self.assertEqual(
            {"thickness": 10, "eta_max": 0.0, "nu_max": 0.1}, bc.damping_layer
        )
        dp = _Recorder()
        bc.populate_dict(dp, "bc", 2)  # the layer goes to Ohm's law, not to the face
        self.assertFalse(any("damping" in path for path in dp.values))

    def test_hybrid_only_keys_refused_without_a_hybrid_model(self):
        for keys in (
            {"stiffness": 0.5, "total_pressure": 1.5},
            {"max_amplitude": 0.1},
            {"wave_memory": 1.0, "reference_inside": 0},
            {"reference_inside": 4},
            {"total_pressure": 1.5},
        ):
            with (
                self.subTest(keys=keys),
                self.assertRaisesRegex(ValueError, "HybridModel"),
            ):
                self._resolve(model="MHDModel", **keys)
        self._resolve(model="MHDModel")  # a plain open face stays an MHD face
        self._resolve(
            model="MHDModel", stiffness=0.0, max_amplitude=0.2, wave_memory=0.0
        )  # the defaults
        self._resolve(
            model=["MHDModel", "HybridModel"], stiffness=0.5, total_pressure=1.5
        )


class TestPrescribedFaceIsTheBaseOfTheInflow(unittest.TestCase):
    """super-magnetofast-hybrid-inflow is a prescribed-hybrid-face with fixed_B = fixed_E = True
    (not user keys) and a wind that does not leave the box (review finding 4)."""

    @property
    def wind(self):
        return {"protons": {"density": 1.0, "vth": [0.3, 0.3, 0.3]}}

    def _resolve(self, **bc):
        return boundary.resolve_boundaries(
            1,
            domain_boundaries={"xlower": bc, "xupper": {"type": "open"}},
            model_options=["HybridModel"],
        )[1]["xlower"]

    def test_the_inflow_is_a_prescribed_face_with_both_fields_fixed(self):
        bc = self._resolve(
            type="super-magnetofast-hybrid-inflow",
            velocity=1.0,
            B=[1, 0, 0],
            populations=self.wind,
        )
        self.assertIsInstance(bc, boundary.PrescribedHybridFaceBoundary)
        self.assertTrue(bc.fixed_B)
        self.assertTrue(bc.fixed_E)
        prescribed = self._resolve(
            type="prescribed-hybrid-face",
            velocity=1.0,
            B=[1, 0, 0],
            populations=self.wind,
        )
        self.assertNotIsInstance(
            prescribed, boundary.SuperMagnetofastHybridInflowBoundary
        )

    def test_the_inflow_takes_no_flags(self):
        for key in ("fixed_B", "fixed_E"):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, key):
                self._resolve(
                    type="super-magnetofast-hybrid-inflow",
                    velocity=1.0,
                    B=[1, 0, 0],
                    populations=self.wind,
                    **{key: False},
                )

    def test_the_inflow_requires_B(self):
        with self.assertRaisesRegex(KeyError, "'B'"):
            self._resolve(
                type="super-magnetofast-hybrid-inflow",
                velocity=1.0,
                populations=self.wind,
            )

    def test_a_prescribed_face_needs_B_only_when_a_field_is_fixed(self):
        bc = self._resolve(
            type="prescribed-hybrid-face", velocity=-1.0, populations=self.wind
        )
        self.assertIsNone(bc.B)
        dp = _Recorder()
        bc.populate_dict(dp, "bc", 1)
        self.assertFalse(any(path.startswith("bc/B/") for path in dp.values))
        for flag in ("fixed_B", "fixed_E"):
            with self.subTest(flag=flag), self.assertRaisesRegex(KeyError, "'B'"):
                self._resolve(
                    type="prescribed-hybrid-face",
                    velocity=1.0,
                    populations=self.wind,
                    **{flag: True},
                )

    def test_the_normal_b_check_runs_when_a_field_reads_B(self):
        from types import SimpleNamespace

        def check(bc):
            sim = SimpleNamespace(
                domain_boundaries={"xlower": bc},
                simulation_domain=lambda: [1.0],
                cells=[10],
                dl=[0.1],
                ndim=1,
            )
            # initial B_x = 0.5, the face's B_x = 1: a jump of B_n
            boundary.check_inflow_normal_b(sim, [lambda x: 0.5 + 0 * x] * 3)

        face = dict(
            type="prescribed-hybrid-face",
            velocity=1.0,
            B=[1, 0, 0],
            populations=self.wind,
        )
        check(self._resolve(**face))  # neither field reads B: no check
        # fixed_B: a jump of B_n; fixed_E: E = -V x B of another B_n than the box's
        for flag in ("fixed_B", "fixed_E"):
            with self.subTest(flag=flag), self.assertRaisesRegex(ValueError, "xlower"):
                check(self._resolve(**face, **{flag: True}))
        face["type"] = "super-magnetofast-hybrid-inflow"
        with self.assertRaisesRegex(ValueError, "xlower"):
            check(self._resolve(**face))
        # the same B_n as the box: accepted
        face["B"] = [0.5, 0, 0]
        check(self._resolve(**face))
        # a normal B given as a function is read on the face at t = 0, as the initial B is
        # (also on a restart)
        face["B"] = [lambda x, t: 0.5 + t, 0, 0]
        check(self._resolve(**face))
        face["B"] = [lambda x, t: 0.6 + t, 0, 0]
        with self.assertRaisesRegex(ValueError, "xlower"):
            check(self._resolve(**face))


class TestRampTime(unittest.TestCase):
    """'ramp_time' of a prescribed-hybrid-face: the drive (E and the bulk velocity of the drawn
    particles) rises smoothly from 0 over that time. A float >= 0, default 0 (no ramp); not a key
    of super-magnetofast-hybrid-inflow, whose wind is there from the start."""

    def _resolve(self, **keys):
        bc = {
            "type": "prescribed-hybrid-face",
            "velocity": [0.0, -0.2, 0.0],
            "B": [1.0, 0.0, 0.0],
            "populations": {"protons": {"density": 1.0, "vth": [0.3, 0.3, 0.3]}},
            "fixed_E": True,
            **keys,
        }
        return boundary.resolve_boundaries(
            2,
            domain_boundaries={"yupper": bc, "ylower": {"type": "open"}},
            model_options=["HybridModel"],
        )[1]["yupper"]

    def test_default_is_no_ramp(self):
        self.assertEqual(0.0, self._resolve().ramp_time)

    def test_a_ramp_is_kept_as_a_float(self):
        bc = self._resolve(ramp_time=5)
        self.assertEqual(5.0, bc.ramp_time)
        self.assertIsInstance(bc.ramp_time, float)

    def test_bad_ramp_times_rejected(self):
        for bad in (-1.0, float("nan"), float("inf"), True, "5"):
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, "ramp_time"):
                self._resolve(ramp_time=bad)

    def test_populate_dict_writes_it(self):
        for ramp_time in (0.0, 5.0):
            with self.subTest(ramp_time=ramp_time):
                dp = _Recorder()
                self._resolve(ramp_time=ramp_time).populate_dict(dp, "bc", 2)
                self.assertEqual(ramp_time, dp.values["bc/ramp_time"])

    def test_refused_on_the_super_magnetofast_inflow(self):
        inflow = {
            "type": "super-magnetofast-hybrid-inflow",
            "velocity": [0.0, -0.2, 0.0],
            "B": [1.0, 0.0, 0.0],
            "populations": {"protons": {"density": 1.0, "vth": [0.3, 0.3, 0.3]}},
        }

        def resolve(bc):
            return boundary.resolve_boundaries(
                2,
                domain_boundaries={"yupper": bc, "ylower": {"type": "open"}},
                model_options=["HybridModel"],
            )

        resolve(inflow)  # the same face without the key is valid
        with self.assertRaisesRegex(ValueError, r"does not take \['ramp_time'\]"):
            resolve({**inflow, "ramp_time": 5.0})


if __name__ == "__main__":
    unittest.main()
