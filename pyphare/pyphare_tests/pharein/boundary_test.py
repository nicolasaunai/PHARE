import unittest

import numpy as np
from declared_faces import hybrid_inflow, mhd_inflow, resolve_face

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


class TestInflowSpeed(unittest.TestCase):
    def test_a_speed_that_is_not_finite_is_refused(self):
        for inflow, model in ((hybrid_inflow, "HybridModel"), (mhd_inflow, "MHDModel")):
            for speed in (float("nan"), float("inf")):
                with (
                    self.subTest(model=model, speed=speed),
                    self.assertRaisesRegex(ValueError, "'velocity'.*'xlower'.*finite"),
                ):
                    resolve_face("xlower", inflow(velocity=speed), model=model)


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

        def scaled(x, y, amplitude):
            return amplitude + 0 * y

        x, y = np.zeros(2), np.ones(2)
        for bz in (lambda x, y, amplitude=0.3: amplitude + 0 * y, functools.partial(scaled, amplitude=0.3)):
            with self.subTest(bz=bz):
                bc = self._resolve(B=[1.0, 0.0, bz])
                np.testing.assert_array_equal([0.3, 0.3], bc.B[2](x, y, 7.0))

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


class TestBoundaryTypeEnum(unittest.TestCase):
    def test_every_type_maps_to_a_cpp_enum_member(self):
        from pyphare.cpp import cpp_etc_lib

        members = cpp_etc_lib().BoundaryType.__members__
        for boundary_type in boundary._BOUNDARY_CLASSES:
            self.assertIn(boundary.boundary_type_enum_member(boundary_type), members)


if __name__ == "__main__":
    unittest.main()
