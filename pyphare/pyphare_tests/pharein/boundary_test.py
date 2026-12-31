import functools
import unittest

import numpy as np
from ddt import data, ddt, unpack
from declared_faces import OPEN, hybrid_inflow, mhd_inflow, resolve, resolve_face

from pyphare.pharein import boundary

FACES = ("xlower", "xupper", "ylower", "yupper")
REFLECTIVE = {"type": "reflective"}
PROTONS = {"density": 1.0, "vth": [0.3, 0.3, 0.3]}
ALPHAS = {"density": 0.04, "vth": [0.1, 0.1, 0.1]}


def without(key, face):
    return {k: value for k, value in face.items() if k != key}


def inward_sign(location):
    return 1.0 if location.endswith("lower") else -1.0


def vector_at(location, *, normal, along):
    """A vector of the plane, from its components normal to the face and along it."""
    return (normal, along, 0.0) if location[0] == "x" else (along, normal, 0.0)


@ddt
class TestFacesOfTheDomain(unittest.TestCase):
    """Which directions are periodic, and the type of each face."""

    def test_default_all_periodic(self):
        periodicities, resolved = boundary.resolve_boundaries(2)
        self.assertEqual([True, True], periodicities)
        for location in FACES:
            self.assertIsInstance(resolved[location], boundary.NoneBoundary)
            self.assertEqual("none", resolved[location].type)

    @data("MHDModel", "HybridModel")
    def test_a_direction_with_given_faces_is_not_periodic(self, model):
        periodicities, resolved = boundary.resolve_boundaries(
            2, domain_boundaries={"xlower": OPEN, "xupper": REFLECTIVE}, model_options=[model]
        )
        self.assertEqual([False, True], periodicities)
        self.assertIsInstance(resolved["xlower"], boundary.OpenBoundary)
        self.assertIsInstance(resolved["xupper"], boundary.ReflectiveBoundary)
        self.assertIsInstance(resolved["ylower"], boundary.NoneBoundary)

    @data(
        ("a face without the opposite one", {"xlower": OPEN}, ValueError),
        ("a face without the opposite one", {"xupper": OPEN}, ValueError),
        ("type none", {"xlower": {"type": "none"}, "xupper": OPEN}, ValueError),
        ("no type", {"xlower": {}, "xupper": OPEN}, KeyError),
        ("unknown location", {"not_a_location": OPEN}, ValueError),
        ("open takes no density", {"xlower": {**OPEN, "density": 1.0}, "xupper": OPEN}, ValueError),
    )
    @unpack
    def test_wrong_faces(self, _, faces, error):
        with self.assertRaises(error):
            resolve(faces, model="MHDModel")

    def test_location_beyond_dimension_rejected(self):
        with self.assertRaises(ValueError):
            resolve({"ylower": OPEN, "yupper": OPEN}, ndim=1, model="MHDModel")

    @data((mhd_inflow(), "HybridModel"), (hybrid_inflow(), "MHDModel"))
    @unpack
    def test_an_inflow_face_is_for_its_model_only(self, face, model):
        with self.assertRaises(ValueError):
            resolve_face("xlower", face, model=model)


class TestInflowSpeed(unittest.TestCase):
    def test_a_speed_that_is_not_finite_is_refused(self):
        for inflow, model in ((hybrid_inflow, "HybridModel"), (mhd_inflow, "MHDModel")):
            for speed in (float("nan"), float("inf")):
                with (
                    self.subTest(model=model, speed=speed),
                    self.assertRaisesRegex(ValueError, "'velocity'.*'xlower'.*finite"),
                ):
                    resolve_face("xlower", inflow(velocity=speed), model=model)


@ddt
class TestMHDInflow(unittest.TestCase):
    @data(*FACES)
    def test_a_scalar_velocity_points_inward(self, location):
        face = resolve_face(location, mhd_inflow(velocity=2.0), model="MHDModel")
        self.assertEqual(
            vector_at(location, normal=2.0 * inward_sign(location), along=0.0), face.velocity
        )

    @data(*FACES)
    def test_a_velocity_vector_must_enter(self, location):
        inward = vector_at(location, normal=2.0 * inward_sign(location), along=0.5)
        face = resolve_face(location, mhd_inflow(velocity=list(inward)), model="MHDModel")
        self.assertEqual(inward, face.velocity)

        outward = vector_at(location, normal=-2.0 * inward_sign(location), along=0.0)
        tangential = vector_at(location, normal=0.0, along=2.0)
        for velocity in (-2.0, 0.0, list(outward), list(tangential)):
            with self.subTest(velocity=velocity), self.assertRaises(ValueError):
                resolve_face(location, mhd_inflow(velocity=velocity), model="MHDModel")

    @data(
        ("B is a number", mhd_inflow(B=0.5), (TypeError, ValueError)),
        ("B is a function", mhd_inflow(B=[lambda x, y, t: 0.5, 1.0, 0.0]), ValueError),
        ("no pressure", without("pressure", mhd_inflow()), KeyError),
        ("unknown parameter", mhd_inflow(temperature=1.0), ValueError),
    )
    @unpack
    def test_wrong_parameters(self, _, face, error):
        with self.assertRaises(error):
            resolve_face("xlower", face, model="MHDModel")


@ddt
class TestHybridInflow(unittest.TestCase):
    """What a user may give a super-magnetofast-hybrid-inflow face (decisions of 2026-11-23).

    normal velocity of the wind   V_n > 0   a wind
                                  V_n = 0   a thermal source (only the thermal motion enters)
                                  V_n < 0   refused: the wind must not point out of the box
    """

    def test_the_wind_of_a_face(self):
        face = resolve_face("xlower", hybrid_inflow(velocity=2.0))
        self.assertIsInstance(face, boundary.SuperMagnetofastHybridInflowBoundary)
        self.assertEqual((2.0, 0.0, 0.0), face.velocity)
        self.assertEqual((1.0, 0.0, 0.0), face.B)
        protons = face.populations["protons"]
        self.assertEqual(1.0, protons["density"])
        self.assertEqual((2.0, 0.0, 0.0), protons["velocity"])  # face velocity by default
        self.assertEqual((0.3, 0.3, 0.3), protons["vth"])

    def test_one_velocity_per_population(self):
        populations = {
            "protons": {**PROTONS, "velocity": 2.0},
            "alpha": {**ALPHAS, "velocity": 2.2},
        }
        face = resolve_face("xlower", without("velocity", hybrid_inflow(populations=populations)))
        self.assertIsNone(face.velocity)
        self.assertEqual((2.0, 0.0, 0.0), face.populations["protons"]["velocity"])
        self.assertEqual((2.2, 0.0, 0.0), face.populations["alpha"]["velocity"])

    @data(
        ("the face and all the populations", True, True, True),
        ("the face and one population", True, False, True),
        ("one population of two", False, False, True),
        ("nobody", False, False, False),
    )
    @unpack
    def test_the_velocity_is_given_by_the_face_or_by_each_population(
        self, _, by_face, by_protons, by_alphas
    ):
        populations = {
            "protons": {**PROTONS, **({"velocity": 2.0} if by_protons else {})},
            "alpha": {**ALPHAS, **({"velocity": 2.2} if by_alphas else {})},
        }
        face = hybrid_inflow(populations=populations)
        with self.assertRaises(ValueError):
            resolve_face("xlower", face if by_face else without("velocity", face))

    @data(*FACES)
    def test_a_scalar_velocity_points_inward(self, location):
        face = resolve_face(location, hybrid_inflow(velocity=2.0))
        self.assertEqual(
            vector_at(location, normal=2.0 * inward_sign(location), along=0.0), face.velocity
        )

    @data(*FACES)
    def test_zero_normal_velocity_is_a_thermal_source(self, location):
        for velocity in (0.0, [0.0] * 3, vector_at(location, normal=0.0, along=0.7)):
            with self.subTest(velocity=velocity):
                face = resolve_face(location, hybrid_inflow(velocity=velocity))
                self.assertEqual(0.0, face.velocity["xyz".index(location[0])])

    def test_zero_normal_velocity_of_a_population(self):
        protons = {**PROTONS, "velocity": [0.0, 0.5, 0.0]}
        face = resolve_face(
            "xlower", hybrid_inflow(velocity=None, populations={"protons": protons})
        )
        self.assertEqual((0.0, 0.5, 0.0), face.populations["protons"]["velocity"])

    @data(*FACES)
    def test_the_wind_does_not_leave_by_its_face(self, location):
        outward = vector_at(location, normal=-0.1 * inward_sign(location), along=0.0)
        for velocity in (outward, -1.0):
            of_population = {"protons": {**PROTONS, "velocity": velocity}}
            for face in (
                hybrid_inflow(velocity=velocity),
                hybrid_inflow(velocity=None, populations=of_population),
            ):
                with (
                    self.subTest(face=face),
                    self.assertRaisesRegex(ValueError, "must not point out of the box"),
                ):
                    resolve_face(location, face)

    def test_wrong_populations(self):
        with self.assertRaises(KeyError):
            resolve_face("xlower", without("populations", hybrid_inflow()))
        with self.assertRaises(ValueError):
            resolve_face("xlower", hybrid_inflow(populations={}))

    @data(
        ("no density", without("density", PROTONS), KeyError, "density"),
        ("no vth", without("vth", PROTONS), KeyError, "vth"),
        ("unknown key", {**PROTONS, "temperature": 1.0}, ValueError, "temperature"),
        *(
            (f"density {density!r}", {**PROTONS, "density": density}, ValueError, "density")
            for density in (0.0, -1.0, float("nan"), float("inf"), "1.0")
        ),
        *(
            (f"vth {vth}", {**PROTONS, "vth": vth}, ValueError, "vth")
            for vth in (
                [0.3, -0.1, 0.3],
                [0.3, float("nan"), 0.3],
                [0.3, float("inf"), 0.3],
                [0.3, 0.3],
            )
        ),
    )
    @unpack
    def test_wrong_population(self, _, protons, error, message):
        with self.assertRaisesRegex(error, message):
            resolve_face("xlower", hybrid_inflow(populations={"protons": protons}))

    def test_cold_wind_accepted(self):
        cold = {**PROTONS, "vth": [0.0] * 3}
        face = resolve_face("xlower", hybrid_inflow(populations={"protons": cold}))
        self.assertEqual((0.0, 0.0, 0.0), face.populations["protons"]["vth"])


class TestInflowFunctions(unittest.TestCase):
    """A super-magnetofast-hybrid-inflow quantity is a number or a function of the coordinates,
    optionally followed by the time."""

    def test_a_quantity_may_be_a_function_of_the_coordinates_and_the_time(self):
        bc = resolve_face(
            "xlower",
            hybrid_inflow(
                velocity=[lambda x, y, t: 1.0 + np.sin(t) * y, 0.0, 0.0],
                B=[1.0, 0.0, lambda x, y: 2.0],
                populations={
                    "protons": {
                        "density": lambda x, y: 1 + y.astype(int),
                        "vth": [0.3, lambda x, y, t: 0.1 * t, 0.3],
                    }
                },
            ),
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
                resolve_face("xlower", hybrid_inflow(B=[1.0, 0.0, bad]))

    def test_an_argument_with_a_default_is_not_taken_for_the_time(self):
        def scaled(x, y, amplitude):
            return amplitude + 0 * y

        x, y = np.zeros(2), np.ones(2)
        for bz in (
            lambda x, y, amplitude=0.3: amplitude + 0 * y,
            functools.partial(scaled, amplitude=0.3),
        ):
            with self.subTest(bz=bz):
                bc = resolve_face("xlower", hybrid_inflow(B=[1.0, 0.0, bz]))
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

        bc = resolve_face(
            "xlower",
            hybrid_inflow(
                B=[1.0, 0.0, lambda x, y: 2.0],
                populations={"protons": {"density": lambda x, y, t: 1.0 + t, "vth": [0.3] * 3}},
            ),
        )
        dp = Recorder()
        bc.populate_dict(dp, "bc", 2)

        self.assertEqual({"bc/B/z", "bc/populations/protons/density"}, set(dp.functions))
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
