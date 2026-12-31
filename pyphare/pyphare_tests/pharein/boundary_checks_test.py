import unittest
import warnings

from declared_faces import OPEN, hybrid_inflow, resolve, resolve_face

from pyphare.pharein import boundary_checks, global_vars, simulation


class TestGhostLayerCrossing(unittest.TestCase):
    """A particle must not cross more than the particle ghost layer in one step
    (decision of 2026-11-23: a warning, the run goes on with a too low flux).

        (|V_n| + 3 vth_n) dt  <=  w dx        w: 1 cell at order 1, 2 at orders 2 and 3
    """

    def _check(self, speed, vth=1.0, interp_order=1):
        wind = {"density": 1.0, "vth": [vth] * 3, "velocity": [speed, 0.0, 0.0]}
        faces = {
            "xlower": hybrid_inflow(velocity=None, populations={"protons": wind}),
            "xupper": OPEN,
        }
        boundary_checks.warn_if_particles_cross_the_ghost_layer(
            resolve(faces),
            time_step=0.01,
            cells=(20, 20),
            dl=(0.1, 0.7),
            interp_order=interp_order,
        )

    def test_no_warning_below_the_limit(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            self._check(5.0)  # (5 + 3) 0.01 = 0.08 <= 0.1
            for interp_order in (2, 3):
                self._check(15.0, interp_order=interp_order)  # 0.18 <= 0.2

    def test_warning_names_the_face_the_population_the_value_and_the_limit(self):
        with self.assertWarns(UserWarning) as caught:
            self._check(9.0)  # 0.12 > 0.1
        message = str(caught.warning)
        for part in ("xlower", "protons", "0.12", "0.1", "too low"):
            self.assertIn(part, message)

    def test_a_function_is_taken_where_it_is_largest_on_the_face(self):
        # y goes up to 14 - 0.35 at the last cell centre
        with self.assertWarnsRegex(UserWarning, r"= 0.1665,"):
            self._check(lambda x, y: y)


class TestWindsGivenAsFunctionsEnter(unittest.TestCase):
    def _check(self, location, normal_velocity):
        velocity = [0.0, 0.0, 0.0]
        velocity["xy".index(location[0])] = normal_velocity
        face = resolve_face(location, hybrid_inflow(velocity=velocity))
        boundary_checks.check_function_winds_enter({location: face}, cells=[20, 20], dl=[0.1, 0.1])

    def test_a_wind_that_enters_everywhere_is_accepted(self):
        self._check("xlower", lambda x, y: 1.0 + y)
        self._check("yupper", lambda x, y: -1.0 - x)

    def test_a_wind_that_leaves_somewhere_is_refused(self):
        with self.assertRaisesRegex(ValueError, "protons.*xlower"):
            self._check("xlower", lambda x, y: 1.0 - y)  # leaves for y > 1
        with self.assertRaisesRegex(ValueError, "yupper"):
            self._check("yupper", lambda x, y: 1.0)


class TestOpenFaces(unittest.TestCase):
    def _open_face_warnings(self, faces, model_options):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            boundary_checks.check_faces(
                resolve(faces),
                cells=(20, 20),
                dl=(0.1, 0.1),
                time_step=0.001,
                interp_order=1,
                model_options=model_options,
            )
        return [str(w.message) for w in caught if "fast speed" in str(w.message)]

    def test_hybrid_open_faces_warn_once_for_super_fast_outflow(self):
        two_open = {"xlower": OPEN, "xupper": OPEN}
        (message,) = self._open_face_warnings(two_open, ["HybridModel"])
        self.assertIn("'xlower'", message)
        self.assertIn("'xupper'", message)
        self.assertEqual(1, len(self._open_face_warnings(two_open, ["MHDModel", "HybridModel"])))
        self.assertEqual([], self._open_face_warnings(two_open, ["MHDModel"]))
        self.assertEqual([], self._open_face_warnings({}, ["HybridModel"]))


class TestDampingLayerStability(unittest.TestCase):
    def test_unstable_layer_warns(self):
        def warned(layer, dt, dl, eta=0.0, nu=0.01):
            face = resolve_face("xupper", {"type": "open", "damping_layer": layer})
            with warnings.catch_warnings(record=True):
                warnings.simplefilter("always")
                return boundary_checks.warn_if_damping_layer_unstable(
                    {"xupper": face}, dt, dl, eta, nu
                )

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


class TestSimulationChecksItsFaces(unittest.TestCase):
    """With its time step, mesh and interpolation order."""

    def setUp(self):
        global_vars.sim = None

    tearDown = setUp

    def _simulation(self, velocity):
        populations = {"protons": {"density": 1.0, "vth": [1.0] * 3}}
        return simulation.Simulation(
            time_step=0.01,
            final_time=0.1,
            cells=(20, 20),
            dl=(0.1, 0.1),
            interp_order=1,
            domain_boundaries={
                "xlower": hybrid_inflow(velocity=velocity, populations=populations),
                "xupper": OPEN,
            },
        )

    def test_a_too_fast_wind_warns_at_setup(self):
        with self.assertWarnsRegex(UserWarning, "xlower.*protons"):
            self._simulation(velocity=9.0)

    def test_a_slow_wind_does_not_warn(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            warnings.filterwarnings("ignore", message="hybrid open faces")
            self._simulation(velocity=5.0)


if __name__ == "__main__":
    unittest.main()
