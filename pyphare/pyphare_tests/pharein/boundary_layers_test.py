import unittest
from types import SimpleNamespace

import numpy as np
from declared_faces import OPEN, hybrid_inflow, resolve, resolve_face

from pyphare.pharein import boundary_layers


def damped(**layer):
    return {"type": "open", "damping_layer": layer}


def masked(**layer):
    return hybrid_inflow(B=[1.0, 0.2, -0.3], mask_layer=layer)


CELLS = (40, 32)


def simulation_with(faces):
    """What the layer functions read of a Simulation."""
    return SimpleNamespace(domain_boundaries=resolve(faces), cells=CELLS, dl=(0.2, 0.5))


class TestDampingLayer(unittest.TestCase):
    """'damping_layer' of a hybrid open face: Ohm's law raises η and ν near the face."""

    def test_open_face_takes_a_layer_and_fills_the_defaults(self):
        self.assertEqual(
            {"thickness": 10, "eta_max": 0.0, "nu_max": 0.1},
            resolve_face("xupper", damped(thickness=10, nu_max=0.1)).damping_layer,
        )
        self.assertIsNone(resolve_face("xupper", OPEN).damping_layer)

    def test_layer_rejected_by_mhd_model(self):
        with self.assertRaises(ValueError):
            resolve_face("xupper", damped(thickness=10, eta_max=0.1), model="MHDModel")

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
            with self.subTest(layer=layer), self.assertRaises(error):
                resolve_face("xupper", {"type": "open", "damping_layer": layer})

    def test_layers_for_ohm_are_lengths_from_the_domain_origin(self):
        lower, upper = boundary_layers.damping_layers(
            simulation_with(
                {
                    "xlower": damped(thickness=4, nu_max=0.5),
                    "xupper": damped(thickness=10, eta_max=0.2, nu_max=0.3),
                }
            )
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


class TestLayersInTheDomain(unittest.TestCase):
    """The domain has 40 cells along x."""

    def _check(self, xlower, xupper):
        boundary_layers.check_layers(resolve({"xlower": xlower, "xupper": xupper}), CELLS)

    def test_layer_thicker_than_the_domain_rejected(self):
        for face in (damped(thickness=41, eta_max=0.2), masked(thickness=41)):
            with self.subTest(face=face), self.assertRaisesRegex(ValueError, "only 40 cells"):
                self._check(face, OPEN)

    def test_overlapping_damping_layers_of_opposite_faces_rejected(self):
        with self.assertRaisesRegex(ValueError, "'xlower'.*'xupper'.*overlap"):
            self._check(damped(thickness=25, nu_max=0.1), damped(thickness=20, nu_max=0.1))

    def test_layers_that_meet_or_leave_a_gap_accepted(self):
        for cells in (20, 10):
            with self.subTest(cells=cells):
                self._check(
                    damped(thickness=cells, nu_max=0.1), damped(thickness=cells, nu_max=0.1)
                )


class TestMaskLayer(unittest.TestCase):
    """'mask_layer' of a hybrid inflow face: the tangential B - B0 is damped near the face."""

    def test_inflow_face_takes_a_layer_and_fills_the_defaults(self):
        self.assertEqual(
            {"thickness": 25, "strength": 0.01, "ions": False},
            resolve_face("xlower", masked(thickness=25)).mask_layer,
        )
        layer = resolve_face("xlower", masked(thickness=25, strength=0.05)).mask_layer
        self.assertEqual(0.05, layer["strength"])
        self.assertIsNone(resolve_face("xlower", hybrid_inflow()).mask_layer)

    def test_other_faces_refuse_the_key(self):
        for face_type in ("open", "reflective"):
            with self.subTest(type=face_type), self.assertRaises(ValueError):
                resolve_face("xlower", {"type": face_type, "mask_layer": {"thickness": 10}})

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
            with self.subTest(layer=layer), self.assertRaises(error):
                resolve_face("xlower", hybrid_inflow(mask_layer=layer))

    def _layer_for_the_solver(self, location, face):
        (layer,) = boundary_layers.mask_layers(
            simulation_with({"xlower": OPEN, "xupper": OPEN, location: face})
        )
        return layer

    def test_layers_for_the_solver_carry_lengths_and_b0(self):
        self.assertEqual(
            {
                "direction": 0,
                "lower": False,
                "face": 8.0,
                "thickness": 2.0,
                "strength": 0.02,
                "B0": (1.0, 0.2, -0.3),
                "winds": {},
            },
            self._layer_for_the_solver("xupper", masked(thickness=10, strength=0.02)),
        )

    def test_a_layer_that_masks_the_ions_carries_the_wind_of_each_population(self):
        winds = self._layer_for_the_solver("xupper", masked(thickness=10, ions=True))["winds"]
        self.assertEqual(["protons"], list(winds))
        self.assertEqual(1.0, winds["protons"]["density"])
        self.assertEqual((-1.0, 0.0, 0.0), winds["protons"]["velocity"])

    def test_a_face_given_as_functions_gives_its_functions_to_the_mask(self):
        inflow = hybrid_inflow(
            B=[1.0, lambda x, y: 0.2 + y, 0.0],
            populations={"protons": {"density": lambda x, y, t: 1.0 + t, "vth": [0.3] * 3}},
            mask_layer={"thickness": 5, "ions": True},
        )
        layer = self._layer_for_the_solver("xlower", inflow)
        x, y = np.zeros(2), np.array([0.5, 1.0])
        np.testing.assert_allclose([0.7, 1.2], layer["B0"][1](x, y, 3.0))
        self.assertEqual(1.0, layer["B0"][0])
        np.testing.assert_allclose([4.0, 4.0], layer["winds"]["protons"]["density"](x, y, 3.0))


if __name__ == "__main__":
    unittest.main()
