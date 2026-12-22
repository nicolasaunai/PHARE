import unittest

import numpy as np
from ddt import data, ddt

from pyphare.pharein import global_vars, simulation
from pyphare.pharein.diagnostics import InfoDiagnostics
from pyphare.pharein.planet import Planet


def declare_simulation(ndim=2, **kwargs):
    global_vars.sim = None
    return simulation.Simulation(
        **{
            "time_step": 0.001,
            "final_time": 0.01,
            "cells": (40,) * ndim,
            "dl": (0.5,) * ndim,
            "diag_options": {"format": "phareh5", "options": {"dir": "planet_test"}},
            **kwargs,
        }
    )


class DictSpy:
    def __init__(self):
        self.values = {}

    def add_double(self, path, value):
        self.values[path] = value


@ddt
class PlanetTest(unittest.TestCase):
    def tearDown(self):
        global_vars.sim = None

    def test_goes_to_the_cpp_dict(self):
        for center in ((10.0, 9), np.array([10.0, 9.0])):
            declare_simulation()
            spy = DictSpy()
            Planet(center=center, radius=3).populate_dict(spy)
            self.assertEqual(
                spy.values,
                {
                    "simulation/planet/center/x": 10.0,
                    "simulation/planet/center/y": 9.0,
                    "simulation/planet/radius": 3.0,
                },
            )

    def test_is_a_sphere_in_3d(self):
        sim = declare_simulation(ndim=3)
        planet = Planet(center=(10.0, 9.0, 8.0), radius=3.0)
        self.assertIs(sim.planet, planet)

    @data(
        dict(center=(10.0,), radius=3.0),
        dict(center=(10.0, 10.0, 10.0), radius=3.0),
        dict(center=(10.0, float("nan")), radius=3.0),
        dict(center=(10.0, None), radius=3.0),
        dict(center=(10.0, 10.0), radius=0.0),
        dict(center=(10.0, 10.0), radius=-1.0),
        dict(center=(10.0, 10.0), radius=float("inf")),
        dict(center=(10.0, 10.0), radius="3"),
        dict(center=(3.9, 10.0), radius=3.0),  # 2 cells of 0.5 from the face: 4 is the limit
        dict(center=(10.0, 16.1), radius=3.0),
    )
    def test_refuses(self, parameters):
        declare_simulation()
        with self.assertRaises(ValueError):
            Planet(**parameters)

    def test_accepts_two_cells_from_the_faces(self):
        declare_simulation()
        Planet(center=(4.0, 16.0), radius=3.0)

    def test_needs_a_simulation(self):
        global_vars.sim = None
        with self.assertRaises(RuntimeError):
            Planet(center=(10.0, 10.0), radius=3.0)

    def test_is_declared_once(self):
        declare_simulation()
        Planet(center=(10.0, 10.0), radius=3.0)
        with self.assertRaises(RuntimeError):
            Planet(center=(10.0, 10.0), radius=2.0)

    def test_makes_no_sense_in_1d(self):
        declare_simulation(ndim=1)
        with self.assertRaisesRegex(ValueError, "1D"):
            Planet(center=(10.0,), radius=3.0)

    def test_absorbed_ions_need_a_planet_declared_before(self):
        declare_simulation()
        with self.assertRaisesRegex(RuntimeError, "Planet"):
            InfoDiagnostics(quantity="absorbed_ions")
        Planet(center=(10.0, 10.0), radius=3.0)
        InfoDiagnostics(quantity="absorbed_ions")

    def test_absorbed_ions_are_refused_in_another_format_than_phareh5(self):
        declare_simulation(
            diag_options={"format": "pharevtkhdf", "options": {"dir": "planet_test"}}
        )
        Planet(center=(10.0, 10.0), radius=3.0)
        with self.assertRaisesRegex(RuntimeError, "phareh5"):
            InfoDiagnostics(quantity="absorbed_ions")

    def test_absorbed_ions_are_refused_with_fine_dumps(self):
        declare_simulation(
            diag_options={
                "format": "phareh5",
                "options": {"dir": "planet_test", "fine_dump_lvl_max": 1},
            }
        )
        Planet(center=(10.0, 10.0), radius=3.0)
        with self.assertRaisesRegex(RuntimeError, "fine_dump_lvl_max"):
            InfoDiagnostics(quantity="absorbed_ions")


if __name__ == "__main__":
    unittest.main()
