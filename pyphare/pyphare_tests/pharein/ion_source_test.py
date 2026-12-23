import unittest

import numpy as np
from ddt import data, ddt

import pyphare.pharein as ph
from pyphare.pharein import global_vars
from pyphare.pharein.initialize import hybrid


def declare_simulation(**kwargs):
    global_vars.sim = None
    return ph.Simulation(
        **{
            "time_step": 0.001,
            "final_time": 0.01,
            "cells": (40, 40),
            "dl": (0.5, 0.5),
            "diag_options": {
                "format": "phareh5",
                "options": {"dir": "ion_source_test"},
            },
            **kwargs,
        }
    )


def declare_sodium(source, seed=12):
    return ph.MaxwellianFluidModel(
        protons={},
        sodium={"mass": 23, "density": 0.0, "init": {"seed": seed}, "source": source},
    )


def source(**replaced):
    return {"rate": lambda x, y: x + y, "vth": 0.036, "weight": 0.016, **replaced}


class DictSpy:
    def __init__(self):
        self.values = {}

    def __getattr__(self, adder):
        def add(*args):
            path, value = args[-2:]
            self.values[path] = value

        return add


@ddt
class IonSourceTest(unittest.TestCase):
    def tearDown(self):
        global_vars.sim = None

    def test_goes_to_the_cpp_dict_with_its_population(self):
        for velocity in ({}, {"velocity": np.array([1.0, -2.0, 0.5])}):
            sim, spy = declare_simulation(), DictSpy()
            declare_sodium(source(**velocity))
            hybrid._populate_populations(spy, sim)

            path = "simulation/ions/pop1/source"
            written = {key: v for key, v in spy.values.items() if "/source" in key}
            self.assertEqual(written.pop(f"{path}/rate")(1.0, 2.0), 3.0)
            vx, vy, vz = velocity.get("velocity", (0.0, 0.0, 0.0))
            self.assertEqual(
                written,
                {
                    f"{path}/thermal_velocity": 0.036,
                    f"{path}/weight": 0.016,
                    f"{path}/velocity/x": vx,
                    f"{path}/velocity/y": vy,
                    f"{path}/velocity/z": vz,
                },
            )

    def test_takes_a_uniform_rate_and_ions_born_without_thermal_velocity(self):
        declare_simulation()
        model = declare_sodium(source(rate=0.1, vth=0))
        self.assertEqual(model.model_dict["sodium"]["source"]["rate"](1.0, 2.0), 0.1)

    @data(
        dict(vth=-0.1),
        dict(vth=float("nan")),
        dict(vth=lambda x, y: 0.1),
        dict(weight=0.0),
        dict(weight=-1.0),
        dict(weight=float("inf")),
        dict(weight=None),
        dict(velocity=(1.0, 0.0)),
        dict(velocity=1.0),
        dict(velocity=None),
        dict(velocity=(1.0, (2.0, 3.0), 0.0)),
        dict(velocity=(1.0, 0.0, float("nan"))),
        dict(charge=1),  # that of the population
    )
    def test_refuses_the_value(self, wrong):
        declare_simulation()
        with self.assertRaisesRegex(ValueError, "'source' of population 'sodium'"):
            declare_sodium(source(**wrong))

    @data("rate", "vth", "weight")
    def test_refuses_to_guess(self, key):
        declare_simulation()
        incomplete = source()
        del incomplete[key]
        with self.assertRaisesRegex(KeyError, key):
            declare_sodium(incomplete)

    def test_refuses_what_is_not_a_dict_nor_a_rate(self):
        for wrong in (0.1, source(rate="0.1"), source(rate=None)):
            declare_simulation()
            with self.assertRaises(TypeError):
                declare_sodium(wrong)

    def test_needs_a_seed(self):
        declare_simulation()
        with self.assertRaisesRegex(ValueError, "seed"):
            declare_sodium(source(), seed=None)

    def test_created_ions_need_a_source_declared_before(self):
        declare_simulation()
        with self.assertRaisesRegex(RuntimeError, "source"):
            ph.InfoDiagnostics(quantity="created_ions")
        ph.MaxwellianFluidModel(protons={})
        with self.assertRaisesRegex(RuntimeError, "source"):
            ph.InfoDiagnostics(quantity="created_ions")

        declare_simulation()
        ph.UniformModel()
        with self.assertRaisesRegex(RuntimeError, "source"):
            ph.InfoDiagnostics(quantity="created_ions")

        declare_simulation()
        declare_sodium(source())
        ph.InfoDiagnostics(quantity="created_ions")


if __name__ == "__main__":
    unittest.main()
