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

    @data(
        dict(mantle_resistivity=2),
        dict(core_radius=1.5, mantle_resistivity=2.0),
        dict(core_radius=3),  # all core
    )
    def test_its_interior_goes_to_the_cpp_dict(self, interior):
        declare_simulation()
        planet, spy = Planet(center=(10.0, 9.0), radius=3.0, **interior), DictSpy()
        planet.populate_dict(spy)
        self.assertTrue(planet.has_interior())
        for key in ("core_radius", "mantle_resistivity"):
            self.assertEqual(spy.values.get(f"simulation/planet/{key}"), interior.get(key))

    @data(
        dict(core_radius=1.5),  # what is in between?
        dict(core_radius=3.1, mantle_resistivity=1.0),
        dict(core_radius=3.0, mantle_resistivity=1.0),
        dict(core_radius=0.0, mantle_resistivity=1.0),
        dict(core_radius=float("nan"), mantle_resistivity=1.0),
        dict(mantle_resistivity=0.0),
        dict(core_radius=1.5, mantle_resistivity=float("inf")),
        dict(mantle_resistivity="1"),
    )
    def test_refuses_an_interior(self, interior):
        declare_simulation()
        with self.assertRaises(ValueError):
            Planet(center=(10.0, 10.0), radius=3.0, **interior)

    @data(
        ("damping_layer", {"thickness": 5, "eta_max": 0.1, "nu_max": 0.0}),
        ("mask_layer", {"thickness": 5, "strength": 0.5}),
    )
    def test_its_interior_must_be_out_of_the_layers_of_the_faces(self, layer):
        name, parameters = layer

        inflow = {
            "type": "super-magnetofast-hybrid-inflow",
            "velocity": 2.0,
            "B": [1.0, 0.0, 0.0],
            "populations": {"protons": {"density": 1.0, "vth": [0.3, 0.3, 0.3]}},
        }
        face = {"damping_layer": {"type": "open"}, "mask_layer": inflow}[name]

        def declare():  # the layer goes up to x = 2.5
            declare_simulation(
                domain_boundaries={
                    "xlower": {**face, name: parameters},
                    "xupper": {"type": "open"},
                },
            )

        declare()
        Planet(center=(5.6, 10.0), radius=3.0, mantle_resistivity=1.0)
        declare()
        Planet(center=(5.4, 10.0), radius=3.0)  # without interior it does not matter
        declare()
        with self.assertRaisesRegex(ValueError, name.split("_")[0]):
            Planet(center=(5.4, 10.0), radius=3.0, mantle_resistivity=1.0)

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

    # In cells of L0 this planet goes from (14, 13) to (26, 25); in cells of L1 from (28, 27) to (52, 51)
    off_the_grid = {"center": (10.1, 9.9), "radius": 3.0}
    crossed_by = {"L0": [((20, 5), (35, 35))]}

    def declare_with_boxes(self, boxes, **interior):
        declare_simulation(
            refinement_boxes={
                level: {f"B{i}": [*box] for i, box in enumerate(of_level)}
                for level, of_level in boxes.items()
            }
        )
        return Planet(**self.off_the_grid, **interior)

    @data(
        {"L0": [((12, 11), (28, 27))]},
        {"L0": [((12, 11), (19, 27)), ((20, 11), (28, 27))]},
        {"L0": [((29, 5), (36, 35))]},  # keeps clear of it
        {"L0": [((8, 8), (32, 32))], "L1": [((26, 25), (54, 53))]},
    )
    def test_accepts_a_level_around_its_mantle_or_clear_of_it(self, boxes):
        self.declare_with_boxes(boxes, mantle_resistivity=1.0)

    @data((), ((0, 0), (79, 79)))
    def test_accepts_a_mantle_at_2_cells_from_a_face_under_a_level_of_the_whole_domain(self, L1_box):
        boxes = {"L0": {"B0": [(0, 0), (39, 39)]}}
        if L1_box:
            boxes["L1"] = {"B0": [*L1_box]}
        open_faces = {f"{axis}{side}": {"type": "open"} for axis in "xy" for side in ("lower", "upper")}
        declare_simulation(refinement_boxes=boxes, domain_boundaries=open_faces)
        Planet(center=(4.0, 16.0), radius=3.0, mantle_resistivity=1.0)

    @data(
        {"L0": [((13, 11), (28, 27))]},
        {"L0": [((12, 12), (28, 27))]},
        {"L0": [((12, 11), (27, 27))]},
        {"L0": [((12, 11), (28, 26))]},
        {"L0": [((12, 11), (19, 27)), ((21, 11), (28, 27))]},
        {"L0": [((28, 5), (36, 35))]},
        {"L0": [((17, 16), (23, 22))]},  # inside
        crossed_by,
        {"L0": [((8, 8), (32, 32))], "L1": [((27, 25), (54, 53))]},
    )
    def test_refuses_a_level_whose_border_crosses_its_mantle(self, boxes):
        with self.assertRaisesRegex(ValueError, f"refined level {len(boxes)} crosses"):
            self.declare_with_boxes(boxes, core_radius=2.0, mantle_resistivity=1.0)

    def test_a_border_may_cross_it_if_it_has_no_mantle(self):
        self.declare_with_boxes(self.crossed_by)
        self.declare_with_boxes(self.crossed_by, core_radius=3.0)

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
