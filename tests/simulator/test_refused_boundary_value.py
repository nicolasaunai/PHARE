#!/usr/bin/env python3

# The density given at a wind face turns negative during the run. Only the ranks that hold the face
# know it: every rank must stop, and tell the user why. When one does not, the run waits for ever:
# the time limit of this test is in CMakeLists.txt.

import unittest

import pyphare.pharein as ph
from pyphare.simulator import simulator
from pyphare.simulator.simulator import Simulator, startMPI

ph.NO_GUI()

SPEED, VTH, BX, BZ = 2.0, 0.5, 0.2, 1.0
TIME_STEP = 0.01
REFUSED_AFTER = 2.5 * TIME_STEP


def wind_density(x, y, t):
    return (1.0 if t < REFUSED_AFTER else -1.0) + 0.0 * y


def uniform(value):
    return lambda x, y: value + 0.0 * x


def simulation():
    wind_face = {
        "type": "super-magnetofast-hybrid-inflow",
        "velocity": [SPEED, 0.0, 0.0],
        "B": [BX, 0.0, BZ],
        "populations": {"protons": {"density": wind_density, "vth": [VTH] * 3}},
    }
    sim = ph.Simulation(
        smallest_patch_size=8,
        largest_patch_size=16,
        time_step=TIME_STEP,
        time_step_nbr=8,
        cells=(64, 32),
        dl=(0.4, 0.4),
        hyper_resistivity=0.001,
        domain_boundaries={"xlower": wind_face, "xupper": {"type": "open"}},
    )
    ph.MaxwellianFluidModel(
        bx=uniform(BX),
        by=uniform(0.0),
        bz=uniform(BZ),
        protons={
            "density": uniform(1.0),
            "vbulkx": uniform(SPEED),
            "vthx": uniform(VTH),
            "vthy": uniform(VTH),
            "vthz": uniform(VTH),
            "nbr_part_per_cell": 20,
            "init": {"seed": 5},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=0.1)
    return sim


class RefusedBoundaryValueTest(unittest.TestCase):
    def test_every_rank_stops_and_says_why(self):
        simulator.exit_on_exception = False
        with self.assertRaises(RuntimeError) as stopped:
            Simulator(simulation()).run()
        self.assertIn("no positive charge density", str(stopped.exception))


if __name__ == "__main__":
    startMPI()
    unittest.main()
