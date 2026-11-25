#!/usr/bin/env python3
"""
Hybrid inflow: a wind population the model does not have (a typo) stops the run, with a
message naming it.

    domain_boundaries  "populations": {"protns": {...}}      ← typo
    model              protons={...}

pyphare refuses it when the model is declared (boundary.check_wind_populations_exist): both the
Simulation and the model are known then, and C++ never starts. This test checks that the user
gets a ValueError naming the face, 'protns' and the model's populations. (The C++
BoundaryFactory refuses it too, for dicts written by hand: test-boundary-factory-hybrid-inflow.)

Usage:  python3 inflow_bad_population.py    (1 rank)
"""

import pyphare.pharein as ph
from pyphare.simulator.simulator import Simulator, startMPI

ph.NO_GUI()


def config():
    sim = ph.Simulation(
        time_step=0.005,
        time_step_nbr=2,
        cells=(16, 16),
        dl=(0.2, 0.2),
        interp_order=1,
        domain_boundaries={
            "xlower": {
                "type": "super-magnetofast-hybrid-inflow",
                "velocity": [0.5, 0.0, 0.0],
                "B": [1.0, 0.0, 0.0],
                "populations": {"protns": {"density": 1.0, "vth": [0.3] * 3}},
            },
            "xupper": {"type": "open"},
        },
    )

    def const(c):
        return lambda x, y: c + 0.0 * x

    ph.MaxwellianFluidModel(
        bx=const(1.0),
        protons={"density": const(1.0), "nbr_part_per_cell": 10, "init": {"seed": 1}},
    )
    ph.ElectronModel(closure="isothermal", Te=0.1)
    return sim


EXPECTED = (
    "xlower super-magnetofast-hybrid-inflow lists population 'protns', "
    "which the model does not have "
    "(model populations: protons)."
)


def main():
    try:
        sim = config()  # the model declaration raises
    except ValueError as error:
        print(f"[measured] B5 bad population name: ValueError: {error}")
        assert str(error) == EXPECTED, f"unexpected message: {error!r}"
        return
    Simulator(sim).reset()
    raise AssertionError("the model was declared with a wind population it does not have")


if __name__ == "__main__":
    startMPI()
    main()
