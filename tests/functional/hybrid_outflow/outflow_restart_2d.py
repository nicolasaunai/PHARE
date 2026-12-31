#!/usr/bin/env python3
"""
Hybrid outflow with a damping layer: a restart gives the same run. 2D, root level, MPI.

    run 0:   t = 0 ──────────── T/2 ──────────── T        restart files written at T/2
    run 1:                      T/2 ──────────── T        started from them

Both x faces are open (outflow), the plasma drifts out through x-upper, and x-upper has a
damping layer (η and ν). The outflow keeps nothing between steps and the layer is read from the
input, so a restart has nothing of its own to save: at T both runs must be equal to round-off
(fields 1e-12, particles 1e-10; not bit for bit because a restart stores the particles in
another order). A layer lost at the restart (η, ν back to the bulk values) would change E far
above round-off.

Usage:  mpirun -n 4 python3 outflow_restart_2d.py
"""

import pyphare.pharein as ph
from pyphare.simulator.simulator import startMPI
from tests.functional.hybrid_inflow.inflow_common import (
    declare_all_dumps,
    run_and_restart,
)
from tests.simulator import maxwellian_population, uniform

ph.NO_GUI()

V0 = 0.5
VTH = 0.3
TIME_STEP = 0.005
N_STEPS = 40
T_RESTART = TIME_STEP * N_STEPS / 2
T_END = TIME_STEP * N_STEPS
OUT = "phare_outputs/hybrid_outflow_restart_2d"
LAYER = {"thickness": 8, "eta_max": 0.005, "nu_max": 0.003}  # ν dt (Σ4/dx²)² = 1.6 at the face


def simulation(diag_dir, restart_options):
    sim = ph.Simulation(
        smallest_patch_size=16,
        largest_patch_size=16,
        time_step=TIME_STEP,
        time_step_nbr=N_STEPS,
        cells=(40, 32),
        dl=(0.2, 0.2),
        interp_order=1,
        resistivity=0.001,
        hyper_resistivity=0.005,
        domain_boundaries={
            "xlower": {"type": "open"},
            "xupper": {"type": "open", "damping_layer": dict(LAYER)},
        },
        diag_options={"format": "phareh5", "options": {"dir": diag_dir, "mode": "overwrite"}},
        restart_options=restart_options,
    )

    ph.MaxwellianFluidModel(
        bx=uniform(1.0),
        by=uniform(0.3),
        bz=uniform(0.0),
        protons=maxwellian_population(ppc=50, bulk=(V0, 0.0, 0.0), thermal=VTH, seed=1357),
    )
    ph.ElectronModel(closure="isothermal", Te=0.1)

    declare_all_dumps(T_END)
    return sim


if __name__ == "__main__":
    startMPI()
    label = "outflow both x faces, layer at x-upper"
    run_and_restart(simulation, OUT, T_RESTART, T_END, label)
