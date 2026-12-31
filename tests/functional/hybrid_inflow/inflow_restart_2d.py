#!/usr/bin/env python3
"""
Hybrid inflow: a restart gives the same run. 2D, root level, MPI.

    run 0:   t = 0 ──────────── T/2 ──────────── T        restart files written at T/2
    run 1:                      T/2 ──────────── T        started from them

The stock (the wind particles beyond the face, in levelGhostParticles) is written in the
restart files, and it must be: a restart does not draw it again (no Init), and the first push
after the restart needs the stock of the start of that step. So at T both runs must be equal:
E, B, n, V and the domain particles.

Same setup as inflow_steady_2d.py (inflow x-lower, open x-upper, y periodic), shorter.

Equal means: the same number of particles, and every value equal to round-off (fields 1e-12,
particles 1e-10). Not bit for bit: a restart stores the particles in another order (sorted),
so the deposits are summed in another order. The exact differences are printed. A stock lost or
drawn twice at the restart would give differences of 1e-2, not 1e-15.

--functions: the face given as functions of y and t (n, Bz, vth), changing fast between T/2
and T: the restarted run must read them at the same times as run 0 (the time of the run, not
the time since the restart).

--order 1|2|3: interpolation order (default 1).

Usage:  mpirun -n 4 python3 inflow_restart_2d.py [--functions] [--order N]
"""

import argparse
from functools import partial

import numpy as np
from inflow_common import declare_all_dumps, run_and_restart, wind_face

import pyphare.pharein as ph
from pyphare.simulator.simulator import startMPI
from tests.simulator import maxwellian_population, uniform

ph.NO_GUI()

V0 = 0.5
VTH = 0.3
TIME_STEP = 0.005
N_STEPS = 40
T_RESTART = TIME_STEP * N_STEPS / 2
T_END = TIME_STEP * N_STEPS
OUT = "phare_outputs/hybrid_inflow_restart_2d"
LY = 32 * 0.2


def face_density(x, y, t):
    return 1.0 + 0.2 * np.cos(2 * np.pi * y / LY) + 2.0 * t + 0.0 * x


def face_bz(x, y, t):
    return 0.3 * np.sin(2 * np.pi * y / LY) + t + 0.0 * x


def face_vth(x, y, t):
    return VTH * (1.0 + t) + 0.0 * x


def simulation(diag_dir, restart_options, functions=False, order=1):
    wind = (V0, 0.0, 0.0)
    face = wind_face(wind, (1.0, 0.0, 0.0), VTH)
    if functions:
        face = wind_face(wind, (1.0, 0.0, face_bz), face_vth, face_density)
    sim = ph.Simulation(
        smallest_patch_size=16,
        largest_patch_size=16,
        time_step=TIME_STEP,
        time_step_nbr=N_STEPS,
        cells=(40, 32),
        dl=(0.2, 0.2),
        interp_order=order,
        hyper_resistivity=0.01,
        domain_boundaries={"xlower": face, "xupper": {"type": "open"}},
        diag_options={"format": "phareh5", "options": {"dir": diag_dir, "mode": "overwrite"}},
        restart_options=restart_options,
    )

    ph.MaxwellianFluidModel(
        bx=uniform(1.0),
        by=uniform(0.0),
        bz=uniform(0.0),
        protons=maxwellian_population(ppc=50, bulk=wind, thermal=VTH, seed=777),
    )
    ph.ElectronModel(closure="isothermal", Te=0.1)

    declare_all_dumps(T_END)
    return sim


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--functions", action="store_true")
    parser.add_argument("--order", type=int, default=1, choices=(1, 2, 3))
    args = parser.parse_args()

    out = OUT + ("_functions" if args.functions else "") + (f"_o{args.order}" if args.order > 1 else "")
    label = f"inflow x-lower{', face as functions of y, t' if args.functions else ''}, order {args.order}"
    declare = partial(simulation, functions=args.functions, order=args.order)
    run_and_restart(declare, out, T_RESTART, T_END, label)


if __name__ == "__main__":
    startMPI()
    main()
