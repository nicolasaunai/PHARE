#!/usr/bin/env python3
"""
Hybrid outflow: a uniform wind with no B crosses a thin box, in at x-lower, out at x-upper.
Quasi-1D (2D, 10 cells in y, periodic: PHARE needs >= 10), root level, MPI.

        y ┤ periodic (10 cells)
 inflow   │ ─► n = 1, V ─►  ─►  ─►  ─►  ─►  ─►  ─►     outflow
 x-lower  │ ─►  ─►  ─►  ─►  ─►  ─►  ─►  ─►  ─►  ─►     x-upper ("open")
          └────────────────────────────────────────── x
          0                                         Lx = 32

B = 0 everywhere, so E is only the electron pressure term -grad(Pe)/n, which is 0 while n is
uniform: the uniform wind is an exact steady state. The question is whether the two faces keep it:
  - the inflow face must let in n V (drifting Maxwellian flux);
  - the outflow face lets out what reaches it and sends nothing back. A Maxwellian with drift V
    and thermal speed vth has a share Phi(-V / vth) of ions moving back (v_x < 0): in a real
    plasma beyond the face they would come in. The outflow face has none, so for a slow wind
    the density near it drops (free streaming: n(face) = Phi(V / vth) n) and the pressure
    gradient that follows pulls on the flow. A fast wind (V >> vth) loses almost nothing.

Sound speed (isothermal electrons, ions gamma 3 in 1D): cs = sqrt(Te + 3 vth^2) ~ 0.61 here.

Measured: profiles of n and V_x along x (mean over y), averaged over the last LATE_SPAN of the run,
in % of the wind values; and the in / out flux balance.

Usage:  mpirun -n 2 python3 outflow_uniform_wind.py --velocity 0.6 [--final-time 40] [--check]
    --check  assert |n - 1| and |V_x - V| stay within the tolerances away from the outflow face

Diagnostic switches (not run by ctest): --bx / --bz (uniform B along or across the wind), --vth, --te,
--cells, --dx, --ppc, --layer-nu (10-cell nu damping layer at the outflow face), --faces, --dt, --nu.
Known case (2026-12-07): B across the wind, sub-fast exit, the exit piles the plasma up:
    --velocity 0.5 --bz 1 --vth 0.1 --te 0.5 --cells 200 --dx 0.5 --ppc 200 --final-time 80
    -> pile-up at t ~ 45-50, outflux -42 % over the last 4000 iterations.
"""

import argparse
import os
import sys

import numpy as np

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.simulator.simulator import Simulator, startMPI

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "hybrid_inflow"))
from inflow_common import profile_along  # noqa: E402

ph.NO_GUI()

VTH = 0.3
TE = 0.1
CELLS = (160, 10)
DL = (0.2, 0.2)
PPC = 160  # 1600 particles per node row along y, as 200 x 8
TIME_STEP = 0.005
HYPER_RESISTIVITY = 0.01  # explicit -nu lap J: stable if nu dt (sum 4/dx^2)^2 <= 2 (here 2)
FINAL_TIME = 80.0  # 16 000 iterations: the slowest wind (0.1) crosses a quarter of the box
DUMP_DT = 1.0
LATE_SPAN = 20.0  # average the profiles over the last 20 time units (4000 iterations)

N_TOLERANCE = 0.03  # mean of 1600 particles per node and 21 dumps: noise < 0.01
V_TOLERANCE = 0.03
FACE_NODES_SKIPPED = 10  # --check ignores the 10 nodes next to the outflow face (2 di)


def parse():
    parser = argparse.ArgumentParser()
    parser.add_argument("--velocity", type=float, required=True)
    parser.add_argument("--final-time", type=float, default=FINAL_TIME)
    parser.add_argument("--check", action="store_true")
    # diagnostic switches, to find what a failure comes from
    parser.add_argument("--bx", type=float, default=0.0, help="uniform B along x (default 0)")
    parser.add_argument("--bz", type=float, default=0.0, help="uniform B along z, across the wind (default 0)")
    parser.add_argument("--vth", type=float, default=VTH)
    parser.add_argument("--te", type=float, default=TE)
    parser.add_argument("--faces", default="inout", choices=("inout", "periodic", "outout"),
                        help="inout: inflow + outflow; periodic: no face; outout: two outflow faces")
    parser.add_argument("--dt", type=float, default=TIME_STEP)
    parser.add_argument("--nu", type=float, default=HYPER_RESISTIVITY)
    parser.add_argument("--tag", default="")
    parser.add_argument("--cells", type=int, default=CELLS[0], help="cells along x (y stays 10)")
    parser.add_argument("--dx", type=float, default=DL[0])
    parser.add_argument("--ppc", type=int, default=PPC)
    parser.add_argument("--layer-nu", type=float, default=0.0, help="nu_max of a 10-cell damping layer at the outflow face (0: none)")
    return parser.parse_args()


def setup(args):
    V = args.velocity
    out = f"phare_outputs/hybrid_outflow_uniform_wind_V{V:g}{args.tag}"
    outflow = {"type": "open"}
    if args.layer_nu > 0:
        outflow["damping_layer"] = {"thickness": 10, "nu_max": args.layer_nu}
    faces = {
        "inout": {
            "xlower": {
                "type": "super-magnetofast-hybrid-inflow",
                "velocity": [V, 0.0, 0.0],
                "B": [args.bx, 0.0, args.bz],
                "populations": {"protons": {"density": 1.0, "vth": [args.vth] * 3}},
            },
            "xupper": outflow,
        },
        "periodic": {},
        "outout": {"xlower": {"type": "open"}, "xupper": {"type": "open"}},
    }[args.faces]
    sim = ph.Simulation(
        smallest_patch_size=10,
        largest_patch_size=(40, 10),
        time_step=args.dt,
        final_time=args.final_time,
        cells=(args.cells, CELLS[1]),
        dl=(args.dx, args.dx),
        interp_order=1,
        hyper_resistivity=args.nu,
        domain_boundaries=faces,
        diag_options={"format": "phareh5", "options": {"dir": out, "mode": "overwrite"}},
    )

    def const(c):
        return lambda x, y: c + 0.0 * x

    ph.MaxwellianFluidModel(
        bx=const(args.bx),
        by=const(0.0),
        bz=const(args.bz),
        protons={
            "charge": 1,
            "density": const(1.0),
            "vbulkx": const(V),
            "vbulky": const(0.0),
            "vbulkz": const(0.0),
            "vthx": const(args.vth),
            "vthy": const(args.vth),
            "vthz": const(args.vth),
            "nbr_part_per_cell": args.ppc,
            "init": {"seed": 12334},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=args.te)

    n_dumps = int(round(args.final_time / DUMP_DT)) + 1
    timestamps = np.round(DUMP_DT * np.arange(n_dumps), 10)
    for quantity in ["E", "B"]:
        ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=timestamps)
    for quantity in ["charge_density", "bulkVelocity"]:
        ph.FluidDiagnostics(quantity=quantity, write_timestamps=timestamps)
    return sim, timestamps, out


def analyse(args, timestamps, out):
    from pyphare.pharesee.run import Run

    run = Run(out)
    V = args.velocity
    VTH, TE = args.vth, args.te
    ns, vxs, exs, bzs, bmax = [], [], [], [], []
    for t in timestamps:
        x, n = profile_along(run.GetNi(t), "value", 0)
        _, vx = profile_along(run.GetVi(t), "x", 0)
        _, ex = profile_along(run.GetE(t), "x", 0)
        ns.append(n)
        vxs.append(vx)
        exs.append(ex)
        bzs.append(profile_along(run.GetB(t), "z", 0)[1])
        worst = 0.0
        for patch in run.GetB(t).level(0).patches:
            for c in "xyz":
                worst = max(worst, float(np.max(np.abs(patch.patch_datas[c][patch.box]))))
        bmax.append(worst)
    ns, vxs, exs = np.array(ns), np.array(vxs), np.array(exs)
    xs = x * args.dx
    late = timestamps >= timestamps[-1] - LATE_SPAN - 1e-9
    n_late, v_late = ns[late].mean(axis=0), vxs[late].mean(axis=0)
    flux_late = (ns * vxs)[late].mean(axis=0)

    np.savez(
        os.path.join(out, "profiles.npz"),
        t=timestamps, x=xs, n=ns, vx=vxs, ex=exs, bz=np.array(bzs), bmax=np.array(bmax), V=V, vth=VTH, Te=TE,
    )

    from scipy.special import ndtr

    cs = np.sqrt(TE + 3 * VTH**2 + args.bz**2)  # fast speed (Bz across the wind, n = 1)
    inner = slice(0, len(xs) - FACE_NODES_SKIPPED)
    pct = lambda a: 100 * a  # noqa: E731
    print(f"\n[{out}] V = {V}, V/vth = {V / VTH:.2f}, V/c(fast or sound) = {V / cs:.2f}, back-moving share "
          f"Phi(-V/vth) = {pct(ndtr(-V / VTH)):.1f} %")
    print(f"  late mean (last {LATE_SPAN:g} t = {LATE_SPAN / args.dt:.0f} it), in % of the wind:")
    print(f"    n   at inflow face {pct(n_late[0] - 1):+6.1f}   middle {pct(n_late[len(xs) // 2] - 1):+6.1f}"
          f"   outflow face {pct(n_late[-1] - 1):+6.1f} (free streaming {pct(ndtr(V / VTH) - 1):+6.1f})")
    print(f"    V_x at inflow face {pct(v_late[0] / V - 1):+6.1f}   middle {pct(v_late[len(xs) // 2] / V - 1):+6.1f}"
          f"   outflow face {pct(v_late[-1] / V - 1):+6.1f}")
    print(f"    worst |n - 1| away from the outflow face (> {FACE_NODES_SKIPPED} nodes) "
          f"{pct(np.max(np.abs(n_late[inner] - 1))):.1f} %, worst |V_x/V - 1| "
          f"{pct(np.max(np.abs(v_late[inner] / V - 1))):.1f} %")
    print(f"    flux n V_x: inflow face {flux_late[0]:.4f}, outflow face {flux_late[-1]:.4f}, "
          f"wind {V:.4f} ({pct(flux_late[-1] / flux_late[0] - 1):+.1f} % out vs in)")
    print(f"    mean n over the box: start {ns[0].mean():.4f}, end {ns[-1].mean():.4f} "
          f"({pct(ns[-1].mean() / ns[0].mean() - 1):+.1f} %); max|B| {max(bmax):.2e}; "
          f"max|E_x| late {np.max(np.abs(exs[late])):.3e}")

    if args.check:
        failures = []
        if np.max(np.abs(n_late[inner] - 1)) > N_TOLERANCE:
            failures.append(f"n not uniform: worst |n - 1| {np.max(np.abs(n_late[inner] - 1)):.3f}")
        if np.max(np.abs(v_late[inner] / V - 1)) > V_TOLERANCE:
            failures.append(f"V_x not uniform: worst {np.max(np.abs(v_late[inner] / V - 1)):.3f}")
        assert not failures, "\n".join(failures)


def main():
    args = parse()
    sim, timestamps, out = setup(args)
    Simulator(sim).run()
    if cpp.mpi_rank() == 0:
        analyse(args, timestamps, out)


if __name__ == "__main__":
    startMPI()
    main()
