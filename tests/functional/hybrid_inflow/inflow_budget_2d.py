#!/usr/bin/env python3
"""
Hybrid inflow: particle budget of a closed box, and no blow-up over a long run. 2D, root
level, MPI.

        y ┤ periodic
          │                              │
 inflow   │   plasma at rest, n = 1      │ inflow
 V_n = 0  │   vth = 0.3, B uniform       │ V_n = 0
          │                              │
          └────────────────────────────── x

Both x faces are super-magnetofast-hybrid-inflow faces with no normal velocity (thermal
sources, allowed since 2026-11-23), with the plasma of the box. Through each face:

    in   the wind, moving in:          n vth / sqrt(2 pi)  per unit time and length
    out  the box, moving out (erased): n vth / sqrt(2 pi)  as long as the plasma is the wind

so the box neither gains nor loses particles: N(t) = N(0), and the plasma stays uniform at rest
(E = -V x B = 0, no pressure gradient). N = sum of w dx dy over the domain particles.
A particle counted twice at a seam or between ranks, a stock deposited twice, or a leaver kept,
shows in N. Noise: 4 streams of about 3800 macro-particles each up to t = 2, so
sigma(N) = 0.05 for N(0) = 51.2 (0.1 %).

(The budget with a drifting wind, N(t) = N(0) + n u L_y t, needs a wall that keeps its
particles: the particle part of the reflective and open rules is not written on this branch.)

A5 (default): to t = 2, the budget at every dump, and n next to both faces.
A6, --long: to t = 20 (4000 steps), oblique B. At every dump: every value finite, n, |B|, |E|
bounded, div B at round-off, and the budget still holds.

Usage:  mpirun -n 4 python3 inflow_budget_2d.py [--long]
"""

import argparse

import numpy as np

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.simulator.simulator import Simulator, startMPI

from inflow_common import field_extrema, max_div_b, profile_along, total_particles

ph.NO_GUI()

VTH = 0.3
CELLS = (40, 32)
DL = (0.2, 0.2)
PPC = 100
TIME_STEP = 0.005

# the plasma stays at rest and uniform: n = 1 and |B| = |B0| up to the noise
N_MAX = 1.5
E_MAX = 0.5
DIVB_TOLERANCE = 1e-10
N_FACE_TOLERANCE = 0.08  # mean over the face of n at the 3 nodes next to it (noise ~ 0.02)


def parse():
    parser = argparse.ArgumentParser()
    parser.add_argument("--long", action="store_true")
    return parser.parse_args()


def setup(args):
    final_time = 20.0 if args.long else 2.0
    dump_dt = 2.0 if args.long else 0.4
    B = (1.0, 0.5, 0.0) if args.long else (1.0, 0.0, 0.0)
    diag_dir = "phare_outputs/hybrid_inflow_" + ("long_2d" if args.long else "budget_2d")

    def face():
        return {
            "type": "super-magnetofast-hybrid-inflow",
            "velocity": [0.0, 0.0, 0.0],
            "B": list(B),
            "populations": {"protons": {"density": 1.0, "vth": [VTH] * 3}},
        }

    sim = ph.Simulation(
        smallest_patch_size=16,
        largest_patch_size=16,
        time_step=TIME_STEP,
        final_time=final_time,
        cells=CELLS,
        dl=DL,
        interp_order=1,
        hyper_resistivity=0.01,
        domain_boundaries={"xlower": face(), "xupper": face()},
        diag_options={"format": "phareh5", "options": {"dir": diag_dir, "mode": "overwrite"}},
    )

    def const(c):
        return lambda x, y: c + 0.0 * x

    ph.MaxwellianFluidModel(
        bx=const(B[0]),
        by=const(B[1]),
        bz=const(B[2]),
        protons={
            "charge": 1,
            "density": const(1.0),
            "vbulkx": const(0.0),
            "vbulky": const(0.0),
            "vbulkz": const(0.0),
            "vthx": const(VTH),
            "vthy": const(VTH),
            "vthz": const(VTH),
            "nbr_part_per_cell": PPC,
            "init": {"seed": 4321},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=0.1)

    timestamps = dump_dt * np.arange(int(round(final_time / dump_dt)) + 1)
    ph.ParticleDiagnostics(quantity="domain", population_name="protons", write_timestamps=timestamps)
    ph.FluidDiagnostics(quantity="charge_density", write_timestamps=timestamps)
    if args.long:
        for quantity in ["E", "B"]:
            ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=timestamps)
    return sim, timestamps, diag_dir, np.linalg.norm(B)


def budget_sigma(t):
    """noise of N(t) - N(0): 4 streams (in and out at 2 faces) of independent crossings"""
    Ly = CELLS[1] * DL[1]
    weight_area = 1.0 / PPC * DL[0] * DL[1]  # physical particles per macro-particle
    per_stream = VTH / np.sqrt(2 * np.pi) * Ly * t / weight_area
    return np.sqrt(4 * per_stream) * weight_area


def check_budget(run, timestamps):
    N0 = total_particles(run, timestamps[0])
    failures = []
    worst = 0.0
    print("\n   t      N - N0    (4 sigma)    n at the 3 nodes next to x-lower | x-upper")
    for t in timestamps[1:]:
        dN = total_particles(run, t) - N0
        sigma = budget_sigma(t)
        _, n = profile_along(run.GetNi(t), "value", 0)
        near = np.concatenate([n[:3], n[-3:]])
        print(f"{t:5.2f}   {dN:+8.4f}   ({4 * sigma:.4f})     {n[0]:.3f} {n[1]:.3f} {n[2]:.3f} | {n[-3]:.3f} {n[-2]:.3f} {n[-1]:.3f}")
        worst = max(worst, abs(dN) / sigma)
        if abs(dN) > 4 * sigma:
            failures.append(f"t={t}: N - N0 = {dN}, expected 0 +- {4 * sigma}")
        if np.max(np.abs(near - 1.0)) > N_FACE_TOLERANCE:
            failures.append(f"t={t}: n next to the faces = {near}, expected 1 +- {N_FACE_TOLERANCE}")
    t = timestamps[-1]
    print(
        f"[measured] A5 budget, closed box with 2 thermal-source faces: N(t) - N(0) = "
        f"{total_particles(run, t) - N0:+.4f} at t = {t} (N(0) = {N0:.2f}), target 0 +- "
        f"{4 * budget_sigma(t):.4f}; worst |N - N0| / sigma over the dumps {worst:.2f}"
    )
    return failures


def check_long(run, timestamps, B0):
    failures = []
    worst = {"n": 0.0, "B": 0.0, "E": 0.0, "divB": 0.0}
    print("\n   t       max n    max|B|   max|E|   max|divB|")
    for t in timestamps:
        ext = field_extrema(run, t)
        divb = max_div_b(run, t)
        print(f"{t:6.2f}   {ext['n']:7.3f}  {ext['B']:7.3f}  {ext['E']:7.3f}   {divb:.2e}")
        for key in ("n", "B", "E"):
            worst[key] = max(worst[key], ext[key])
        worst["divB"] = max(worst["divB"], divb)
        if not ext["finite"]:
            failures.append(f"t={t}: non-finite values")
        if ext["n"] > N_MAX or ext["B"] > 1.2 * B0 or ext["E"] > E_MAX:
            failures.append(f"t={t}: n {ext['n']}, |B| {ext['B']}, |E| {ext['E']} out of bounds")
        if divb > DIVB_TOLERANCE:
            failures.append(f"t={t}: max |div B| = {divb}")
    print(
        f"[measured] A6 long run to t = {timestamps[-1]}: max n {worst['n']:.3f} (<= {N_MAX}), "
        f"max|B| {worst['B']:.3f} (<= {1.2 * B0:.3f}), max|E| {worst['E']:.3f} (<= {E_MAX}), "
        f"max|divB| {worst['divB']:.2e}"
    )
    return failures


def main():
    args = parse()
    sim, timestamps, diag_dir, B0 = setup(args)
    Simulator(sim).run()
    if cpp.mpi_rank() == 0:
        from pyphare.pharesee.run import Run

        run = Run(diag_dir)
        failures = check_budget(run, timestamps)
        if args.long:
            failures += check_long(run, timestamps, B0)
        assert not failures, "\n".join(failures)


if __name__ == "__main__":
    startMPI()
    main()
