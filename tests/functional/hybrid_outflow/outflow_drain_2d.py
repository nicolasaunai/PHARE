#!/usr/bin/env python3
"""
Hybrid outflow: a box at rest drains through its two outflow faces. 2D, root level, MPI.

        y ┤ periodic
          │                                  │
 open     │   plasma at rest, n = 1          │ open
 (outflow)│   vth = 0.3, B = (1, 0, 0)       │ (outflow)
          │   Te ~ 0: no pressure push       │
          └────────────────────────────────── x
          0                                  Lx = 8

Nothing comes in, and B is along the normal with cold electrons, so E stays ~0 and each ion
moves in a straight line: it is gone once it crossed a face. With v ~ N(0, vth^2) along x:

    N(t) = N(0) E[ max(0, 1 - |v| t / Lx) ]         slope at t = 0: -2 Ly n vth / sqrt(2 pi)

and near a face (d from it) the density is n(d, t) = n Phi(d / (vth t)) (the other face is too
far to matter at the times checked): 0.5 at the face. The nodes read it through their shape,
the face node completed by the outflow condition (divided by 1/2 at order 1).

A particle kept beyond a face, sent back, or counted twice at a seam or between ranks shows in N;
a face node not completed shows as n ~ 0.25 instead of ~0.5 at the face.

Usage:  mpirun -n 4 python3 outflow_drain_2d.py
"""

import os
import sys

import numpy as np

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.simulator.simulator import Simulator, startMPI

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "hybrid_inflow"))
from inflow_common import profile_along, total_particles  # noqa: E402

ph.NO_GUI()

VTH = 0.3
CELLS = (40, 32)
DL = (0.2, 0.2)
PPC = 100
TIME_STEP = 0.005
FINAL_TIME = 2.0
DUMP_DT = 0.4
T_PROFILE = 1.0
N_PROFILE_TOLERANCE = 0.05  # mean over the face of one node: 3200 particles, noise ~ 0.02
OUT = "phare_outputs/hybrid_outflow_drain_2d"


def setup():
    sim = ph.Simulation(
        smallest_patch_size=16,
        largest_patch_size=16,
        time_step=TIME_STEP,
        final_time=FINAL_TIME,
        cells=CELLS,
        dl=DL,
        interp_order=1,
        hyper_resistivity=0.01,
        domain_boundaries={"xlower": {"type": "open"}, "xupper": {"type": "open"}},
        diag_options={"format": "phareh5", "options": {"dir": OUT, "mode": "overwrite"}},
    )

    def const(c):
        return lambda x, y: c + 0.0 * x

    ph.MaxwellianFluidModel(
        bx=const(1.0),
        by=const(0.0),
        bz=const(0.0),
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
            "init": {"seed": 2468},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=1e-4)

    timestamps = DUMP_DT * np.arange(int(round(FINAL_TIME / DUMP_DT)) + 1)
    timestamps = np.unique(np.append(timestamps, T_PROFILE))
    ph.ParticleDiagnostics(quantity="domain", population_name="protons", write_timestamps=timestamps)
    ph.FluidDiagnostics(quantity="charge_density", write_timestamps=timestamps)
    return sim, timestamps


def expected_fraction(t, Lx):
    """E[max(0, 1 - |v| t / Lx)], v ~ N(0, VTH^2), by quadrature"""
    if t == 0.0:
        return 1.0
    v = np.linspace(0.0, Lx / t, 200001)
    g = np.exp(-0.5 * (v / VTH) ** 2) / (VTH * np.sqrt(2 * np.pi))
    return float(np.trapezoid(2.0 * g * (1.0 - v * t / Lx), v))


def expected_node(k, t):
    """order-1 node k cells from a face, n(d) = Phi(d / (vth t)), divided by its inside part"""
    from math import erf, sqrt

    d = np.linspace(max(0.0, k - 1.0), k + 1.0, 20001)  # in cells
    hat = np.maximum(0.0, 1.0 - np.abs(d - k))
    n = np.array([0.5 * (1.0 + erf(x * DL[0] / (VTH * t) / sqrt(2.0))) for x in d])
    inside = 0.5 if k == 0 else 1.0
    return float(np.trapezoid(hat * n, d)) / inside


def check(run, timestamps):
    Lx, Ly = CELLS[0] * DL[0], CELLS[1] * DL[1]
    area = 1.0 / PPC * DL[0] * DL[1]  # physical particles per macro-particle
    N0 = total_particles(run, timestamps[0])
    failures = []
    worst = 0.0
    print("\n   t      N        expected   (4 sigma)")
    for t in timestamps[1:]:
        N = total_particles(run, t)
        expected = N0 * expected_fraction(t, Lx)
        sigma = np.sqrt(max(N0 - expected, area) / area) * area
        print(f"{t:5.2f}   {N:8.3f}   {expected:8.3f}   ({4 * sigma:.3f})")
        worst = max(worst, abs(N - expected) / sigma)
        if abs(N - expected) > 4 * sigma:
            failures.append(f"t={t}: N = {N}, expected {expected} +- {4 * sigma}")
    t = timestamps[-1]
    print(
        f"[measured] P4 drain of a box at rest through 2 outflow faces: N({t}) = "
        f"{total_particles(run, t):.3f}, expected {N0 * expected_fraction(t, Lx):.3f} "
        f"(N(0) = {N0:.2f}, slope at 0: -{2 * Ly * VTH / np.sqrt(2 * np.pi):.3f}); worst "
        f"|N - expected| / sigma over the dumps {worst:.2f}"
    )

    _, n = profile_along(run.GetNi(T_PROFILE), "value", 0)
    print(f"\n   node   n x-lower   n x-upper   expected   (t = {T_PROFILE})")
    for k in range(6):
        expected = expected_node(k, T_PROFILE)
        lo, up = n[k], n[-1 - k]
        print(f"   {k}      {lo:.3f}       {up:.3f}       {expected:.3f}")
        for side, value in (("x-lower", lo), ("x-upper", up)):
            if abs(value - expected) > N_PROFILE_TOLERANCE:
                failures.append(f"{side} node {k}: n = {value}, expected {expected}")
    print(
        f"[measured] P4 face nodes at t = {T_PROFILE}: n {n[0]:.3f} | {n[-1]:.3f} "
        f"(expected {expected_node(0, T_PROFILE):.3f}, a node left half empty would read about "
        f"{0.5 * expected_node(0, T_PROFILE):.3f})"
    )
    return failures


def main():
    sim, timestamps = setup()
    Simulator(sim).run()
    if cpp.mpi_rank() == 0:
        from pyphare.pharesee.run import Run

        failures = check(Run(OUT), timestamps)
        assert not failures, "\n".join(failures)


if __name__ == "__main__":
    startMPI()
    main()
