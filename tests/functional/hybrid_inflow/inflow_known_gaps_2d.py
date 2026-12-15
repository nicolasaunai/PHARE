#!/usr/bin/env python3
"""
Known gaps of the hybrid inflow face, in whole runs. These tests check the right physics and
FAIL today: they run under the ctest label "inflow_known_gaps". Each prints the measured value
next to the target.

--case corner (B9): inflow on y-lower, reflective x faces (and y-upper). The plasma of the box is
the wind, flowing along y, parallel to the walls: a steady state.

        reflective │ ▲ ▲ ▲ ▲ ▲ ▲ │ reflective
                   │ ▲ ▲ ▲ ▲ ▲ ▲ │
                  ●┼─────────────┼●     ● corner nodes, checked
            corner │   inflow    │ corner
             box   │  y-lower    │  box

    The cells beyond both faces (the corner box) belong to ONE face: the boundary manager picks
    the face of the higher direction (PriorityPolicy::ByDirection: y before x), so here the
    inflow face. It draws its stock in the corner box too, with its own velocities: not the
    mirror, across the wall, of its stock beyond the face.
    Measured: n at the corner nodes, against what the two faces give apart:
        expected n(corner) = n(wall, far from the inflow face) x n(inflow face, far from walls)
    Each factor is about 1; their product removes the effect of each face alone.
    NOT INTERPRETABLE YET (kaa, 2026-11-23, again 2026-12-15): on this branch the particle part
    of the reflective rule is not written, so the walls are sinks (n = 0.33 at the wall node)
    while the corner node keeps the inflow stock of the corner box: +122 % over the product,
    which has no meaning here. Rerun once reflective particles exist (reflective branch: the
    corner node is right to < 1e-3 in the normal flux, zero on average).

(C8, a refined level at the inflow face, passes since 2026-12-14: moved to inflow_amr_2d.py)

Usage:  mpirun -n 4 python3 inflow_known_gaps_2d.py --case corner
"""

import argparse

import numpy as np

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.simulator.simulator import Simulator, startMPI

from inflow_common import profile_along

ph.NO_GUI()

V0 = 0.5
VTH = 0.3
TIME_STEP = 0.005


def const(c):
    return lambda x, y: c + 0.0 * x


def corner_setup():
    cells, dl, ppc = (24, 24), (0.2, 0.2), 400
    diag_dir = "phare_outputs/hybrid_inflow_known_gaps_corner"
    sim = ph.Simulation(
        smallest_patch_size=12,
        largest_patch_size=12,
        time_step=TIME_STEP,
        final_time=1.0,
        cells=cells,
        dl=dl,
        interp_order=1,
        hyper_resistivity=0.01,
        domain_boundaries={
            "ylower": {
                "type": "super-magnetofast-hybrid-inflow",
                "velocity": [0.0, V0, 0.0],
                "B": [0.0, 1.0, 0.0],
                "populations": {"protons": {"density": 1.0, "vth": [VTH] * 3}},
            },
            "yupper": {"type": "reflective"},
            "xlower": {"type": "reflective"},
            "xupper": {"type": "reflective"},
        },
        diag_options={"format": "phareh5", "options": {"dir": diag_dir, "mode": "overwrite"}},
    )
    ph.MaxwellianFluidModel(
        bx=const(0.0),
        by=const(1.0),
        bz=const(0.0),
        protons={
            "charge": 1,
            "density": const(1.0),
            "vbulkx": const(0.0),
            "vbulky": const(V0),
            "vbulkz": const(0.0),
            "vthx": const(VTH),
            "vthy": const(VTH),
            "vthz": const(VTH),
            "nbr_part_per_cell": ppc,
            "init": {"seed": 99},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=0.1)
    timestamps = 0.1 * np.arange(1, 11)
    ph.FluidDiagnostics(quantity="charge_density", write_timestamps=timestamps)
    return sim, timestamps, diag_dir, cells


def node_values(hier):
    """n on every domain node of level 0, as one 2D array (nodes 0..nx, 0..ny)"""
    patches = hier.level(0).patches
    nx = max(p.box.upper[0] for p in patches) + 2
    ny = max(p.box.upper[1] for p in patches) + 2
    n = np.full((nx, ny), np.nan)
    for p in patches:
        values = np.asarray(p.patch_datas["value"][p.box])
        x0, y0 = p.box.lower
        n[x0 : x0 + values.shape[0], y0 : y0 + values.shape[1]] = values
    return n


def corner_check(timestamps, diag_dir, cells):
    from pyphare.pharesee.run import Run

    run = Run(diag_dir)
    mean = np.mean([node_values(run.GetNi(t)) for t in timestamps], axis=0)
    nx, ny = cells
    mid_x = slice(nx // 2 - 4, nx // 2 + 5)
    mid_y = slice(ny // 2 - 4, ny // 2 + 5)

    rows = []
    worst = 0.0
    for ix in (0, nx):  # the two corners on the inflow face
        for k in range(2):  # the corner node and the next one along the face
            x = ix + (k if ix == 0 else -k)
            wall = float(np.nanmean(mean[x, mid_y]))  # same distance to the wall, far from inflow
            face = float(np.nanmean(mean[mid_x, 0]))  # on the inflow face, far from the walls
            expected = wall * face
            measured = float(mean[x, 0])
            rows.append((x, measured, wall, face, expected))
            worst = max(worst, abs(measured - expected) / expected)

    # noise of one node: 1 / sqrt(4 ppc x 10 snapshots) ~ 0.008 (4 cells around a node)
    tolerance = 0.04
    print("\n node x   n measured   n wall   n face   expected (wall x face)")
    for x, m, w, f, e in rows:
        print(f"  {x:4d}    {m:8.4f}   {w:7.4f}  {f:7.4f}   {e:8.4f}   ({100 * (m - e) / e:+.1f} %)")
    print(
        f"[measured] B9 corner (inflow y-lower, reflective x): worst relative deficit at the "
        f"corner nodes {100 * worst:.1f} %, target 0 +- {100 * tolerance:.0f} %"
    )
    assert worst <= tolerance, "the corner nodes of the inflow face differ from wall x face"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--case", required=True, choices=("corner",))
    parser.parse_args()
    sim, timestamps, diag_dir, cells = corner_setup()
    Simulator(sim).run()
    if cpp.mpi_rank() == 0:
        corner_check(timestamps, diag_dir, cells)


if __name__ == "__main__":
    startMPI()
    main()
