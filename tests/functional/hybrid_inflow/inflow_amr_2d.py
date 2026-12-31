#!/usr/bin/env python3
"""
Inflow face with a refined level (level 1) touching it (was C8 of inflow_known_gaps_2d.py).

The steady wind of inflow_steady_2d.py: n = 1, V = (0.5, 0, 0), B = (1, 0, 0), x-lower inflow,
x-upper open, y periodic. The box starts with the wind, so n = 1 is the answer at all times.

      face            level 1 (dx 0.1)  |  level 0 only (dx 0.2)
   wind ──► │░░░░░░░░░░░░░░░░░░░░░░░░░░░│                         │ open
            x = 0                     x = 2 (static), or by tagging  x = 8

    Level 1: --static, a fixed box against the face (level-0 cells x 0..9, y 4..27: its ends
    along the face are coarse-fine corners); else tagging on a By bump next to the face, that
    the wind carries away (regrids).
    Measured: n on level 1 at its 3 nodes next to the face (mean over y), worst over
    t = 0.1 .. 0.5; target |n - 1| <= 0.08, the bound of the steady test on level 0.
    With --static, also n at each node of the face, mean over the times: the first and the last
    one, where level 1 ends along the face, take a quarter of their ions from the wind beyond the
    face in front of level ghost cells.
    kaa, 2026-12-14: 0.022 (tagging), 0.038 (static). It needs the inflow stock on level 1
    (559643a0) and the split mirror at the face (9617c7d3): without it, 0.185.
    hyper_resistivity is 0.001: 0.01 is unstable on level 1 (dx = 0.1).

Usage:  mpirun -n 4 python3 inflow_amr_2d.py [--static]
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


def amr_setup(static):
    diag_dir = "phare_outputs/hybrid_inflow_amr_" + ("static" if static else "tagging")
    sim = ph.Simulation(
        smallest_patch_size=8,
        largest_patch_size=16,
        time_step=TIME_STEP,
        final_time=0.5,
        cells=(40, 32),
        dl=(0.2, 0.2),
        interp_order=1,
        hyper_resistivity=0.001,  # 0.01 is unstable on level 1 (dx = 0.1)
        **(
            {"refinement_boxes": {"L0": {"B0": [(0, 4), (9, 27)]}}}  # against the face
            if static
            else {"refinement": "tagging", "max_nbr_levels": 2, "tagging_threshold": 0.05}
        ),
        domain_boundaries={
            "xlower": {
                "type": "super-magnetofast-hybrid-inflow",
                "velocity": [V0, 0.0, 0.0],
                "B": [1.0, 0.0, 0.0],
                "populations": {"protons": {"density": 1.0, "vth": [VTH] * 3}},
            },
            "xupper": {"type": "open"},
        },
        diag_options={"format": "phareh5", "options": {"dir": diag_dir, "mode": "overwrite"}},
    )

    def by_bump(x, y):  # tags the cells next to the face; Bx = 1 stays the B_n of the wind
        return 0.3 * np.exp(-(((x - 0.6) / 0.5) ** 2)) + 0.0 * y

    ph.MaxwellianFluidModel(
        bx=const(1.0),
        by=by_bump,
        bz=const(0.0),
        protons={
            "charge": 1,
            "density": const(1.0),
            "vbulkx": const(V0),
            "vbulky": const(0.0),
            "vbulkz": const(0.0),
            "vthx": const(VTH),
            "vthy": const(VTH),
            "vthz": const(VTH),
            "nbr_part_per_cell": 100,
            "init": {"seed": 5},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=0.1)
    timestamps = 0.02 * np.arange(0, 26)
    ph.FluidDiagnostics(quantity="charge_density", write_timestamps=timestamps)
    return sim, timestamps, diag_dir


def amr_check(timestamps, diag_dir):
    from pyphare.pharesee.run import Run

    run = Run(diag_dir)
    tolerance = 0.08  # same bound as the steady test on level 0
    hier = run.GetNi(timestamps[1])
    if 1 not in hier.levels():
        raise AssertionError("no level 1: the case cannot be set up")
    lowest = min(p.box.lower[0] for p in hier.level(1).patches)
    print(f"level 1 patches: {[str(p.box) for p in hier.level(1).patches]}")
    if lowest != 0:
        raise AssertionError(f"level 1 does not touch the face (lowest x = {lowest})")
    print("\n   t    level 0: n at nodes 0..2        level 1: n at nodes 0..2")
    worst = 0.0
    for t in timestamps:
        hier = run.GetNi(t)
        _, n0 = profile_along(hier, "value", 0, level=0)
        _, n1 = profile_along(hier, "value", 0, level=1)
        print(f"{t:5.2f}   {n0[0]:.3f} {n0[1]:.3f} {n0[2]:.3f}            {n1[0]:.3f} {n1[1]:.3f} {n1[2]:.3f}")
        if t > 0:
            worst = max(worst, float(np.max(np.abs(n1[:3] - 1.0))))
    print(
        f"[measured] level 1 touching the face: worst |n - 1| on its 3 nodes next to the face "
        f"{worst:.3f}, target <= {tolerance}"
    )
    assert worst <= tolerance, "level 1 does not get the wind at the inflow face"


def density_at_the_nodes_of_the_face(run, timestamps):
    """{y index: n on level 1 at x = 0, mean over the timestamps}"""
    values = {}
    for t in timestamps:
        for patch in run.GetNi(t).level(1).patches:
            if patch.box.lower[0] == 0:
                on_face = np.asarray(patch.patch_datas["value"][patch.box])[0]
                for j, n in enumerate(on_face, start=patch.box.lower[1]):
                    values.setdefault(j, []).append(float(n))
    return {j: np.mean(n) for j, n in sorted(values.items())}


def check_each_node_of_the_face(timestamps, diag_dir):
    from pyphare.pharesee.run import Run

    # Noise of a mean, one standard deviation: 0.067 at a time (100 particles per cell, linear
    # shape). Half of the ions of a node are redrawn at each step, the others stay 0.2, the time to
    # cross a cell: 0.067 sqrt((1/25 + 1/2.5) / 2) = 0.031 over these 25 times. 4 of them:
    tolerance = 0.12
    density = density_at_the_nodes_of_the_face(Run(diag_dir), timestamps[1:])
    print("\nlevel 1, n at the nodes of the face, mean over the times:")
    print("  ".join(f"{j}: {n:.3f}" for j, n in density.items()))
    wrong = {j: round(n, 3) for j, n in density.items() if abs(n - 1.0) > tolerance}
    assert not wrong, f"n is not 1 +- {tolerance} at the nodes {wrong} of the face"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--static", action="store_true", help="a fixed level-1 box, no tagging")
    args = parser.parse_args()
    sim, timestamps, diag_dir = amr_setup(args.static)
    Simulator(sim).run()
    if cpp.mpi_rank() == 0:
        amr_check(timestamps, diag_dir)
        if args.static:  # by tagging the level moves
            check_each_node_of_the_face(timestamps, diag_dir)


if __name__ == "__main__":
    startMPI()
    main()
