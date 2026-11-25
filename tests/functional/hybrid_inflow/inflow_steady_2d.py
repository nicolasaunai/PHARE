#!/usr/bin/env python3
"""
Hybrid inflow, steady state. 2D, root level only (no AMR), run with MPI.

The domain holds a uniform plasma flowing along B: n = 1, V = V0 b, B = |B| b, the wind has
the same plasma. V is parallel to B, so E = -V x B = 0 and the uniform flow is an exact steady
state. The inflow face injects the wind (super-magnetofast-hybrid-inflow); the opposite face is
open; the other direction is periodic. Patches of 16 cells: two patches touch the inflow face,
so the seam between them is crossed by the stock particles too.

        y ┤ periodic
          │ ─► n = 1, V0 ─►  ─►  ─►  ─►
 inflow   │                              open
          │ ─►  ─►  ─►  ─►  ─►  ─►  ─►
          └──────────────────────────── x
            checked: the 6 nodes next to the face, and the mean over the half next to it

If the inflow lets in the right plasma, the density and the bulk velocity stay at their
initial values next to the face, for the whole run. Too few particles (wrong flux) or too many
(a stock particle counted twice at a seam) show as a density step at the face. div B must stay
at round-off everywhere, the face cells included.

The open side is not checked: on this branch the particle part of the open rule is not
written yet, so the density drops there. The half next to the inflow face is far enough from it.

Options (each one is a separate ctest):
    --order 1|2|3          interpolation order (A8; the stock is 1 cell thick at order 1, 2 above)
    --face xlower|ylower   which face injects (A8)
    --oblique              B = (1, 0.5) along the normal and the face, V parallel to B (A7)
    --lb                   load balancing every 20 steps: root patches move between ranks, the
                           stock of a moved patch is drawn again (C6)
    --no-seed              no seed: each rank draws its own key base. Counts must stay right on
                           average, the run is just not reproducible (C7)
    --final-time T         stop at T (default 2). The oblique case runs to 0.6: with an oblique
                           B the open face (no particle rule on this branch, n drops to 0.4
                           there) blows up at t = 1.15 (kaa, 2026-11-23), far from the inflow face

Usage:  mpirun -n 4 python3 inflow_steady_2d.py [options]
"""

import argparse

import numpy as np

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.simulator.simulator import Simulator, startMPI

from inflow_common import max_div_b, profile_along

ph.NO_GUI()

V0 = 0.5
VTH = 0.3
NCELLS_NORMAL = 40
NCELLS_ALONG = 32
DL = 0.2
PPC = 100
TIME_STEP = 0.005
FINAL_TIME = 2.0
DUMP_EVERY = 40  # steps

NODES_CHECKED = 6

# noise of a mean over the face: about 1 / sqrt(PPC * NCELLS_ALONG) = 0.018 on n, VTH times that
# on V. The bounds are about 4 times the noise (a run on kaa, 2026-11-17: |n - 1| <= 0.025).
N_TOLERANCE = 0.08
V_TOLERANCE = 0.03
MEAN_N_TOLERANCE = 0.02  # mean over 20 nodes: about 4 times less noise
DIVB_TOLERANCE = 1e-10  # round-off: |B| ~ 1, dx = 0.2, a few hundred steps


def parse():
    parser = argparse.ArgumentParser()
    parser.add_argument("--order", type=int, default=1, choices=(1, 2, 3))
    parser.add_argument("--face", default="xlower", choices=("xlower", "ylower"))
    parser.add_argument("--oblique", action="store_true")
    parser.add_argument("--lb", action="store_true")
    parser.add_argument("--no-seed", action="store_true")
    parser.add_argument("--final-time", type=float, default=FINAL_TIME)
    return parser.parse_args()


def setup(args):
    normal = "xy".index(args.face[0])
    along = 1 - normal

    b = np.zeros(3)
    b[normal] = 1.0
    if args.oblique:
        b[along] = 0.5
    B = b.copy()  # |B_n| = 1
    V = V0 * b  # V parallel to B, normal part V0

    cells = [0, 0]
    cells[normal] = NCELLS_NORMAL
    cells[along] = NCELLS_ALONG

    tag = f"{args.face}_o{args.order}" + "".join(
        f"_{k}" for k in ("oblique", "lb", "no_seed") if getattr(args, k)
    )
    diag_dir = f"phare_outputs/hybrid_inflow_steady_2d_{tag}"
    opposite = args.face[0] + "upper"

    kwargs = {}
    if args.lb:
        kwargs = dict(refinement="tagging", max_nbr_levels=1)

    sim = ph.Simulation(
        smallest_patch_size=16,
        largest_patch_size=16,
        time_step=TIME_STEP,
        final_time=args.final_time,
        cells=tuple(cells),
        dl=(DL, DL),
        interp_order=args.order,
        hyper_resistivity=0.01,
        domain_boundaries={
            args.face: {
                "type": "super-magnetofast-hybrid-inflow",
                "velocity": list(V),
                "B": list(B),
                "populations": {"protons": {"density": 1.0, "vth": [VTH] * 3}},
            },
            opposite: {"type": "open"},
        },
        diag_options={"format": "phareh5", "options": {"dir": diag_dir, "mode": "overwrite"}},
        **kwargs,
    )
    if args.lb:
        ph.LoadBalancer(mode="nppc", tol=0.0, on_init=True, every=20)

    def const(c):
        return lambda x, y: c + 0.0 * x

    protons = {
        "charge": 1,
        "density": const(1.0),
        "vbulkx": const(V[0]),
        "vbulky": const(V[1]),
        "vbulkz": const(V[2]),
        "vthx": const(VTH),
        "vthy": const(VTH),
        "vthz": const(VTH),
        "nbr_part_per_cell": PPC,
    }
    if not args.no_seed:
        protons["init"] = {"seed": 12334}

    ph.MaxwellianFluidModel(bx=const(B[0]), by=const(B[1]), bz=const(B[2]), protons=protons)
    ph.ElectronModel(closure="isothermal", Te=0.1)

    n_dumps = int(round(args.final_time / (TIME_STEP * DUMP_EVERY))) + 1
    timestamps = np.round(TIME_STEP * DUMP_EVERY * np.arange(n_dumps), 10)
    for quantity in ["E", "B"]:
        ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=timestamps)
    for quantity in ["charge_density", "bulkVelocity"]:
        ph.FluidDiagnostics(quantity=quantity, write_timestamps=timestamps)

    return sim, timestamps, diag_dir, normal, V


def check(timestamps, diag_dir, normal, V):
    from pyphare.pharesee.run import Run

    run = Run(diag_dir)
    print(f"\n[{diag_dir}] mean over the face, at the nodes next to it (node 0 is on the face)")
    print("   t     n: " + "  ".join(f"#{i:<4d}" for i in range(NODES_CHECKED)) + "   V: worst")

    failures = []
    worst_n = worst_v = worst_divb = 0.0
    for t in timestamps:
        _, n = profile_along(run.GetNi(t), "value", normal)
        Vhier = run.GetVi(t)
        near_n = n[:NODES_CHECKED]
        half = n[: len(n) // 2]
        worst_vt = 0.0
        for c, comp in enumerate("xyz"):
            _, vc = profile_along(Vhier, comp, normal)
            worst_vt = max(worst_vt, float(np.max(np.abs(vc[:NODES_CHECKED] - V[c]))))
        divb = max_div_b(run, t)

        worst_n = max(worst_n, float(np.max(np.abs(near_n - 1.0))))
        worst_v = max(worst_v, worst_vt)
        worst_divb = max(worst_divb, divb)
        print(
            f"{t:6.3f}     "
            + "  ".join(f"{v:5.3f}" for v in near_n)
            + f"   {worst_vt:.3f}   mean n (half) {half.mean():.4f}   max|divB| {divb:.2e}"
        )

        if not np.all(np.isfinite(n)):
            failures.append(f"t={t}: non-finite n")
            continue
        if np.max(np.abs(near_n - 1.0)) > N_TOLERANCE:
            failures.append(f"t={t}: n next to the face = {near_n}, expected 1 +- {N_TOLERANCE}")
        if worst_vt > V_TOLERANCE:
            failures.append(f"t={t}: V next to the face off by {worst_vt} > {V_TOLERANCE}")
        if abs(half.mean() - 1.0) > MEAN_N_TOLERANCE:
            failures.append(f"t={t}: mean n over the half next to the face = {half.mean()}")
        if divb > DIVB_TOLERANCE:
            failures.append(f"t={t}: max |div B| = {divb} > {DIVB_TOLERANCE}")

    print(
        f"[measured] steady {diag_dir}: worst |n-1| near face {worst_n:.4f} (<= {N_TOLERANCE}), "
        f"worst |V-V0| {worst_v:.4f} (<= {V_TOLERANCE}), max|divB| {worst_divb:.2e}"
    )
    assert not failures, "the inflow does not hold the steady state:\n" + "\n".join(failures)


def main():
    args = parse()
    sim, timestamps, diag_dir, normal, V = setup(args)
    Simulator(sim).run()
    if cpp.mpi_rank() == 0:
        check(timestamps, diag_dir, normal, V)


if __name__ == "__main__":
    startMPI()
    main()
