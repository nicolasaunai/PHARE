#!/usr/bin/env python3
"""
Task T15: does a refined level next to a non-periodic hybrid face crash? (smallest script)

Ewan reported a SAMRAI segfault "at the first tagging regrid with non-periodic hybrid faces" (open /
open too; fully periodic runs fine), `tests/functional/hybrid_inflow/inflow_known_gaps_2d.py:26-37`.
This script reproduces or dismisses it before any AMR work on the open face. No physics is checked.

The uniform wind of wind.py in a small 2D box, wind in at x-lower, out at x-upper, and a level 1
near x-upper:

    --refine tagging   a small B_z bump in the last cells before the face is tagged: level 1 touches
                       the face from the start, and is regridded while the bump leaves the box
    --refine static    a refinement box one coarse cell away from the face. pyphare refuses a box that
                       touches a domain edge (nesting buffer against the whole domain,
                       pharein/simulation.py check_refinement_boxes), so this is the closest a static
                       box gets: level 1 next to the face, never in contact, never regridded
    --refine none      no level 1 (control)

    --upper open       the open face, stiffness 0 (ghost state = fit, mirror-like fields)
    --upper s1         prescribed-hybrid-face, both flags False (mirror fields, known wind drawn)
    --upper periodic   no face at all (control: Ewan says this one runs)

It prints one line per stage, flushed, so that after a crash the last line says where it stopped:

    [amr_face] setup done / initialized / step k t = ... / finished

The first and last dumps list the level-1 patches and whether they touch x-upper (--report-only
reads them again without running).

Usage:
    mpirun --bind-to none -n 2 python3 amr_face.py --refine tagging --upper open
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np

WORKTREE = Path(__file__).resolve().parents[3]
DENSITY = 1.0
REFINEMENT_RATIO = 2


def parse():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--refine", required=True, choices=("tagging", "static", "none"))
    parser.add_argument("--upper", required=True, choices=("open", "s1", "periodic"))
    parser.add_argument("--lower", default="inflow", choices=("inflow", "open"),
                        help="x-lower face when x-upper is not periodic")
    parser.add_argument("--velocity", type=float, default=0.5)
    parser.add_argument("--bx", type=float, default=0.0)
    parser.add_argument("--bz", type=float, default=1.0)
    parser.add_argument("--bump", type=float, default=0.3, help="amplitude of the tagged B_z bump")
    parser.add_argument("--threshold", type=float, default=0.05, help="tagging threshold")
    parser.add_argument("--vth", type=float, default=0.3)
    parser.add_argument("--te", type=float, default=0.1)
    parser.add_argument("--cells", type=int, nargs=2, default=(40, 32))
    parser.add_argument("--dx", type=float, default=0.2)
    parser.add_argument("--dt", type=float, default=0.005)
    parser.add_argument("--nu", type=float, default=0.001, help="0.01 is unstable on level 1 (dx / 2)")
    parser.add_argument("--ppc", type=int, default=100)
    parser.add_argument("--seed", type=int, default=5)
    parser.add_argument("--steps", type=int, default=40)
    parser.add_argument("--report-only", action="store_true")
    parser.add_argument("--out", default=None)
    return parser.parse_args()


def say(text):
    """One flushed line, from rank 0."""
    from pyphare import cpp

    if cpp.mpi_rank() == 0:
        print(f"[amr_face] {text}", flush=True)


def out_dir(args):
    if args.out:
        return Path(args.out)
    return WORKTREE / "build" / "runs" / "amr_face" / f"{args.refine}_{args.lower}-{args.upper}"


def boundaries(args):
    if args.upper == "periodic":
        return {}
    wind = {
        "velocity": [args.velocity, 0.0, 0.0],
        "B": [args.bx, 0.0, args.bz],
        "populations": {"protons": {"density": DENSITY, "vth": [args.vth] * 3}},
    }
    lower = {"type": "super-magnetofast-hybrid-inflow", **wind} if args.lower == "inflow" else {"type": "open"}
    upper = (
        {"type": "prescribed-hybrid-face", **wind, "fixed_B": False, "fixed_E": False}
        if args.upper == "s1"
        else {"type": "open"}
    )
    return {"xlower": lower, "xupper": upper}


def refinement(args):
    """The keywords of ph.Simulation that make (or not) a level 1 near x-upper."""
    if args.refine == "none":
        return {}
    if args.refine == "tagging":
        return {"refinement": "tagging", "max_nbr_levels": 2, "tagging_threshold": args.threshold}
    # static: 8 x 16 coarse cells, its upper x edge one cell (the nesting buffer) away from the face
    nx, ny = args.cells
    last = nx - 2
    box = [(last - 7, ny // 2 - 8), (last, ny // 2 + 7)]
    return {"refinement_boxes": {"L0": {"B0": box}}, "nesting_buffer": 1}


def setup(args, out):
    import pyphare.pharein as ph

    final_time = args.steps * args.dt
    sim = ph.Simulation(
        smallest_patch_size=8,
        largest_patch_size=16,
        time_step=args.dt,
        final_time=final_time,
        cells=tuple(args.cells),
        dl=(args.dx, args.dx),
        interp_order=1,
        refined_particle_nbr=4,
        hyper_resistivity=args.nu,
        domain_boundaries=boundaries(args),
        diag_options={"format": "phareh5", "options": {"dir": str(out), "mode": "overwrite"}},
        **refinement(args),
    )
    length_x = args.cells[0] * args.dx
    bump = args.bump if args.refine == "tagging" else 0.0

    def const(value):
        return lambda x, y: value + 0.0 * x

    def bz(x, y):  # the bump sits 3 cells inside the face: its gradient tags the cells next to it
        return args.bz + bump * np.exp(-(((x - (length_x - 3 * args.dx)) / (2.5 * args.dx)) ** 2)) + 0.0 * y

    ph.MaxwellianFluidModel(
        bx=const(args.bx),
        by=const(0.0),
        bz=bz,
        protons={
            "charge": 1,
            "density": const(DENSITY),
            "vbulkx": const(args.velocity),
            "vbulky": const(0.0),
            "vbulkz": const(0.0),
            "vthx": const(args.vth),
            "vthy": const(args.vth),
            "vthz": const(args.vth),
            "nbr_part_per_cell": args.ppc,
            "init": {"seed": args.seed},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=args.te)
    ph.ElectromagDiagnostics(quantity="B", write_timestamps=[0.0, final_time])
    return sim


def report_levels(args, out, say=say):
    """Level-1 patches at the first and last dumps, and whether they touch x-upper."""
    from pyphare.pharesee.run import Run

    run = Run(str(out))
    last_fine_cell = REFINEMENT_RATIO * args.cells[0] - 1
    for t in (0.0, args.steps * args.dt):
        try:
            levels = run.GetB(t, all_primal=False).levels()
        except Exception as error:  # the last dump is missing after a crash
            say(f"t = {t:g}: no dump ({type(error).__name__})")
            continue
        if 1 not in levels:
            say(f"t = {t:g}: no level 1")
            continue
        boxes = [patch.box for patch in levels[1].patches]
        touching = sum(int(box.upper[0] == last_fine_cell) for box in boxes)
        say(f"t = {t:g}: level 1 has {len(boxes)} patches, {touching} touch x-upper "
            f"(largest fine x index {max(int(box.upper[0]) for box in boxes)} of {last_fine_cell})")


def main():
    args = parse()
    out = out_dir(args)

    import pyphare.pharein as ph
    from pyphare import cpp
    from pyphare.simulator.simulator import Simulator, startMPI

    ph.NO_GUI()
    if args.report_only:  # MPI is not started: plain prints
        report_levels(args, out, say=lambda text: print(f"[amr_face] {text}", flush=True))
        return

    startMPI()
    os.makedirs(out, exist_ok=True)
    sim = setup(args, out)
    say(f"setup done: refine {args.refine}, faces {args.lower if args.upper != 'periodic' else '-'} | {args.upper}, "
        f"{cpp.mpi_size()} ranks, output {out}")

    step = {"count": 0}

    def after_each_step(time):
        step["count"] += 1
        say(f"step {step['count']} of {args.steps}, t = {time:.4f}")

    simulator = Simulator(sim, post_advance=after_each_step)
    simulator.initialize()
    say("initialized (level 1 built if any)")
    simulator.run()
    say("finished")
    if cpp.mpi_rank() == 0:
        report_levels(args, out)


if __name__ == "__main__":
    sys.exit(main())
