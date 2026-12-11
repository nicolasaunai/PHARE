#!/usr/bin/env python3
"""
Open boundary, driven reconnection: a single Harris sheet, SKELETON (first version, not run yet).

        y ┤  driven inflow: E_z = -V_in B_0 imposed, B floating, lobe plasma drawn    (y-upper)
          │  ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓
   open   │  ─────────── B_x > 0 ────────────       open
   x-lower│  ←── exhaust ──  X  ── exhaust ──→      x-upper
          │  ─────────── B_x < 0 ────────────
          │  ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑
          └────────────────────────────────── x     (y-lower: driven inflow)

Faces:
    y  prescribed-hybrid-face, fixed_E = True, fixed_B = False. The lobe plasma (n_b, T_b) is
       drawn with the velocity V_in toward the sheet. E = -V x B is the same on both faces,
       E_z = -V_in B_0: the drive. B_t is free: the fast wave going out leaves through it.
    x  open (IMPL_SPEC_v1): stiffness, and total_pressure = the lobe total pressure K. The face
       subtracts B_n^2 / 2 itself, so one number serves the lobes and the exhaust.
       --x-faces mirror gives today's open face (nothing comes in) for comparison.

Missing, on purpose:
    - the time ramp of the drive (task T13). Without it E_z jumps at t = 0 on the y faces and a
      fast front runs to the sheet: start with a small --vin, or wait for T13 (--ramp is passed
      to the faces as "ramp_time" once T13 defines that key);
    - refinement (tasks T15-T17);
    - the open x face itself until tasks T2-T12 are merged: use --x-faces mirror meanwhile.

Diagnostics (report.txt, timeseries.npz), from the dumps:
    reconnection rate      E_z at the X point (mean over a few nodes), in units of V_A B_0 = 1
    mass budget            n V.n integrated along each of the 4 faces (positive = leaving)
    flux budget            mean E_z on each face: on the y faces it is the drive, on the x faces
                           it is the rate at which reconnected flux (B_y) leaves
    outflow                largest |V_x| on the mid-plane, and V_x on the mid-plane at the x faces

Usage:
    mpirun -n 4 python3 harris_open.py --x-faces mirror --final-time 20
    python3 harris_open.py --analyse-only
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from open_common import level0_nodes  # noqa: E402

WORKTREE = Path(__file__).resolve().parents[3]
B0 = 1.0
PEAK_DENSITY = 1.0  # sheet density above the background


def parse():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--vin", type=float, default=0.2, help="driven inflow speed, in V_A")
    parser.add_argument("--ramp", type=float, default=0.0, help="ramp time of the drive (needs T13)")
    parser.add_argument("--x-faces", default="open", choices=("open", "mirror"))
    parser.add_argument("--stiffness", type=float, default=0.5)
    parser.add_argument("--layer-nu", type=float, default=0.0, help="nu_max of 10-cell damping layers on the x faces")
    parser.add_argument("--background", type=float, default=0.4, help="lobe density n_b")
    parser.add_argument("--total-pressure", type=float, default=0.7, help="K = n T + B^2 / 2, uniform at t = 0")
    parser.add_argument("--sheet", type=float, default=0.5, help="half thickness of the sheet")
    parser.add_argument("--perturbation", type=float, default=0.1)
    parser.add_argument("--te", type=float, default=0.0)
    parser.add_argument("--cells", type=int, nargs=2, default=(200, 100))
    parser.add_argument("--dx", type=float, default=0.4)
    parser.add_argument("--dt", type=float, default=0.005)
    parser.add_argument("--nu", type=float, default=0.002, help="hyper-resistivity")
    parser.add_argument("--eta", type=float, default=0.001, help="resistivity")
    parser.add_argument("--ppc", type=int, default=100)
    parser.add_argument("--seed", type=int, default=12334)
    parser.add_argument("--final-time", type=float, default=50.0)
    parser.add_argument("--dump-dt", type=float, default=1.0)
    parser.add_argument("--analyse-only", action="store_true")
    parser.add_argument("--out", default=None)
    parser.add_argument("--tag", default="")
    return parser.parse_args()


class Sheet:
    """The Harris sheet of PHARE's harris_2d.py, one sheet in the middle of the box instead of two."""

    def __init__(self, args):
        self.args = args
        self.length = np.array(args.cells) * args.dx
        self.lobe_temperature = (args.total_pressure - 0.5 * B0**2) / args.background
        if self.lobe_temperature <= 0:
            raise ValueError("--total-pressure must exceed B0^2 / 2")

    def _centred(self, x, y):
        return x - 0.5 * self.length[0], y - 0.5 * self.length[1]

    def density(self, x, y):
        _, y0 = self._centred(x, y)
        return self.args.background + PEAK_DENSITY / np.cosh(y0 / self.args.sheet) ** 2

    def bx(self, x, y):
        x0, y0 = self._centred(x, y)
        seed = -2 * self.args.perturbation * y0 * np.exp(-(x0**2 + y0**2))
        return B0 * np.tanh(y0 / self.args.sheet) + seed

    def by(self, x, y):
        x0, y0 = self._centred(x, y)
        return 2 * self.args.perturbation * x0 * np.exp(-(x0**2 + y0**2))

    def temperature(self, x, y):
        b2 = self.bx(x, y) ** 2 + self.by(x, y) ** 2
        T = (self.args.total_pressure - 0.5 * b2) / self.density(x, y) - self.args.te
        assert np.all(T > 0), "ion temperature not positive: raise --total-pressure or lower --te"
        return T

    def vth(self, x, y):
        return np.sqrt(self.temperature(x, y))


def out_dir(args):
    if args.out:
        return Path(args.out)
    stiff = f"_r{args.stiffness:g}" if args.x_faces == "open" else ""
    return WORKTREE / "build" / "runs" / "harris" / f"vin{args.vin:g}_{args.x_faces}{stiff}{args.tag}"


def boundaries(args, sheet):
    lobe_vth = float(np.sqrt(sheet.lobe_temperature - args.te))

    def driven(side):  # side = -1 at y-lower (B_x = -B0, flow up), +1 at y-upper (B_x = +B0, flow down)
        entry = {
            "type": "prescribed-hybrid-face",
            "velocity": [0.0, -side * args.vin, 0.0],
            "B": [side * B0, 0.0, 0.0],
            "populations": {"protons": {"density": args.background, "vth": [lobe_vth] * 3}},
            "fixed_B": False,
            "fixed_E": True,
        }
        if args.ramp > 0:
            entry["ramp_time"] = args.ramp  # key to be confirmed by task T13
        return entry

    def open_face():
        entry = {"type": "open"}
        if args.x_faces == "open":
            entry["stiffness"] = args.stiffness
            if args.stiffness > 0:
                entry["total_pressure"] = args.total_pressure
        if args.layer_nu > 0:
            entry["damping_layer"] = {"thickness": 10, "nu_max": args.layer_nu}
        return entry

    return {"xlower": open_face(), "xupper": open_face(), "ylower": driven(-1), "yupper": driven(+1)}


def timestamps_of(args):
    nbr = int(round(args.final_time / args.dump_dt)) + 1
    return np.round(args.dump_dt * np.arange(nbr), 10)


def setup(args, sheet, out):
    import pyphare.pharein as ph

    sim = ph.Simulation(
        time_step=args.dt,
        final_time=args.final_time,
        cells=tuple(args.cells),
        dl=(args.dx, args.dx),
        interp_order=1,
        refined_particle_nbr=4,
        hyper_resistivity=args.nu,
        resistivity=args.eta,
        domain_boundaries=boundaries(args, sheet),
        diag_options={"format": "phareh5", "options": {"dir": str(out), "mode": "overwrite"}},
    )

    def zero(x, y):
        return 0.0 * x

    ph.MaxwellianFluidModel(
        bx=sheet.bx,
        by=sheet.by,
        bz=zero,
        protons={
            "charge": 1,
            "density": sheet.density,
            "vbulkx": zero,
            "vbulky": zero,
            "vbulkz": zero,
            "vthx": sheet.vth,
            "vthy": sheet.vth,
            "vthz": sheet.vth,
            "nbr_part_per_cell": args.ppc,
            "init": {"seed": args.seed},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=args.te)

    timestamps = timestamps_of(args)
    for quantity in ["E", "B"]:
        ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=timestamps)
    for quantity in ["charge_density", "bulkVelocity"]:
        ph.FluidDiagnostics(quantity=quantity, write_timestamps=timestamps)
    return sim


# --------------------------------------------------------------------------------------------
# analysis
# --------------------------------------------------------------------------------------------


def along_face(values, dl):
    """Integral along a face of values on its nodes (trapezoid)."""
    return dl * (values.sum() - 0.5 * (values[0] + values[-1]))


def one_dump(run, t, args):
    """The numbers of one dump: rate, budgets through the 4 faces, outflow."""
    cells, dl = tuple(args.cells), args.dx
    n = level0_nodes(run.GetNi(t), "value", cells)
    velocity = run.GetVi(t)
    Vx, Vy = level0_nodes(velocity, "x", cells), level0_nodes(velocity, "y", cells)
    Ez = level0_nodes(run.GetE(t, all_primal=False), "Ez", cells)  # primal in x and y: no recentring

    ix, iy = cells[0] // 2, cells[1] // 2
    faces = {
        "xlower": (np.s_[0, :], -Vx), "xupper": (np.s_[-1, :], Vx),
        "ylower": (np.s_[:, 0], -Vy), "yupper": (np.s_[:, -1], Vy),
    }
    numbers = {
        "rate": -Ez[ix - 2 : ix + 3, iy - 2 : iy + 3].mean(),
        "outflow_max": np.abs(Vx[:, iy]).max(),
        "outflow_xlower": -Vx[0, iy - 1 : iy + 2].mean(),
        "outflow_xupper": Vx[-1, iy - 1 : iy + 2].mean(),
        "mass": dl * dl * n[:-1, :-1].sum(),
    }
    for name, (where, outward_velocity) in faces.items():
        numbers[f"mass_out_{name}"] = along_face((n * outward_velocity)[where], dl)
        numbers[f"Ez_{name}"] = Ez[where].mean()
    return numbers


def analyse(args, out):
    path = out / "timeseries.npz"
    if args.analyse_only and path.exists():
        series = dict(np.load(path))
    else:
        from pyphare.pharesee.run import Run

        run, times = Run(str(out)), timestamps_of(args)
        dumps = [one_dump(run, t, args) for t in times]
        series = {key: np.array([dump[key] for dump in dumps]) for key in dumps[0]}
        series["t"] = times
        np.savez(path, **series)

    t = series["t"]
    names = ("xlower", "xupper", "ylower", "yupper")
    net_out = sum(series[f"mass_out_{name}"] for name in names)
    # d(mass)/dt + net outflow = 0 if the faces count what they let through
    mass_rate = np.gradient(series["mass"], t)
    lines = [
        f"[{out.name}]  drive V_in = {args.vin:g} (E_z = {-args.vin * B0:+g}), x faces {args.x_faces}",
        "     t    rate    E_z: xlower  xupper  ylower  yupper | V_x out: xlower  xupper   max  | mass  dM/dt + out",
    ]
    for k in range(0, t.size, max(1, t.size // 20)):
        lines.append(
            f"  {t[k]:6.1f}  {series['rate'][k]:+.3f}       "
            + "  ".join(f"{series[f'Ez_{name}'][k]:+.3f}" for name in names)
            + f" |          {series['outflow_xlower'][k]:+.3f}  {series['outflow_xupper'][k]:+.3f}  "
            f"{series['outflow_max'][k]:.3f} | {series['mass'][k]:8.2f}  {mass_rate[k] + net_out[k]:+.3f}"
        )
    text = "\n".join(lines)
    print("\n" + text)
    (out / "report.txt").write_text(text + "\n")


def main():
    args = parse()
    out = out_dir(args)
    if args.analyse_only:
        analyse(args, out)
        return

    import pyphare.pharein as ph
    from pyphare import cpp
    from pyphare.simulator.simulator import Simulator, startMPI

    ph.NO_GUI()
    startMPI()
    os.makedirs(out, exist_ok=True)
    Simulator(setup(args, Sheet(args), out)).run()
    if cpp.mpi_rank() == 0:
        analyse(args, out)


if __name__ == "__main__":
    main()
