#!/usr/bin/env python3
"""
Open boundary, driven reconnection: one Harris sheet, inflow driven through the y faces, open x faces.

        y ┤  y-upper: prescribed-hybrid-face, E_z fixed (the drive), B floating, lobe plasma drawn
          │  ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓        V_y = -V_in, B_x = +B0
   open   │  ─────────── B_x > 0 ────────────       open
   x-lower│  ←── exhaust ──  X  ── exhaust ──→      x-upper
          │  ─────────── B_x < 0 ────────────
          │  ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑        V_y = +V_in, B_x = -B0
          └────────────────────────────────── x     y-lower: same face type

THE FIRST CASE (defaults), and why
    Units: PHARE's (B0 = 1, n0 = 1, so V_A0 = 1, d_i0 = 1, Omega_ci0 = 1).
    Lobes   n_b = 0.25: lobe V_A,b = B0 / sqrt(n_b) = 2, lobe d_i = 2. Lobe beta 0.2:
            n_b (T_i + T_e) = 0.1, so the total pressure is K = 0.1 + B0^2 / 2 = 0.6, uniform at t = 0.
    Sheet   n = n_b + 1 / cosh^2(y / L), L = 1 (2.5 cells), T_i from K (T_e = 0.1 everywhere, isothermal).
    Drive   V_in = 0.2 = 0.1 V_A,b: E_drive = -V_in B0 = -0.2 on both y faces (sign: E_z = V_y B_x),
            i.e. 0.1 B0 V_A,b, the usual fast-reconnection rate in lobe units. Ramp 10 (T13).
    Box     128 x 64 cells, dx 0.5: L_x = 64 = 32 lobe d_i, L_y = 32; dt 0.003 (whistler at the grid scale:
            k^2 B / n dt ~ 0.8 with B up to 1.5 after pile-up); ppc 50 (lobe cells hold 50 particles of weight
            n_b / 50); hyper-resistivity 0.002, resistivity 0.001 (as PHARE's harris_2d); a 10-cell damping
            layer at each open x face, nu_max 0.05 (stable: nu dt (8 / dx^2)^2 = 0.15 < 2).
    Time    T = 150: the fast wave of the drive reaches the sheet at t ~ 8-10; driven lobe plasma moves
            16 / 0.2 = 80 to cross the half box. About 4e5 particles, 5e4 steps: tens of minutes on 4 ranks.

WHAT WE EXPECT (code units)
    rate      in a steady state curl E = 0 in 2D, so E_z is the same everywhere: E_z at the X point -> E_drive
              = -0.2, and so do E_z along the x faces (lobes: V_y B_x; exhaust: -V_x B_y). The reconnection
              rate normalised to the lobe, E_z / (B0 V_A,b) = 0.1. If the X line cannot reconnect that fast,
              flux piles up upstream (B_up > B0) until it can: watch B_up.
    outflow   ~ V_A,up = B_up / sqrt(n_up) ~ 2 (0.7 to 1 times it in hybrid runs), NOT imposed: it is what the
              open x face lets out. At the face, V_x(exhaust) B_y(exhaust) = 0.2 in a steady state.
    mass      influx through the two y faces = 2 n_b V_in L_x = 6.4 per unit time; the x faces must let as
              much out once steady, and d(mass)/dt + outflux - influx = 0 at every time (the faces count).
    inward particles at the open faces: in the lobes the plasma barely moves along x (u_x ~ 0, v_th,i ~ 0.55):
              half the particles there come IN through the open face; in the exhaust core u_x > v_th, almost none.

DIAGNOSTICS (report.txt and timeseries.npz)
    rate           E_z at the X point (where B_y changes sign on the mid-plane, near the centre), / E_drive
    E_z on faces   mean and spread of E_z along each face (y faces: the drive; x faces: flux leaving)
    flux budgets   d/dt of the B_y and B_x fluxes of the box from the dumps, against the face integrals of E_z
                   (dPhi_y/dt = int E_z(x-upper) - E_z(x-lower) dy; dPhi_x/dt = -int E_z(y-upper) - E_z(y-lower) dx)
    mass budget    flux through each face, and d(mass)/dt + net outflux
    outflow        V_x on the mid-plane: largest value, value at each x face; V_A,up measured 2 d_i above the X point
    stuck structure n, B_y and V_x on the mid-plane at the face node and 10 cells inside: their difference over time
                   (a plasmoid or a jump stuck at the face shows as a growing difference); 2 dx amplitude near the face
    inward flux    at the x-upper face, along y: the Maxwellian estimate of the inward particle flux from n, u_x and P_xx,
                   over the outward flux n u_x (large in the lobes, ~0 in the exhaust core)

Needs T13 (ramp_time on the prescribed face) for --ramp > 0; --ramp 0 runs without it (E_z steps at t = 0).

Usage:
    mpirun -n 4 python3 harris_open.py                        # the first case
    mpirun -n 4 python3 harris_open.py --stiffness 0          # the neutral open face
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
PEAK_DENSITY = 1.0  # sheet density above the lobes


def parse():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--vin", type=float, default=0.2, help="driven inflow speed (code units)")
    parser.add_argument("--ramp", type=float, default=10.0, help="ramp time of the drive (T13); 0 = a step")
    parser.add_argument("--stiffness", type=float, default=0.5)
    parser.add_argument("--layer-nu", type=float, default=0.05, help="nu_max of 10-cell damping layers at the x faces")
    parser.add_argument("--background", type=float, default=0.25, help="lobe density n_b")
    parser.add_argument("--lobe-beta", type=float, default=0.2)
    parser.add_argument("--sheet", type=float, default=1.0, help="half thickness L of the sheet")
    parser.add_argument("--perturbation", type=float, default=0.1)
    parser.add_argument("--te", type=float, default=0.1)
    parser.add_argument("--cells", type=int, nargs=2, default=(128, 64))
    parser.add_argument("--dx", type=float, default=0.5)
    parser.add_argument("--dt", type=float, default=0.003)
    parser.add_argument("--nu", type=float, default=0.002, help="hyper-resistivity")
    parser.add_argument("--eta", type=float, default=0.001, help="resistivity")
    parser.add_argument("--ppc", type=int, default=50)
    parser.add_argument("--seed", type=int, default=12334)
    parser.add_argument("--final-time", type=float, default=150.0)
    parser.add_argument("--dump-dt", type=float, default=1.0)
    parser.add_argument("--analyse-only", action="store_true")
    parser.add_argument("--no-movie", action="store_true", help="skip harris.mp4")
    parser.add_argument("--out", default=None)
    parser.add_argument("--tag", default="")
    return parser.parse_args()


class Sheet:
    """One Harris sheet in the middle of the box, in total-pressure balance with lobes of beta lobe_beta."""

    def __init__(self, args):
        self.args = args
        self.length = np.array(args.cells) * args.dx
        self.total_pressure = 0.5 * B0**2 * (1.0 + args.lobe_beta)  # K = n_b T + B0^2 / 2
        lobe_thermal = self.total_pressure - 0.5 * B0**2
        self.lobe_ion_temperature = lobe_thermal / args.background - args.te
        if self.lobe_ion_temperature <= 0:
            raise ValueError("the lobe ion temperature is not positive: lower --te or raise --lobe-beta")
        self.drive = -args.vin * B0  # E_z on both y faces
        self.lobe_alfven = B0 / np.sqrt(args.background)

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

    def ion_temperature(self, x, y):
        b2 = self.bx(x, y) ** 2 + self.by(x, y) ** 2
        T = (self.total_pressure - 0.5 * b2) / self.density(x, y) - self.args.te
        assert np.all(T > 0), "ion temperature not positive"
        return T

    def vth(self, x, y):
        return np.sqrt(self.ion_temperature(x, y))


def out_dir(args):
    if args.out:
        return Path(args.out)
    name = f"vin{args.vin:g}_r{args.stiffness:g}_nb{args.background:g}_c{args.cells[0]}x{args.cells[1]}{args.tag}"
    return WORKTREE / "build" / "runs" / "harris" / name


def boundaries(args, sheet):
    lobe_vth = float(np.sqrt(sheet.lobe_ion_temperature))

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
            entry["ramp_time"] = args.ramp  # T13
        return entry

    def open_face():
        entry = {"type": "open", "stiffness": args.stiffness}
        if args.stiffness > 0:
            # the C++ takes B_n^2 / 2 off: lobes (B normal) hold n T, the sheet centre holds K
            entry["total_pressure"] = sheet.total_pressure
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
    # what pharesee's GetPressure reads (momentum tensor, flux and density of the population)
    for quantity in ["momentum_tensor", "flux", "density"]:
        ph.FluidDiagnostics(quantity=quantity, write_timestamps=timestamps, population_name="protons")
    return sim


# --------------------------------------------------------------------------------------------
# analysis
# --------------------------------------------------------------------------------------------


def along(values, dl):
    """Integral of node values along a line (trapezoid)."""
    return dl * (values.sum() - 0.5 * (values[0] + values[-1]))


def x_point(By_mid, centre, half_window):
    """Index on the mid-plane where B_y goes from negative to positive closest to the centre (B_y = d psi / dx
    changes sign there); the centre if none."""
    lo, hi = centre - half_window, centre + half_window
    crossings = [i for i in range(lo, hi) if By_mid[i] <= 0.0 < By_mid[i + 1]]
    return min(crossings, key=lambda i: abs(i - centre)) if crossings else centre


def inward_over_outward(n, u, P_xx):
    """For a drifting Maxwellian (density n, outward velocity u, P_xx = n T_xx): inward particle flux over the net
    outward flux n u. Inward flux = n [vt / sqrt(2 pi) exp(-u^2 / 2 vt^2) - u Phi(-u / vt)], vt^2 = P_xx / n."""
    from scipy.special import ndtr

    vt = np.sqrt(np.maximum(P_xx / np.maximum(n, 1e-12), 1e-12))
    inward = n * (vt / np.sqrt(2 * np.pi) * np.exp(-0.5 * (u / vt) ** 2) - u * ndtr(-u / vt))
    return inward / np.where(np.abs(n * u) > 1e-12, np.abs(n * u), np.nan)


def one_dump(run, t, args, sheet, maps=None):
    """The numbers of one dump; if `maps` is a dict of lists, the 2D maps of the movie are appended to it."""
    cells, dl = tuple(args.cells), args.dx
    nx, ny = cells
    n = level0_nodes(run.GetNi(t), "value", cells)
    velocity = run.GetVi(t)
    Vx, Vy = level0_nodes(velocity, "x", cells), level0_nodes(velocity, "y", cells)
    Ez = level0_nodes(run.GetE(t, all_primal=False), "Ez", cells)  # primal in x and y: no recentring
    B = run.GetB(t)  # recentred on the nodes: fine inside, the face values average a ghost
    Bx, By = level0_nodes(B, "x", cells), level0_nodes(B, "y", cells)

    iy = ny // 2
    ix = x_point(By[:, iy], nx // 2, nx // 4)
    up = min(ny, iy + int(round(2 * np.sqrt(1 / args.background) / dl)))  # 2 lobe d_i above the sheet
    outward = {"xlower": (np.s_[0, :], -Vx), "xupper": (np.s_[-1, :], Vx),
               "ylower": (np.s_[:, 0], -Vy), "yupper": (np.s_[:, -1], Vy)}
    numbers = {
        "x_point": ix * dl,
        "Ez_X": Ez[ix - 1 : ix + 2, iy - 1 : iy + 2].mean(),
        "B_up": Bx[ix, up],
        "VA_up": abs(Bx[ix, up]) / np.sqrt(max(n[ix, up], 1e-12)),
        "outflow_max": np.abs(Vx[:, iy]).max(),
        "outflow_xlower": -Vx[0, iy - 1 : iy + 2].mean(),
        "outflow_xupper": Vx[-1, iy - 1 : iy + 2].mean(),
        "mass": dl * dl * (n[:-1, :-1].sum()),
        "Phi_x": dl * dl * Bx[:-1, :-1].sum(),
        "Phi_y": dl * dl * By[:-1, :-1].sum(),
    }
    for name, (where, outward_velocity) in outward.items():
        numbers[f"mass_out_{name}"] = along((n * outward_velocity)[where], dl)
        numbers[f"Ez_mean_{name}"] = Ez[where].mean()
        numbers[f"Ez_spread_{name}"] = Ez[where].std()
    if maps is not None:
        from movies import flux_function

        maps["Jz"].append(np.gradient(By, dl, axis=0) - np.gradient(Bx, dl, axis=1))
        maps["n"].append(n)
        maps["Vx"].append(Vx)
        maps["Ez"].append(Ez)
        maps["A"].append(flux_function(Bx, By, dl, dl))
    numbers["Ez_int_xlower"], numbers["Ez_int_xupper"] = along(Ez[0, :], dl), along(Ez[-1, :], dl)
    numbers["Ez_int_ylower"], numbers["Ez_int_yupper"] = along(Ez[:, 0], dl), along(Ez[:, -1], dl)
    inside = 10
    for name, field in (("n", n), ("By", By), ("Vx", Vx)):
        numbers[f"stuck_{name}_xupper"] = field[-1, iy - 1 : iy + 2].mean() - field[-1 - inside, iy - 1 : iy + 2].mean()
        numbers[f"stuck_{name}_xlower"] = field[0, iy - 1 : iy + 2].mean() - field[inside, iy - 1 : iy + 2].mean()
    return numbers


def face_profiles(run, t, args):
    """Profiles along the x-upper face at time t: n, u_x, E_z, and inward / outward particle flux."""
    cells = tuple(args.cells)
    n = level0_nodes(run.GetNi(t), "value", cells)[-1, :]
    ux = level0_nodes(run.GetVi(t), "x", cells)[-1, :]
    Ez = level0_nodes(run.GetE(t, all_primal=False), "Ez", cells)[-1, :]
    pressure = run.GetPressure(t, "protons")
    Pxx = level0_nodes(pressure, "Pxx", cells)[-1, :]  # "protons_Pxx" (pharesee/run/utils.py:494)
    return n, ux, Ez, inward_over_outward(n, ux, Pxx)


def analyse(args, sheet, out):
    path = out / "timeseries.npz"
    if args.analyse_only and path.exists():
        series = dict(np.load(path))
        run = None
    else:
        from pyphare.pharesee.run import Run

        run, times = Run(str(out)), timestamps_of(args)
        maps = {name: [] for name in ("Jz", "n", "Vx", "Ez", "A")}
        dumps = [one_dump(run, t, args, sheet, maps) for t in times]
        series = {key: np.array([dump[key] for dump in dumps]) for key in dumps[0]}
        series["t"] = times
        np.savez(path, **series)
        np.savez(out / "maps.npz", t=times, **{name: np.array(value, dtype=np.float32) for name, value in maps.items()})

    t = series["t"]
    faces = ("xlower", "xupper", "ylower", "yupper")
    net_out = sum(series[f"mass_out_{name}"] for name in faces)
    mass_budget = np.gradient(series["mass"], t) + net_out
    # Faraday: dPhi_y/dt = int E_z(x-upper) - E_z(x-lower) dy ; dPhi_x/dt = -(int E_z(y-upper) - E_z(y-lower) dx)
    flux_y_budget = np.gradient(series["Phi_y"], t) - (series["Ez_int_xupper"] - series["Ez_int_xlower"])
    flux_x_budget = np.gradient(series["Phi_x"], t) + (series["Ez_int_yupper"] - series["Ez_int_ylower"])

    lines = [
        f"[{out.name}]  V_in {args.vin:g} = {args.vin / sheet.lobe_alfven:.2f} V_A,b; E_drive {sheet.drive:+g} "
        f"= {sheet.drive / sheet.lobe_alfven:+.2f} B0 V_A,b; open x faces, stiffness {args.stiffness:g}; ramp {args.ramp:g}",
        f"influx expected once ramped: {2 * args.background * args.vin * sheet.length[0]:.2f} per unit time",
        "",
        "     t | E_z(X)/E_drv  x_X  B_up  V_A,up | E_z mean on faces: x-lo  x-up  y-lo  y-up | V_x out: x-lo  x-up  max"
        " | mass  budget | flux budgets: Phi_y  Phi_x | stuck x-up: n  B_y  V_x",
    ]
    for k in range(0, t.size, max(1, t.size // 25)):
        lines.append(
            f"{t[k]:6.1f} | {series['Ez_X'][k] / sheet.drive:+6.2f}  {series['x_point'][k]:5.1f}  {series['B_up'][k]:+.2f}  "
            f"{series['VA_up'][k]:.2f} |           "
            + "  ".join(f"{series[f'Ez_mean_{name}'][k]:+.3f}" for name in faces)
            + f" |          {series['outflow_xlower'][k]:+.2f}  {series['outflow_xupper'][k]:+.2f}  {series['outflow_max'][k]:.2f}"
            f" | {series['mass'][k]:7.1f}  {mass_budget[k]:+.2f} |             {flux_y_budget[k]:+.3f}  {flux_x_budget[k]:+.3f}"
            f" |             {series['stuck_n_xupper'][k]:+.3f}  {series['stuck_By_xupper'][k]:+.3f}  {series['stuck_Vx_xupper'][k]:+.3f}"
        )
    if run is not None:
        n, ux, Ez, ratio = face_profiles(run, t[-1], args)
        lines += ["", f"x-upper face at t = {t[-1]:g}, along y (every 4th node): n, u_x, E_z, inward/outward particle flux"]
        for j in range(0, n.size, 4):
            lines.append(f"   y {j * args.dx:5.1f}   n {n[j]:.3f}   u_x {ux[j]:+.3f}   E_z {Ez[j]:+.3f}   in/out {ratio[j]:.2f}")
    text = "\n".join(lines)
    print("\n" + text)
    (out / "report.txt").write_text(text + "\n")
    if not args.no_movie and (out / "maps.npz").exists():
        movie(args, sheet, out, series)


def movie(args, sheet, out, series):
    """harris.mp4: J_z with field lines, n, V_x, E_z (faces: orange = open, blue = driven), and the rate."""
    from movies import assemble, map_frame, render_frames

    maps = dict(np.load(out / "maps.npz"))
    t = maps["t"]
    extent = (0.0, args.cells[0] * args.dx, 0.0, args.cells[1] * args.dx)
    faces = {"xlower": "open", "xupper": "open", "ylower": "driven", "yupper": "driven"}
    rate = series["Ez_X"] / sheet.drive

    def draw(fig, k):
        def rate_plot(ax):
            ax.plot(t, rate, color="0.7", lw=1)
            ax.plot(t[: k + 1], rate[: k + 1], color="tab:red", lw=1.5, label="E_z(X) / E_drive")
            for name, colour in (("xlower", "tab:orange"), ("xupper", "tab:orange")):
                ax.plot(t[: k + 1], series[f"Ez_mean_{name}"][: k + 1] / sheet.drive, color=colour, lw=0.8)
            ax.axhline(1.0, color="k", ls=":", lw=0.8)
            ax.set_xlabel("t")
            ax.set_ylabel("/ E_drive")
            ax.set_ylim(-0.2, 1.6)
            ax.set_title("rate at the X point (red) and mean E_z on the open faces (orange)", fontsize=9)

        map_frame(fig, {"J_z (lines: field lines)": maps["Jz"][k], "n": maps["n"][k], "V_x": maps["Vx"][k],
                        "E_z": maps["Ez"][k]}, extent, faces,
                  f"{out.name}   t = {t[k]:.1f}   (orange: open faces, blue: driven faces)",
                  contours=maps["A"][k], side_plot=rate_plot)

    frames = render_frames(out / "frames", t.size, draw, figsize=(13, 10))
    assemble(frames, out / "harris.mp4")


def main():
    args = parse()
    sheet = Sheet(args)
    out = out_dir(args)
    if args.analyse_only:
        analyse(args, sheet, out)
        return

    import pyphare.pharein as ph
    from pyphare import cpp
    from pyphare.simulator.simulator import Simulator, startMPI

    ph.NO_GUI()
    startMPI()
    os.makedirs(out, exist_ok=True)
    Simulator(setup(args, sheet, out)).run()
    if cpp.mpi_rank() == 0:
        analyse(args, sheet, out)


if __name__ == "__main__":
    main()
