#!/usr/bin/env python3
"""
Open boundary: what a wind carries must leave through the open face.

A uniform wind (V, u_y) enters at x-lower (inflow face, a uniform plasma: the only inflow there is) and
leaves through the open x-upper face. At t = 0 the box holds something else beyond x0 (--start); the wind
sweeps it out through the open face. Two things are known without any other run:

    the end state    once everything has left, the box holds the uniform wind
    the reference    the same run in a longer box (--cells 3x --window: its first cells). There the
                     structure crosses a virtual wall, with real plasma beyond it.

        y ┤ periodic
 x-lower  │ ─► wind (V, u_y) ─►   │ x0: something else  ─►        x-upper = open, the face under test
 inflow   └───────────────────────┴──────────────────────────── x

--case shock   the plasma beyond x0 is at rest. A wind faster than the fast wave runs into it: a forward
               shock into the plasma at rest, a reverse shock into the wind, the contact between them.
               In the frame of the contact (speed V / 2) each shock moves at (V / 2) / (r - 1), r its
               compression: the reverse shock is carried to the right if r > 2. With V = 4 c_f, r ~ 3.3:
               forward shock 3.4, contact 2.35, reverse shock 1.3. The open face sees, in turn, plasma at
               rest, shocked plasma leaving slower than the fast wave (the hard regime), then the wind.
               B along the face (--bz or --by): perpendicular shocks. Thin box, 10 cells along y.
--case shear   u_y is reversed beyond x0: a shear layer (normal x, flow along the periodic y) carried by
               the wind. Kelvin-Helmholtz grows on it (seeded: V_x = seed |u_y| sin(2 pi m y / L_y) on the
               layer), the vortices are carried to the open face and leave. V > |u_y|: the plasma never
               flows back in through the open face. tanh half-width a = 1 (2 cells): fastest mode
               k a ~ 0.44, wavelength ~ 14: m = 2 in L_y = 32. Growth ~ 0.19 |u_y| / a.
               (A mixing layer fed by the inflow face needs an inflow that varies along the face: not there.)

Open face: its reference read inside the box (the default); --reference-inside 0 gives the two settings of
before: the remembered reference (stiffness 0.5 and the default wave memory), or with --stiffness 0
--wave-memory 0 the plain copy.

Output, in <out>/ (default <worktree>/build/runs/swept_out/<name>):
    profiles.npz   mean over y of n, V, B, E along x at every dump, each field at its own nodes
    maps.npz       n, V_x, V_y, B_z of level 0 at their own nodes, [time, x node, y node] (float32)
    report.txt     the end state against the wind; with --compare, the difference with the reference
    compare.png    (x, t) pictures: this run, the reference, their difference
    face.png       histories 5 cells inside the open face, this run and the reference
    swept_out.mp4  the run above the reference
With --window every file holds the first --window cells only: a reference run is read like a short one.

Usage:
    mpirun --bind-to none -n 4 python3 swept_out.py --case shock --cells 600 10 --window 200 --tag _ref
    mpirun --bind-to none -n 4 python3 swept_out.py --case shock --compare <reference dir>
    mpirun --bind-to none -n 12 python3 swept_out.py --case shear --cells 480 64 --window 240 --tag _ref
    mpirun --bind-to none -n 12 python3 swept_out.py --case shear --compare <reference dir>
    python3 swept_out.py --case shock --analyse-only --compare <reference dir>
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from open_common import (  # noqa: E402
    PRIMAL_X,
    add_wave_memory_argument,
    collect_profiles,
    face_wave_speed,
    fast_speed,
    level0_map,
    structure_along_face,
    wave_memory_of,
    reference_options,
    reference_suffix,
    stiffness_of,
    wave_memory_suffix,
)

WORKTREE = Path(__file__).resolve().parents[3]
DENSITY = 1.0
CASES = {
    "shock": {"velocity": 4.7, "uy": 0.0, "cells": (200, 10), "start": 50, "final_time": 90.0, "ppc": 200},
    "shear": {"velocity": 1.0, "uy": 0.5, "cells": (240, 64), "start": 60, "final_time": 140.0, "ppc": 100},
}
MAPS = {"n": ("n", "value"), "Vx": ("V", "x"), "Vy": ("V", "y"), "Bz": ("B", "Bz")}  # name: (hierarchy, key)
MAP_IS_PRIMAL_X = {"n": True, "Vx": True, "Vy": True, "Bz": False}
SKIPPED_AT_INFLOW = 10  # nodes next to the inflow face left out of every number
PROBE_CELLS = 5  # the histories of face.png are read this far inside the open face
SPANS = 6  # the report cuts the run in this many equal spans


def parse(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--case", required=True, choices=tuple(CASES))
    parser.add_argument("--velocity", type=float, default=None, help="wind speed along x (default: the case's)")
    parser.add_argument("--uy", type=float, default=None, help="wind speed along the face (default: the case's)")
    parser.add_argument("--bx", type=float, default=0.0)
    parser.add_argument("--by", type=float, default=0.0)
    parser.add_argument("--bz", type=float, default=1.0)
    parser.add_argument("--vth", type=float, default=0.3)
    parser.add_argument("--te", type=float, default=0.1)
    parser.add_argument("--cells", type=int, nargs=2, default=None, metavar=("NX", "NY"))
    parser.add_argument("--window", type=int, default=None, metavar="CELLS",
                        help="keep the first CELLS cells along x only: a longer box read as the reference")
    parser.add_argument("--start", type=int, default=None, help="cell x0 beyond which the box holds the other state")
    parser.add_argument("--width", type=float, default=2.0, help="tanh half-width of the transition at x0, in cells")
    parser.add_argument("--seed-amplitude", type=float, default=0.1, help="shear: V_x seed, in units of |u_y|")
    parser.add_argument("--mode", type=int, default=2, help="shear: wavelengths of the seed along y")
    parser.add_argument("--stiffness", type=float, default=None,
                        help="r of the open face (default: 0, or 0.5 with --reference-inside 0)")
    add_wave_memory_argument(parser)
    parser.add_argument("--seed", type=int, default=12334)
    parser.add_argument("--ppc", type=int, default=None)
    parser.add_argument("--dx", type=float, default=0.5)
    parser.add_argument("--dt", type=float, default=0.005)
    parser.add_argument("--nu", type=float, default=0.01, help="hyper-resistivity")
    parser.add_argument("--final-time", type=float, default=None)
    parser.add_argument("--dump-dt", type=float, default=1.0)
    parser.add_argument("--late-span", type=float, default=15.0, help="the end state is the mean over the last span")
    parser.add_argument("--compare", default=None, help="directory of the reference run (longer box, --window)")
    parser.add_argument("--analyse-only", action="store_true")
    parser.add_argument("--no-movie", action="store_true")
    parser.add_argument("--out", default=None)
    parser.add_argument("--tag", default="")
    args = parser.parse_args(argv)
    for key, value in CASES[args.case].items():
        if getattr(args, key) is None:
            setattr(args, key, value)
    args.cells = tuple(args.cells)
    # the memory of the face is that of the short box, also in the longer reference: the run name carries it
    kept_length = (args.window or args.cells[0]) * args.dx
    args.stiffness = stiffness_of(args)
    args.wave_memory = wave_memory_of(args, kept_length, face_wave_speed(DENSITY, args.vth, args.te, field_of(args)))
    return args


def field_of(args):
    return np.array([args.bx, args.by, args.bz])


class Wind:
    """The uniform wind: what enters, and what the box must hold at the end."""

    def __init__(self, args):
        self.V = np.array([args.velocity, args.uy, 0.0])
        self.B = field_of(args)
        self.fast = fast_speed(DENSITY, args.vth, args.te, self.B)
        self.total_pressure = DENSITY * (args.vth**2 + args.te) + 0.5 * float(self.B @ self.B)
        self.nominal = {"n": DENSITY, "Vx": self.V[0], "Vy": self.V[1], "Bz": self.B[2]}


def kept_cells(args):
    """Cells along x and y the analysis keeps: the whole box, or its first --window cells along x."""
    return (args.window or args.cells[0], args.cells[1])


def run_name(args):
    fields = "".join(f"_{c}{getattr(args, c):g}" for c in ("bx", "by", "bz") if getattr(args, c) != 0.0)
    flow = f"_V{args.velocity:g}" + (f"_uy{args.uy:g}" if args.uy != 0.0 else "")
    face = f"_r{args.stiffness:g}{wave_memory_suffix(args.wave_memory)}{reference_suffix(args)}"
    return f"{args.case}{flow}{fields}_c{args.cells[0]}x{args.cells[1]}{face}{args.tag}"


def out_dir(args):
    return Path(args.out) if args.out else WORKTREE / "build" / "runs" / "swept_out" / run_name(args)


def timestamps_of(args):
    nbr = int(round(args.final_time / args.dump_dt)) + 1
    return np.round(args.dump_dt * np.arange(nbr), 10)


# --------------------------------------------------------------------------------------------
# the run
# --------------------------------------------------------------------------------------------


def initial_velocity(args, wind):
    """(V_x, V_y) at t = 0 as functions of (x, y): the wind up to x0, the other state beyond."""
    x0, width = args.start * args.dx, args.width * args.dx
    length_y = args.cells[1] * args.dx

    def beyond(x):  # 0 in the wind, 1 beyond x0
        return 0.5 * (1.0 + np.tanh((x - x0) / width))

    if args.case == "shock":  # at rest beyond x0
        return (lambda x, y: wind.V[0] * (1.0 - beyond(x)),
                lambda x, y: wind.V[1] * (1.0 - beyond(x)))

    seed = args.seed_amplitude * abs(wind.V[1])

    def seeded_vx(x, y):
        on_the_layer = np.exp(-(((x - x0) / (2.0 * width)) ** 2))
        return wind.V[0] + seed * np.sin(2.0 * np.pi * args.mode * y / length_y) * on_the_layer

    return seeded_vx, lambda x, y: wind.V[1] * (1.0 - 2.0 * beyond(x))  # u_y reversed beyond x0


def boundaries(args, wind):
    inflow = {
        "type": "super-magnetofast-hybrid-inflow",
        "velocity": [float(v) for v in wind.V],
        "B": [float(b) for b in wind.B],
        "populations": {"protons": {"density": DENSITY, "vth": [args.vth] * 3}},
    }
    open_face = {"type": "open", "stiffness": args.stiffness}
    if args.stiffness > 0:
        open_face["total_pressure"] = wind.total_pressure
    if args.wave_memory > 0:
        open_face["wave_memory"] = float(args.wave_memory)
    open_face.update(reference_options(args))
    return {"xlower": inflow, "xupper": open_face}


def setup(args, wind, out):
    import pyphare.pharein as ph

    sim = ph.Simulation(
        smallest_patch_size=10,
        largest_patch_size=(40, min(args.cells[1], 32)),
        time_step=args.dt,
        final_time=args.final_time,
        cells=args.cells,
        dl=(args.dx, args.dx),
        interp_order=1,
        refined_particle_nbr=4,  # the only 2D permutation built
        hyper_resistivity=args.nu,
        domain_boundaries=boundaries(args, wind),
        diag_options={"format": "phareh5", "options": {"dir": str(out), "mode": "overwrite"}},
    )

    def const(value):
        return lambda x, y: value + 0.0 * x

    vx, vy = initial_velocity(args, wind)
    ph.MaxwellianFluidModel(
        bx=const(wind.B[0]),
        by=const(wind.B[1]),
        bz=const(wind.B[2]),
        protons={
            "charge": 1,
            "density": const(DENSITY),
            "vbulkx": vx,
            "vbulky": vy,
            "vbulkz": const(0.0),
            "vthx": const(args.vth),
            "vthy": const(args.vth),
            "vthz": const(args.vth),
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
# reading the dumps
# --------------------------------------------------------------------------------------------


def read_profiles(args, out):
    """profiles.npz: the y means along x of the kept cells, [time, node]."""
    path = out / "profiles.npz"
    if args.analyse_only and path.exists():
        return dict(np.load(path))
    from pyphare.pharesee.run import Run

    times = timestamps_of(args)
    whole = collect_profiles(Run(str(out)), times, args.cells[0])
    kept = kept_cells(args)[0]
    data = {name: series[:, : kept + (1 if name in PRIMAL_X else 0)]
            for name, series in whole.items() if not name.endswith("_ghost")}
    data.update(t=times, dx=args.dx)
    np.savez(path, **data)
    return data


def read_maps(args, out):
    """maps.npz: n, V_x, V_y, B_z of the kept cells at their own nodes, [time, x node, y node]. Along y
    the cells_y distinct nodes (the periodic image of a primal node is left out)."""
    path = out / "maps.npz"
    if args.analyse_only and path.exists():
        return dict(np.load(path))
    from pyphare.pharesee.run import Run

    run = Run(str(out))
    times = timestamps_of(args)
    kept_x, cells_y = kept_cells(args)
    maps = {name: [] for name in MAPS}
    for t in times:
        hierarchies = {"n": run.GetNi(t), "V": run.GetVi(t), "B": run.GetB(t, all_primal=False)}
        for name, (source, key) in MAPS.items():
            nodes_x = kept_x + (1 if MAP_IS_PRIMAL_X[name] else 0)
            whole = level0_map(hierarchies[source], key, args.cells)
            maps[name].append(whole[:nodes_x, :cells_y].astype(np.float32))
    content = {name: np.array(series) for name, series in maps.items()}
    content.update(t=times, dx=args.dx)
    np.savez(path, **content)
    return content


def series_of(profiles, maps):
    """What the report and the figures follow, [time, x node]: the y means and, from the maps, the rms
    over y of the two in-plane velocities (the vortices of the shear case; noise in the shock case)."""
    series = {name: profiles[name] for name in ("n", "Vx", "Vy", "Bz")}
    series["rms_y Vx"] = structure_along_face(maps["Vx"])
    series["rms_y Vy"] = structure_along_face(maps["Vy"])
    return series


# --------------------------------------------------------------------------------------------
# the report
# --------------------------------------------------------------------------------------------


def nominal_of(name, wind):
    return wind.nominal.get(name, 0.0)  # the rms over y of a uniform wind is 0 (noise apart)


def away_from_inflow(values):
    return values[..., SKIPPED_AT_INFLOW:]


def report_end_state(say, series, t, wind, args):
    """The mean over the last span against the wind: the worst node and the mean over the box."""
    late = t >= t[-1] - args.late_span
    say(f"End state (mean over t >= {t[-1] - args.late_span:g}), against the wind. "
        f"{SKIPPED_AT_INFLOW} nodes left out at the inflow face.")
    say(f"  {'':10s} {'wind':>8s} {'box mean':>10s} {'worst node':>11s} {'at x':>7s} {'last 3 nodes (face last)':>28s}")
    for name, values in series.items():
        late_mean = away_from_inflow(values[late].mean(axis=0))
        nominal = nominal_of(name, wind)
        worst = int(np.argmax(np.abs(late_mean - nominal)))
        x_worst = (worst + SKIPPED_AT_INFLOW) * args.dx
        last = "  ".join(f"{v:8.4f}" for v in late_mean[-3:])
        say(f"  {name:10s} {nominal:8.4f} {late_mean.mean():10.4f} {late_mean[worst]:11.4f} {x_worst:7.1f}   {last}")


def spans_of(t):
    edges = np.linspace(t[0], t[-1], SPANS + 1)
    return [(lo, hi, (t >= lo) & (t <= hi)) for lo, hi in zip(edges[:-1], edges[1:])]


def report_difference(say, series, reference, t, wind):
    """This run minus the reference, per span of the run: the rms along x of the difference, in units of
    the largest departure of the reference from the wind (the size of what crosses the wall)."""
    say("Difference with the reference (rms along x of this run minus the reference), per span of the run,")
    say("in % of the size of what the reference carries (its largest departure from the wind, any x, any t).")
    header = "".join(f"{f't {lo:.0f}-{hi:.0f}':>11s}" for lo, hi, _ in spans_of(t))
    say(f"  {'':10s} {'size':>8s}{header} {'worst':>8s} {'at t':>6s}")
    for name, values in series.items():
        ours, theirs = away_from_inflow(values), away_from_inflow(reference[name])
        size = float(np.max(np.abs(theirs - nominal_of(name, wind))))
        difference = np.sqrt(np.mean((ours - theirs) ** 2, axis=1)) / size * 100.0
        per_span = "".join(f"{difference[mask].mean():11.2f}" for _, _, mask in spans_of(t))
        worst = int(np.argmax(difference))
        say(f"  {name:10s} {size:8.4f}{per_span} {difference[worst]:8.2f} {t[worst]:6.1f}")


def passage_times(values, nominal, t):
    """When a history first leaves its initial value by half of its largest excursion, and when it last
    is further than that from the wind value: the arrival of the first front and the exit of the last."""
    excursion = np.abs(values - values[0])
    if excursion.max() == 0.0:
        return np.nan, np.nan
    arrived = t[np.argmax(excursion > 0.5 * excursion.max())]
    from_wind = np.abs(values - nominal)
    still_there = np.nonzero(from_wind > 0.5 * from_wind.max())[0]
    return arrived, (t[still_there[-1]] if still_there.size else np.nan)


def report_passage(say, series, reference, t, wind):
    say(f"Passage {PROBE_CELLS} cells inside the open face: first front in, last front out "
        "(half of the largest excursion).")
    say(f"  {'':10s} {'this run':>16s} {'reference':>16s}")
    for name in ("n", "Vx", "Vy"):
        ours = passage_times(series[name][:, -1 - PROBE_CELLS], nominal_of(name, wind), t)
        theirs = passage_times(reference[name][:, -1 - PROBE_CELLS], nominal_of(name, wind), t)
        say(f"  {name:10s} {ours[0]:7.1f} {ours[1]:8.1f} {theirs[0]:7.1f} {theirs[1]:8.1f}")


# --------------------------------------------------------------------------------------------
# figures
# --------------------------------------------------------------------------------------------


def _pyplot():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    return plt


def compare_figure(out, series, reference, t, args, wind):
    """compare.png: one row per quantity, (x, t) pictures of this run, the reference and the difference."""
    plt = _pyplot()
    fig, axes = plt.subplots(len(series), 3, figsize=(15, 2.6 * len(series)), sharex=True, sharey=True,
                             constrained_layout=True)
    length = kept_cells(args)[0] * args.dx
    extent = (0.0, length, t[0], t[-1])
    for row, (name, values) in zip(axes, series.items()):
        nominal = nominal_of(name, wind)
        size = float(np.max(np.abs(reference[name] - nominal))) or 1.0
        pictures = (values - nominal, reference[name] - nominal, values - reference[name])
        titles = (f"{name}: this run - wind", "reference - wind", "this run - reference")
        for ax, picture, title in zip(row, pictures, titles):
            image = ax.imshow(picture, origin="lower", aspect="auto", extent=extent, cmap="RdBu_r",
                              vmin=-size, vmax=size)
            ax.set_title(title, fontsize=10)
        fig.colorbar(image, ax=row, fraction=0.02, pad=0.01)
        row[0].set_ylabel("t")
    for ax in axes[-1]:
        ax.set_xlabel("x  (inflow at 0, open face at the right edge)")
    fig.suptitle(out.name)
    fig.savefig(out / "compare.png", dpi=110)
    plt.close(fig)


def face_figure(out, series, reference, t, wind):
    """face.png: the histories PROBE_CELLS inside the open face."""
    plt = _pyplot()
    fig, axes = plt.subplots(2, 3, figsize=(15, 7), sharex=True, constrained_layout=True)
    for ax, (name, values) in zip(axes.flat, series.items()):
        ax.plot(t, values[:, -1 - PROBE_CELLS], color="tab:orange", label="open face")
        if reference is not None:
            ax.plot(t, reference[name][:, -1 - PROBE_CELLS], color="k", lw=1, label="reference (virtual wall)")
        ax.axhline(nominal_of(name, wind), color="grey", ls=":", lw=1)
        ax.set_title(f"{name}, {PROBE_CELLS} cells inside the face")
    axes[0, 0].legend()
    for ax in axes[-1]:
        ax.set_xlabel("t")
    fig.suptitle(out.name)
    fig.savefig(out / "face.png", dpi=110)
    plt.close(fig)


def movie(out, args, wind, profiles, maps, reference_profiles, reference_maps):
    """swept_out.mp4: a map of this run above the same map of the reference, and the y means of both."""
    from movies import assemble, render_frames

    shown = "n" if args.case == "shock" else "Vy"
    t, dx = maps["t"], args.dx
    kept_x, cells_y = kept_cells(args)
    extent = (0.0, kept_x * dx, 0.0, cells_y * dx)
    nominal = nominal_of(shown, wind)
    runs = [("open face", maps[shown])] + ([("reference: the same place in a longer box", reference_maps[shown])]
                                           if reference_maps is not None else [])
    scale = max(float(np.nanmax(np.abs(m - nominal))) for _, m in runs)
    lines = ("n", "Vx", "Vy")
    limits = {name: (min(profiles[name].min(), nominal_of(name, wind)) - 0.1,
                     max(profiles[name].max(), nominal_of(name, wind)) + 0.1) for name in lines}

    def draw(fig, k):
        grid = fig.add_gridspec(len(lines), 2, width_ratios=(1.4, 1.0))
        for row, (label, run_maps) in enumerate(runs):
            ax = fig.add_subplot(grid[row, 0])
            ax.imshow(run_maps[k].T, origin="lower", aspect="auto", extent=extent, cmap="RdBu_r",
                      vmin=nominal - scale, vmax=nominal + scale)
            ax.set_title(f"{shown}, {label}", fontsize=10)
            ax.set_ylabel("y")
        for row, name in enumerate(lines):
            ax = fig.add_subplot(grid[row, 1])
            x = np.arange(profiles[name].shape[1]) * dx
            ax.plot(x, profiles[name][k], color="tab:orange", label="open face")
            if reference_profiles is not None:
                ax.plot(x, reference_profiles[name][k], color="k", lw=1, label="reference")
            ax.axhline(nominal_of(name, wind), color="grey", ls=":", lw=1)
            ax.set_ylim(*limits[name])
            ax.set_ylabel(f"{name} (y mean)")
            if row == 0:
                ax.legend(loc="upper right", fontsize=8)
        fig.suptitle(f"{out.name}   t = {t[k]:6.1f}")

    frames = render_frames(out / "frames", len(t), draw, figsize=(15, 8))
    assemble(frames, out / "swept_out.mp4")


def analyse(args, wind, out):
    profiles, maps = read_profiles(args, out), read_maps(args, out)
    t = profiles["t"]
    series = series_of(profiles, maps)
    lines = []
    say = lines.append
    say(f"{out.name}: wind V = {wind.V[0]:g} ({wind.V[0] / wind.fast:.2f} c_f), u_y = {wind.V[1]:g}, "
        f"B = {tuple(float(b) for b in wind.B)}, c_f = {wind.fast:.3f}")
    say(f"open face: reference {args.reference_inside} cells inside, stiffness {args.stiffness:g}, "
        f"wave memory {args.wave_memory:.4g}; "
        f"box {args.cells[0]} x {args.cells[1]} cells, kept {kept_cells(args)[0]}, other state beyond cell {args.start}")
    say("")
    report_end_state(say, series, t, wind, args)

    reference_profiles = reference_maps = reference = None
    if args.compare:
        reference_dir = Path(args.compare)
        reference_profiles = dict(np.load(reference_dir / "profiles.npz"))
        reference_maps = dict(np.load(reference_dir / "maps.npz"))
        reference = series_of(reference_profiles, reference_maps)
        say("")
        say(f"Reference: {reference_dir.name}")
        report_difference(say, series, reference, t, wind)
        say("")
        report_passage(say, series, reference, t, wind)
        compare_figure(out, series, reference, t, args, wind)
    face_figure(out, series, reference, t, wind)

    text = "\n".join(lines)
    print("\n" + text)
    (out / "report.txt").write_text(text + "\n")
    if not args.no_movie:
        movie(out, args, wind, profiles, maps, reference_profiles, reference_maps)


def main():
    args = parse()
    wind = Wind(args)
    out = out_dir(args)

    if args.analyse_only:
        analyse(args, wind, out)
        return

    import pyphare.pharein as ph
    from pyphare import cpp
    from pyphare.simulator.simulator import Simulator, startMPI

    ph.NO_GUI()
    startMPI()
    os.makedirs(out, exist_ok=True)
    Simulator(setup(args, wind, out)).run()
    if cpp.mpi_rank() == 0:
        analyse(args, wind, out)


if __name__ == "__main__":
    main()
