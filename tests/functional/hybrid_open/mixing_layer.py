#!/usr/bin/env python3
"""
Inflow that varies along the face and in time: two streams enter side by side and mix on their way out.

The inflow face (x-lower) gives a fast stream between two slow ones, V_x(y), and shakes the two shear
layers in time: a swirl of wavelength --wavelength carried at the mean speed U, which does not compress
the plasma (a ripple of V_y alone does, and radiates away as sound within a few cells). Kelvin-Helmholtz
grows on each layer as the plasma goes downstream; the vortices leave through the open x-upper face.
n, B (along z) and the temperatures are uniform: the two streams are in pressure balance.

        y ┤ periodic
          │ slow ─►
          │ ≈≈≈≈≈≈≈≈ layer at 3 L_y / 4 ≈≈≈≈ ripples grow ≈≈≈≈ vortices ─►
 x-lower  │ fast ══►                                                       x-upper = open face
 inflow   │ ≈≈≈≈≈≈≈≈ layer at L_y / 4   ≈≈≈≈ ripples grow ≈≈≈≈ vortices ─►
          │ slow ─►
          └──────────────────────────────────────────────────────────── x

    streams      V_x(y) = slow + (fast - slow) / 2 [tanh((y - y1) / a) - tanh((y - y2) / a)]
    swirl        psi(x, y, t) = (seed / k) cos(k (x - U t)) [sech^2((y - y1) / a) + sech^2((y - y2) / a)]
                 V_y = -d psi / dx = seed sin(k (x - U t)) [sech^2 + sech^2]
                 V_x = +d psi / dy, added to the streams                         U = (slow + fast) / 2

Three things are read:

    what comes in    just inside the inflow face: the time mean of V_x(y) against the profile asked for,
                     n and B_z against 1, and V_y(t) on each layer against the wave asked for
    the growth       the amplitude of V_y on each layer along x: it grows, then saturates
    the open face    with --compare: the same run in a longer box (--cells 2x --window), read at the same
                     place. Time means and fluctuations of both runs over the late times.

Both streams are faster than the fast wave by default (the inflow face imposes B and E, right only then).

Output, in <out>/ (default <worktree>/build/runs/mixing_layer/<name>):
    maps.npz           n, V_x, V_y, B_z of level 0 at their own nodes, [time, x node, y node] (float32)
    report.txt         the numbers above
    inflow.png         V_x(y) and V_y(t) just inside the inflow face, against what was asked for
    growth.png         amplitude of V_y on each layer along x (and the reference's)
    mixing_layer.mp4   V_y and n of the run, V_y of the reference

Usage:
    mpirun --bind-to none -n 12 python3 mixing_layer.py --cells 640 64 --window 320 --tag _ref
    mpirun --bind-to none -n 12 python3 mixing_layer.py --compare <reference dir>
    python3 mixing_layer.py --analyse-only --compare <reference dir>
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from open_common import (  # noqa: E402
    add_wave_memory_argument,
    face_wave_speed,
    fast_speed,
    wave_memory_of,
    reference_options,
    reference_suffix,
    stiffness_of,
    wave_memory_suffix,
)
from swept_out import kept_cells, read_maps, timestamps_of  # noqa: E402

WORKTREE = Path(__file__).resolve().parents[3]
DENSITY = 1.0
FASTEST_MODE = 0.44  # k a of the fastest Kelvin-Helmholtz mode of a tanh layer of half-width a
INFLOW_NODES = slice(2, 7)  # "just inside the inflow face": the x nodes read there
PROBE_CELLS = 5  # the open face is read this far inside
LATE_FLOW_THROUGHS = 1.2  # "late": after this many crossings of the kept box by the slow stream


def parse(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--slow", type=float, default=1.4, help="V_x of the outer streams")
    parser.add_argument("--fast", type=float, default=2.4, help="V_x of the inner stream")
    parser.add_argument("--half-width", type=float, default=1.0, help="tanh half-width a of the layers (a length)")
    parser.add_argument("--seed-amplitude", type=float, default=0.1, help="V_y of the shaking at the inflow")
    parser.add_argument("--wavelength", type=float, default=None,
                        help="of the shaking (default: the fastest mode, 2 pi a / 0.44)")
    parser.add_argument("--bz", type=float, default=1.0)
    parser.add_argument("--vth", type=float, default=0.3)
    parser.add_argument("--te", type=float, default=0.1)
    parser.add_argument("--cells", type=int, nargs=2, default=(320, 64), metavar=("NX", "NY"))
    parser.add_argument("--window", type=int, default=None, metavar="CELLS",
                        help="keep the first CELLS cells along x only: a longer box read as the reference")
    parser.add_argument("--stiffness", type=float, default=None,
                        help="r of the open face (default: 0, or 0.5 with --reference-inside 0)")
    add_wave_memory_argument(parser)
    parser.add_argument("--seed", type=int, default=12334)
    parser.add_argument("--ppc", type=int, default=100)
    parser.add_argument("--dx", type=float, default=0.5)
    parser.add_argument("--dt", type=float, default=0.005)
    parser.add_argument("--nu", type=float, default=0.01, help="hyper-resistivity")
    parser.add_argument("--final-time", type=float, default=200.0)
    parser.add_argument("--dump-dt", type=float, default=1.0)
    parser.add_argument("--compare", default=None, help="directory of the reference run (longer box, --window)")
    parser.add_argument("--analyse-only", action="store_true")
    parser.add_argument("--no-movie", action="store_true")
    parser.add_argument("--out", default=None)
    parser.add_argument("--tag", default="")
    args = parser.parse_args(argv)
    args.cells = tuple(args.cells)
    if args.wavelength is None:
        args.wavelength = 2.0 * np.pi * args.half_width / FASTEST_MODE
    # the memory of the face is that of the short box, also in the longer reference: the run name carries it
    kept_length = kept_cells(args)[0] * args.dx
    field = np.array([0.0, 0.0, args.bz])
    args.stiffness = stiffness_of(args)
    args.wave_memory = wave_memory_of(args, kept_length, face_wave_speed(DENSITY, args.vth, args.te, field))
    return args


class Streams:
    """The plasma the inflow face gives: the two streams and the shaking of their layers."""

    def __init__(self, args):
        self.slow, self.fast_stream = args.slow, args.fast
        self.mean_speed = 0.5 * (args.slow + args.fast)
        self.half_width = args.half_width
        self.seed = args.seed_amplitude
        self.wavenumber = 2.0 * np.pi / args.wavelength
        self.pulsation = self.wavenumber * self.mean_speed
        length_y = args.cells[1] * args.dx
        self.layers = (0.25 * length_y, 0.75 * length_y)
        self.B = np.array([0.0, 0.0, args.bz])
        self.fast_wave = fast_speed(DENSITY, args.vth, args.te, self.B)
        self.total_pressure = DENSITY * (args.vth**2 + args.te) + 0.5 * args.bz**2

    def streams_vx(self, x, y):
        lower, upper = self.layers
        a = self.half_width
        return self.slow + 0.5 * (self.fast_stream - self.slow) * (np.tanh((y - lower) / a) - np.tanh((y - upper) / a))

    def on_the_layers(self, y):
        return sum(1.0 / np.cosh((y - layer) / self.half_width) ** 2 for layer in self.layers)

    def slope_on_the_layers(self, y):  # d on_the_layers / dy
        a = self.half_width
        return sum(-2.0 / a * np.tanh((y - layer) / a) / np.cosh((y - layer) / a) ** 2 for layer in self.layers)

    def phase(self, x, t):
        return self.wavenumber * (x - self.mean_speed * t)

    def vy(self, x, y, t):
        return self.seed * np.sin(self.phase(x, t)) * self.on_the_layers(y)

    def vx(self, x, y, t):
        swirl = self.seed / self.wavenumber * np.cos(self.phase(x, t)) * self.slope_on_the_layers(y)
        return self.streams_vx(x, y) + swirl


def run_name(args):
    face = f"_r{args.stiffness:g}{wave_memory_suffix(args.wave_memory)}{reference_suffix(args)}"
    return f"streams_{args.slow:g}_{args.fast:g}_seed{args.seed_amplitude:g}_c{args.cells[0]}x{args.cells[1]}{face}{args.tag}"


def out_dir(args):
    return Path(args.out) if args.out else WORKTREE / "build" / "runs" / "mixing_layer" / run_name(args)


# --------------------------------------------------------------------------------------------
# the run
# --------------------------------------------------------------------------------------------


def boundaries(args, streams):
    inflow = {
        "type": "super-magnetofast-hybrid-inflow",
        "velocity": [streams.vx, streams.vy, 0.0],  # functions of (x, y, t)
        "B": [float(b) for b in streams.B],
        "populations": {"protons": {"density": DENSITY, "vth": [args.vth] * 3}},
    }
    open_face = {"type": "open", "stiffness": args.stiffness}
    if args.stiffness > 0:
        open_face["total_pressure"] = streams.total_pressure
    if args.wave_memory > 0:
        open_face["wave_memory"] = float(args.wave_memory)
    open_face.update(reference_options(args))
    return {"xlower": inflow, "xupper": open_face}


def setup(args, streams, out):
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
        domain_boundaries=boundaries(args, streams),
        diag_options={"format": "phareh5", "options": {"dir": str(out), "mode": "overwrite"}},
    )

    def const(value):
        return lambda x, y: value + 0.0 * x

    # the box starts with the two streams, not shaken: the ripples can only come from the inflow face
    ph.MaxwellianFluidModel(
        bx=const(0.0),
        by=const(0.0),
        bz=const(args.bz),
        protons={
            "charge": 1,
            "density": const(DENSITY),
            "vbulkx": streams.streams_vx,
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

    timestamps = timestamps_of(args)
    for quantity in ["E", "B"]:
        ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=timestamps)
    for quantity in ["charge_density", "bulkVelocity"]:
        ph.FluidDiagnostics(quantity=quantity, write_timestamps=timestamps)
    return sim


# --------------------------------------------------------------------------------------------
# what the report reads
# --------------------------------------------------------------------------------------------


def late_times(t, args, streams):
    """The dumps after the slow stream has crossed the kept box LATE_FLOW_THROUGHS times: what the box
    held at t = 0 has left, only what came through the inflow face is there."""
    crossing = kept_cells(args)[0] * args.dx / streams.slow
    return t >= LATE_FLOW_THROUGHS * crossing


def layer_rows(args, streams):
    """The y nodes on the two layers (V is on the nodes: node j at j dx)."""
    return [int(round(layer / args.dx)) for layer in streams.layers]


def wave_fit(t, signal, pulsation):
    """Amplitude and phase of the part of `signal` at `pulsation`: signal ~ amplitude sin(phase - pulsation t)."""
    basis = np.column_stack([np.sin(pulsation * t), np.cos(pulsation * t), np.ones_like(t)])
    (on_sin, on_cos, _), *_ = np.linalg.lstsq(basis, signal, rcond=None)
    # A sin(phase - w t) = -A cos(phase) sin(w t) + A sin(phase) cos(w t)
    return float(np.hypot(on_sin, on_cos)), float(np.arctan2(on_cos, -on_sin))


def amplitude_along_x(vy, rows):
    """Amplitude of V_y on each layer along x: sqrt(2) x the rms in time (that of a sine), [layer, x node]."""
    on_layers = np.asarray(vy[:, :, rows], dtype=float)  # [time, x, layer]
    return np.sqrt(2.0) * on_layers.std(axis=0).T


def report_inflow(say, maps, late, args, streams):
    """Just inside the inflow face: what came in against what was asked for."""
    t = maps["t"]
    x_nodes = np.arange(maps["Vx"].shape[1])[INFLOW_NODES] * args.dx
    y_nodes = np.arange(maps["Vx"].shape[2]) * args.dx
    say(f"What comes in, read at x = {x_nodes[0]:g} to {x_nodes[-1]:g} over the late times (t >= {t[late][0]:g}):")

    mean_vx = maps["Vx"][late][:, INFLOW_NODES].mean(axis=(0, 1))
    asked = streams.streams_vx(0.0, y_nodes)  # the swirl averages out
    difference = mean_vx - asked
    say(f"  V_x(y) against the profile asked for ({streams.slow:g} to {streams.fast_stream:g}): "
        f"largest difference {np.abs(difference).max():.3f}, rms {difference.std():.3f}")
    for name in ("n", "Bz"):
        here = maps[name][late][:, INFLOW_NODES].mean(axis=0)
        say(f"  {name}: mean {here.mean():.4f}, largest departure of the time mean from 1: {np.abs(here - 1.0).max():.4f}")

    say(f"  V_y on the layers against the wave asked for (amplitude {streams.seed:g}, period "
        f"{2.0 * np.pi / streams.pulsation:.2f}):")
    for row, layer in zip(layer_rows(args, streams), streams.layers):
        for node in (INFLOW_NODES.start, INFLOW_NODES.stop - 1):
            amplitude, phase = wave_fit(t[late], maps["Vy"][late, node, row].astype(float), streams.pulsation)
            asked_phase = streams.wavenumber * node * args.dx
            lag = (phase - asked_phase + np.pi) % (2.0 * np.pi) - np.pi
            say(f"    layer y = {layer:g}, x = {node * args.dx:g}: amplitude {amplitude:.3f}, "
                f"phase {lag:+.2f} rad from a wave carried at U = {streams.mean_speed:g}")
    return y_nodes, mean_vx, asked


def report_growth(say, maps, late, args, streams):
    amplitude = amplitude_along_x(maps["Vy"][late], layer_rows(args, streams))
    nodes = amplitude.shape[1]
    say("Amplitude of V_y on each layer along x (late times):")
    shown = [n for n in (4, 20, 40, 80, 120, 160, 240, 320, 400) if n < nodes - PROBE_CELLS] + [nodes - 1 - PROBE_CELLS]
    say("  " + f"{'x':>10s}" + "".join(f"{n * args.dx:>8g}" for n in shown))
    for layer, values in zip(streams.layers, amplitude):
        say("  " + f"{'y = ' + format(layer, 'g'):>10s}" + "".join(f"{values[n]:8.3f}" for n in shown))
    return amplitude


def report_difference(say, maps, reference, late, args):
    """This run against the same place of the longer box, over the late times: the time mean and the
    fluctuation (rms in time) of each field, over the whole kept box and over its last 20 cells."""
    say("Against the reference, over the late times. Largest difference over the box | over the last 20 cells "
        "before the open face; the reference's own range next to it.")
    say(f"  {'':22s} {'box':>8s} {'last 20':>8s} {'range of the reference':>24s}")
    for name in ("n", "Vx", "Vy", "Bz"):
        ours, theirs = maps[name][late].astype(float), reference[name][late].astype(float)
        for label, reduce in (("time mean", lambda m: m.mean(axis=0)), ("fluctuation", lambda m: m.std(axis=0))):
            a, b = reduce(ours), reduce(theirs)
            difference = np.abs(a - b)
            say(f"  {name + ' ' + label:22s} {difference.max():8.3f} {difference[-20:].max():8.3f} "
                f"{b.min():12.3f} to {b.max():.3f}")


def report_probe(say, maps, reference, late, args, streams):
    """V_y on each layer PROBE_CELLS inside the open face, this run against the reference: the wave is
    locked on the shaking of the inflow, so the two histories can be compared instant by instant."""
    node = maps["Vy"].shape[1] - 1 - PROBE_CELLS
    say(f"V_y on the layers {PROBE_CELLS} cells inside the open face (x = {node * args.dx:g}), late times:")
    for row, layer in zip(layer_rows(args, streams), streams.layers):
        ours = maps["Vy"][late, node, row].astype(float)
        theirs = reference["Vy"][late, node, row].astype(float)
        correlation = np.corrcoef(ours, theirs)[0, 1]
        say(f"  y = {layer:g}: rms {ours.std():.3f} against {theirs.std():.3f} in the reference, "
            f"correlation of the two histories {correlation:.2f}")


# --------------------------------------------------------------------------------------------
# figures and movie
# --------------------------------------------------------------------------------------------


def _pyplot():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    return plt


def inflow_figure(out, maps, late, args, streams, y_nodes, mean_vx, asked):
    plt = _pyplot()
    t = maps["t"]
    fig, (left, right) = plt.subplots(1, 2, figsize=(14, 5), constrained_layout=True)
    left.plot(asked, y_nodes, color="k", lw=1, label="asked for")
    left.plot(mean_vx, y_nodes, color="tab:orange", marker=".", ls="", label="just inside the face, time mean")
    left.set_xlabel("V_x")
    left.set_ylabel("y")
    left.legend()
    left.set_title("the two streams")

    node, row = INFLOW_NODES.start, layer_rows(args, streams)[0]
    shown = late & (t <= t[late][0] + 6.0 * 2.0 * np.pi / streams.pulsation)
    fine = np.linspace(t[shown][0], t[shown][-1], 600)
    right.plot(fine, streams.vy(node * args.dx, streams.layers[0], fine), color="k", lw=1, label="asked for")
    right.plot(t[shown], maps["Vy"][shown, node, row], color="tab:orange", marker="o", ls="", label="in the box")
    right.set_xlabel("t")
    right.set_ylabel("V_y")
    right.legend()
    right.set_title(f"the shaking, on the layer y = {streams.layers[0]:g} at x = {node * args.dx:g}")
    fig.suptitle(out.name)
    fig.savefig(out / "inflow.png", dpi=110)
    plt.close(fig)


def growth_figure(out, amplitude, reference_amplitude, args, streams):
    plt = _pyplot()
    fig, ax = plt.subplots(figsize=(12, 5), constrained_layout=True)
    x = np.arange(amplitude.shape[1]) * args.dx
    for values, layer, colour in zip(amplitude, streams.layers, ("tab:orange", "tab:blue")):
        ax.semilogy(x, values, color=colour, label=f"layer y = {layer:g}")
    if reference_amplitude is not None:
        for values in reference_amplitude:
            ax.semilogy(x, values, color="k", lw=1, ls="--")
        ax.plot([], [], color="k", lw=1, ls="--", label="the same in the longer box")
    ax.axhline(streams.seed, color="grey", ls=":", lw=1)
    ax.set_xlabel("x")
    ax.set_ylabel("amplitude of V_y on the layer")
    ax.legend()
    fig.suptitle(out.name)
    fig.savefig(out / "growth.png", dpi=110)
    plt.close(fig)


def movie(out, args, streams, maps, reference):
    """mixing_layer.mp4: V_y and n of this run, and V_y of the reference at the same place."""
    from movies import assemble, render_frames

    t = maps["t"]
    kept_x, cells_y = kept_cells(args)
    extent = (0.0, kept_x * args.dx, 0.0, cells_y * args.dx)
    rows = [("V_y, open face", maps["Vy"], 0.0), ("n, open face", maps["n"], DENSITY)]
    if reference is not None:
        rows.append(("V_y, the same place in a longer box", reference["Vy"], 0.0))
    scales = [float(np.nanpercentile(np.abs(values - centre), 99.5)) for _, values, centre in rows]

    def draw(fig, k):
        for index, ((label, values, centre), scale) in enumerate(zip(rows, scales)):
            ax = fig.add_subplot(len(rows), 1, index + 1)
            image = ax.imshow(values[k].T, origin="lower", aspect="equal", extent=extent, cmap="RdBu_r",
                              vmin=centre - scale, vmax=centre + scale)
            fig.colorbar(image, ax=ax, pad=0.01)
            ax.set_title(label, fontsize=10)
            ax.set_ylabel("y")
        fig.suptitle(f"{out.name}   t = {t[k]:6.1f}")

    frames = render_frames(out / "frames", len(t), draw, figsize=(16, 3.2 * len(rows)))
    assemble(frames, out / "mixing_layer.mp4")


def analyse(args, streams, out):
    maps = read_maps(args, out)
    t = maps["t"]
    late = late_times(t, args, streams)
    lines = []
    say = lines.append
    say(f"{out.name}: streams {streams.slow:g} and {streams.fast_stream:g} (c_f = {streams.fast_wave:.3f}), layers "
        f"of half-width {streams.half_width:g} at y = {streams.layers[0]:g} and {streams.layers[1]:g}")
    say(f"shaking at the inflow: V_y = {streams.seed:g}, wavelength {args.wavelength:.2f}, carried at "
        f"{streams.mean_speed:g}; open face: reference {args.reference_inside} cells inside, stiffness {args.stiffness:g}, "
        f"wave memory {args.wave_memory:.4g}; "
        f"box {args.cells[0]} x {args.cells[1]} cells, kept {kept_cells(args)[0]}")
    say("")
    y_nodes, mean_vx, asked = report_inflow(say, maps, late, args, streams)
    say("")
    amplitude = report_growth(say, maps, late, args, streams)

    reference = reference_amplitude = None
    if args.compare:
        reference = dict(np.load(Path(args.compare) / "maps.npz"))
        reference_amplitude = amplitude_along_x(reference["Vy"][late], layer_rows(args, streams))
        say("")
        say(f"Reference: {Path(args.compare).name}")
        report_difference(say, maps, reference, late, args)
        say("")
        report_probe(say, maps, reference, late, args, streams)

    text = "\n".join(lines)
    print("\n" + text)
    (out / "report.txt").write_text(text + "\n")
    inflow_figure(out, maps, late, args, streams, y_nodes, mean_vx, asked)
    growth_figure(out, amplitude, reference_amplitude, args, streams)
    if not args.no_movie:
        movie(out, args, streams, maps, reference)


def main():
    args = parse()
    streams = Streams(args)
    out = out_dir(args)

    if args.analyse_only:
        analyse(args, streams, out)
        return

    import pyphare.pharein as ph
    from pyphare import cpp
    from pyphare.simulator.simulator import Simulator, startMPI

    ph.NO_GUI()
    startMPI()
    os.makedirs(out, exist_ok=True)
    Simulator(setup(args, streams, out)).run()
    if cpp.mpi_rank() == 0:
        analyse(args, streams, out)


if __name__ == "__main__":
    main()
