#!/usr/bin/env python3
"""
Open faces against a virtual wall: the driven Harris sheet of harris_open.py in its box with open x faces, and the
same sheet in a box 5 times longer, periodic along x, read on its middle part only (harris_open.py --x-faces periodic
--window). The ends of that window are virtual walls: real plasma on both sides, at the place of the open faces.
What happens there is what an open face should let happen.

Two limits (harris_open.py, THE REFERENCE): the long box is valid until what the X point sends out comes round
(~ 96 after it is sent); and beyond the walls its sheet is real, driven, and can push back on the exhaust.
The particles of two runs are different draws: a second open run with another seed gives the spread to judge
a difference with.

    python3 harris_virtual_wall.py --open <open run> [<open run, other seed>] --reference <periodic run> --out <dir>

OUTPUT (in --out)
    virtual_wall.txt    the table printed
    virtual_wall.png    over time: rate, reconnected flux, upstream field, mass of the box, mass leaving through each
                        x wall, flux leaving through each x wall (integral of E_z), outflow on the mid-plane
    wall_profiles.png   along y on the walls (both x walls averaged, the upper one mirrored), averaged over a few
                        time spans: n, outward u_x, E_z, and the inward particle flux of a Maxwellian of the wall's
                        n, u_x, P_xx (in the reference: the plasma that really comes back from beyond the wall)
    virtual_wall.mp4    J_z with field lines, n, V_x: open box above, window of the reference below
    full_box.png        with --full-box T1 T2 ...: n over the whole reference box at these times (what the sheet
                        does beyond the walls)
"""

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

SPANS = ((20.0, 40.0), (40.0, 60.0), (60.0, 80.0), (80.0, 120.0))
WALLS = ("xlower", "xupper")
B0 = 1.0


def parse():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--open", nargs="+", required=True, help="open run directories (one per seed)")
    parser.add_argument("--reference", required=True, help="periodic run directory, analysed with --window")
    parser.add_argument("--out", required=True)
    parser.add_argument("--vin", type=float, default=0.2)
    parser.add_argument("--dx", type=float, default=0.5)
    parser.add_argument("--reference-cells", type=int, nargs=2, default=(480, 64))
    parser.add_argument("--full-box", type=float, nargs="*", default=(), metavar="T")
    parser.add_argument("--no-movie", action="store_true")
    return parser.parse_args()


def load(directory):
    return dict(np.load(Path(directory) / "timeseries.npz"))


def running_integral(values, t):
    steps = 0.5 * (values[1:] + values[:-1]) * np.diff(t)
    return np.concatenate(([0.0], np.cumsum(steps)))


def smoothed(values, half_width=2):
    """Mean over +-half_width dumps (the ends over what there is)."""
    kernel = np.ones(2 * half_width + 1)
    return np.convolve(values, kernel, mode="same") / np.convolve(np.ones_like(values), kernel, mode="same")


def inward_flux(n, u_out, Pxx):
    """Inward particle flux through a wall for a drifting Maxwellian (density n, outward velocity u_out, P_xx)."""
    from scipy.special import ndtr

    vt = np.sqrt(np.maximum(Pxx / np.maximum(n, 1e-12), 1e-12))
    return n * (vt / np.sqrt(2 * np.pi) * np.exp(-0.5 * (u_out / vt) ** 2) - u_out * ndtr(-u_out / vt))


def histories(series, drive):
    """What is compared over time, by name."""
    t = series["t"]
    return {
        "rate E_z(X) / E_drive": smoothed(series["Ez_X"] / drive),
        "reconnected flux": running_integral(np.abs(series["Ez_X"]), t),
        "upstream field B_up": smoothed(np.abs(series["B_up"])),
        "mass of the box": series["mass"],
        "mass leaving, x-lower wall": smoothed(series["mass_out_xlower"]),
        "mass leaving, x-upper wall": smoothed(series["mass_out_xupper"]),
        "flux leaving, x-lower wall (-int E_z dy)": smoothed(-series["Ez_int_xlower"]),
        "flux leaving, x-upper wall (-int E_z dy)": smoothed(-series["Ez_int_xupper"]),
        "outflow on the mid-plane, x-lower wall": smoothed(series["outflow_xlower"]),
        "outflow on the mid-plane, x-upper wall": smoothed(series["outflow_xupper"]),
    }


def wall_profiles(series, span):
    """n, outward u_x, E_z and Maxwellian inward flux along y, both x walls averaged, mean over the time span."""
    t = series["t"]
    dumps = (t >= span[0]) & (t <= span[1])

    def both_walls(name):
        return 0.5 * (series[f"{name}_xlower"][dumps].mean(axis=0) + series[f"{name}_xupper"][dumps].mean(axis=0))

    inward = 0.5 * sum(
        inward_flux(series[f"face_n_{wall}"][dumps], series[f"face_uout_{wall}"][dumps], series[f"face_Pxx_{wall}"][dumps]).mean(axis=0)
        for wall in WALLS
    )
    return {"n": both_walls("face_n"), "outward u_x": both_walls("face_uout"), "E_z": both_walls("face_Ez"),
            "inward particle flux": inward}


def table(opens, reference, drive):
    names = list(histories(reference, drive))
    lines = ["Means over time spans: open run(s) | reference (virtual wall). Difference open - reference in the last "
             "column, against the difference between the two open seeds when there are two.", ""]
    for span in SPANS:
        lines.append(f"t = {span[0]:g} to {span[1]:g}")
        for name in names:
            def mean(series):
                t = series["t"]
                values = histories(series, drive)[name]
                return float(values[(t >= span[0]) & (t <= span[1])].mean())

            mine, theirs = [mean(series) for series in opens], mean(reference)
            seeds = f"   seeds differ by {abs(mine[0] - mine[1]):.3f}" if len(mine) > 1 else ""
            lines.append(f"   {name:44s} " + "  ".join(f"{value:+8.3f}" for value in mine)
                         + f"  | {theirs:+8.3f}   open - ref {np.mean(mine) - theirs:+8.3f}{seeds}")
        lines.append("")
    return lines


def history_figure(opens, reference, drive, out):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = list(histories(reference, drive))
    fig, axes = plt.subplots(5, 2, figsize=(15, 17), sharex=True)
    for ax, name in zip(axes.ravel(), names):
        for k, series in enumerate(opens):
            ax.plot(series["t"], histories(series, drive)[name], color=("tab:orange", "tab:red")[k % 2],
                    label=f"open faces, seed {k + 1}")
        ax.plot(reference["t"], histories(reference, drive)[name], color="k", label="virtual wall in the long periodic box")
        ax.set_title(name)
        ax.grid(alpha=0.3)
    for ax in axes[-1]:
        ax.set_xlabel("t")
    axes[0, 0].legend()
    fig.tight_layout()
    fig.savefig(out / "virtual_wall.png", dpi=110)
    plt.close(fig)


def profile_figure(opens, reference, dx, out):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    quantities = list(wall_profiles(reference, SPANS[0]))
    fig, axes = plt.subplots(len(quantities), len(SPANS), figsize=(4.6 * len(SPANS), 3.2 * len(quantities)), sharex=True,
                             sharey="row")
    for column, span in enumerate(SPANS):
        expected = wall_profiles(reference, span)
        y = np.arange(expected["n"].size) * dx
        for row, quantity in enumerate(quantities):
            ax = axes[row, column]
            for k, series in enumerate(opens):
                ax.plot(y, wall_profiles(series, span)[quantity], color=("tab:orange", "tab:red")[k % 2],
                        label=f"open, seed {k + 1}")
            ax.plot(y, expected[quantity], color="k", label="virtual wall")
            ax.grid(alpha=0.3)
            if row == 0:
                ax.set_title(f"t = {span[0]:g} to {span[1]:g}")
            if column == 0:
                ax.set_ylabel(quantity)
    for ax in axes[-1]:
        ax.set_xlabel("y along the wall")
    axes[0, 0].legend()
    fig.tight_layout()
    fig.savefig(out / "wall_profiles.png", dpi=110)
    plt.close(fig)


def movie(open_dir, reference_dir, dx, out):
    from movies import assemble, render_frames

    mine, theirs = dict(np.load(Path(open_dir) / "maps.npz")), dict(np.load(Path(reference_dir) / "maps.npz"))
    dumps = min(mine["t"].size, theirs["t"].size)
    nx, ny = mine["n"].shape[1] - 1, mine["n"].shape[2] - 1
    extent = (0.0, nx * dx, 0.0, ny * dx)
    panels = (("Jz", "J_z and field lines", "RdBu_r", True), ("n", "density", "viridis", False),
              ("Vx", "V_x", "RdBu_r", True))
    scales = {}
    for name, _, _, signed in panels:
        top = float(np.nanpercentile(np.abs(np.concatenate([mine[name][:dumps].ravel(), theirs[name][:dumps].ravel()])), 99.8))
        scales[name] = (-top, top) if signed else (0.0, top)
    x, y = np.arange(nx + 1) * dx, np.arange(ny + 1) * dx
    spacing = 2.0 * B0 * ny * dx / 2 / 24  # 24 field lines across the box at t = 0

    def draw(fig, frame):
        axes = fig.subplots(2, 3, sharex=True, sharey=True)
        for row, (maps, label) in enumerate(((mine, "open faces"), (theirs, "window of the long periodic box"))):
            A = maps["A"][frame]
            levels = np.arange(np.nanmin(A), np.nanmax(A) + spacing, spacing)
            for column, (name, title, cmap, _) in enumerate(panels):
                ax = axes[row, column]
                image = ax.imshow(maps[name][frame].T, origin="lower", extent=extent, cmap=cmap, vmin=scales[name][0],
                                  vmax=scales[name][1], aspect="equal")
                if name == "Jz":
                    ax.contour(x, y, A.T, levels=levels, colors="k", linewidths=0.4)
                ax.set_title(f"{label}: {title}", fontsize=10)
                for wall in (extent[0], extent[1]):
                    ax.axvline(wall, color="tab:orange" if row == 0 else "0.3", lw=3, ls="-" if row == 0 else "--")
                fig.colorbar(image, ax=ax, shrink=0.75)
        fig.suptitle(f"t = {mine['t'][frame]:.0f}    orange: open faces    dashed: virtual walls, plasma on both sides")

    frames = out / "virtual_wall_frames"
    render_frames(frames, dumps, draw, figsize=(17, 8.5), dpi=90)
    return assemble(frames, out / "virtual_wall.mp4", fps=8)


def full_box_figure(reference_dir, cells, dx, times, out):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from open_common import level0_nodes
    from pyphare.pharesee.run import Run

    run = Run(str(reference_dir))
    fig, axes = plt.subplots(len(times), 1, figsize=(18, 2.6 * len(times)), sharex=True)
    centre, half = 0.5 * cells[0] * dx, 24.0
    for ax, t in zip(np.atleast_1d(axes), times):
        n = level0_nodes(run.GetNi(t), "value", tuple(cells))
        image = ax.imshow(n.T, origin="lower", extent=(0, cells[0] * dx, 0, cells[1] * dx), cmap="viridis", vmin=0,
                          vmax=2.0, aspect="equal")
        for wall in (centre - half, centre + half):
            ax.axvline(wall, color="w", ls="--", lw=1.5)
        ax.set_title(f"density over the whole periodic box, t = {t:g} (dashed: the virtual walls)", fontsize=10)
        fig.colorbar(image, ax=ax, shrink=0.8)
    fig.tight_layout()
    fig.savefig(out / "full_box.png", dpi=110)
    plt.close(fig)


def main():
    args = parse()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    drive = -args.vin * B0
    opens, reference = [load(directory) for directory in args.open], load(args.reference)
    text = "\n".join(table(opens, reference, drive))
    print(text)
    (out / "virtual_wall.txt").write_text(text + "\n")
    history_figure(opens, reference, drive, out)
    profile_figure(opens, reference, args.dx, out)
    if args.full_box:
        full_box_figure(args.reference, args.reference_cells, args.dx, list(args.full_box), out)
    if not args.no_movie:
        movie(args.open[0], args.reference, args.dx, out)
    print(f"[virtual wall] {out}")


if __name__ == "__main__":
    main()
