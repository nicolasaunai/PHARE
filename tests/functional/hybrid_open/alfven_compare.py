#!/usr/bin/env python3
"""
The Alfven pulse through today's open face and through the closure, side by side (two pulse.py --kind alfven
run directories; no run, profiles.npz and report.txt only).

Shown: the Alfven polarisation (B_y for B = B_x, B_z for B oblique), about the background, and its two
invariants W toward +x and W toward -x (open_common.alfven_characteristics). The outgoing halves are the same in
both runs; what differs is what comes back from the faces.

    alfven_compare.png   x-t maps, one row per run: W toward +x | W toward -x (a reflection is a line leaving a
                         face), the R lines of each report in the row title
    alfven_compare.mp4   frames along x: B of the polarisation, then both W, the two runs overlaid
                         (frames in alfven_compare_frames/)

Usage:
    python3 alfven_compare.py <today's run> <closure run> [--labels "today" "closure"] [--out DIR]
    default --out: build/runs/pulse/compare_<closure run name>
"""

import argparse
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from movies import _pyplot, assemble, render_frames  # noqa: E402
from open_common import alfven_characteristics  # noqa: E402

WORKTREE = HERE.parents[2]
DIRECTIONS = (("right", "W toward +x"), ("left", "W toward -x"))
RUN_COLOURS = ("0.35", "tab:red")
MOVIE_FPS = 12


class PulseRun:
    """One run: its signed invariants and B along the pulse's polarisation, about the background."""

    def __init__(self, directory, label):
        self.directory, self.label = Path(directory), label
        data = dict(np.load(self.directory / "profiles.npz"))
        self.t, self.dx = data["t"], float(data["dx"])
        B = np.asarray(data["B"], dtype=float)
        polarisation = 1 if B[1] != 0 else 0  # (y, z) index: n x B_t when B is oblique, else y
        self.component = "yz"[polarisation]
        invariants = alfven_characteristics(data)
        sign = np.sign(B[0]) or 1.0
        background = {"right": -0.5 * sign * B[1 + polarisation], "left": 0.5 * sign * B[1 + polarisation]}
        self.W = {direction: invariants[direction][..., polarisation] - background[direction]
                  for direction, _ in DIRECTIONS}
        self.B_pulse = data["B" + self.component] - B[1 + polarisation]
        self.amplitude = 0.5 * float(data["eps"]) * float(np.linalg.norm(B))
        self.reflection_lines = reflection_lines(self.directory)

    def x_nodes(self):
        return np.arange(self.W["right"].shape[1]) * self.dx

    def x_cells(self):
        return (np.arange(self.B_pulse.shape[1]) + 0.5) * self.dx


def reflection_lines(directory):
    """R +- sigma of each face, from the report of the pulse run ('x-upper: R = ... +- ...')."""
    report = directory / "report.txt"
    if not report.exists():
        return "no report.txt"
    found = re.findall(r"(x-upper|x-lower): R = ([+-][0-9.]+) \+- ([0-9.]+)", report.read_text())
    return ", ".join(f"{face} R = {R} +- {sigma}" for face, R, sigma in found) or "no R in report.txt"


def parse():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("today", help="run directory of the pulse through today's face")
    parser.add_argument("closure", help="run directory of the pulse through the closure")
    parser.add_argument("--labels", nargs=2, default=("today's face", "Alfven closure"))
    parser.add_argument("--out", default=None)
    parser.add_argument("--no-movie", action="store_true")
    return parser.parse_args()


def spacetime_figure(runs, out):
    plt = _pyplot()
    fig, axes = plt.subplots(len(runs), 2, figsize=(12, 4.2 * len(runs)), sharex=True, sharey=True, squeeze=False)
    top = max(run.amplitude for run in runs)
    for row, run in zip(axes, runs):
        extent = (0.0, run.x_nodes()[-1], run.t[0], run.t[-1])
        for ax, (direction, label) in zip(row, DIRECTIONS):
            image = ax.imshow(run.W[direction], origin="lower", aspect="auto", extent=extent,
                              vmin=-top, vmax=top, cmap="RdBu_r")
            ax.set_title(f"{run.label}: {label} ({run.component})", fontsize=10)
        row[0].set_ylabel("t")
        row[1].text(1.02, 0.5, run.reflection_lines.replace(", ", "\n"), transform=row[1].transAxes,
                    fontsize=8, va="center")
    for ax in axes[-1]:
        ax.set_xlabel("x")
    fig.colorbar(image, ax=axes, label="W (velocity of the wave)", shrink=0.8, location="left", pad=0.08)
    fig.savefig(out / "alfven_compare.png", dpi=110, bbox_inches="tight")
    plt.close(fig)
    print(f"[alfven_compare] {out / 'alfven_compare.png'}")


def movie(runs, out):
    count = min(run.t.size for run in runs)
    top = 1.3 * max(run.amplitude for run in runs)

    def draw(fig, k):
        axes = fig.subplots(1 + len(DIRECTIONS), 1, sharex=True)
        for run, colour in zip(runs, RUN_COLOURS):
            axes[0].plot(run.x_cells(), run.B_pulse[k], color=colour, label=run.label)
            for ax, (direction, _) in zip(axes[1:], DIRECTIONS):
                ax.plot(run.x_nodes(), run.W[direction][k], color=colour)
        axes[0].set_ylabel(f"B_{runs[0].component} - B0")
        axes[0].legend(loc="upper right", fontsize=8)
        for ax, (_, label) in zip(axes[1:], DIRECTIONS):
            ax.set_ylabel(label)
        for ax in axes:
            ax.set_ylim(-2 * top if ax is axes[0] else -top, 2 * top if ax is axes[0] else top)
            ax.axhline(0.0, color="0.8", lw=0.5)
        axes[-1].set_xlabel("x")
        fig.suptitle(f"Alfven pulse   t = {runs[0].t[k]:.1f}", fontsize=11)

    frames = render_frames(out / "alfven_compare_frames", count, draw, figsize=(11, 8))
    assemble(frames, out / "alfven_compare.mp4", fps=MOVIE_FPS)


def main():
    args = parse()
    runs = [PulseRun(directory, label) for directory, label in zip((args.today, args.closure), args.labels)]
    out = Path(args.out) if args.out else WORKTREE / "build" / "runs" / "pulse" / f"compare_{runs[1].directory.name}"
    out.mkdir(parents=True, exist_ok=True)
    spacetime_figure(runs, out)
    if not args.no_movie:
        movie(runs, out)


if __name__ == "__main__":
    main()
