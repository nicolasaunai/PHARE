#!/usr/bin/env python3
"""
The transverse drift of a wind run, split into its two Alfven invariants (no run, profiles.npz only).

    W_right = (V_t - s b_t) / 2   moves toward +x        W_left = (V_t + s b_t) / 2   moves toward -x
    (b_t = B_t / sqrt(n), s = sign of B_x; open_common.alfven_characteristics)

A wind runs from x-lower (inflow) to x-upper (open): W_left is what the open face sends in, W_right what
leaves through it. Per run:

    table      W_left and W_right (y, z) at the inflow side, the middle and the face, every 20 dumps
    walk       D(lag) / lag of W_left at the face, D = mean |W(t + lag) - W(t)|^2: flat = a random walk,
               falling = noise about a fixed value, rising = a drift that keeps its direction
    figure     alfven_drift.png in the run directory: |W_right| and |W_left| in x-t

Every W is its departure from the initial wind (mean over x at t = 0). With a B_y in the wind (oblique),
the y components also carry the fast and slow waves: the Alfven polarisation is z alone.

Usage:
    python3 alfven_drift.py build/runs/wind/*_f2
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from open_common import alfven_characteristics

BAND_CELLS = 10  # the inflow side, the middle and the face: means over this many nodes
TABLE_EVERY = 20  # dumps between the rows of the table
LAGS = (1, 2, 5, 10, 20, 40, 80)  # in dumps


def bands(nodes):
    middle = nodes // 2
    return {"inflow": slice(0, BAND_CELLS), "middle": slice(middle - BAND_CELLS // 2, middle + BAND_CELLS // 2),
            "face": slice(nodes - BAND_CELLS, nodes)}


def table_lines(t, invariants):
    places = bands(invariants["left"].shape[1])
    lines = ["      t  " + "".join(f"{name + ': W_left (y z) | W_right (y z)':>40s}" for name in places)]
    for k in range(0, t.size, TABLE_EVERY):
        cells = []
        for band in places.values():
            left, right = (invariants[direction][k, band].mean(axis=0) for direction in ("left", "right"))
            cells.append(f"{left[0]:+.3f} {left[1]:+.3f} | {right[0]:+.3f} {right[1]:+.3f}")
        lines.append(f"  {t[k]:5.0f}  " + "".join(f"{cell:>40s}" for cell in cells))
    return lines


def walk_line(invariants):
    face = bands(invariants["left"].shape[1])["face"]
    series = invariants["left"][:, face].mean(axis=1)
    usable = [lag for lag in LAGS if lag < series.shape[0] // 2]
    ratios = [np.mean(np.sum((series[lag:] - series[:-lag]) ** 2, axis=1)) / lag for lag in usable]
    return "  D(lag)/lag of W_left at the face, 1e-5 per dump:  " + "  ".join(
        f"{lag}: {1e5 * ratio:.2f}" for lag, ratio in zip(usable, ratios))


def figure(run, t, invariants, dx):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    nodes = invariants["left"].shape[1]
    extent = (0.0, (nodes - 1) * dx, t[0], t[-1])
    magnitudes = {direction: np.linalg.norm(values, axis=-1) for direction, values in invariants.items()}
    top = np.percentile(np.concatenate([m.ravel() for m in magnitudes.values()]), 99.5)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
    for ax, (direction, label) in zip(axes, (("right", "toward +x (out of the open face)"),
                                             ("left", "toward -x (sent in by the open face)"))):
        image = ax.imshow(magnitudes[direction], origin="lower", aspect="auto", extent=extent,
                          vmin=0.0, vmax=top, cmap="viridis")
        ax.set_title(f"|W| {label}", fontsize=10)
        ax.set_xlabel("x")
    axes[0].set_ylabel("t")
    fig.colorbar(image, ax=axes, label="|W| (velocity of the wave)")
    fig.suptitle(run.name, fontsize=9)
    fig.savefig(run / "alfven_drift.png", dpi=110)
    plt.close(fig)


def main():
    for run in map(Path, sys.argv[1:]):
        profiles = dict(np.load(run / "profiles.npz"))
        invariants = {direction: values - values[0].mean(axis=0)  # the departure from the initial wind
                      for direction, values in alfven_characteristics(profiles).items()}
        print(f"\n[{run.name}]  V = {profiles['V']}, B = {profiles['B']}")
        print("\n".join(table_lines(profiles["t"], invariants)))
        print(walk_line(invariants))
        figure(run, profiles["t"], invariants, float(profiles["dx"]))


if __name__ == "__main__":
    main()
