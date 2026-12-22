#!/usr/bin/env python3
"""
First look at a run of mercury_2d.py:

    python3 mercury_2d_look.py phare_outputs/mercury_2d/scan [--window 120 157] [--movie]

Prints, over a time window (the last quarter of the run by default):

  * the bow shock and the magnetopause on the line from the wind to the planet's centre, with
    their drift between the two halves of the window: a position means something if it does not drift.
    Then over the last quarter of the window alone: the shock still moves away, a mean lags behind;
  * the part of the force J x B the ions do not get because of the Hall limiter;
  * what the planet absorbs, over what the wind brings on its cross-section.

Writes in <run>/look: subsolar.png, maps.png and, with --movie, one frame per dump.
"""

import argparse
from dataclasses import dataclass
from pathlib import Path

import mercury_analysis as analysis
import mercury_references as references
import numpy as np
from mercury_2d import load_parameters
from mercury_parameters import DENSITY_FLOOR, IMF, PLANET_RADIUS, WIND

from pyphare.pharesee.run import Run

# The subsolar profiles are means over |y - y_centre| < 1.5 d_i, against the noise. A magnetopause
# of curvature radius R0 moves by 0.05 d_i over that height
PROFILE_HALF_HEIGHT = 0.1 * PLANET_RADIUS
# Kept away from the shock ramp and from the surface when looking for the magnetopause: half of the
# distance between the magnetopause and the surface
BOUNDARY_MARGIN_IN_GAPS = 0.5

FEWEST_FRAMES = 4  # for a mean and a drift between two halves

SEQUENTIAL, DIVERGING = "Blues", "RdBu_r"  # one hue for magnitudes, two around a neutral zero


@dataclass(frozen=True)
class Frame:
    """The fields at one time on the nodes of the finest level, indexed [x, y]."""

    time: float
    x: np.ndarray
    y: np.ndarray
    n: np.ndarray
    B: np.ndarray  # total, (3, x, y) as the next ones
    B1: np.ndarray
    J: np.ndarray
    V: np.ndarray


def read_frame(run, time, box=None):
    """box = {"x": (from, to), "y": (from, to)}, default the whole domain."""

    def on_finest_nodes(field):
        return field.finest(box=box)

    def vector(field):
        grid = on_finest_nodes(field)
        return np.array([grid[component] for component in "xyz"])

    density = on_finest_nodes(run.GetNi(time))
    return Frame(
        time,
        density.x,
        density.y,
        density.data,
        vector(run.GetB(time)),
        vector(run.GetB1(time)),
        vector(run.GetJ(time)),  # curl of B1
        vector(run.GetVi(time)),
    )


def outside_planet(parameters, frame):
    x_centre, y_centre = parameters.centre
    return (
        np.hypot(*np.meshgrid(frame.x - x_centre, frame.y - y_centre, indexing="ij"))
        > PLANET_RADIUS
    )


# --------------------------------------------------------------------------------- measurements


@dataclass(frozen=True)
class SubsolarHistory:
    """Profiles [time, x] on the line from the wind to the planet's centre."""

    times: np.ndarray
    x: np.ndarray
    n: np.ndarray
    B: np.ndarray
    J: np.ndarray


def subsolar_history(run, parameters, times):
    x_centre, y_centre = parameters.centre
    band = {
        "x": (0.0, x_centre),
        "y": (y_centre - PROFILE_HALF_HEIGHT, y_centre + PROFILE_HALF_HEIGHT),
    }
    frames = [read_frame(run, time, band) for time in times]

    def magnitudes(vectors):
        """|mean over the height|: the mean of |J| would keep the noise."""
        return np.array([np.linalg.norm(vector.mean(axis=2), axis=0) for vector in vectors])

    return SubsolarHistory(
        np.asarray(times),
        frames[0].x,
        np.array([frame.n.mean(axis=1) for frame in frames]),
        magnitudes(frame.B for frame in frames),
        magnitudes(frame.J for frame in frames),
    )


def boundaries(history, parameters, window):
    """(bow shock, magnetopause), distances to the planet's centre."""
    return analysis.subsolar_boundaries(
        history.times,
        history.x,
        history.n,
        history.J,
        window=window,
        x_centre=parameters.centre[0],
        planet_radius=PLANET_RADIUS,
        expected_compression=references.perpendicular_shock_compression(
            WIND.M_A, WIND.beta_i, WIND.beta_e
        ),
        margin=BOUNDARY_MARGIN_IN_GAPS * (parameters.standoff - PLANET_RADIUS),
    )


def lost_force(parameters, frame):
    return analysis.lost_JxB_fraction(
        frame.n,
        frame.J,
        frame.B,
        parameters.limiter_constant,
        DENSITY_FLOOR,
        region=outside_planet(parameters, frame),
    )


def limiter_map(parameters, frame):
    B = np.linalg.norm(frame.B, axis=0)
    active = analysis.limiter_active(frame.n, B, parameters.limiter_constant, DENSITY_FLOOR)
    return active & outside_planet(parameters, frame)


def absorbed_flux(run, window):
    """Absorbed mass per unit time over n V 2 R_M, the flux of the wind on the planet's width. 1
    without magnetic field; a magnetosphere brings it well below."""
    absorbed = run.GetAbsorbedIons("protons")
    in_window = (absorbed.times >= window[0]) & (absorbed.times <= window[1])
    times, mass = absorbed.times[in_window], absorbed.mass[in_window]
    return (mass[-1] - mass[0]) / (times[-1] - times[0]) / (WIND.V * 2.0 * PLANET_RADIUS)


# ------------------------------------------------------------------------------------- pictures


def plot_subsolar(history, parameters, window, found, path):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, 1, sharex=True, figsize=(8, 8), layout="constrained")
    distance = (parameters.centre[0] - history.x) / PLANET_RADIUS
    for ax, name in zip(axes, ("n", "B", "J")):
        mean = analysis.time_averaged(history.times, getattr(history, name), *window)
        ax.plot(distance, mean, color="C0", lw=2)
        ax.set_ylabel(name if name == "n" else f"|{name}|")
        ax.axvspan(0, 1, color="0.85")
        for boundary in found:
            ax.axvline(boundary.distance / PLANET_RADIUS, color="0.4", ls="--", lw=1)
    axes[0].set_title(f"{parameters.name}, mean over t = {window[0]:g} to {window[1]:g}")
    axes[-1].set_xlabel("distance to the planet's centre (R_M), the wind comes from the left")
    axes[-1].invert_xaxis()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_maps(frame, parameters, path, limits):
    """n, |B|, |B1| and Jz, with the planet and the edge of the limited region."""
    import matplotlib.pyplot as plt

    x_centre, y_centre = parameters.centre
    extent = (
        *(frame.x[[0, -1]] - x_centre) / PLANET_RADIUS,
        *(frame.y[[0, -1]] - y_centre) / PLANET_RADIUS,
    )
    panels = {
        "n": (frame.n, SEQUENTIAL),
        "|B|": (np.linalg.norm(frame.B, axis=0), SEQUENTIAL),
        "|B1|": (np.linalg.norm(frame.B1, axis=0), SEQUENTIAL),
        "Jz": (frame.J[2], DIVERGING),
    }
    fig, axes = plt.subplots(2, 2, figsize=(11, 10), sharex=True, sharey=True, layout="constrained")
    limited = limiter_map(parameters, frame)
    for ax, (name, (values, colours)) in zip(axes.flat, panels.items()):
        lowest = -limits[name] if colours == DIVERGING else 0.0
        image = ax.imshow(
            values.T, origin="lower", extent=extent, cmap=colours, vmin=lowest, vmax=limits[name]
        )
        fig.colorbar(image, ax=ax, label=name, shrink=0.8)
        if limited.any() and not limited.all():
            ax.contour(limited.T, levels=[0.5], extent=extent, colors="0.3", linewidths=0.8)
        ax.add_patch(plt.Circle((0, 0), 1, color="0.6"))
    fig.suptitle(f"{parameters.name}, t = {frame.time:g}. Grey line: the Hall limiter acts inside")
    fig.supxlabel("x (R_M)")
    fig.supylabel("y (R_M)")
    fig.savefig(path, dpi=130)
    plt.close(fig)


def colour_limits(parameters):
    """The same for all frames: from the wind and the pressure balance, not from the data."""
    compression = references.perpendicular_shock_compression(WIND.M_A, WIND.beta_i, WIND.beta_e)
    B_magnetopause = references.ram_pressure_field(WIND.V)
    return {
        "n": 1.5 * compression,  # room for the overshoot
        "|B|": 1.5 * B_magnetopause,
        "|B1|": 1.5 * B_magnetopause,
        "Jz": B_magnetopause / 4.0,  # the drop of B over a magnetopause 4 d_i thick
    }


def picture_box(parameters):
    """Up to 4 R0 to each side: the whole box is three times higher than wide."""
    _, y_centre = parameters.centre
    half_height = min(4.0 * parameters.standoff, parameters.domain.half_width)
    return {
        "x": (0.0, parameters.cells[0] * parameters.mesh_size),
        "y": (y_centre - half_height, y_centre + half_height),
    }


def write_movie_frames(run, parameters, directory):
    """ffmpeg -framerate 12 -i <directory>/%04d.png -pix_fmt yuv420p mercury.mp4"""
    directory.mkdir(exist_ok=True)
    limits, box = colour_limits(parameters), picture_box(parameters)
    for number, time in enumerate(run.times("Ni")):
        plot_maps(read_frame(run, time, box), parameters, directory / f"{number:04d}.png", limits)


# -------------------------------------------------------------------------------------- command


def print_boundaries(found, window):
    for name, boundary in zip(("bow shock", "magnetopause"), found):
        print(f"{name}, t = {window[0]:g} to {window[1]:g}: {boundary.distance:.2f} d_i = "
              f"{boundary.distance / PLANET_RADIUS:.2f} R_M, drift {boundary.drift:+.2f}")  # fmt: skip


def look(run_directory, window=None, movie=False):
    parameters, run = load_parameters(run_directory), Run(str(run_directory))
    pictures = Path(run_directory) / "look"
    pictures.mkdir(exist_ok=True)

    times = run.times("Ni")
    window = window or (0.75 * times[-1], times[-1])
    in_window = times[(times >= window[0]) & (times <= window[1])]

    last_frame = read_frame(run, times[-1], picture_box(parameters))
    plot_maps(last_frame, parameters, pictures / "maps.png", colour_limits(parameters))
    print(f"{parameters.name}, t = {window[0]:g} to {window[1]:g}, IMF {IMF}")
    print(
        f"force J x B lost to the limiter at the last time: {100 * lost_force(parameters, last_frame):.1f} %"
    )
    print(f"absorbed flux / wind flux on the planet's width: {absorbed_flux(run, window):.3f}")

    history = subsolar_history(run, parameters, in_window)
    try:
        found = boundaries(history, parameters, window)
    except ValueError as nothing_found:
        print(f"no subsolar boundary: {nothing_found}")
        found = ()
    print_boundaries(found, window)
    end = (window[1] - 0.25 * (window[1] - window[0]), window[1])
    if found and np.count_nonzero(times >= end[0]) >= FEWEST_FRAMES:
        print_boundaries(boundaries(history, parameters, end), end)
    nearest, farthest = (nose * parameters.standoff for nose in references.BowShock2D.NOSE)
    print(
        f"expected: magnetopause {parameters.standoff:.2f} d_i, bow shock {nearest:.0f} to {farthest:.0f} d_i"
    )
    plot_subsolar(history, parameters, window, found, pictures / "subsolar.png")

    if movie:
        write_movie_frames(run, parameters, pictures / "movie")


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("run_directory")
    parser.add_argument("--window", type=float, nargs=2, metavar=("FROM", "TO"))
    parser.add_argument("--movie", action="store_true")
    options = parser.parse_args()

    import matplotlib

    matplotlib.use("Agg")
    look(options.run_directory, options.window, options.movie)


if __name__ == "__main__":
    main()
