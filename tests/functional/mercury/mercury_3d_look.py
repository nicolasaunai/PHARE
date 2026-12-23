#!/usr/bin/env python3
"""
First look at a run of mercury_3d.py:

    python3 mercury_3d_look.py phare_outputs/mercury_3d/small3d [--window 48 60]

The parts that '--restart' wrote are read too.

Prints, for each tenth of the time that the files hold and then for the window (default: the last fifth):

  * the bow shock and the magnetopause ahead of the planet, distances to the dipole in the plane of its equator, with
    their drift between the two halves of the time looked at;
  * the flux of Bz through that plane, from the core to the magnetopause, within 42 degrees of the wind. If it keeps the
    value it has at the start, the start still decides where the magnetopause is;
  * the distance of the bow shock to the line through the dipole along the wind, CROSSING_AT ahead of the planet, towards
    the middle of the sides of level 1 and towards its corners. Only the sides may hold it (README.md): the difference
    tells.

Writes <run>/look/maps.png: density and total |B| in the two planes through the dipole.
"""

import argparse
from dataclasses import dataclass
from itertools import pairwise
from pathlib import Path

import mercury_analysis as analysis
import mercury_references as references
import numpy as np
from mercury_3d import DECK
from mercury_run import WIND

from pyphare.pharesee.run import Run

# Seven sectors, the middle one along the wind. In each the profiles are means over its rays and over the slab, against
# the noise: the magnetopause is 0.3 % farther 6 degrees away from its nose
SECTOR_OPENING = np.radians(12.0)
SECTORS = np.radians(np.arange(-36.0, 37.0, 12.0))
RAYS_OF_A_SECTOR = np.radians(np.arange(-4.8, 5.0, 2.4))
NOSE = len(SECTORS) // 2
SLAB_HALF_THICKNESS = 0.5
SURFACE_CURRENT_WIDTH = 0.5  # a cell of level 1

FARTHEST = 30.0  # d_i, beyond any shock ahead of the planet, before the inflow face
RAY_STEP = 0.25  # half a cell of level 1

CROSSING_AT = 5.0  # d_i ahead of the planet: there a shock with its nose at 17 is at the sides of level 1
TOWARDS_THE_SIDES = np.radians([0.0, 90.0, 180.0, 270.0])
TOWARDS_THE_CORNERS = TOWARDS_THE_SIDES + np.radians(45.0)
FARTHEST_FROM_AXIS = 45.0


@dataclass(frozen=True)
class EquatorialHistory:
    """Profiles [time, sector, distance to the dipole] in the plane of its equator."""

    times: np.ndarray
    distances: np.ndarray
    n: np.ndarray
    J: np.ndarray  # |mean over the sector|: the mean of |J| would keep the noise
    Bz: np.ndarray  # total


def slab(position):
    return (position - SLAB_HALF_THICKNESS, position + SLAB_HALF_THICKNESS)


def distances_from_dipole(parameters):
    farthest = min(FARTHEST, parameters.domain.upstream - 1.0)
    core = radius_in_the_equator(parameters, parameters.planet.core_radius)
    return np.arange(core, farthest, RAY_STEP)


def read_equator(run, parameters, time, distances):
    """n, |J|, Bz: [sector, distance]."""
    x_dipole, y_dipole, z_dipole = parameters.dipole.position
    box = {"x": (0.0, x_dipole), "z": slab(z_dipole)}
    angles = (SECTORS[:, None] + RAYS_OF_A_SECTOR).ravel()

    def mean_in_sectors(grid, *components):
        values = np.array([grid[component].mean(axis=2) for component in components])
        rays = analysis.on_rays(grid.x, grid.y, values, (x_dipole, y_dipole), angles, distances)
        return rays.reshape(len(components), len(SECTORS), len(RAYS_OF_A_SECTOR), -1).mean(axis=2)

    (n,) = mean_in_sectors(run.GetNi(time).finest(box=box), *run.GetNi(time).names)
    J = mean_in_sectors(run.GetJ(time).finest(box=box), "x", "y", "z")
    (B1z,) = mean_in_sectors(run.GetB1(time).finest(box=box), "z")
    B0z = parameters.dipole_strength / distances**3  # on the equator of the dipole
    return n, np.linalg.norm(J, axis=0), B1z + B0z


def equatorial_history(run, parameters, times):
    distances = distances_from_dipole(parameters)
    frames = [read_equator(run, parameters, time, distances) for time in times]
    n, J, Bz = (np.array(profiles) for profiles in zip(*frames, strict=True))
    return EquatorialHistory(np.asarray(times), distances, n, J, Bz)


def bow_shock(history, sector, window):
    def distance(window):
        n = analysis.time_averaged(history.times, history.n[:, sector], *window)
        return -analysis.bow_shock_position(-history.distances[::-1], n[::-1], 1.0, compression())

    return with_drift(distance, window)


def magnetopause(history, parameters, sector, window):
    def distance(window):
        return analysis.magnetopause_at_density_drop(
            history.distances,
            analysis.time_averaged(history.times, history.n[:, sector], *window),
            analysis.time_averaged(history.times, history.J[:, sector], *window),
            shock=bow_shock(history, sector, window).distance,
            surface=radius_in_the_equator(parameters, parameters.PLANET_RADIUS) + SURFACE_CURRENT_WIDTH,
        )

    return with_drift(distance, window)


def with_drift(distance, window):
    """The boundary at distance(window), and what it moves from the first half of the window to the second."""
    first_half, second_half = halves(window)
    drift = distance(second_half) - distance(first_half)
    return analysis.SubsolarBoundary(distance(window), drift)


def halves(window):
    middle = np.mean(window)
    return (window[0], middle), (middle, window[1])


def radius_in_the_equator(parameters, radius):
    """Of a sphere around the planet's centre, in the plane of the dipole's equator."""
    return np.sqrt(radius**2 - parameters.planet.dipole_north_offset**2)


def compression():
    return references.perpendicular_shock_compression(WIND.M_A, WIND.beta_i, WIND.beta_e)


def dayside_flux(history, parameters, window):
    """From the core to the magnetopause of each sector."""
    mean_Bz = analysis.time_averaged(history.times, history.Bz, *window)
    return sum(
        analysis.flux_through_sector(
            history.distances,
            mean_Bz[sector],
            SECTOR_OPENING,
            history.distances[0],
            magnetopause(history, parameters, sector, window).distance,
        )
        for sector in range(len(SECTORS))
    )


def shock_from_axis(run, parameters, times, angles):
    """Distances of the bow shock to the axis at CROSSING_AT, on the mean density: one per angle, NaN if not found."""
    x_centre, *_ = parameters.centre
    _, y_dipole, z_dipole = parameters.dipole.position
    farthest = min(FARTHEST_FROM_AXIS, parameters.domain.half_width - 2.0 * parameters.planet.dipole_north_offset)
    distances = np.arange(parameters.PLANET_RADIUS, farthest, RAY_STEP)

    def density_on_rays(time):
        grid = run.GetNi(time).finest(box={"x": slab(x_centre - CROSSING_AT)})
        (n,) = grid.names
        return analysis.on_rays(grid.y, grid.z, grid[n].mean(axis=0), (y_dipole, z_dipole), angles, distances)

    def shock_on(ray):
        try:
            return -analysis.bow_shock_position(-distances[::-1], ray[::-1], 1.0, compression())
        except ValueError:
            return np.nan

    return np.array([shock_on(ray) for ray in np.mean([density_on_rays(time) for time in times], axis=0)])


# -------------------------------------------------------------------------------------- command


class RunInParts:
    """A run and its restarts, which write in <run>/from_<time>. Each time is read in the last part that has it."""

    def __init__(self, directory):
        restarts = sorted(Path(directory).glob("from_*"), key=lambda part: float(part.name.removeprefix("from_")))
        with_dumps = [part for part in (directory, *restarts) if (Path(part) / "ions_charge_density.h5").exists()]
        self._part_with = {}
        for part in map(Run, map(str, with_dumps)):
            self._part_with.update(dict.fromkeys(part.times("Ni"), part))

    @property
    def times(self):
        return np.array(sorted(self._part_with))

    def GetNi(self, time):
        return self._part_with[time].GetNi(time)

    def GetJ(self, time):
        return self._part_with[time].GetJ(time)

    def GetB1(self, time):
        return self._part_with[time].GetB1(time)


def print_window(history, parameters, window):
    """What is not found is said, the rest printed."""

    def value_or_reason(measure):
        try:
            return measure()
        except ValueError as reason:
            return f"not found ({reason})"

    def in_words(boundary):
        return f"{boundary.distance:.2f} (drift {boundary.drift:+.2f})"

    shock = value_or_reason(lambda: in_words(bow_shock(history, NOSE, window)))
    nose = value_or_reason(lambda: in_words(magnetopause(history, parameters, NOSE, window)))
    flux = value_or_reason(lambda: f"{dayside_flux(history, parameters, window):.0f}")
    print(f"  t = {window[0]:5.1f} to {window[1]:5.1f}: bow shock {shock}, magnetopause {nose}, flux {flux}")


def windows(times, nbr_windows=10):
    """Consecutive ones, with a dump in each half for a drift."""
    for window in pairwise(np.linspace(times[0], times[-1], nbr_windows + 1)):
        if all(np.any((times >= begin) & (times <= end)) for begin, end in halves(window)):
            yield window


def refuse_a_window_without_dumps(window, times):
    if window[0] < times[0] or window[1] > times[-1]:
        raise ValueError(f"window {window} goes beyond the dumps, t = {times[0]:g} to {times[-1]:g}")


def plot_maps(run, parameters, time, path):
    import matplotlib.pyplot as plt

    _, y_dipole, z_dipole = parameters.dipole.position
    fig, axes = plt.subplots(2, 2, figsize=(13, 13), layout="constrained")
    planes = (("y", "z", 2, z_dipole), ("z", "y", 1, y_dipole))
    for row, (across, normal, normal_axis, position) in zip(axes, planes, strict=True):
        box = {normal: slab(position)}
        density, B1 = run.GetNi(time).finest(box=box), run.GetB1(time).finest(box=box)
        mesh = np.meshgrid(density.x, density.y, density.z, indexing="ij")
        B = np.array([B1[component] for component in "xyz"]) + parameters.dipole.field(*mesh)
        (n,) = density.names
        extent = np.concatenate([density.x[[0, -1]], getattr(density, across)[[0, -1]]])
        for ax, name, values, largest in (
            (row[0], "n", density[n], 1.5 * compression()),
            (row[1], "|B|", np.linalg.norm(B, axis=0), 1.5 * references.ram_pressure_field(WIND.V)),
        ):
            image = ax.imshow(
                values.mean(axis=normal_axis).T, origin="lower", extent=extent, cmap="Blues", vmin=0.0, vmax=largest
            )
            fig.colorbar(image, ax=ax, label=name, shrink=0.7)
            ax.set(xlabel="x (d_i)", ylabel=f"{across} (d_i)")
    fig.suptitle(f"{parameters.name}, t = {time:g}, in the planes z and y of the dipole")
    fig.savefig(path, dpi=130)
    plt.close(fig)


def look(run_directory, window=None):
    parameters, run = DECK.load_parameters(run_directory), RunInParts(run_directory)
    times = run.times
    window = window or (times[-1] - (times[-1] - times[0]) / 5.0, times[-1])
    refuse_a_window_without_dumps(window, times)
    in_window = times[(times >= window[0]) & (times <= window[1])]

    history = equatorial_history(run, parameters, times)
    print(f"{parameters.name}, IMF {parameters.IMF}, R_M = {parameters.PLANET_RADIUS:g}, distances to the dipole in d_i")
    for part in windows(times):
        print_window(history, parameters, part)
    print("window")
    print_window(history, parameters, window)
    for name, angles in (("sides", TOWARDS_THE_SIDES), ("corners", TOWARDS_THE_CORNERS)):
        found = shock_from_axis(run, parameters, in_window, angles)
        print(f"  bow shock {CROSSING_AT:g} d_i ahead, towards the {name}: {np.round(found, 1)} from the axis")

    pictures = Path(run_directory) / "look"
    pictures.mkdir(exist_ok=True)
    plot_maps(run, parameters, times[-1], pictures / "maps.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("run_directory")
    parser.add_argument("--window", type=float, nargs=2, metavar=("FROM", "TO"))
    options = parser.parse_args()

    import matplotlib

    matplotlib.use("Agg")
    look(options.run_directory, options.window)


if __name__ == "__main__":
    main()
