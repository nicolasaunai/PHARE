#!/usr/bin/env python3
"""
First look at a run of mercury_3d.py:

    python3 mercury_3d_look.py phare_outputs/mercury_3d/small3d [--window 40 60]

Prints, for each tenth of the time that the files hold and then for the window (default: the last third):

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

FARTHEST = 30.0  # d_i, beyond any shock ahead of the planet, before the inflow face
RAY_STEP = 0.25  # half a cell of level 1

CROSSING_AT = 4.0  # d_i ahead of the planet: there a shock with its nose at 17 is at the sides of level 1
TOWARDS_THE_SIDES = np.radians([0.0, 90.0, 180.0, 270.0])
TOWARDS_THE_CORNERS = TOWARDS_THE_SIDES + np.radians(45.0)
FARTHEST_FROM_AXIS = 45.0

FEWEST_FRAMES = 2  # for a drift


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
    return np.arange(parameters.planet.core_radius, farthest, RAY_STEP)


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


def boundaries(history, parameters, sector, window):
    """(bow shock, magnetopause) in a sector, distances to the dipole."""
    surface = np.sqrt(parameters.PLANET_RADIUS**2 - parameters.planet.dipole_north_offset**2)
    return analysis.subsolar_boundaries(
        history.times,
        -history.distances[::-1],
        history.n[:, sector, ::-1],
        history.J[:, sector, ::-1],
        window=window,
        x_centre=0.0,
        planet_radius=surface,
        expected_compression=compression(),
        margin=0.5 * (parameters.standoff - parameters.PLANET_RADIUS),
    )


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
            parameters.planet.core_radius,
            boundaries(history, parameters, sector, window)[1].distance,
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


def print_window(history, parameters, window):
    try:
        shock, magnetopause = boundaries(history, parameters, NOSE, window)
        flux = f"{dayside_flux(history, parameters, window):.0f}"
    except ValueError as nothing_found:
        print(f"  t = {window[0]:5.1f} to {window[1]:5.1f}: {nothing_found}")
        return
    print(
        f"  t = {window[0]:5.1f} to {window[1]:5.1f}: bow shock {shock.distance:.2f} (drift {shock.drift:+.2f}), "
        f"magnetopause {magnetopause.distance:.2f} (drift {magnetopause.drift:+.2f}), flux {flux}"
    )


def windows(times, nbr_windows=10):
    """Consecutive ones, with enough dumps in each half for a drift."""
    edges = np.linspace(times[0], times[-1], nbr_windows + 1)
    for window in pairwise(edges):
        middle = np.mean(window)
        halves = ((window[0], middle), (middle, window[1]))
        if all(np.any((times >= begin) & (times <= end)) for begin, end in halves):
            yield window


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
    parameters, run = DECK.load_parameters(run_directory), Run(str(run_directory))
    times = np.asarray(run.times("Ni"))
    window = window or (times[-1] - (times[-1] - times[0]) / 3.0, times[-1])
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
