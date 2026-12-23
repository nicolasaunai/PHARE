#!/usr/bin/env python3
"""
Reconnection in a 2D run with a southward field, for the case 'southward' of mercury_2d.py.

    python3 mercury_reconnection.py phare_outputs/mercury_2d/southward [--window 100 157]

In 2D the field in the plane is B = curl(A_z z), its lines are the lines of constant A_z, and
dA_z/dt = -Ez. The gauge is the wind's: A_z falls at V b on the inflow face, which holds Ez = V b. So

  * the rate of reconnection at an X point is Ez there, -dA_z/dt following the point;
  * in a steady state both X points have the rate V b of the wind, whatever breaks the lines. The rate then
    says that the state is steady, nothing on the physics of the X point.

The two X points are saddles of A_z.

  day     ahead of the planet A_z has a maximum along x on each row, where By changes sign: a ridge. Islands are its
          maxima, X points its minima. The one of the lowest A_z has reconnected the most.
  tail    the same behind the planet: a maximum along y on each column, where Bx changes sign.

A_z comes from the fields of level 0, on the faces of its cells: where a finer level is, they are its means, and hold the
same flux. So its places are known to 1 cell of level 0, its values to the round-off of the files.
"""

import argparse
from dataclasses import dataclass
from pathlib import Path

import mercury_analysis as analysis
import numpy as np
from mercury_2d import load_parameters
from mercury_parameters import OUTFLOW_LAYER_THICKNESS, PLANET_RADIUS, WIND

from pyphare.pharesee.run import Run

# Where the X points are looked for, around the dipole's equator. Beyond, on the day side, the ridge goes down into the
# cusps. An X point on the edge of these windows is not one: XPoint.on_edge
DAY_HALF_HEIGHT = PLANET_RADIUS
TAIL_HALF_HEIGHT = 2.0 * PLANET_RADIUS


@dataclass(frozen=True)
class FluxFunction:
    """A_z on the nodes of level 0, indexed [x, y]."""

    x: np.ndarray
    y: np.ndarray
    A_z: np.ndarray

    def at(self, x, y):
        """On the nearest node."""
        return self.A_z[np.argmin(np.abs(self.x - x)), np.argmin(np.abs(self.y - y))]


@dataclass(frozen=True)
class XPoint:
    x: float
    y: float
    A_z: float
    on_edge: bool  # of the window where it was looked for


# ------------------------------------------------------------------------------ the flux function


def nodes(parameters):
    return tuple(np.arange(cells + 1) * parameters.mesh_size for cells in parameters.cells)


def flux_function(Bx, By, parameters, time):
    """From the normal fields on the faces of the cells: Bx = dA_z/dy, By = -dA_z/dx. 0 at t = 0 on the first node."""

    def integral(field, axis):
        start = np.zeros_like(np.take(field, [0], axis=axis))
        return np.concatenate([start, np.cumsum(field * parameters.mesh_size, axis=axis)], axis=axis)

    along_the_inflow_face = integral(Bx[0], axis=0)
    fallen = WIND.V * parameters.southward_IMF * time
    A_z = along_the_inflow_face - integral(By, axis=0) - fallen
    return FluxFunction(*nodes(parameters), A_z)


def read_flux_function(run, parameters, time):
    B = run.GetB(time, all_primal=False)
    return flux_function(*(_on_level_0(B, time, name) for name in ("Bx", "By")), parameters, time)


def _on_level_0(hierarchy, time, name):
    """The values of a field of the mesh on the whole box, its patches put together."""
    patches = [patch.patch_datas[name] for patch in hierarchy.level(0, time).patches]
    sizes = [data[data.box].shape for data in patches]
    ends = [data.box.lower + size for data, size in zip(patches, sizes, strict=True)]
    whole = np.full(np.max(ends, axis=0), np.nan)
    for data, end in zip(patches, ends, strict=True):
        whole[tuple(slice(*span) for span in zip(data.box.lower, end))] = data[data.box]
    return whole


# ---------------------------------------------------------------------------------- the X points


def _dipole_place(parameters):
    return parameters.dipole.position


def _lowest_of_the_ridge(A_z, across):
    """Indices (i, j) of the lowest of the maxima along the axis 'across'."""
    ridge = np.max(A_z, axis=across)
    along = np.argmin(ridge)
    top = np.argmax(np.take(A_z, along, axis=1 - across))
    return (top, along) if across == 0 else (along, top)


def _x_point(flux, across, in_x, in_y, hidden=None):
    """In the window of the masks in_x, in_y, without the 'hidden' nodes."""
    x, y = flux.x[in_x], flux.y[in_y]
    A_z = flux.A_z[np.ix_(in_x, in_y)]
    if hidden is not None:
        A_z = np.where(hidden[np.ix_(in_x, in_y)], -np.inf, A_z)
    i, j = _lowest_of_the_ridge(A_z, across)
    along, last = (j, y.size - 1) if across == 0 else (i, x.size - 1)
    return XPoint(x[i], y[j], A_z[i, j], on_edge=along in (0, last))


def day_x_point(flux, parameters):
    """On the surface if no closed flux is left ahead of the planet."""
    x_centre, y_centre = parameters.centre
    x, y = np.meshgrid(flux.x, flux.y, indexing="ij")
    in_planet = np.hypot(x - x_centre, y - y_centre) < PLANET_RADIUS
    _, y_dipole = _dipole_place(parameters)
    near_equator = np.abs(flux.y - y_dipole) <= DAY_HALF_HEIGHT
    return _x_point(flux, 0, flux.x <= x_centre, near_equator, hidden=in_planet)


def tail_x_point(flux, parameters):
    x_dipole, y_dipole = _dipole_place(parameters)
    layer_begins = flux.x[-1] - OUTFLOW_LAYER_THICKNESS
    behind = (flux.x > x_dipole + PLANET_RADIUS) & (flux.x < layer_begins)
    return _x_point(flux, 1, behind, np.abs(flux.y - y_dipole) <= TAIL_HALF_HEIGHT)


def closed_day_flux(flux, parameters):
    """Between the day X point and the surface, on the dipole's equator."""
    x_dipole, y_dipole = _dipole_place(parameters)
    offset = y_dipole - parameters.centre[1]
    x_surface = x_dipole - np.sqrt(PLANET_RADIUS**2 - offset**2)
    on_equator = flux.A_z[:, np.argmin(np.abs(flux.y - y_dipole))]
    on_surface = np.interp(x_surface, flux.x, on_equator)
    return max(day_x_point(flux, parameters).A_z - on_surface, 0.0)


# -------------------------------------------------------------------------------------- in time


@dataclass(frozen=True)
class History:
    times: np.ndarray
    day: list  # XPoint at each time
    tail: list
    closed_day_flux: np.ndarray

    def _rate(self, x_points):
        return -np.gradient(np.array([point.A_z for point in x_points]), self.times)

    @property
    def day_rate(self):
        return self._rate(self.day)

    @property
    def tail_rate(self):
        return self._rate(self.tail)

    @property
    def open_flux(self):
        """From the planet to the wind, in each lobe, but for a constant: the flux the day side has opened and the tail
        has not closed."""
        return np.array([tail.A_z - day.A_z for day, tail in zip(self.day, self.tail, strict=True)])


def history(times, fluxes, parameters):
    day, tail, closed = [], [], []
    for flux in fluxes:
        day.append(day_x_point(flux, parameters))
        tail.append(tail_x_point(flux, parameters))
        closed.append(closed_day_flux(flux, parameters))
    return History(np.asarray(times), day, tail, np.array(closed))


def mean_rate(times, x_points, window):
    """Slope of a straight line through their A_z over the window. An island that leaves changes A_z by 10 or so: give
    it 40 / Omega_ci or more."""
    inside = np.flatnonzero((times >= window[0]) & (times <= window[1]))
    on_edge = sum(x_points[i].on_edge for i in inside)
    if on_edge:
        raise ValueError(f"{on_edge} of {inside.size} X points are on the edge of the window where they are looked for")
    slope, _ = np.polyfit(times[inside], [x_points[i].A_z for i in inside], 1)
    return -slope


# ------------------------------------------------------------------------------------- budgets


def mass_budget(run, parameters, times):
    """(mass in the box, residual of its budget) at each time."""
    mesh = (parameters.mesh_size,) * 2
    every = 2 ** (parameters.nbr_levels - 1)  # nodes of the finest level from one node of level 0 to the next
    contents, outward = [], []
    for time in times:
        n = run.GetNi(time).finest().data[::every, ::every]
        V = run.GetVi(time).finest()
        contents.append(analysis.box_content(n, mesh))
        outward.append(analysis.outward_flux([n * V[axis][::every, ::every] for axis in "xy"], mesh))
    absorbed = run.GetAbsorbedIons("protons")
    absorbed_mass = np.interp(times, absorbed.times, absorbed.mass)
    return np.array(contents), analysis.budget_residual(times, contents, outward, absorbed_mass)


def magnetic_power(run, parameters, time):
    """(lost in the planet, given to the plasma): the integrals of J.E in and out of the planet, on level 0."""
    every = 2 ** (parameters.nbr_levels - 1)
    J, E = run.GetJ(time).finest(), run.GetE(time).finest()
    J_dot_E = sum(J[axis] * E[axis] for axis in "xyz")[::every, ::every]
    x, y = np.meshgrid(*nodes(parameters), indexing="ij")
    in_planet = np.hypot(x - parameters.centre[0], y - parameters.centre[1]) < PLANET_RADIUS
    cell = parameters.mesh_size**2
    return np.sum(J_dot_E[in_planet]) * cell, np.sum(J_dot_E[~in_planet]) * cell


# -------------------------------------------------------------------------------------- command


def print_table(found, parameters, every=5):
    x_centre, y_centre = parameters.centre
    print("    t  day: rate      x      y  tail: rate      x      y  closed ahead  open flux   (* on the edge)")
    for i in range(0, found.times.size, every):
        columns = [f"{found.times[i]:5.0f}"]
        for rate, x_point in ((found.day_rate[i], found.day[i]), (found.tail_rate[i], found.tail[i])):
            mark = "*" if x_point.on_edge else " "
            columns.append(f"{rate:9.2f} {x_point.x - x_centre:6.1f} {x_point.y - y_centre:6.1f}{mark}")
        opened = found.open_flux[i] - found.open_flux[0]
        print(" ".join([*columns, f"{found.closed_day_flux[i]:12.1f} {opened:10.1f}"]))


def print_window(found, parameters, window):
    wind = WIND.V * parameters.southward_IMF
    print(f"t = {window[0]:g} to {window[1]:g}, the wind brings {wind:g}")
    for name, x_points in (("day", found.day), ("tail", found.tail)):
        try:
            rate = mean_rate(found.times, x_points, window)
        except ValueError as no_x_point:
            print(f"  {name:4s} no rate: {no_x_point}")
            continue
        print(f"  {name:4s} rate {rate:.2f} = {rate / wind:.2f} of the wind's")


def plot_history(found, parameters, path):
    import matplotlib.pyplot as plt

    fig, (rates, places, fluxes) = plt.subplots(3, 1, sharex=True, figsize=(8, 9), layout="constrained")
    for name, colour, rate, x_points in (
        ("day side", "C0", found.day_rate, found.day),
        ("tail", "C1", found.tail_rate, found.tail),
    ):
        rates.plot(found.times, rate, color=colour, label=name)
        distance = [abs(point.x - parameters.centre[0]) for point in x_points]
        places.plot(found.times, distance, color=colour)
    rates.axhline(WIND.V * parameters.southward_IMF, color="0.4", ls="--", lw=1, label="wind, V b")
    rates.set_ylabel("Ez at the X point")
    rates.legend()
    places.axhspan(0, PLANET_RADIUS, color="0.85")
    places.set_ylabel("X points along x, from the centre (d_i)")
    fluxes.plot(found.times, found.closed_day_flux, color="C0", label="closed, ahead of the planet")
    fluxes.plot(found.times, found.open_flux - found.open_flux[0], color="C2", label="open, since t = 0")
    fluxes.set_ylabel("flux")
    fluxes.set_xlabel("t (1 / Omega_ci)")
    fluxes.legend()
    rates.set_title(parameters.name)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def look(run_directory, window=None):
    parameters, run = load_parameters(run_directory), Run(str(run_directory))
    pictures = Path(run_directory) / "look"
    pictures.mkdir(exist_ok=True)
    times = np.asarray(run.times("B"))
    window = window or (0.75 * times[-1], times[-1])

    found = history(times, (read_flux_function(run, parameters, time) for time in times), parameters)
    print_table(found, parameters)
    print_window(found, parameters, window)
    in_planet, to_plasma = magnetic_power(run, parameters, times[-1])
    print(f"J.E at the last time: {in_planet:.0f} in the planet, {to_plasma:.0f} outside")
    contents, residual = mass_budget(run, parameters, times)
    print(f"mass in the box {contents[0]:.0f} -> {contents[-1]:.0f}, budget open by {residual[-1]:.0f}")
    plot_history(found, parameters, pictures / "reconnection.png")
    return found


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("run_directory")
    parser.add_argument("--window", type=float, nargs=2, metavar=("FROM", "TO"))
    options = parser.parse_args()

    import matplotlib

    matplotlib.use("Agg")
    look(options.run_directory, options.window)


if __name__ == "__main__":
    main()
