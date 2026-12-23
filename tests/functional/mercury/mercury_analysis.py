"""
Measurements on plain numpy arrays: where the boundaries are, what the Hall limiter does, budgets.

Subsolar line: the line through the planet's centre along the wind, x increasing downstream, cut
at the planet's surface. Along it:

  bow shock     the first point met from the wind where the density has made half of its jump,
                n = n_wind (1 + r) / 2, r being the expected compression.
  magnetopause  the maximum of |J|, away from the shock ramp and from the surface.

J is curl B1: the dipole's own discrete curl must not enter it.
Both are read on a profile averaged in time. A position without its drift says nothing about a
steady state, so SubsolarBoundary gives both.
"""

from dataclasses import dataclass

import numpy as np

# ---------------------------------------------------------------------------- subsolar boundaries


def bow_shock_position(x, n, n_wind, expected_compression):
    """x of the first half-jump of density, linear between two points."""
    threshold = 0.5 * n_wind * (1.0 + expected_compression)
    above = np.flatnonzero(n > threshold)
    if above.size == 0 or above[0] == 0:
        raise ValueError(f"the density does not cross {threshold:.2f} along the subsolar line")
    first = above[0]
    fraction = (threshold - n[first - 1]) / (n[first] - n[first - 1])
    return x[first - 1] + fraction * (x[first] - x[first - 1])


def magnetopause_position(x, J_magnitude, x_shock, x_surface, margin):
    """x of the largest |J| between the shock and the surface, 'margin' away from both. The
    margin must cover the shock ramp and overshoot, and the cells where density goes to zero."""
    between = np.flatnonzero((x > x_shock + margin) & (x < x_surface - margin))
    if between.size < 3:
        raise ValueError("no point between the bow shock and the surface: is margin too large?")
    peak = between[np.argmax(J_magnitude[between])]
    if peak in (between[0], between[-1]):
        raise ValueError(
            "the largest |J| is at the edge of the searched interval: "
            "this is the shock or the surface, not the magnetopause"
        )
    return _parabola_top(x, J_magnitude, peak)


def magnetopause_at_density_drop(distances, n, J_magnitude, *, shock, surface, n_wind=1.0, reach=2.5):
    """Distance of the largest |J| within 'reach' of the place where the density, on the way in from the shock, falls below
    the wind's. A strong field of the sheath or an overshoot of the shock can carry more current than the magnetopause:
    they are not where the density falls. Increasing distances."""
    emptied = np.flatnonzero((n < n_wind) & (distances > surface) & (distances < shock))
    if emptied.size == 0:
        raise ValueError("the density stays above the wind's from the bow shock to the surface")
    drop = distances[emptied[-1]]
    if drop >= shock - reach:
        raise ValueError("the density falls right behind the bow shock")
    searched = np.flatnonzero((distances > surface) & (np.abs(distances - drop) <= reach))
    peak = searched[np.argmax(J_magnitude[searched])]
    if peak in (searched[0], searched[-1]):
        raise ValueError("the largest |J| is not at the density drop: the shock's or the surface's is larger")
    return _parabola_top(distances, J_magnitude, peak)


def _parabola_top(x, values, peak):
    """The top of the parabola through the peak and its two neighbours, on a uniform mesh."""
    before, top, after = values[peak - 1 : peak + 2]
    shift = 0.5 * (before - after) / (before - 2.0 * top + after)
    return x[peak] + shift * (x[peak + 1] - x[peak])


@dataclass(frozen=True)
class SubsolarBoundary:
    """A distance to the planet's centre: over the whole window, and how much it moved from the
    first to the second half of it. Steady means drift small compared with the distance."""

    distance: float
    drift: float


def time_averaged(times, profiles, t_start, t_end):
    """Mean over t_start <= t <= t_end of profiles[time, ...], for dumps evenly spaced in time."""
    in_window = (times >= t_start) & (times <= t_end)
    if not np.any(in_window):
        raise ValueError(f"no dump between {t_start:g} and {t_end:g}")
    return np.mean(np.asarray(profiles)[in_window], axis=0)


def subsolar_boundaries(
    times, x, n, J_magnitude, *, window, x_centre, planet_radius, expected_compression, margin,
    n_wind=1.0,
):  # fmt: skip
    """(bow shock, magnetopause) as SubsolarBoundary, from profiles n[time, x], J_magnitude[time, x]
    on the subsolar line. window = (t_start, t_end)."""

    def positions(t_start, t_end):
        mean_n = time_averaged(times, n, t_start, t_end)
        mean_J = time_averaged(times, J_magnitude, t_start, t_end)
        x_shock = bow_shock_position(x, mean_n, n_wind, expected_compression)
        x_surface = x_centre - planet_radius
        x_magnetopause = magnetopause_position(x, mean_J, x_shock, x_surface, margin)
        return np.array([x_shock, x_magnetopause])

    t_start, t_end = window
    t_middle = 0.5 * (t_start + t_end)
    distances = x_centre - positions(t_start, t_end)
    drifts = positions(t_start, t_middle) - positions(t_middle, t_end)
    return tuple(SubsolarBoundary(*boundary) for boundary in zip(distances, drifts))


# ------------------------------------------------------------------------------ the Hall limiter


def hall_density(n, B_magnitude, limiter_constant, n_floor):
    """The density the Hall current is divided by: max(n, n_floor, C |B|), B the total field."""
    return np.maximum(np.maximum(n, n_floor), limiter_constant * B_magnitude)


def limiter_active(n, B_magnitude, limiter_constant, n_floor):
    """Where the Hall term is not the physical one."""
    return hall_density(n, B_magnitude, limiter_constant, n_floor) > n


def lost_JxB_fraction(n, J, B, limiter_constant, n_floor, region=None):
    """Part of the force |J x B| that the ions do not get, summed over 'region' (a boolean map,
    default everywhere). They get n E_Hall = (n / n_Hall) J x B. J, B have shape (3, points). Leave
    the planet out of 'region': a cell without ions counts as a force entirely lost."""
    force = np.linalg.norm(np.cross(J, B, axis=0), axis=0)
    B_magnitude = np.linalg.norm(B, axis=0)
    lost = (1.0 - n / hall_density(n, B_magnitude, limiter_constant, n_floor)) * force
    if region is not None:
        force, lost = force[region], lost[region]
    total = np.sum(force)
    return np.sum(lost) / total if total > 0 else 0.0


# ------------------------------------------------------------------------------- budgets of a box


def box_content(density, mesh_size):
    """Integral of a node-centred density over the box its nodes span (trapezoidal rule)."""
    content = density
    for dx in reversed(mesh_size):  # the last axis is integrated first
        content = 0.5 * dx * np.sum(content[..., 1:] + content[..., :-1], axis=-1)
    return content


def outward_flux(flux, mesh_size):
    """Integral over the faces of the box of a node-centred flux, flux[direction] being its
    component along each resolved direction."""
    total = 0.0
    for direction in range(len(mesh_size)):
        along_face = [d for i, d in enumerate(mesh_size) if i != direction]
        upper = box_content(np.take(flux[direction], -1, axis=direction), along_face)
        lower = box_content(np.take(flux[direction], 0, axis=direction), along_face)
        total += upper - lower
    return total


def budget_residual(times, contents, outward_fluxes, absorbed=None):
    """content(t) - content(0) + what left through the faces + what the planet absorbed, at each
    time. Zero for a conserved quantity. 'absorbed' is cumulated since the first time."""
    times, contents, fluxes = (
        np.asarray(a, dtype=float) for a in (times, contents, outward_fluxes)
    )
    mean_flux = 0.5 * (fluxes[1:] + fluxes[:-1])
    left = np.concatenate([[0.0], np.cumsum(mean_flux * np.diff(times))])
    absorbed = 0.0 if absorbed is None else np.asarray(absorbed) - absorbed[0]
    return contents - contents[0] + left + absorbed


# ----------------------------------------------------------------------------------- along rays


def on_rays(first_axis, second_axis, values, origin, angles, distances):
    """values[..., first, second] of a plane, read at [..., angle, distance] from 'origin', linear between the points.
    Angles in radians, 0 towards decreasing 'first_axis': the wind, if it is x."""
    from scipy.interpolate import RegularGridInterpolator

    first = origin[0] - np.outer(np.cos(angles), distances)
    second = origin[1] + np.outer(np.sin(angles), distances)
    # the interpolator wants the axes of the plane first
    read = RegularGridInterpolator((first_axis, second_axis), np.moveaxis(values, (-2, -1), (0, 1)))
    return np.moveaxis(read((first, second)), (0, 1), (-2, -1))


def flux_through_sector(distances, normal_field, opening, inner, outer):
    """Integral of the normal field, a profile along the distance, over the sector of a plane between two radii. The
    trapezoidal rule, ends included."""
    r = np.concatenate([[inner], distances[(distances > inner) & (distances < outer)], [outer]])
    B = np.interp(r, distances, normal_field)
    return opening * np.trapezoid(B * r, r)
