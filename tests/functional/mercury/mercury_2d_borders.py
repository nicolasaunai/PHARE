#!/usr/bin/env python3
"""
Did the borders of the refined levels stay away from the slow fronts, dump by dump? For levels in bands nobody knows it
before the run (for boxes the budget says it):

    python3 mercury_2d_borders.py phare_outputs/mercury_2d/bands [--window 20 157] [--every 1]

For each refined level and each front, in cells of the coarser level: the distance from the slow part of the front to the
nearest border parallel to it, and the part of its slow points nearer than 5 cells, at the nose (45 degrees from the
wind or less, seen from the dipole) and beyond. The rule, and why: mercury_level_edges.py.

The fronts are read in the dumps, on rays from the dipole:
  bow shock      from outside, the first density over the middle of the jump of a planar shock
  magnetopause   from outside, the first place where the field in the plane is larger than Bz: with an IMF out of the plane
A front is slow under SLOWEST_FRONT_THAT_CROSSES, a speed along the ray, between the dumps before and after.
"""

import argparse
from dataclasses import dataclass

import mercury_analysis as analysis
import mercury_level_edges as level_edges
import numpy as np
from mercury_2d import load_parameters
from mercury_2d_look import read_frame
from mercury_parameters import Stair
from mercury_run_in_parts import RunInParts

SLOWEST_FRONT_THAT_CROSSES = 0.7  # V_A of the wind (milestone M6f)
DENSITY_AT_SHOCK = 1.8  # between the wind's, 1, and 2.6 to 3 behind
ANGLES = np.radians(np.arange(-80.0, 80.1, 2.0))  # from the wind
NOSE = np.radians(45.0)
RAY_STEP = 0.1  # d_i, less than half a cell of the finest level
SMOOTHED_RAYS = 5  # the normal of a front is the one of its mean over so many rays: noise is no direction


@dataclass(frozen=True)
class FrontOnRays:
    """Distances to the dipole [ray], NaN where the ray does not meet the front."""

    name: str
    distances: np.ndarray


def fronts_on_rays(frame, dipole):
    """The shock and the magnetopause of a dump."""
    outwards = np.arange(0.0, dipole[0], RAY_STEP)

    def on_rays(values):
        padded = analysis.on_rays(frame.x, frame.y, values, dipole, ANGLES, outwards)
        return padded[:, ::-1]

    def first_from_outside(name, is_inside):
        met = is_inside.any(axis=1)
        return FrontOnRays(name, np.where(met, outwards[::-1][is_inside.argmax(axis=1)], np.nan))

    in_plane = np.hypot(frame.B[0], frame.B[1]) - np.abs(frame.B[2])
    return (
        first_from_outside("bow shock", on_rays(frame.n) > DENSITY_AT_SHOCK),
        first_from_outside("magnetopause", on_rays(in_plane) > 0.0),
    )


def is_slow(before, after, elapsed):
    """On each ray. Where the front is not met in one of the dumps nothing says that it is fast."""
    return ~(np.abs(after.distances - before.distances) > SLOWEST_FRONT_THAT_CROSSES * elapsed)


def as_front(on_rays, dipole, rays):
    """The points of these rays, d_i from the planet's centre, 'dipole' being its place there too."""
    met = np.flatnonzero(np.isfinite(on_rays.distances))
    if met.size < SMOOTHED_RAYS:
        return level_edges.Front(on_rays.name, np.empty((0, 2)), np.empty((0, 2)))
    padded = np.pad(on_rays.distances[met], SMOOTHED_RAYS // 2, mode="edge")
    distances = np.convolve(padded, np.full(SMOOTHED_RAYS, 1.0 / SMOOTHED_RAYS), mode="valid")
    directions = np.stack([-np.cos(ANGLES[met]), np.sin(ANGLES[met])], axis=1)
    points = dipole + distances[:, None] * directions
    along = np.gradient(points, axis=0)
    normals = np.stack([-along[:, 1], along[:, 0]], axis=1) / np.linalg.norm(along, axis=1)[:, None]
    wanted = rays[met]
    return level_edges.Front(on_rays.name, points[wanted], normals[wanted])


def level_boxes(density, parameters, time, level):
    """The patches of a level, d_i from the planet's centre."""
    mesh = parameters.mesh_size_of(level)
    boxes = []
    for patch in density.level(level, time).patches:
        lower = np.array(patch.box.lower) * mesh - parameters.centre
        upper = (np.array(patch.box.upper) + 1) * mesh - parameters.centre
        boxes.append(Stair(begins=lower[0], ends=upper[0], south=lower[1], north=upper[1]))
    return boxes


def cells_to_borders(front, borders, coarse_mesh):
    """At each point of the front, to the nearest border parallel to it."""
    distances = [np.where(b.faces(front), b.distances_to(front.points), np.inf) for b in borders]
    return np.min(distances, axis=0) / coarse_mesh


def look(run_directory, window, every):
    parameters, run = load_parameters(run_directory), RunInParts(run_directory)
    times = run.times
    times = times[(times >= window[0]) & (times <= window[1])][::every]
    dipole_from_centre = np.subtract(parameters.dipole.position, parameters.centre)
    fronts = [fronts_on_rays(read_frame(run, time), parameters.dipole.position) for time in times]
    parts = {"nose": np.abs(ANGLES) <= NOSE, "beyond": np.abs(ANGLES) > NOSE}

    seen = {}
    for i, time in enumerate(times):
        before, after = max(i - 1, 0), min(i + 1, len(times) - 1)
        density = run.GetNi(time)
        for level in range(1, density.levelNbr(time)):
            boxes = level_boxes(density, parameters, time, level)
            borders = [b for b in level_edges.borders(boxes) if not on_domain_face(b, parameters)]
            for number, front in enumerate(fronts[i]):
                slow = is_slow(fronts[before][number], fronts[after][number], times[after] - times[before])
                for part, rays in parts.items():
                    slow_front = as_front(front, dipole_from_centre, slow & rays)
                    cells = cells_to_borders(slow_front, borders, parameters.mesh_size_of(level - 1))
                    seen.setdefault((level, front.name, part), []).append((time, cells, slow_front.points))
        print(f"t = {time:6.1f}  " + "  ".join(nearest(*key, dumps[-1]) for key, dumps in seen.items()), flush=True)
    return seen


def on_domain_face(border, parameters):
    """The end of the domain is not the border of a level."""
    domain = parameters.domain
    lower, upper = (-domain.upstream, -domain.half_width), (domain.downstream, domain.half_width)
    along_normal = border.normal.astype(bool)
    return bool(np.any(np.isclose(border.lower, lower)[along_normal] | np.isclose(border.lower, upper)[along_normal]))


def nearest(level, front, part, dump):
    _, cells, points = dump
    if cells.size == 0:
        return f"L{level} {front} {part}: fast"
    x, y = points[np.argmin(cells)]
    return f"L{level} {front} {part}: {np.min(cells):.1f} at ({x:.0f}, {y:.0f})"


def report(seen):
    wanted = level_edges.NEAREST_BORDER_CELLS
    for (level, front, part), dumps in seen.items():
        cells = np.concatenate([cells for _, cells, _ in dumps])
        if cells.size == 0:
            continue
        print(
            f"level {level}, {front}, {part}: {np.min(cells):.1f} cells of level {level - 1} to a parallel border at least, "
            f"{100 * np.mean(cells < wanted):.1f} % of the slow points under {wanted}"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("run")
    parser.add_argument("--window", type=float, nargs=2, default=(0.0, np.inf))
    parser.add_argument("--every", type=int, default=1, help="look at one dump out of so many")
    options = parser.parse_args()
    report(look(options.run, options.window, options.every))
