"""
The border of a refined level holds a front that is slow and parallel to it (milestone M6f of the campaign). Which
borders of a run are that near to a slow front?

    slow_fronts(parameters)                        2D: the magnetopause, the standing bow shock, its nose on its way out
    slow_fronts_3d(parameters)                     3D: the magnetopause, the nose of the bow shock in three places
    borders(boxes)                                 the outline of a refined level, 2D or 3D
    cells_to_front(front, boxes, coarse_mesh)      the number to read: NEAREST_BORDER_CELLS or more is clear
    angle_where_it_crosses(front, boxes)           between a front and the border it leaves the level through; 50 or
                                                   more is no obstacle

Why. Each level closes the pressure of its ions with its own value on the edge node. The two differ, and the
difference is a force that nobody receives back. On planar shocks it was felt from 1.5 coarse cells before the edge to
3.5 behind, and held fronts slower than about 0.5 V_A. For a magnetopause it is the formula that says so, no run did.

"Parallel" means here that the normals of the front and of the border are less than 50 degrees apart. The formula only
has derivatives along the normal of the border, so the force goes like the square of the cosine and its part along the
normal of the front like the cube, a quarter at 50 degrees. The limit is a choice, above 45 so that a front in diagonal
is parallel to both kinds of borders. A front may go through a border that lies across it.

Of the shock on its way out only the nose is looked at. The rows 10 to 20 d_i beside it slow down nearer to the planet,
27 to 29 d_i ahead of it, and no edge can be 5 cells from them and from the magnetopause too:
see 'showcase' in README.md.
"""

from collections.abc import Iterator
from dataclasses import dataclass
from itertools import pairwise
from math import inf

import mercury_references as references
import numpy as np

NEAREST_BORDER_CELLS = 5.0  # of the coarser level, on either side
PARALLEL_BELOW = 50.0  # degrees between the normals
SMALLEST_COSINE_WHEN_PARALLEL = np.cos(np.radians(PARALLEL_BELOW))
NOSE_ON_ITS_WAY_OUT = "nose of the bow shock on its way out"
# When the wind's field reconnects the magnetopause moves in, by a tenth or two: expected, not measured
ERODED_MAGNETOPAUSE, SMALLEST_ERODED_SIZE = "eroded magnetopause", 0.8
FRONT_SAMPLING = 0.1  # d_i, less than half a cell of the finest level
CROSSING = 0.5  # d_i: a point of a front this near to a border is on it
ANGLES_AROUND_THE_AXIS = 180  # a multiple of 4: a surface of revolution is nearest to the sides of a box at 0, 90...


@dataclass(frozen=True)
class Front:
    """A front that is slow or stands: points, d_i from the planet's centre, and its normal at each. Arrays
    [point, (x, y)] or [point, (x, y, z)]."""

    name: str
    points: np.ndarray
    normals: np.ndarray

    @classmethod
    def along(cls, name, corners):
        points, normals = [], []
        for begin, end in pairwise(np.asarray(corners, dtype=float)):
            side = end - begin
            length = np.hypot(*side)
            fractions = np.linspace(0.0, 1.0, 2 + int(length / FRONT_SAMPLING))
            points.append(begin + fractions[:, None] * side)
            normals.append(np.tile((-side[1] / length, side[0] / length), (fractions.size, 1)))
        return cls(name, np.concatenate(points), np.concatenate(normals))

    @classmethod
    def of_revolution(cls, name, profile, axis):
        """'profile': its corners (x, distance to the axis). 'axis': (y, z) of this axis, along x."""
        meridian = cls.along(name, profile)
        around = np.linspace(0.0, 2.0 * np.pi, ANGLES_AROUND_THE_AXIS, endpoint=False)

        def turned(along_meridian):
            x, outwards = along_meridian.T
            components = (
                np.outer(x, np.ones_like(around)),
                np.outer(outwards, np.cos(around)),
                np.outer(outwards, np.sin(around)),
            )
            return np.stack([component.ravel() for component in components], axis=1)

        return cls(name, turned(meridian.points) + (0.0, *axis), turned(meridian.normals))

    def facing_the_wind(self):
        """The part whose normal is parallel to the wind and to no other direction."""
        towards_the_wind = np.abs(self.normals[:, 0])
        across_the_wind = np.linalg.norm(self.normals[:, 1:], axis=1)
        faces_it = (towards_the_wind > SMALLEST_COSINE_WHEN_PARALLEL) & (
            across_the_wind < SMALLEST_COSINE_WHEN_PARALLEL
        )
        return Front(f"nose of the {self.name}", self.points[faces_it], self.normals[faces_it])


def slow_fronts(parameters):
    """Those of MeasuredFronts2D. For another standoff they are taken to grow like it, around the dipole: assumed, not
    measured."""
    measured = references.MeasuredFronts2D
    dipole = np.array(measured.DIPOLE)
    size = parameters.standoff / measured.STANDOFF

    def at_this_standoff(points, eroded_to=1.0):
        return dipole + eroded_to * size * (np.array(points) - dipole)

    nose_on_its_way_out = [(-measured.BOW_SHOCK_NOSE_SLOW_AT, measured.DIPOLE[1])]
    fronts = (
        Front.along("magnetopause", at_this_standoff(measured.MAGNETOPAUSE)),
        Front.along("standing bow shock", at_this_standoff(measured.BOW_SHOCK)),
        Front(NOSE_ON_ITS_WAY_OUT, at_this_standoff(nose_on_its_way_out), np.array([(-1.0, 0.0)])),
    )
    if parameters.southward_IMF == 0.0:
        return fronts
    eroded = at_this_standoff(measured.MAGNETOPAUSE, eroded_to=SMALLEST_ERODED_SIZE)
    return (*fronts, Front.along(ERODED_MAGNETOPAUSE, eroded))


def slow_fronts_3d(parameters):
    """Published shapes, not measured by these runs. The magnetopause where the start puts it, and where a blunt one would
    be. Of the bow shock, its nose alone, where no side of a level is parallel to it: how its flanks leave the level is for
    angle_where_it_crosses."""
    shapes, axis = references.PublishedFronts3D, axis_of_the_fronts(parameters)
    standoffs = (parameters.standoff, shapes.BLUNT_OVER_PLANE_STANDOFF * parameters.standoff)
    magnetopauses = [
        Front.of_revolution(f"magnetopause at {standoff:.1f}", shapes.magnetopause(standoff), axis)
        for standoff in standoffs
    ]
    return (*magnetopauses, *(shock.facing_the_wind() for shock in bow_shocks_3d(parameters)))


def bow_shocks_3d(parameters):
    """For the nearest, the expected and the farthest nose."""
    shapes = references.PublishedFronts3D
    noses = [nose * parameters.PLANET_RADIUS for nose in shapes.BOW_SHOCK_NOSES]
    axis = axis_of_the_fronts(parameters)
    return [
        Front.of_revolution(f"bow shock at {nose:.1f}", shapes.bow_shock(nose), axis) for nose in noses
    ]


def axis_of_the_fronts(parameters):
    """(y, z) of the line along the wind through the dipole."""
    return (0.0, parameters.planet.dipole_north_offset)


@dataclass(frozen=True)
class Border:
    """A side of a refined level, or a piece of it: flat along one direction, where 'lower' and 'upper' are the same."""

    lower: tuple
    upper: tuple

    @property
    def normal(self):
        return np.equal(self.lower, self.upper).astype(float)

    def distances_to(self, points):
        nearest = np.clip(points, self.lower, self.upper)
        return np.hypot.reduce(points - nearest, axis=1)

    def faces(self, front):
        """At each point of the front: is it parallel to this border?"""
        return np.abs(front.normals @ self.normal) > SMALLEST_COSINE_WHEN_PARALLEL


def borders(boxes) -> Iterator[Border]:
    """Of the union of boxes: what two of them share is not a border."""
    corners = np.array([(box.lower, box.upper) for box in boxes], dtype=float)
    # the mesh made by all the sides of the boxes: each of its cells is in the level or out of it
    edges = [np.unique(along_direction) for along_direction in np.moveaxis(corners, -1, 0)]
    in_level = np.pad(_cells_in_a_box(edges, corners), 1)
    for direction in range(len(edges)):
        for place in np.argwhere(np.diff(in_level, axis=direction)):
            yield _face_of_mesh(edges, direction, place)


def _cells_in_a_box(edges, corners):
    centres = np.meshgrid(*(0.5 * (e[1:] + e[:-1]) for e in edges), indexing="ij")
    centres = np.stack(centres, axis=-1)
    return np.any(
        [np.all((centres > lower) & (centres < upper), axis=-1) for lower, upper in corners], axis=0
    )


def _face_of_mesh(edges, normal_direction, place):
    """Between two cells of the mesh along 'normal_direction'. 'place' counts one cell more, before the first, in the
    other directions."""
    lower, upper = [], []
    for direction, (edge, index) in enumerate(zip(edges, place, strict=True)):
        lower.append(edge[index if direction == normal_direction else index - 1])
        upper.append(edge[index])
    return Border(tuple(lower), tuple(upper))


def cells_to_front(front, boxes, coarse_mesh):
    """From the front to the nearest border parallel to it, in cells of the coarser level."""
    distances = (
        np.min(border.distances_to(front.points)[border.faces(front)], initial=inf)
        for border in borders(boxes)
    )
    return min(distances) / coarse_mesh


def angle_where_it_crosses(front, boxes):
    """Degrees between the normals of the front and of the border it goes through, the smallest one. A border with 90
    is no obstacle, with 0 it lies along the front. NaN if the front stays in the level or out of it."""
    cosines = [
        np.max(np.abs(front.normals @ border.normal)[border.distances_to(front.points) < CROSSING], initial=0.0)
        for border in borders(boxes)
    ]
    largest_cosine = max(cosines)
    return np.degrees(np.arccos(largest_cosine)) if largest_cosine > 0.0 else np.nan
