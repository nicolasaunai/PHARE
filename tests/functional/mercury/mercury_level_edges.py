"""
The border of a refined level holds a front that is slow and parallel to it (milestone M6f of the campaign). Which
borders of a run are that near to a slow front?

    slow_fronts(parameters)                        the magnetopause, the standing bow shock, its nose on its way out
    borders(stairs)                                the outline of a refined level
    cells_to_front(front, stairs, coarse_mesh)     the number to read: NEAREST_BORDER_CELLS or more is clear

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

from dataclasses import dataclass
from itertools import pairwise
from math import inf

import mercury_references as references
import numpy as np

NEAREST_BORDER_CELLS = 5.0  # of the coarser level, on either side
SMALLEST_COSINE_WHEN_PARALLEL = np.cos(np.radians(50.0))
NOSE_ON_ITS_WAY_OUT = "nose of the bow shock on its way out"
# When the wind's field reconnects the magnetopause moves in, by a tenth or two: expected, not measured
ERODED_MAGNETOPAUSE, SMALLEST_ERODED_SIZE = "eroded magnetopause", 0.8
FRONT_SAMPLING = 0.1  # d_i, less than half a cell of the finest level


@dataclass(frozen=True)
class Front:
    """A front that is slow or stands: points, d_i from the planet's centre, and its normal at each. Arrays
    [point, (x, y)]."""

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


@dataclass(frozen=True)
class Border:
    """A side of a refined level, along x or along y."""

    lower: tuple
    upper: tuple

    @property
    def normal(self):
        along_y = self.lower[0] == self.upper[0]
        return np.array((1.0, 0.0) if along_y else (0.0, 1.0))

    def distances_to(self, points):
        nearest = np.clip(points, self.lower, self.upper)
        return np.hypot(*(points - nearest).T)

    def faces(self, front):
        """At each point of the front: is it parallel to this border?"""
        return np.abs(front.normals @ self.normal) > SMALLEST_COSINE_WHEN_PARALLEL


def borders(stairs):
    """Of the union of stairs that follow each other along x: what two of them share is not a border."""
    yield Border((stairs[0].begins, stairs[0].south), (stairs[0].begins, stairs[0].north))
    yield Border((stairs[-1].ends, stairs[-1].south), (stairs[-1].ends, stairs[-1].north))
    for stair in stairs:
        for y in (stair.south, stair.north):
            yield Border((stair.begins, y), (stair.ends, y))
    for stair, following in pairwise(stairs):
        for ends in ((stair.south, following.south), (stair.north, following.north)):
            if ends[0] != ends[1]:
                yield Border((stair.ends, min(ends)), (stair.ends, max(ends)))


def cells_to_front(front, stairs, coarse_mesh):
    """From the front to the nearest border parallel to it, in cells of the coarser level."""
    distances = (
        np.min(border.distances_to(front.points)[border.faces(front)], initial=inf)
        for border in borders(stairs)
    )
    return min(distances) / coarse_mesh
