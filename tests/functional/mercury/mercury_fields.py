"""
Magnetic field and plasma around Mercury, as plain functions a PHARE deck can use.

Frame. The wind blows along +x. North is the last resolved direction: y in 2D, z in 3D. With
respect to the usual Mercury frame (x to the Sun, z north), 3D is turned by 180 degrees around z.

Dipole. Directed southward, so the field points north at the equator, where B = M / r^d, d = 2 or
3 dimensions ("strength" M). PHARE's DipoleExternalField wants a moment m with another factor:

    2D  A_z = (m x r)_z / (2 pi r^2)     m = (0, -2 pi M)      A_z = +M x / r^2
    3D  A   = (m x r)   / (4 pi r^3)     m = (0, 0, -4 pi M)   A   =  M (y, -x, 0) / r^3

(src/core/models/external_field_updater_dipole.hpp). Inside its 'radius' the field is uniform.

Image-dipole start. A plane x = x_plane stands upstream of the planet. Upstream, the total field
is the IMF. Downstream it is the planet's dipole plus the same dipole mirrored by the plane, so
that no field line crosses the plane. PHARE evolves B1 = B_total - B0. Everything derives from

    A1 = taper(r) (A_total - A_dipole - grad chi)

See ImageDipoleStart, and derive_start_field.py for the sympy version.
"""

from collections.abc import Callable
from dataclasses import dataclass
from functools import lru_cache
from math import pi, prod, sqrt
from typing import Optional

import numpy as np

# ---------------------------------------------------------------------------- the planet's dipole


@dataclass(frozen=True)
class Planet:
    """Centre and radii, in d_i. The number of coordinates of the centre is the dimension."""

    centre: tuple
    radius: float
    core_radius: float
    dipole_north_offset: float = 0.0

    def __post_init__(self):
        if self.ndim not in (2, 3):
            raise ValueError(f"a planet is 2D or 3D, got the centre {self.centre}")
        if not 0 < self.core_radius < self.radius:
            raise ValueError(
                f"need 0 < core_radius < radius, got {self.core_radius} and {self.radius}"
            )

    @property
    def ndim(self):
        return len(self.centre)

    @property
    def dipole_position(self):
        *equatorial, north = self.centre
        return (*equatorial, north + self.dipole_north_offset)


def dipole_strength(equatorial_surface_field, planet_radius, ndim):
    """M = B_eq R^d, with B_eq the field at one planetary radius from the dipole, at its equator."""
    return equatorial_surface_field * planet_radius**ndim


_FULL_ANGLE = {2: 2.0 * pi, 3: 4.0 * pi}


def phare_moment(strength, ndim):
    """The 'moment' DipoleExternalField takes for a southward dipole of this strength."""
    return (0.0,) * (ndim - 1) + (-_FULL_ANGLE[ndim] * strength,)


@dataclass(frozen=True)
class Dipole:
    """A dipole with PHARE's own convention, uniform inside 'uniform_radius'."""

    position: tuple
    moment: tuple
    uniform_radius: float

    def external_field_arguments(self):
        """ph.DipoleExternalField(**dipole.external_field_arguments())"""
        return dict(position=self.position, moment=self.moment, radius=self.uniform_radius)

    @property
    def ndim(self):
        return len(self.position)

    @property
    def _reduced_moment(self):
        """The moment as a 3-vector, without the 2 pi or 4 pi of the convention."""
        moment = np.zeros(3)
        moment[: self.ndim] = self.moment
        return moment / _FULL_ANGLE[self.ndim]

    def _from_dipole(self, coordinates):
        return _as_vectors(c - c0 for c, c0 in zip(coordinates, self.position, strict=True))

    def potential(self, *coordinates):
        """A, shape (3, points): the formula of external_field_updater_dipole.hpp."""
        r = self._from_dipole(coordinates)
        distance2 = np.maximum(np.sum(r**2, axis=0), self.uniform_radius**2)
        potential = _cross(self._reduced_moment, r) / distance2 ** (self.ndim / 2)
        if self.ndim == 2:
            potential[:2] = 0.0  # only A_z makes a field in the plane
        return potential

    def field(self, *coordinates):
        """B = curl A, shape (3, points)."""
        d = self.ndim
        r = self._from_dipole(coordinates)
        distance2 = np.sum(r**2, axis=0)
        m = self._reduced_moment.reshape((3,) + (1,) * (r.ndim - 1))

        inside = distance2 < self.uniform_radius**2
        safe_distance2 = np.where(inside, 1.0, distance2)
        dipolar = (d * np.sum(m * r, axis=0) * r / safe_distance2 - m) / safe_distance2 ** (d / 2)
        if not np.any(inside):
            return dipolar
        uniform = (d - 1) * m / self.uniform_radius**d
        return np.where(inside, uniform, dipolar)


def planet_dipole(planet: Planet, strength, uniform_radius):
    """The planet's southward dipole. 'uniform_radius' must keep the uniform part in the core:
    outside it, B0 would not be curl-free on that sphere."""
    if not uniform_radius > 0:
        raise ValueError("give the dipole a uniform part: a point dipole is infinite in the core")
    if abs(planet.dipole_north_offset) + uniform_radius > planet.core_radius:
        raise ValueError(
            f"the uniform part of the dipole (radius {uniform_radius}, "
            f"offset {planet.dipole_north_offset}) leaves the core (radius {planet.core_radius})"
        )
    return Dipole(planet.dipole_position, phare_moment(strength, planet.ndim), uniform_radius)


# ----------------------------------------------------------------------------- the initial state


@dataclass(frozen=True)
class Wind:
    """The uniform solar wind in PHARE units: V along +x, IMF a 3-vector."""

    V: float
    IMF: tuple
    density: float = 1.0


@dataclass(frozen=True)
class MagnetosphereSides:
    """Where the start's magnetosphere ends sideways: distances to the planet's centre along y and, in 3D, along z.
    Whole up to 'inner', nothing beyond 'outer'."""

    inner: float
    outer: float

    def __post_init__(self):
        if not 0 < self.inner < self.outer:
            raise ValueError(f"need 0 < inner < outer, got {self.inner} and {self.outer}")

    def weight(self, *distances):
        """The product of one weight per direction across the wind."""
        return prod(self._weight_along(distance) for distance in distances)

    def weight_gradient(self, *distances):
        """Its derivative along each of them."""
        weights = [self._weight_along(distance) for distance in distances]
        slopes = [self._slope_along(distance) for distance in distances]
        return [
            prod([slope, *weights[:direction], *weights[direction + 1 :]])
            for direction, slope in enumerate(slopes)
        ]

    def _weight_along(self, distance):
        return 1.0 - smooth_step((np.abs(distance) - self.inner) / (self.outer - self.inner))

    def _slope_along(self, distance):
        width = self.outer - self.inner
        progress = (np.abs(distance) - self.inner) / width
        return -np.sign(distance) * smooth_step_derivative(progress) / width


@dataclass(frozen=True)
class ImageDipoleStart:
    """Initial B1, velocity and density: wind upstream of a plane, magnetosphere at rest behind.

    Smooth plane. The step at x_plane is spread over 'transition_width' by moving the point where
    the dipoles are evaluated: x -> X(x), with X = x downstream, X = x_plane upstream, X' from 0
    to 1 in between. The total field is then (Bx, X' By, X' Bz) read at (X, y, z): divergence-free
    whatever X, no overshoot, and exactly zero upstream since Bx = 0 on the plane.

    Taper. A1 is multiplied by 0 in the core and 1 beyond the surface, so B1 = 0 in the core.
    This squeezes into the mantle the image field that would cross the core. grad chi takes from
    A1 what makes no field but would be turned into one by the taper.

    IMF. It is everywhere from the start, except the core: uniform, it makes no current, and the
    magnetosphere is open. Stopped at the plane, all its flux would have to go round the magnetosphere, as a
    Bx on the sides that grows downstream. The Bz of 2D, out of the plane, has no such flux: it stops there.

    mesh_size. None: B1 is the exact curl of A1, so its divergence on a mesh is a truncation
    error. The mesh size of level 0: B1 is the centred difference of A1, so on the faces of
    level 0 its divergence is round-off, and the total upstream is the IMF to round-off once
    PHARE's own discrete curl of A_dipole is added. A deck should give it: Faraday's law keeps
    div B, so an initial error stays for the whole run.

    sides. Without them the plane is infinite, and the dipoles' field crosses the side faces.
    A prescribed-wind face cannot hold that: it imposes Ez = -V By with the initial By, so
    dBy/dt = dEz/dx = -V dBy/dx is constant there and By grows for ever (Ey = V Bz and Bz on the faces
    across z). With sides, the potential
    of the dipoles is multiplied by a weight 1 near the planet and 0 beyond sides.outer: past it
    the total field is the IMF and the plasma is the wind, also behind the plane.
    """

    planet: Planet
    dipole: Dipole
    wind: Wind
    x_plane: float
    transition_width: float
    density_at_rest: float
    mesh_size: Optional[tuple] = None
    sides: Optional[MagnetosphereSides] = None

    def __post_init__(self):
        if self.sides is not None:
            self._check_sides()
        plane_reaches = self.x_plane + 0.5 * self.transition_width
        if plane_reaches > self.planet.centre[0] - self.planet.radius:
            raise ValueError("the plane and its transition must stand upstream of the planet")
        if self.x_plane - 0.5 * self.transition_width <= 0:
            raise ValueError("the wind must enter at x = 0 upstream of the plane's transition")
        if self.mesh_size is not None and len(self.mesh_size) != self.ndim:
            raise ValueError(f"mesh_size must have {self.ndim} values, got {self.mesh_size}")

    def _check_sides(self):
        if self.wind.IMF[0] != 0:
            raise ValueError("the sides of the start need an IMF across the wind")
        if self.sides.inner < self.planet.radius:
            raise ValueError("the sides of the start must stay out of the planet")

    @property
    def ndim(self):
        return self.planet.ndim

    # what the deck uses

    def magnetic_functions(self):
        """(bx, by, bz) of B1, functions of (x, y) or (x, y, z)."""
        return tuple(_user_function(self.ndim, self._B1, component) for component in range(3))

    def velocity_functions(self):
        """(vx, vy, vz) of the ions."""
        return (
            _user_function(self.ndim, lambda *at: self.wind.V * self._wind_weight(at)),
            _user_function(self.ndim, lambda x, *_: 0.0 * x),
            _user_function(self.ndim, lambda x, *_: 0.0 * x),
        )

    def density_function(self):
        def density(*coordinates):
            wind = self._wind_weight(coordinates)
            return self.wind.density * wind + self.density_at_rest * (1.0 - wind)

        return _user_function(self.ndim, density)

    def inflow_face_functions(self, location):
        """The B of a prescribed-wind face ('xlower', 'ylower'...) in the evolved field B1.

        Along the face: B_wind - B0. Across it: the B1 of this start, because the face keeps the
        normal field of the initial state and pyphare refuses another one. On 'xlower' both are
        the same, since the total field there is the IMF. On a side face too if the start has
        'sides'. Without them the normal field there is the dipole's and its image's."""
        normal = "xyz".index(location[0])
        across, along = _remembered(self._B1), _remembered(self._wind_minus_B0)
        return tuple(
            _user_function(self.ndim, across if component == normal else along, component)
            for component in range(3)
        )

    # the potential

    def vector_potential_B1(self, *coordinates):
        """A1, shape (3, points), 0 in the core."""
        A = self._untapered_potential(coordinates)
        return self._outside_core_weight(coordinates) * A

    def _untapered_potential(self, coordinates):
        inside_sides = self._inside_sides(coordinates)
        return (
            inside_sides * self._dipoles_potential(coordinates)
            - self.dipole.potential(*coordinates)
            + self._imf_potential(coordinates, inside_sides)
            - self._grad_chi(coordinates)
        )

    def _dipoles_potential(self, coordinates):
        """Of the planet's dipole and its image, read at X."""
        x, *transverse = coordinates
        X, dX_dx = self._moved_x(x)
        A = self.dipole.potential(X, *transverse) + self._image.potential(X, *transverse)
        A[0] *= dX_dx
        return A

    @property
    def _image(self):
        x_dipole, *transverse = self.dipole.position
        return Dipole((2.0 * self.x_plane - x_dipole, *transverse), self.dipole.moment, 0.0)

    def _imf_potential(self, coordinates, inside_sides):
        """0 at the planet's centre, for the taper. A uniform field is the curl of (IMF x r) / 2."""
        r = self._from_centre(coordinates)
        if self.ndim == 3:
            return 0.5 * _cross(np.asarray(self.wind.IMF), r)
        IMF_x, IMF_y, IMF_z = self.wind.IMF
        x = coordinates[0]
        X, _ = self._moved_x(x)
        # X is x in the magnetosphere: what derives from this distance is 0 there. For Bz = dA_y/dx the
        # weight of the sides does not matter
        ahead_of_plane = x - inside_sides * X
        return _as_vectors([0.0 * x, IMF_z * ahead_of_plane, IMF_x * r[1] - IMF_y * r[0]])

    def _grad_chi(self, coordinates):
        """The value of the image's potential at the planet's centre and, in 3D, the symmetric
        part of its gradient there: neither makes any field."""
        centre = [np.array([c]) for c in self.planet.centre]
        r = self._from_centre(coordinates)
        points = (3,) + (1,) * (r.ndim - 1)
        A_at_centre = self._image.potential(*centre)[:, 0]
        if self.ndim == 2:
            return A_at_centre.reshape(points) + 0.0 * r

        R = self._image._from_dipole(centre)[:, 0]
        distance = sqrt(np.sum(R**2))
        A_outer_R = np.outer(A_at_centre, R)
        symmetric_gradient = -1.5 * (A_outer_R + A_outer_R.T) / distance**2
        return A_at_centre.reshape(points) + np.tensordot(symmetric_gradient, r, axes=1)

    # its curl

    @property
    def _B1(self):
        return self._analytic_B1 if self.mesh_size is None else self._discrete_curl_A1

    def _discrete_curl_A1(self, *coordinates):
        return centred_curl(self.vector_potential_B1, coordinates, self.mesh_size)

    def _analytic_B1(self, *coordinates):
        """curl(taper A) = taper curl A + grad(taper) x A."""
        curl_A = self._total_field(coordinates) - self.dipole.field(*coordinates)
        return self._outside_core_weight(coordinates) * curl_A + _cross(
            self._grad_outside_core_weight(coordinates), self._untapered_potential(coordinates)
        )

    def _total_field(self, coordinates):
        """The total field where the taper is 1: curl(weight A) = weight curl A + grad(weight) x A, and the IMF."""
        x, *transverse = coordinates
        X, _ = self._moved_x(x)
        B = self.dipole.field(X, *transverse) + self._image.field(X, *transverse)
        IMF_x, IMF_y, IMF_z = self.wind.IMF
        wind = self._wind_weight(coordinates)
        inside = 1.0 - wind
        IMF_z_weight = wind if self.ndim == 2 else 1.0
        B_total = _as_vectors(
            [
                self._inside_sides(coordinates) * B[0] + IMF_x,
                inside * B[1] + IMF_y,
                inside * B[2] + IMF_z_weight * IMF_z,
            ]
        )
        if self.sides is not None:
            across_the_wind = self.sides.weight_gradient(*self._from_axis(coordinates))
            grad_weight = _as_vectors([0.0 * x, *across_the_wind])
            B_total += _cross(grad_weight, self._dipoles_potential(coordinates))
        return B_total

    def _wind_minus_B0(self, *coordinates):
        IMF = np.asarray(self.wind.IMF).reshape((3,) + (1,) * np.ndim(coordinates[0]))
        if self.mesh_size is None:
            return IMF - self.dipole.field(*coordinates)
        return IMF - centred_curl(self.dipole.potential, coordinates, self.mesh_size)

    # the smooth weights

    def _moved_x(self, x):
        """X and dX/dx."""
        progress = (x - self.x_plane) / self.transition_width + 0.5
        in_transition = self.x_plane + self.transition_width * smooth_step_integral(progress)
        X = np.where(progress >= 1.0, x, in_transition)
        return X, smooth_step(progress)

    def _wind_weight(self, coordinates):
        """1 in the wind, 0 in the magnetosphere at rest."""
        behind_plane = self._moved_x(coordinates[0])[1]
        return 1.0 - behind_plane * self._inside_sides(coordinates)

    def _inside_sides(self, coordinates):
        return 1.0 if self.sides is None else self.sides.weight(*self._from_axis(coordinates))

    def _from_axis(self, coordinates):
        """Distances to the planet's centre across the wind: along y and, in 3D, along z."""
        return [c - c0 for c, c0 in zip(coordinates[1:], self.planet.centre[1:], strict=True)]

    def _mantle_progress(self, distance):
        return (distance - self.planet.core_radius) / (self.planet.radius - self.planet.core_radius)

    def _from_centre(self, coordinates):
        return _as_vectors(c - c0 for c, c0 in zip(coordinates, self.planet.centre, strict=True))

    def _outside_core_weight(self, coordinates):
        distance = np.sqrt(np.sum(self._from_centre(coordinates) ** 2, axis=0))
        return smooth_step(self._mantle_progress(distance))

    def _grad_outside_core_weight(self, coordinates):
        r = self._from_centre(coordinates)
        distance = np.sqrt(np.sum(r**2, axis=0))
        slope = smooth_step_derivative(self._mantle_progress(distance)) / (
            self.planet.radius - self.planet.core_radius
        )
        return slope * r / np.where(distance > 0, distance, 1.0)


# ------------------------------------------------------------------------------------- helpers


def centred_curl(potential, coordinates, mesh_size):
    """curl A by differences over one cell. At the centre of a cell face, this is PHARE's discrete
    curl of A sampled on the cell edges. The potential does not depend on the missing directions."""

    def derivative(direction):
        if direction >= len(coordinates):
            return np.zeros((3,) + np.shape(coordinates[0]))
        half = 0.5 * mesh_size[direction]
        ahead, behind = list(coordinates), list(coordinates)
        ahead[direction] = coordinates[direction] + half
        behind[direction] = coordinates[direction] - half
        return (potential(*ahead) - potential(*behind)) / mesh_size[direction]

    d_dx, d_dy, d_dz = (derivative(direction) for direction in range(3))
    return _as_vectors([d_dy[2] - d_dz[1], d_dz[0] - d_dx[2], d_dx[1] - d_dy[0]])


def smooth_step(s):
    """0 for s <= 0, 1 for s >= 1, two continuous derivatives: the derivative of A1, a field, must
    itself be smooth for div B1 to converge everywhere."""
    s = np.clip(s, 0.0, 1.0)
    return s**3 * (10.0 - 15.0 * s + 6.0 * s**2)


def smooth_step_derivative(s):
    s = np.clip(s, 0.0, 1.0)
    return 30.0 * s**2 * (1.0 - s) ** 2


def smooth_step_integral(s):
    """From 0 to s, for s <= 1. It is 1/2 at 1."""
    s = np.clip(s, 0.0, 1.0)
    return s**4 * (2.5 - 3.0 * s + s**2)


def _as_vectors(components):
    """Stack the given components, completed with zeros, into an array of shape (3, points)."""
    components = [np.asarray(c, dtype=float) for c in components]
    missing = [np.zeros_like(components[0])] * (3 - len(components))
    return np.stack(np.broadcast_arrays(*components, *missing)).copy()


def _cross(a, b):
    return np.stack(
        [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    )


def _user_function(ndim, field: Callable, component=None):
    """A function with exactly the arguments pharein looks for: (x, y) or (x, y, z)."""

    def value(*coordinates):
        values = field(*(np.asarray(c, dtype=float) for c in coordinates))
        return values if component is None else values[component]

    if ndim == 2:
        return lambda x, y: value(x, y)
    return lambda x, y, z: value(x, y, z)


# A few per patch on a face. The least recently used are dropped: those of patches that are gone
MOST_POINT_SETS = 4096


def _remembered(field):
    """The same steady field, computed once per set of points. PHARE asks for the B of a face each time it fills
    ghosts, always on the nodes of the same patches: it took three quarters of a step of 'smoke3d'."""

    @lru_cache(maxsize=MOST_POINT_SETS)
    def at_point_set(shape, *coordinates_as_bytes):
        coordinates = (np.frombuffer(one).reshape(shape) for one in coordinates_as_bytes)
        values = field(*coordinates)
        values.flags.writeable = False  # they are given again
        return values

    return lambda *coordinates: at_point_set(
        coordinates[0].shape, *(one.tobytes() for one in coordinates)
    )
