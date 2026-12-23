#!/usr/bin/env python3
"""
Sympy derivation of the fields of mercury_fields.py: dipoles in PHARE's convention, image-dipole
start. Written from the formulas, without importing mercury_fields, so the tests can compare both.

    python3 derive_start_field.py     proves the identities and prints them

start_field(ndim, region) returns the components of B1 = curl A1 as numerical functions.
"""

import sympy as sp

x, y, z = coordinates = sp.symbols("x y z", real=True)
M, D, a, w, h = sp.symbols("M D a w h", positive=True)
# D: planet to plane, h: north offset of the dipole, w: width of the transition, a: any radius
R_core, R_planet = sp.symbols("R_core R_planet", positive=True)
IMF = sp.symbols("IMF_x IMF_y IMF_z", real=True)

PARAMETERS = (M, D, w, h, R_core, R_planet, *IMF)

# The planet's centre is the origin. North is y in 2D, z in 3D.


def curl(A):
    return sp.Matrix(
        [
            sp.diff(A[2], y) - sp.diff(A[1], z),
            sp.diff(A[0], z) - sp.diff(A[2], x),
            sp.diff(A[1], x) - sp.diff(A[0], y),
        ]
    )


def divergence(B):
    return sum(sp.diff(component, axis) for component, axis in zip(B, coordinates))


def dipole_potential(ndim, r):
    """external_field_updater_dipole.hpp, with the moment of mercury_fields.phare_moment."""
    if ndim == 2:
        moment = (0, -2 * sp.pi * M)
        A_z = (moment[0] * r[1] - moment[1] * r[0]) / (2 * sp.pi * (r[0] ** 2 + r[1] ** 2))
        return sp.Matrix([0, 0, A_z])
    moment = sp.Matrix([0, 0, -4 * sp.pi * M])
    return moment.cross(sp.Matrix(r)) / (4 * sp.pi * sum(c**2 for c in r) ** sp.Rational(3, 2))


def planet_and_image_potentials(ndim):
    """The dipole at height h above the centre, and its mirror image in the plane x = -D."""
    if ndim == 2:
        return dipole_potential(2, (x, y - h)), dipole_potential(2, (x + 2 * D, y - h))
    return dipole_potential(3, (x, y, z - h)), dipole_potential(3, (x + 2 * D, y, z - h))


def smooth_step(s):
    return 6 * s**5 - 15 * s**4 + 10 * s**3


def moved_x(region):
    """X(x): the plane upstream, x downstream, the integral of a smooth step in between."""
    if region == "upstream":
        return -D
    if region == "transition":
        s = sp.Symbol("s")
        progress = (x + D) / w + sp.Rational(1, 2)
        return -D + w * sp.integrate(smooth_step(s), (s, 0, progress))
    return x


def imf_potential(ndim, X):
    IMF_x, IMF_y, IMF_z = IMF
    if ndim == 2:  # the field in the plane is uniform everywhere, only Bz stops at the plane
        return sp.Matrix([0, IMF_z * (x - X), IMF_x * y - IMF_y * x])
    transverse = (0, IMF_z * (x - X), -IMF_y * (x - X))
    return IMF_x * sp.Matrix([0, -z / 2, y / 2]) + sp.Matrix(transverse)


def fieldless_potential(ndim, image):
    """Value and, in 3D, symmetric gradient of the image's potential at the planet's centre."""
    at_centre = {x: 0, y: 0, z: 0}
    value = image.subs(at_centre)
    if ndim == 2:
        return value
    gradient = image.jacobian(coordinates).subs(at_centre)
    return value + (gradient + gradient.T) / 2 * sp.Matrix(coordinates)


def start_potential(ndim, region):
    """A1 in 'upstream', 'transition', 'downstream' or 'mantle'."""
    dipole, image = planet_and_image_potentials(ndim)
    X = moved_x(region)
    total = (dipole + image).subs(x, X)
    total[0] = total[0] * sp.diff(X, x)
    A1 = total + imf_potential(ndim, X) - dipole - fieldless_potential(ndim, image)
    if region != "mantle":
        return A1
    distance = sp.sqrt(sum(c**2 for c in coordinates[:ndim]))
    return smooth_step((distance - R_core) / (R_planet - R_core)) * A1


def start_field(ndim, region):
    """B1(x, y, z, *PARAMETERS) as a numpy function."""
    return sp.lambdify((*coordinates, *PARAMETERS), list(curl(start_potential(ndim, region))))


def prove_identities():
    zero = sp.zeros(3, 1)
    for ndim in (2, 3):
        dipole, image = planet_and_image_potentials(ndim)
        B = curl(dipole)
        north = 1 if ndim == 2 else 2
        equator = {y: h if ndim == 2 else 0, z: h}
        axis = {x: 0, y: h + a} if ndim == 2 else {x: 0, y: 0, z: h + a}

        assert sp.simplify(divergence(B)) == 0
        assert sp.simplify(curl(B)) == zero
        assert sp.simplify(B[north].subs(equator).subs(x, a) - M / a**ndim) == 0
        assert sp.simplify(B[north].subs(axis) + (ndim - 1) * M / a**ndim) == 0
        print(f"{ndim}D dipole: div B = 0, curl B = 0, +M/a^{ndim} at the equator, "
              f"-{ndim - 1} M/a^{ndim} on the axis")  # fmt: skip

        on_plane = curl(dipole + image).subs(x, -D)
        assert sp.simplify(on_plane[0]) == 0
        assert sp.simplify(on_plane[north].subs(equator) - 2 * M / D**ndim) == 0
        print(f"{ndim}D dipole + image: Bx = 0 on the plane, 2 M/D^{ndim} on the subsolar line")

        total_upstream = curl(start_potential(ndim, "upstream") + dipole)
        assert sp.simplify(total_upstream - sp.Matrix(IMF)) == zero
        print(f"{ndim}D start: the total field upstream of the plane is the IMF")

        assert sp.simplify(curl(fieldless_potential(ndim, image))) == zero
        print(f"{ndim}D start: the potential removed before the taper makes no field")

    without_IMF = start_potential(2, "downstream").subs(dict.fromkeys(IMF, 0))
    IMF_behind_the_plane = curl(start_potential(2, "downstream") - without_IMF)
    assert sp.simplify(IMF_behind_the_plane - sp.Matrix([IMF[0], IMF[1], 0])) == zero
    print("2D start: behind the plane the field of the wind keeps its part in the plane, not Bz")


if __name__ == "__main__":
    prove_identities()
