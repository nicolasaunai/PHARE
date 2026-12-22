"""
Where the bow shock of a 2D planet stands, and how long it takes to get there.

The IMF of the first runs points out of the plane. A field along z is frozen in the flow,
B = n, and pushes only by its pressure n^2 / 2. Ions that nothing scatters out of the plane have
gamma = 2, p_i ~ n^2. The wind then flows as a 2D gas of index 2 (the isothermal electrons, a
sixth of the squared fast speed, are the only approximation):

    d(rho)/dt + div(rho u) = 0       d(rho u)/dt + div(rho u u + p) = 0
    d(e)/dt + div((e + p) u) = 0     e = p / (gamma - 1) + rho u^2 / 2,  gamma = 2

The wind has the fast Mach number of the run. Nothing else sets a scale: lengths are in standoff
distances R0, times in R0 / V, and the result holds for any dipole strength.

The obstacle is a solid of the shape of a magnetopause, in two versions that should bracket it:

    circle   r = R0                                  the magnetopause as a cylinder
    open     r = R0 sqrt(2 / (1 + cos(angle)))       opening into a tail of half-width 2 R0

Second-order finite volumes (HLL, minmod) on a mesh that follows the surface, from the nose to
150 degrees from it. A solid made of square cells is not an option: its steps slow the flow down on
any mesh, and push the shock of the circle from 2.2 to 2.5 R0.

Check: at gamma = 1.4 the shock of a circle is at 1 + 0.386 exp(4.67 / M^2) (fit of measurements,
Billig 1967, quoted from memory).

Run it to get the numbers of mercury_references.BowShock2D: python3 derive_bow_shock_2d.py
"""

from dataclasses import dataclass

import numpy as np

CFL = 0.4  # below the 1/2 of an unsplit two-dimensional scheme
DENSITY_AT_REST = 0.2  # behind the plane, as in the deck; the end state does not depend on it
WIND_DENSITY = WIND_SPEED = 1.0
LARGEST_ANGLE = np.radians(150.0)
# The mesh ends at 5 R0 on the axis, and opens faster than the shock on the flanks
OUTER_NOSE, OUTER_OPENING = 5.0, 0.8


def fast_mach(M_A=5.0, beta_i=0.65, beta_e=0.65):
    """Across B: V / sqrt(1 + 2 Ti + Te), ions of index 2 and isothermal electrons."""
    return M_A / np.sqrt(1.0 + beta_i + 0.5 * beta_e)


def compression(mach, gamma):
    return (gamma + 1.0) * mach**2 / (2.0 + (gamma - 1.0) * mach**2)


def opening(angle):
    """2 / (1 + cos(angle)), 1 at the nose."""
    return 2.0 / (1.0 + np.cos(angle))


def surface_distance(angle, shape):
    return np.ones_like(angle) if shape == "circle" else np.sqrt(opening(angle))


class Mesh:
    """Quadrilaterals [along the surface, away from it]. The angle is counted from the nose, the
    corners are at x = -r cos, y = r sin."""

    def __init__(self, shape, along, away):
        angle = np.linspace(0.0, LARGEST_ANGLE, along + 1)[:, None]
        progress = np.linspace(0.0, 1.0, away + 1)[None, :]
        inner = surface_distance(angle, shape)
        outer = OUTER_NOSE * opening(angle) ** OUTER_OPENING
        r = inner + (outer - inner) * progress
        x, y = -r * np.cos(angle), r * np.sin(angle)

        def mean_of_corners(at):
            return 0.25 * (at[1:, 1:] + at[1:, :-1] + at[:-1, 1:] + at[:-1, :-1])

        self.shape, self.x, self.y = shape, mean_of_corners(x), mean_of_corners(y)
        # normals times lengths of the faces. 'side' faces look along the surface (growing angle),
        # 'radial' ones away from it
        self.side_faces = np.stack([np.diff(y, axis=1), -np.diff(x, axis=1)])
        self.radial_faces = np.stack([-np.diff(y, axis=0), np.diff(x, axis=0)])
        diagonals = (x[1:, 1:] - x[:-1, :-1], y[1:, 1:] - y[:-1, :-1],
                     x[:-1, 1:] - x[1:, :-1], y[:-1, 1:] - y[1:, :-1])  # fmt: skip
        self.area = 0.5 * np.abs(diagonals[0] * diagonals[3] - diagonals[1] * diagonals[2])

    def step(self, signal):
        """Largest time step for this signal speed."""
        side = np.linalg.norm(self.side_faces, axis=0)
        radial = np.linalg.norm(self.radial_faces, axis=0)
        width = self.area / np.maximum(side[1:], radial[:, 1:])
        return CFL * np.min(width / signal)


@dataclass(frozen=True)
class Gas:
    """primitive = (density, u, v, pressure), conserved = (density, momentum along x, y, energy)."""

    gamma: float

    def conserved(self, primitive):
        rho, u, v, p = primitive
        return np.array([rho, rho * u, rho * v, p / (self.gamma - 1.0) + 0.5 * rho * (u**2 + v**2)])

    def primitive(self, conserved):
        # the wake empties: these floors keep the division finite there, far from the shock
        rho = np.maximum(conserved[0], 1e-3)
        u, v = conserved[1] / rho, conserved[2] / rho
        p = (self.gamma - 1.0) * (conserved[3] - 0.5 * rho * (u**2 + v**2))
        return np.array([rho, u, v, np.maximum(p, 1e-5)])

    def sound_speed(self, primitive):
        return np.sqrt(self.gamma * primitive[3] / primitive[0])

    def fastest_signal(self, primitive):
        return np.hypot(primitive[1], primitive[2]) + self.sound_speed(primitive)

    def hll_flux(self, before, after, faces):
        """Through faces given by their normal times their length."""
        length = np.linalg.norm(faces, axis=0)
        normal = faces / length
        across = [state[1] * normal[0] + state[2] * normal[1] for state in (before, after)]
        sound = [self.sound_speed(state) for state in (before, after)]
        slowest = np.minimum(np.minimum(across[0] - sound[0], across[1] - sound[1]), 0.0)
        fastest = np.maximum(np.maximum(across[0] + sound[0], across[1] + sound[1]), 0.0)
        flux_before, flux_after = (
            self._flux(state, u_n, normal) for state, u_n in zip((before, after), across)
        )
        jump = self.conserved(after) - self.conserved(before)
        mean = fastest * flux_before - slowest * flux_after + slowest * fastest * jump
        return length * mean / (fastest - slowest)

    def _flux(self, primitive, across, normal):
        p = primitive[3]
        flux = across * self.conserved(primitive)
        flux[1] += p * normal[0]
        flux[2] += p * normal[1]
        flux[3] += p * across
        return flux


@dataclass(frozen=True)
class GasFlow:
    """The flow at the end of a run, and the way the nose of the shock got there."""

    mesh: Mesh
    density: np.ndarray
    threshold: float  # the half-jump of density, as in mercury_analysis.bow_shock_position
    times: np.ndarray
    nose_distances: np.ndarray

    def nose_distance(self, time):
        return np.interp(time, self.times, self.nose_distances)

    def shock_height(self, x):
        """Distance of the shock to the axis at this x."""
        y = np.linspace(0.0, 25.0, 2501)
        return y[np.flatnonzero(self._density_at(x + 0.0 * y, y) > self.threshold)[-1]]

    def mean_density(self, x_range, height):
        """Over a box symmetric about the axis. The obstacle and the wake behind it are empty."""
        spacing = 0.05
        x, y = np.meshgrid(np.arange(*x_range, spacing), np.arange(0.0, height, spacing))
        return self._density_at(x, y).mean()

    def _density_at(self, x, y):
        from scipy.interpolate import LinearNDInterpolator

        mesh = self.mesh
        centres = np.stack([mesh.x.ravel(), mesh.y.ravel()], axis=1)
        density = LinearNDInterpolator(centres, self.density.ravel(), fill_value=1.0)(x, y)
        distance, angle = np.hypot(x, y), np.arctan2(y, -x)
        outside = distance > surface_distance(np.minimum(angle, LARGEST_ANGLE), mesh.shape)
        return np.where(outside & (angle < LARGEST_ANGLE), density, 0.0)


def flow_past(shape, mach, final_time, along=120, away=100, gamma=2.0):
    mesh, gas = Mesh(shape, along, away), Gas(gamma)
    pressure = WIND_DENSITY * (WIND_SPEED / mach) ** 2 / gamma
    wind = np.array([WIND_DENSITY, WIND_SPEED, 0.0, pressure])

    behind_plane = mesh.x > -1.0
    rho = np.where(behind_plane, DENSITY_AT_REST, WIND_DENSITY)
    u = np.where(behind_plane, 0.0, WIND_SPEED)
    conserved = gas.conserved(np.array([rho, u, 0.0 * u, pressure + 0.0 * u]))

    threshold = 0.5 * WIND_DENSITY * (1.0 + compression(mach, gamma))
    time, times, noses = 0.0, [], []
    while time < final_time:
        dt = mesh.step(gas.fastest_signal(gas.primitive(conserved)))
        predicted = conserved + dt * _rate(conserved, gas, mesh, wind)
        conserved = 0.5 * (conserved + predicted + dt * _rate(predicted, gas, mesh, wind))
        time += dt
        times.append(time)
        noses.append(_nose(mesh, conserved[0], threshold))
    return GasFlow(mesh, conserved[0], threshold, np.array(times), np.array(noses))


def _nose(mesh, density, threshold):
    """On the first row of cells, next to the axis: the last compressed cell on the way out."""
    distance, along_axis = np.hypot(mesh.x[0], mesh.y[0]), density[0]
    last = np.flatnonzero(along_axis > threshold)
    if last.size == 0:
        return 1.0
    i = last[-1]
    fraction = (along_axis[i] - threshold) / (along_axis[i] - along_axis[i + 1])
    return distance[i] + fraction * (distance[i + 1] - distance[i])


def _rate(conserved, gas, mesh, wind):
    W = gas.primitive(conserved)

    # along the surface: mirror image below the axis, the last cell again at the end
    mirror = W[:, 1::-1] * np.array([1.0, 1.0, -1.0, 1.0])[:, None, None]
    along = np.concatenate([mirror, W, W[:, -1:], W[:, -1:]], axis=1)
    side = gas.hll_flux(*_face_states(along), mesh.side_faces)

    # away from it: the wind outside. The solid lets nothing through and pushes with the pressure
    outside = np.tile(wind[:, None, None], (1, W.shape[1], 2))
    first = W[:, :, :1]
    away = np.concatenate([first, first, W, outside], axis=2).transpose(0, 2, 1)
    before, after = (state.transpose(0, 2, 1) for state in _face_states(away))
    radial = gas.hll_flux(before, after, mesh.radial_faces)
    radial[:, :, 0] = 0.0
    radial[1:3, :, 0] = W[3, :, 0] * mesh.radial_faces[:, :, 0]

    return -(np.diff(side, axis=1) + np.diff(radial, axis=2)) / mesh.area


def _face_states(W):
    """On both sides of the faces across the second axis, W having two ghost cells there."""
    slope = _minmod(W[:, 1:-1] - W[:, :-2], W[:, 2:] - W[:, 1:-1])
    return (W[:, 1:-1] + 0.5 * slope)[:, :-1], (W[:, 1:-1] - 0.5 * slope)[:, 1:]


def _minmod(a, b):
    return np.where(a * b > 0, np.sign(a) * np.minimum(np.abs(a), np.abs(b)), 0.0)


def main():
    for shape in ("circle", "open"):
        flow = flow_past(shape, fast_mach(), final_time=72.0)
        print(f"{shape}: the nose of the shock, in R0")
        for time in (6, 12, 18, 24, 30, 36, 48, 72):
            print(f"  t = {time:3d} R0/V   {flow.nose_distance(time):.2f}")
        for x in (0.0, 1.0, 2.0, 3.5):
            print(f"  height of the shock at x = {x}: {flow.shock_height(x):.1f}")
        print(f"  mean density: box {flow.mean_density((-3.5, 3.5), 12.0):.2f}")
        print(f"  around the magnetopause {flow.mean_density((-1.5, 0.9), 1.5):.2f}")
        print(f"  up to the shock {flow.mean_density((-3.15, 1.15), 3.0):.2f}")


if __name__ == "__main__":
    main()
