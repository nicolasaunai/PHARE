"""
Known answers for the Mercury test ladder, in PHARE units (mu0 = m = e = 1, wind n = |B| = 1).

Each function carries its derivation. test_mercury_python.py evaluates each one a second way.
"""

from math import log, pi, sqrt

import numpy as np

# ------------------------------------------------------- diffusion of the field in the planet


def diffusion_decay_time(planet_radius, resistivity, ndim, core_radius=0.0):
    """Decay time of the slowest mode of the transverse field in a resistive planet: a cylinder
    (ndim 2, field in the plane) or a sphere (ndim 3), with an optional perfect conductor below
    core_radius, and no current outside (vacuum: much more resistive than the planet).

    dB/dt = -curl(eta curl B), eta uniform inside, so the potential A decays as exp(-eta k^2 t).
    The mode that a uniform or a dipole field excites is A_z = f(r) sin(phi) in 2D and
    A_phi = f(r) sin(theta) in 3D, with

        f = J1(k r), Y1(k r)     or     f = j1(k r), y1(k r)  (spherical).

    Outside, f = 1 / r^(ndim - 1). f and f' are continuous at the planet's radius R (no surface
    current): f'(R) + (ndim - 1) f(R) / R = 0. With the recurrence f1' + (ndim - 1) f1 / x = f0
    this is f0(k R) = 0, where f0 is the same combination of the order-0 functions. In the core
    B = 0 so A is a constant, 0 by symmetry: f(core_radius) = 0.

    No core:  J0(k R) = 0, k R = 2.4048, time = R^2 / (5.783 eta)
              sin(k R) / (k R) = 0, k R = pi, time = R^2 / (pi^2 eta)
    Thin shell, thickness L << R: k L = pi / 2, time = 4 L^2 / (pi^2 eta).
    """
    kR = _slowest_diffusion_wavenumber(core_radius / planet_radius, ndim)
    return planet_radius**2 / (resistivity * kR**2)


def _slowest_diffusion_wavenumber(core_fraction, ndim):
    from scipy.optimize import brentq

    regular0, singular0, regular1, singular1 = _radial_functions(ndim)

    def mismatch_at_surface(kR):
        if core_fraction == 0:
            return regular0(kR)
        k_core = kR * core_fraction
        return regular0(kR) * singular1(k_core) - singular0(kR) * regular1(k_core)

    # near a quarter wave between core and surface: k R is 1 to 1.05 times it for a thin mantle,
    # 1.53 (2D) and 2 (3D) times it without a core
    quarter_wave = 0.5 * pi / (1.0 - core_fraction)
    trial_kR = np.linspace(0.5, 2.5, 400) * quarter_wave
    mismatch = np.array([mismatch_at_surface(kR) for kR in trial_kR])
    first_sign_change = np.flatnonzero(mismatch[:-1] * mismatch[1:] < 0)[0]
    return brentq(mismatch_at_surface, *trial_kR[first_sign_change : first_sign_change + 2])


def _spherical_j0(x):
    return np.sin(x) / x


def _spherical_y0(x):
    return -np.cos(x) / x


def _spherical_j1(x):
    return np.sin(x) / x**2 - np.cos(x) / x


def _spherical_y1(x):
    return -np.cos(x) / x**2 - np.sin(x) / x


def _radial_functions(ndim):
    """Order 0 regular and singular at the centre, then order 1."""
    from scipy.special import j0, j1, y0, y1

    if ndim == 2:
        return j0, y0, j1, y1
    return _spherical_j0, _spherical_y0, _spherical_j1, _spherical_y1


def conducting_core_equatorial_amplification(distance, core_radius, ndim):
    """B / B_ext on the magnetic equator of a perfect conductor put in a uniform field B_ext.

    Outside, curl-free and divergence-free, B_ext plus the field of an induced dipole -N opposite
    to B_ext, whose equatorial field N / r^d adds to B_ext, and whose polar field -(d - 1) N / r^d
    (d = ndim) opposes it. The normal field is 0 at the pole of the conductor of radius a:
    N = B_ext a^d / (d - 1). Hence 1 + a^2 / r^2 for a cylinder, 1 + a^3 / (2 r^3) for a sphere.
    """
    return 1.0 + (core_radius / distance) ** ndim / (ndim - 1)


# ----------------------------------------------------------------- plasma expansion into vacuum


def isothermal_fan(x, t, Te, n0=1.0):
    """Density, velocity and electric field of a cold-ion plasma (Ti << Te) filling x < 0 at
    t = 0 and expanding into the vacuum x > 0. Isothermal electrons, quasi-neutral.

        dn/dt + d(n u)/dx = 0,  du/dt + u du/dx = E = -Te d(ln n)/dx,  c_s = sqrt(Te)

    The solution depends on x / t only. The equations then ask for u = c_s + x / t and
    n = n0 exp(-(1 + x / (c_s t))) for x > -c_s t (undisturbed plasma before that), so
    E = Te / (c_s t), uniform. Only valid where a cell still has particles and n is above the
    density floor.
    """
    x = np.asarray(x, dtype=float)
    c_s = sqrt(Te)
    in_fan = x > -c_s * t
    n = np.where(in_fan, n0 * np.exp(-(1.0 + x / (c_s * t))), n0)
    u = np.where(in_fan, c_s + x / t, 0.0)
    E = np.where(in_fan, Te / (c_s * t), 0.0)
    return n, u, E


# -------------------------------------------------------------------------- where boundaries are

# 2D: C = f / sqrt(K). f = field just inside the boundary over the bare dipole's (2 for a plane
# boundary; 1.83 for a free 2D boundary, a number of the reports S3 and C1, not rederived here).
# K = 0.88: pressure on the nose over n m V^2 (C1's value). For the deck's standoff check.
STANDOFF_COEFFICIENT_BRACKET = (1.80, 2.15)


def ram_pressure_field(V, n=1.0):
    """B_ram, the field whose pressure is the ram pressure: B_ram^2 / 2 = n V^2.
    It is sqrt(2) M_A in the wind of a PHARE run."""
    return sqrt(2.0 * n) * V


def standoff_distance(strength, V, ndim, coefficient, n=1.0):
    """Distance from the dipole to the subsolar magnetopause: R_mp = (C M / B_ram)^(1 / ndim).

    The field just inside the boundary is f times the bare dipole's, M / R^ndim. It balances
    a fraction K of the ram pressure: (f M / R^ndim)^2 / 2 = K n V^2, so f M / R^ndim =
    sqrt(K) B_ram, and C = f / sqrt(K). A conducting core adds to M: see
    strength_with_induced_moment.
    """
    return (coefficient * strength / ram_pressure_field(V, n)) ** (1.0 / ndim)


def strength_for_standoff(standoff, V, ndim, coefficient, n=1.0):
    """The dipole strength M that puts the magnetopause there: standoff_distance inverted."""
    return standoff**ndim * ram_pressure_field(V, n) / coefficient


def strength_with_induced_moment(strength, core_radius, standoff, ndim, cavity_field):
    """The dipole strength seen from outside, with a perfectly conducting core.

    The magnetopause currents make at the planet a field H = cavity_field * M / R_mp^ndim, which
    the core keeps out with an induced dipole H a^ndim / (ndim - 1), along the planet's own. First
    order: the currents that answer this induced dipole are left out. For a plane magnetopause,
    the image dipole gives cavity_field = 1 / 2^ndim (1/4 in 2D), exact for a planet small enough.
    For a free 2D boundary S3 gives 0.557, not rederived here.
    """
    return strength * (1.0 + cavity_field * (core_radius / standoff) ** ndim / (ndim - 1))


def standoff_with_core(strength, V, core_radius, cavity_field, coefficient, n=1.0, ndim=2):
    """The standoff of a dipole of this strength over a conducting core.

    strength_with_induced_moment depends on the standoff R, which solves, d = ndim,
    R^d = K (1 + cavity_field a^d / ((d - 1) R^d)), K = R^d without core: a quadratic equation for R^d.
    """
    K = standoff_distance(strength, V, ndim, coefficient, n) ** ndim
    induced = cavity_field * core_radius**ndim / (ndim - 1)
    return (0.5 * (K + sqrt(K**2 + 4.0 * K * induced))) ** (1.0 / ndim)


# --------------------------------------------------------------------------- perpendicular shock


def perpendicular_shock_compression(M_A, beta_i, beta_e, gamma_i=2.0):
    """n2 / n1 across a shock with B along the front, ions of index gamma_i and isothermal
    electrons. M_A is measured in the shock frame. gamma_i = 2 when nothing scatters the ions out
    of the plane perpendicular to B, as in a 2D run with B out of the plane.

    In the shock frame n u = M_A and B = n (frozen in, both 1 upstream). With r = n2 / n1:

      momentum    n u^2 + p_i + n Te + B^2 / 2                             is conserved
      ion energy  u^2 / 2 + h p_i / n + Te ln n + B^2 / n                  is conserved,

    h = gamma_i / (gamma_i - 1). Te ln n is the work of the electron pressure field, the potential
    of -(1/n) d(n Te)/dx; B^2 / n is the flux of magnetic energy per ion. The first gives p_i
    downstream, the second is then an equation for r, with the trivial root r = 1.
    """
    from scipy.optimize import brentq

    Ti, Te = 0.5 * beta_i, 0.5 * beta_e
    if M_A**2 <= 1.0 + gamma_i * Ti + Te:
        raise ValueError(f"no shock: M_A = {M_A} is below the fast speed")
    h = gamma_i / (gamma_i - 1.0)

    def ion_pressure(r):
        return Ti + Te * (1.0 - r) + M_A**2 * (1.0 - 1.0 / r) + 0.5 * (1.0 - r**2)

    def energy_per_ion(r):
        return 0.5 * (M_A / r) ** 2 + h * ion_pressure(r) / r + Te * log(r) + r

    def energy_jump(r):
        return energy_per_ion(r) - energy_per_ion(1.0)

    # start just above the trivial root r = 1, end above the strongest shock of the ions alone
    strongest = (gamma_i + 1.0) / (gamma_i - 1.0) + 1.0
    trial_r = np.linspace(1.0 + 1e-6, strongest, 2000)
    jumps = np.array([energy_jump(r) for r in trial_r])
    sign_change = np.flatnonzero(jumps[:-1] * jumps[1:] < 0)[0]
    return brentq(energy_jump, *trial_r[sign_change : sign_change + 2])


# ------------------------------------------------------------------------- the 2D bow shock


class BowShock2D:
    """The bow shock ahead of a 2D magnetopause at M_A = 5, beta_i = beta_e = 0.65, IMF out of the
    plane: numbers printed by derive_bow_shock_2d.py. Distances in standoff distances R0, times in
    R0 / V. Each pair is (circle, open tail), two obstacles that should bracket a magnetopause.

    An estimate, for a gas. In PHARE the sheath is a quarter thinner than round the circle, for a reason not
    known: MeasuredFronts2D says where the shock stands, at 1.79."""

    NOSE = (2.23, 2.80)  # distance of the subsolar point to the planet's centre, steady
    SETTLING_TIME = 36.0  # from the image-dipole start: the nose is then within 3 % of NOSE,
    # the shock on the flanks within 6 % of the next lines
    DOWNSTREAM = 3.5  # where the next line is taken, distance behind the planet's centre
    HEIGHT_DOWNSTREAM = (8.1, 10.2)  # distance of the shock to the axis there
    # mean density in units of the wind's, over the domain and in the box around the magnetopause, the empty
    # obstacle included
    MEAN_DENSITY_IN_DOMAIN = (1.15, 1.30)
    MEAN_DENSITY_AT_MAGNETOPAUSE = (1.05, 0.90)


class MeasuredFronts2D:
    """Where the slow fronts of the deck are in PHARE, with no border of a refined level to hold them: run
    edge_none_long, scan without level 1 (dx = 1, core and mantle), steady from t = 99 to its end at 157. Its first
    45 / Omega_ci are the run edge_none.

    (x, y) in d_i from the planet's centre, x along the wind, y north, from south to north."""

    STANDOFF = 21.75  # R0 of that run

    # First density over 1.8 from upstream, mean over t = 99 to 157; the subsolar point stays within 38.7 to 39.3
    BOW_SHOCK_NOSE = 38.9  # 1.79 R0 ahead of the centre
    BOW_SHOCK = (
        (2.8, -80), (-5.0, -70), (-13.4, -60), (-21.3, -50), (-26.8, -40), (-31.4, -30), (-35.1, -20), (-37.7, -10),
        (-38.9, 0), (-38.6, 10), (-37.1, 20), (-34.3, 30), (-30.0, 40), (-25.0, 50), (-19.0, 60), (-11.8, 70),
        (-3.5, 80),
    )  # fmt: skip
    # Farther behind, its distance to the axis on the north side, the larger one, and what it gains per d_i from there on
    BEHIND, BOW_SHOCK_HEIGHT_BEHIND, BOW_SHOCK_SLOPE_BEHIND = 77.0, 160.0, 0.82
    # Its nose on its way out, at t = 16. It slows down all along: 0.9 V_A at 26 d_i, 0.5 at 31, 0.25 beyond 32.5. An
    # edge of level 1 at 27 let it through, one at 33 held it: this place, 5 cells after the first, separates the two
    BOW_SHOCK_NOSE_SLOW_AT = 32.3

    DIPOLE = (0.0, 3.0)  # its place, north of the planet's centre
    SUBSOLAR_MAGNETOPAUSE = (-21.2, 3.0)
    # |B in the plane| = |Bz| in the mean field of t = 110 to 157, B taken from the faces to the centres of the cells.
    # Up to 70 degrees from the wind nearly a circle round the dipole: radius 20.5 +- 1.1, 21.2 at the nose. Before
    # t = 80 the tail is up to 3 d_i wider
    MAGNETOPAUSE = (
        (52.0, -30.8), (40.0, -31.4), (32.0, -31.1), (24.0, -30.1), (20.0, -29.2), (16.0, -28.1), (12.0, -26.7),
        (8.0, -24.9), (4.6, -22.9), (0.0, -19.3), (-3.4, -16.1), (-6.4, -14.6), (-10.2, -14.7), (-13.4, -13.0),
        (-16.2, -10.6), (-18.5, -7.7), (-20.2, -4.3), (-21.0, -0.7), (-21.2, 3.0), (-20.9, 6.7), (-19.7, 10.2),
        (-18.0, 13.4), (-15.7, 16.2), (-12.9, 18.4), (-9.5, 19.4), (-6.1, 19.6), (-3.0, 20.0), (0.0, 23.3), (4.1, 26.3),
        (8.0, 28.4), (12.0, 30.1), (16.0, 31.2), (20.0, 32.2), (24.0, 32.9), (32.0, 33.4), (40.0, 33.3), (52.0, 32.0),
    )  # fmt: skip


class PublishedFronts3D:
    """Where Mercury's magnetopause and bow shock are, and their shapes, from other codes and from observations: surfaces
    of revolution. Distances to the planet's centre, noses in planetary radii.

    Shapes: Winslow et al. 2013, 10.1002/jgra.50237. The flaring 0.5 is quoted by the scout report S3; the three numbers of
    the conic are recalled, NOT VERIFIED (their nose, 1.90, agrees with the 1.96 at M_A = 6.6 that S3 quotes)."""

    # Four codes with northward IMF, Aizawa et al. 2021 case (a) (report S3): mean, smallest, largest
    MAGNETOPAUSE_NOSE = (1.40, 1.30, 1.50)
    BOW_SHOCK_NOSE = (2.12, 1.99, 2.21)
    # The magnetopause of a blunt body stands this much farther than that of a plane: field 2.44 times the dipole's, 0.88 of
    # the ram pressure on it. Textbook numbers, recalled, NOT VERIFIED
    BLUNT_OVER_PLANE_STANDOFF = (2.44 / (2.0 * np.sqrt(0.88))) ** (1.0 / 3.0)  # 1.09
    # Those a run of a small planet has to have room for: with 8 d_i in the radius the ions' gyroradius is not small
    # against the sheath, 6 d_i, and may push the shock away. 2.6 is a guess
    BOW_SHOCK_NOSES = (1.99, 2.12, 2.6)

    MAGNETOPAUSE_FLARING = 0.5
    BOW_SHOCK_ECCENTRICITY, BOW_SHOCK_FOCAL_PARAMETER, BOW_SHOCK_FOCUS = 1.04, 2.75, 0.5

    @classmethod
    def magnetopause(cls, nose):
        """[point, (x, distance to the axis)], from the nose to 6 of its distances behind the planet or so:
        r = nose (2 / (1 + cos angle))^flaring, x = -r cos angle."""
        angle = np.radians(np.linspace(0.0, 162.0, 325))
        r = nose * (2.0 / (1.0 + np.cos(angle))) ** cls.MAGNETOPAUSE_FLARING
        return np.stack([-r * np.cos(angle), r * np.sin(angle)], axis=1)

    @classmethod
    def bow_shock(cls, nose):
        """The conic r = p e / (1 + e cos angle) around its focus, X_0 ahead of the planet, brought to this nose."""
        eccentricity, focus = cls.BOW_SHOCK_ECCENTRICITY, cls.BOW_SHOCK_FOCUS
        size = cls.BOW_SHOCK_FOCAL_PARAMETER * eccentricity
        angle = np.radians(np.linspace(0.0, 140.0, 281))
        r = size / (1.0 + eccentricity * np.cos(angle))
        shape = np.stack([-(focus + r * np.cos(angle)), r * np.sin(angle)], axis=1)
        return shape * nose / (focus + size / (1.0 + eccentricity))


# ------------------------------------------------------------------ stability of the time scheme

# The two averaging passes of SolverPPC multiply a mode dB/dt = lambda B by R(lambda dt),
# R(z) = 1 + z + z^2/2 + z^3/4. |R| <= 1 up to |z| = 2 on the imaginary axis (whistlers) and on the
# negative real one (diffusion). A run is asked for z <= 1 of each: |R| <= 1 for any mix of the two.
# Ions frozen, uniform plasma; with ions PHARE was measured stable up to eta dt / dx^2 = 0.24 and
# unstable at 0.27 (milestone M0), for 0.25 predicted in 2D.
STABILITY_BOUNDARY = 2.0
STABILITY_BUDGET = 1.0

# The largest whistler frequency on PHARE's mesh is 4 B / (n dx^2) in 1D, 2D and 3D. The averages
# J edges -> nodes and Ve nodes -> edges remove the factor ndim of the continuous estimate.
WHISTLER_EIGENVALUE = 4.0


def predictor_corrector_amplification(z):
    """R(z): predict, average, predict, average, correct."""
    return 1.0 + z + z**2 / 2.0 + z**3 / 4.0


def hall_limiter_constant(dt, dx):
    """C in n_Hall = max(n, C |B|): the density below which a whistler would go over the budget.
    The same on every level, since dt goes as dx^2. dx is the smallest mesh size."""
    return WHISTLER_EIGENVALUE * dt / (STABILITY_BUDGET * np.min(dx) ** 2)


def whistler_number(B, n, dt, dx):
    """omega_max dt. n is the density the Hall term divides by."""
    return WHISTLER_EIGENVALUE * B * dt / (n * np.min(dx) ** 2)


def diffusion_number(resistivity, hyper_resistivity, dt, mesh_size):
    """(eta k^2 + nu k^4) dt at the largest k of the mesh, k^2 = sum(4 / dx_i^2). The two add up.

    hyper_resistivity is the one applied on that level: with PHARE's 'spatial' mode, multiply by
    spatial_hyper_resistivity_factor and by 1 / 4^level. With dt / 4 on each finer level the number
    is then the same on all of them."""
    k2_max = sum(4.0 / dx**2 for dx in mesh_size)
    return (resistivity * k2_max + hyper_resistivity * k2_max**2) * dt


SPATIAL_MODE_DENSITY = 0.1  # min_density of ohm.hpp


def spatial_hyper_resistivity_factor(B, n):
    """What PHARE's 'spatial' mode multiplies nu by, before 1 / 4^level (ohm.hpp)."""
    return B / (n + SPATIAL_MODE_DENSITY) + 1.0


def largest_resistivity(dt, mesh_size, hyper_resistivity=0.0):
    """The resistivity that fills the diffusion budget: dx^2 / (4 ndim dt) with nu = 0."""
    k2_max = sum(4.0 / dx**2 for dx in mesh_size)
    left_for_eta = STABILITY_BUDGET - diffusion_number(0.0, hyper_resistivity, dt, mesh_size)
    return max(0.0, left_for_eta) / (k2_max * dt)


# Noise grows slowly at the edge of a refined level, limiter or not. Measured in PHARE (2D, square
# cells, milestone M3): cured from nu = 0.0006 (B / n_H) dx^2 on level 0.
EDGE_NOISE_HYPER_RESISTIVITY = 0.0006


def smallest_hyper_resistivity(dx, density_floor):
    """The nu of the 'spatial' mode that holds this noise at every B and n, the void included.
    dx is the mesh size of level 0.

    Asked on level l:   nu (B / (n + 0.1) + 1) / 4^l  >=  0.0006 (B / n_H) (dx / 2^l)^2,
    where 4^l drops out. n_H, the density under the Hall current, is n or more and n_floor or more:

        (B / (n + 0.1) + 1) n_H / B  >  n_H / (n + 0.1)  >=  n_H / (n_H + 0.1)
                                                         >=  n_floor / (n_floor + 0.1).

    The Hall limiter only raises n_H: its constant, so the time step, does not enter."""
    guaranteed = density_floor / (density_floor + SPATIAL_MODE_DENSITY)
    return EDGE_NOISE_HYPER_RESISTIVITY * dx**2 / guaranteed
