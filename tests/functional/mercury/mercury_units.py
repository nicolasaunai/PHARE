"""
Mercury and its solar wind: SI numbers, PHARE's normalised units, and the scaled-down planet.

PHARE units, built on the solar wind (n_sw, B_sw, protons):

    length d_i = c / omega_pi     time 1 / Omega_ci     velocity V_A = B_sw / sqrt(mu0 n m)
    field B_sw                    density n_sw          temperature m V_A^2
    resistivity mu0 V_A d_i

In these units a temperature T gives beta = 2 T, and the wind speed is the Alfven Mach number.

Source tags: [pdf] read in the full text by the scout report S3, [abs] abstract only,
[2nd] quoted by another paper, [UNV] not verified. The papers were not opened again here.
"""

from dataclasses import dataclass
from math import sqrt

# CODATA 2018
VACUUM_PERMEABILITY = 1.25663706212e-6  # H/m
ELEMENTARY_CHARGE = 1.602176634e-19  # C
PROTON_MASS = 1.67262192369e-27  # kg

# mean radius of Mercury, the absorbing radius of RHybrid's Mercury set-up too (S3 section 1)
MERCURY_RADIUS_KM = 2439.7

# Dipole strength M (equatorial surface field, nT R_M^3), directed southward: the field points
# north at the equator.
DIPOLE_ANDERSON_2012_NT = 190.0  # Anderson et al. 2012, 10.1029/2012JE004159 [abs]
DIPOLE_ANDERSON_2011_NT = 195.0  # Anderson et al. 2011, 10.1126/science.1211001 [2nd, Dong 2019]
DIPOLE_AIZAWA_2021_NT = 200.0  # Aizawa et al. 2021, 10.1016/j.pss.2021.105176 [pdf]

# 479 +- 6 km north of the centre: Anderson et al. 2012 [abs]. 479 / 2439.7 = 0.196
DIPOLE_NORTH_OFFSET_KM = 479.0
DIPOLE_NORTH_OFFSET_RADII = 0.2

# Conducting core. The lower end of the resistive layer in BATSRUS' Mercury set-up (Jia et al.
# 2015, read in its PARAM.in by S3), and the conducting wall of Dong et al. 2019 [pdf]
CORE_RADIUS_RADII = 0.8


@dataclass(frozen=True)
class SolarWind:
    """The solar wind in the units papers use. B is its magnitude."""

    n_cm3: float
    V_km_s: float
    B_nT: float
    Tp_eV: float
    Te_eV: float


# Aizawa et al. 2021, case (a), IMF purely northward, dipole 200 nT R_M^3 [pdf]
AIZAWA_2021_CASE_A = SolarWind(n_cm3=30.0, V_km_s=400.0, B_nT=20.0, Tp_eV=21.5, Te_eV=21.5)


@dataclass(frozen=True)
class PhareUnits:
    """The SI value of PHARE's units for one solar wind."""

    length_km: float  # d_i
    time_s: float  # 1 / Omega_ci
    velocity_km_s: float  # V_A
    field_nT: float
    temperature_eV: float  # m V_A^2
    resistivity_ohm_m: float  # mu0 V_A d_i

    @classmethod
    def of(cls, wind: SolarWind):
        B = wind.B_nT * 1e-9
        mass_density = wind.n_cm3 * 1e6 * PROTON_MASS
        V_A = B / sqrt(VACUUM_PERMEABILITY * mass_density)
        Omega_ci = ELEMENTARY_CHARGE * B / PROTON_MASS
        d_i = V_A / Omega_ci
        return cls(
            length_km=d_i * 1e-3,
            time_s=1.0 / Omega_ci,
            velocity_km_s=V_A * 1e-3,
            field_nT=wind.B_nT,
            temperature_eV=PROTON_MASS * V_A**2 / ELEMENTARY_CHARGE,
            resistivity_ohm_m=VACUUM_PERMEABILITY * V_A * d_i,
        )


@dataclass(frozen=True)
class NormalisedWind:
    """The solar wind in PHARE units: n = 1 and |B| = 1 by construction."""

    V: float
    Ti: float
    Te: float

    @classmethod
    def of(cls, wind: SolarWind):
        units = PhareUnits.of(wind)
        return cls(
            V=wind.V_km_s / units.velocity_km_s,
            Ti=wind.Tp_eV / units.temperature_eV,
            Te=wind.Te_eV / units.temperature_eV,
        )

    @property
    def M_A(self):
        return self.V

    @property
    def beta_i(self):
        return 2.0 * self.Ti

    @property
    def beta_e(self):
        return 2.0 * self.Te

    @property
    def ion_vth(self):
        """The 'vth' PHARE's populations take: sqrt(T / m), per direction."""
        return sqrt(self.Ti)

    def fast_mach(self, gamma=5.0 / 3.0):
        """V / sqrt(V_A^2 + c_s^2) across B, c_s^2 = gamma (Ti + Te). 5/3 is what papers use."""
        return self.V / sqrt(1.0 + gamma * (self.Ti + self.Te))


def mercury_radius_in_di(wind: SolarWind):
    return MERCURY_RADIUS_KM / PhareUnits.of(wind).length_km


def equatorial_surface_field(wind: SolarWind, dipole_nT):
    """B_eq in units of the IMF. It stays the same on a scaled-down planet."""
    return dipole_nT / wind.B_nT


@dataclass(frozen=True)
class ScaledPlanet:
    """Mercury with fewer d_i in its radius, everything else kept: wind (M_A, betas, IMF
    direction), B_eq / B_sw, and the planet's own proportions.

    In 3D the standoff distance in planetary radii is then unchanged. In 2D, B_eq / B_sw must be
    chosen from the wanted standoff instead (mercury_references.strength_for_standoff). What is lost: the ion gyroradius
    is too large compared with the planet (cusps, asymmetries, precipitation)."""

    radius: float  # d_i

    @property
    def core_radius(self):
        return CORE_RADIUS_RADII * self.radius

    @property
    def dipole_north_offset(self):
        return DIPOLE_NORTH_OFFSET_RADII * self.radius
