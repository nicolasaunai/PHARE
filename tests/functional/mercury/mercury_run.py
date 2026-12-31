"""
What the 2D and the 3D runs of Mercury's magnetosphere have in common: mesh, time, box, refined boxes, start.

    MercuryRun   a run without its dimension; Mercury2D (mercury_parameters.py) and Mercury3D (mercury_parameters_3d.py)
                 say which planet, which box, which levels
    variant      a case with some parameters changed

PHARE units (mercury_units.py). Frame: wind along +x, north is the last direction. R0 is the standoff distance
expected for the dipole of the run.
"""

from dataclasses import dataclass, replace
from functools import cached_property
from math import ceil, hypot, isclose, prod
from typing import ClassVar

import mercury_fields as fields
import mercury_references as references
import mercury_units as units

# Aizawa et al. 2021 case (a) rounded (M_A 5.02), decision of the campaign's plan
WIND = units.NormalisedWind(V=5.0, Ti=0.325, Te=0.325)
# Pressure balance with a plane magnetopause, the field of the image-dipole start
STANDOFF_COEFFICIENT = 2.0

# dt / dx^2 on every level. Limiter constant C = 4 dt/dx^2 = 0.016: the density under J x B is at
# least 0.016 |B|, 0.11 just inside the subsolar magnetopause, where |B| = sqrt(2) V = 7.1
TIME_STEP_OVER_MESH_SQUARED = 4e-3
DENSITY_FLOOR = 0.05  # PHARE's default, given here because the budgets read it

# Behind the plane of the start. Above C |B| at the surface in 2D (0.15 with the strength of the scan
# deck): the limiter does nothing at t = 0. Small: little mass to push out of the box
DENSITY_AT_REST = 0.2

# The front of the start is not thinner than this
SMALLEST_FRONT_WIDTH = 4.0
# Its magnetosphere is whole up to the half-width of the tail of a magnetopause that opens as
# r = R0 sqrt(2 / (1 + cos)), and gone 4 cells before the side faces
START_SIDES_IN_STANDOFFS, SIDE_FACE_MARGIN_CELLS = 2.0, 4

# A refined level contains the planet and this many of its own cells around it
PLANET_MARGIN_CELLS = 10


@dataclass(frozen=True)
class Region:
    """A box around the planet, distances to its centre. The half-width is the same along y and z."""

    upstream: float
    downstream: float
    half_width: float


def check_strength_of_the_wind_field(IMF):
    """It is the unit of field, and the Mach number is given for it: a case turns it, no more."""
    if not isclose(hypot(*IMF), 1.0):
        raise ValueError(f"the strength of the wind's field is 1, got {hypot(*IMF):g} for {IMF}")


@dataclass(frozen=True)
class MercuryRun:
    """Lengths in d_i. Each dimension gives the class constants, dipole_strength, standoff, IMF, _lengths_around_centre
    and refined_boxes."""

    ndim: ClassVar[int]
    PLANET_RADIUS: ClassVar[float]
    MANTLE_RESISTIVITY: ClassVar[float]
    # Field of the magnetopause currents at the planet over M / R0^ndim
    CAVITY_FIELD: ClassVar[float]
    # nu / dx^2 on level 0, in PHARE's 'spatial' mode: nu (|B| / (n + 0.1) + 1) / 4^level is applied
    HYPER_RESISTIVITY_OVER_MESH_SQUARED: ClassVar[float]
    # Damping layer of the outflow face, eta (1 - d / thickness)^2 at the distance d
    OUTFLOW_LAYER_THICKNESS: ClassVar[float]
    OUTFLOW_LAYER_RESISTIVITY: ClassVar[float]
    FRONT_WIDTH_CELLS: ClassVar[int]  # of level 0
    # what the run writes: fields of ph.ElectromagDiagnostics
    DUMPED_FIELDS: ClassVar[tuple]

    name: str
    mesh_size: float = 1.0  # level 0
    # cells of the longest side of a patch: smaller ones share a level between more ranks, larger ones have fewer
    # ghost cells. On 16 ranks scan took 0.31 s per step with 40, 0.50 with 20 (first 140 steps)
    largest_patch: int = 40
    particles_per_cell: int = 50

    has_core: bool = True
    dipole_strength_factor: float = 1.0
    mantle_resistivity_factor: float = 1.0
    hyper_resistivity_factor: float = 1.0
    time_step_factor: float = 1.0
    half_width_factor: float = 1.0
    side_faces: str = "wind"  # or "open"
    # where the front of the start stands, in R0. Two runs that differ by it alone tell whether the magnetopause
    # remembers the start
    start_front_factor: float = 1.0

    run_length: float = references.BowShock2D.SETTLING_TIME  # in R0 / V
    dump_period: float = 1.0  # 1 / Omega_ci
    # The first dump period is dumped at this finer period: the field left in the mantle by the start
    # is gone in 0.2 / Omega_ci. None: like the rest
    first_dump_period: float | None = None
    nbr_restart_files: int = 4
    dump_particles: bool = False  # at the end of the run
    # the ions born around the planet: one of mercury_exosphere.EXOSPHERES. None: the wind brings all the ions
    exosphere: str | None = None
    exosphere_at_start: float = 0.0  # density of these ions at the subsolar point, in n_sw
    max_core_hours: float = 50.0

    # ------------------------------------------------------------------------ planet and dipole

    @cached_property
    def scaled_planet(self):
        return units.ScaledPlanet(self.PLANET_RADIUS)

    @cached_property
    def planet(self):
        """Its core radius shapes the start and hides the dipole's uniform part. Without
        'has_core' the body is resistive there too."""
        return fields.Planet(
            self.centre,
            self.PLANET_RADIUS,
            self.scaled_planet.core_radius,
            self.scaled_planet.dipole_north_offset,
        )

    @cached_property
    def dipole(self):
        """Uniform within half a core radius: with the offset it ends 0.2 R_M inside the core."""
        return fields.planet_dipole(
            self.planet, self.dipole_strength, 0.5 * self.scaled_planet.core_radius
        )

    @property
    def mantle_resistivity(self):
        return self.mantle_resistivity_factor * self.MANTLE_RESISTIVITY

    # ----------------------------------------------------------------------------- mesh and time

    @property
    def nbr_levels(self):
        return 1 + len(self.refined_regions)

    def mesh_size_of(self, level):
        return self.mesh_size / 2**level

    def time_step_of(self, level):
        return self.time_step / 4**level

    @property
    def time_step(self):
        return self.time_step_factor * TIME_STEP_OVER_MESH_SQUARED * self.mesh_size**2

    @property
    def limiter_constant(self):
        return references.hall_limiter_constant(self.time_step, self.mesh_size)

    @property
    def hyper_resistivity(self):
        """The nu given to PHARE, for its 'spatial' mode."""
        return (
            self.hyper_resistivity_factor
            * self.HYPER_RESISTIVITY_OVER_MESH_SQUARED
            * self.mesh_size**2
        )

    @property
    def outflow_layer_cells(self):
        """Of level 0."""
        return self._whole_cells(self.OUTFLOW_LAYER_THICKNESS)

    @property
    def steps_per_dump(self):
        return round(self.dump_period / self.time_step)

    @property
    def first_dump_times(self):
        """Those between t = 0 and the end of the first dump period."""
        if self.first_dump_period is None:
            return []
        steps = round(self.first_dump_period / self.time_step)
        return [step * self.time_step for step in range(steps, self.steps_per_dump, steps)]

    @property
    def nbr_dumps(self):
        duration = self.run_length * self.standoff / WIND.V
        return ceil(duration / (self.steps_per_dump * self.time_step))

    @property
    def nbr_steps(self):
        return self.nbr_dumps * self.steps_per_dump

    @property
    def final_time(self):
        return self.nbr_steps * self.time_step

    @property
    def dump_times(self):
        start, *regular = self._regular_dump_times
        return [start, *self.first_dump_times, *regular]

    @property
    def _regular_dump_times(self):
        return [dump * self.steps_per_dump * self.time_step for dump in range(self.nbr_dumps + 1)]

    @property
    def restart_times(self):
        """The dump times that end each part of the run, the last one included."""
        parts = range(1, self.nbr_restart_files + 1)
        times = self._regular_dump_times
        return [times[self.nbr_dumps * part // self.nbr_restart_files] for part in parts]

    # ---------------------------------------------------------------------------------- the box

    def _whole_cells(self, length):
        return ceil(round(length / self.mesh_size, 9))

    @cached_property
    def _cells_around_centre(self):
        """Upstream, downstream, on each side."""
        return tuple(self._whole_cells(length) for length in self._lengths_around_centre)

    @cached_property
    def domain(self):
        return Region(*(cells * self.mesh_size for cells in self._cells_around_centre))

    @property
    def cells(self):
        upstream, downstream, side = self._cells_around_centre
        return (upstream + downstream, *(2 * side,) * (self.ndim - 1))

    @property
    def centre(self):
        """On a corner of the cells of level 0: the staircase of the planet is symmetric."""
        return (self.domain.upstream, *(self.domain.half_width,) * (self.ndim - 1))

    # ----------------------------------------------------------------------- the refined levels

    def planet_region(self, level):
        reach = self.PLANET_RADIUS + PLANET_MARGIN_CELLS * self.mesh_size_of(level)
        return Region(reach, reach, reach)

    def refinement_boxes(self, level):
        """(lower, upper) cells of the coarser level, upper included, of each of refined_boxes."""
        coarse_mesh = self.mesh_size_of(level - 1)

        def cells_from(corner):
            return tuple(
                round((centre + distance) / coarse_mesh)
                for centre, distance in zip(self.centre, corner, strict=True)
            )

        return [
            (cells_from(box.lower), tuple(cell - 1 for cell in cells_from(box.upper)))
            for box in self.refined_boxes(level)
        ]

    @property
    def refinement(self):
        """The argument of ph.Simulation that says what to refine."""
        boxes = {
            f"L{level - 1}": {
                f"B{number}": [*box] for number, box in enumerate(self.refinement_boxes(level))
            }
            for level in range(1, self.nbr_levels)
        }
        return {"refinement_boxes": boxes}

    def without_finest_level(self):
        """What to change for it, see variant."""
        return {"refined_regions": self.refined_regions[:-1]}

    def nbr_cells(self, level):
        if level == 0:
            return prod(self.cells)
        return sum(
            prod(2 * (last - first + 1) for first, last in zip(lower, upper, strict=True))
            for lower, upper in self.refinement_boxes(level)
        )

    # ------------------------------------------------------------------------- the initial state

    @property
    def front_width(self):
        return max(self.FRONT_WIDTH_CELLS * self.mesh_size, SMALLEST_FRONT_WIDTH)

    @property
    def start_front(self):
        """Distance of the plane of the start to the planet's centre."""
        return self.start_front_factor * self.standoff

    @cached_property
    def start(self):
        return fields.ImageDipoleStart(
            self.planet,
            self.dipole,
            fields.Wind(WIND.V, self.IMF),
            x_plane=self.centre[0] - self.start_front,
            transition_width=self.front_width,
            density_at_rest=DENSITY_AT_REST,
            mesh_size=(self.mesh_size,) * self.ndim,
            sides=fields.MagnetosphereSides(
                inner=START_SIDES_IN_STANDOFFS * self.standoff,
                outer=self.domain.half_width - SIDE_FACE_MARGIN_CELLS * self.mesh_size,
            ),
        )


def variant(case, **changes):
    """The case with some parameters changed, and a name that says which."""
    changes = {key: value for key, value in changes.items() if value != getattr(case, key)}
    suffix = "".join(f"_{key}-{_short(value)}" for key, value in sorted(changes.items()))
    return replace(case, name=case.name + suffix, **changes)


def _short(value):
    if isinstance(value, tuple):
        return "+".join(str(v).replace(" ", "-") for v in value) or "none"
    return f"{value:g}" if isinstance(value, float) else str(value)
