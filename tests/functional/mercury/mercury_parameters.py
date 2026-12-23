"""
The parameters of the 2D runs of Mercury's magnetosphere, and what follows from them.

    Mercury2D   everything a run is made of, frozen; no PHARE in it
    CASES       smoke, scan, showcase, southward

PHARE units (mercury_units.py). Frame: wind along +x, north along +y. R0 is the standoff distance
expected for the dipole of the run: the box, the refined regions and the duration are given in R0
and R0 / V, so that they follow the magnetopause when the dipole changes.
"""

from dataclasses import dataclass, replace
from functools import cached_property
from math import ceil, sqrt

import mercury_fields as fields
import mercury_references as references
import mercury_units as units

# ------------------------------------------------------------------------- what all runs share

# Aizawa et al. 2021 case (a) rounded (M_A 5.02), decision of the campaign's plan
WIND = units.NormalisedWind(V=5.0, Ti=0.325, Te=0.325)
# The smallest scaled planet of the plan: its magnetopause is 20 d_i away or more
PLANET_RADIUS = 15.0
# Mercury's mean magnetopause (Winslow et al. 2013, quoted by the scout report S3), in radii. In 2D
# the dipole strength is chosen to get it
STANDOFF_RADII = 1.45
# Pressure balance with a plane magnetopause, the field of the image-dipole start
STANDOFF_COEFFICIENT = 2.0
# Field of the magnetopause currents at the planet over M / R0^2 (scout report S3)
CAVITY_FIELD = 0.557

# dt / dx^2 on every level. Limiter constant C = 4 dt/dx^2 = 0.016: the density under J x B is at
# least 0.016 |B|, 0.11 just inside the subsolar magnetopause, where |B| = sqrt(2) V = 7.1
TIME_STEP_OVER_MESH_SQUARED = 4e-3
DENSITY_FLOOR = 0.05  # PHARE's default, given here because the budgets read it

# Decision of the plan, scanned by a factor 1/2 and 1.5 (2 breaks the budget). It fills half of the
# diffusion budget, and the field crosses the mantle in 0.2 / Omega_ci. It should grow like the planet's radius
MANTLE_RESISTIVITY = 15.0

# nu / dx^2 on level 0, in PHARE's 'spatial' mode: nu (|B| / (n + 0.1) + 1) / 4^level is applied. 5.6
# times what holds the noise at the edge of a refined level (smallest_hyper_resistivity), little enough
# for the planar shock: 1.97 at dx = 1 and 2.00 at 0.5, 2.11 without any loss (table in the README)
HYPER_RESISTIVITY_OVER_MESH_SQUARED = 0.01

# Damping layer of the outflow face, eta (1 - d / thickness)^2 at the distance d. An open face sends
# oblique whistlers back amplified. In a model of the face without flow, at the B and n of the wake there
# (B = 1 to 2, n = 0.01), they grow at 0.4 to 0.6 Omega_ci without layer, 0.1 with a third of this
# resistivity, not at all with it. The ions do not feel eta J. The wake in the layer is not physical
OUTFLOW_LAYER_THICKNESS = 20.0
OUTFLOW_LAYER_RESISTIVITY = 15.0

# Behind the plane of the start. Above C |B| at the surface (0.15 with the strength of the scan
# deck): the limiter does nothing at t = 0. Small: little mass to push out of the box
DENSITY_AT_REST = 0.2

# The front of the start is spread over 4 cells of level 0, and not less than 4 d_i
FRONT_WIDTH_CELLS, SMALLEST_FRONT_WIDTH = 4, 4.0
# Its magnetosphere is whole up to the half-width of the tail of a magnetopause that opens as
# r = R0 sqrt(2 / (1 + cos)), and gone 4 cells before the side faces
START_SIDES_IN_STANDOFFS, SIDE_FACE_MARGIN_CELLS = 2.0, 4

# A refined level contains the planet and this many of its own cells around it
PLANET_MARGIN_CELLS = 10

# Box around the magnetopause: 1.5 R0 to the wind and to the sides
MAGNETOPAUSE_REGION = 1.5

# The planar shock of the deck's Mach number was only tried up to this one (table in the README)
LARGEST_MESH_AT_SHOCK = 1.0


@dataclass(frozen=True)
class Stair:
    """A rectangle of a refined level. x along the wind, y north, d_i from the planet's centre."""

    begins: float
    ends: float
    south: float
    north: float


# Two levels that go round the magnetopause and the tail in steps, from t = 0. They leave the bow shock on level 0. The
# budget checks that none of their borders may hold a front (mercury_level_edges.py). In d_i, for the standoff of the
# deck: they do not follow another dipole strength. Whole cells of the coarser level.
# The upstream edge of level 1 has 1 d_i of freedom: 5 cells ahead of the magnetopause, at 21.2, and 5 cells before
# the place where the nose of the shock is slow on its way out, 32.3. The steps ahead of the planet are centred on the
# dipole, 3 d_i north of the planet's centre, as the magnetopause is. The sides of level 1 have room for the wider tail of
# t = 45 to 80. Level 2 lets the magnetopause out through its side at x = 6, across it, and keeps the planet and the
# current sheet of the tail behind
STAIRCASES = {
    "staircase": {
        1: (Stair(-27, -21, -14, 19), Stair(-21, -10, -21, 27), Stair(-10, 55, -40, 41)),
        2: (
            Stair(-24, -19, -12, 17),
            Stair(-19, -8, -19, 24),
            Stair(-8, 6, -28, 31),
            Stair(6, 18, -18, 18),
            Stair(18, 43, -8, 8),
        ),
    },
    # For a field that reconnects: the same steps ahead of the planet, room for a tail that opens, then the current
    # sheet of the tail as far as 110 d_i, beyond the X point expected at 40 to 80
    "long staircase": {
        1: (
            Stair(-27, -21, -14, 19),
            Stair(-21, -10, -21, 27),
            Stair(-10, 30, -48, 49),
            Stair(30, 110, -14, 20),
        ),
    },
}


@dataclass(frozen=True)
class Region:
    """A rectangle around the planet, distances to its centre."""

    upstream: float
    downstream: float
    half_width: float


@dataclass(frozen=True)
class Mercury2D:
    name: str
    mesh_size: float = 1.0  # level 0
    # Part of the wind's field in the plane, against the planet's at its equator. The rest is along z, |B| = 1 and
    # the Mach number stay. A field out of the plane is carried round the planet, this one has to reconnect
    southward_IMF: float = 0.0
    # what each refined level is, from level 1: "magnetopause", a box that follows the standoff, or one of STAIRCASES
    refined_regions: tuple = ("magnetopause",)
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

    # in R0: 25 % beyond the farthest nose of BowShock2D, its downstream reference, 18 % beyond the
    # shock there: ample, that estimate is too large. The shock then leaves through the outflow face and not
    # through the sides
    upstream_length: float = 3.5
    downstream_length: float = references.BowShock2D.DOWNSTREAM
    half_width: float = 12.0
    run_length: float = references.BowShock2D.SETTLING_TIME  # in R0 / V

    dump_period: float = 1.0  # 1 / Omega_ci: five frames while the wind crosses R0
    # The first dump period is dumped at this finer period: the field left in the mantle by the start
    # is gone in 0.2 / Omega_ci. None: like the rest
    first_dump_period: float | None = None
    nbr_restart_files: int = 4
    dump_particles: bool = False  # at the end of the run

    # a run too short, too small or too coarse for a steady bow shock, or whose bow shock nobody has measured yet, says
    # so, and is not checked for it
    measures_bow_shock: bool = True
    # a run where the border of a refined level may hold the bow shock or the magnetopause says so. Its budget still
    # shows it
    borders_may_hold_fronts: bool = False
    max_core_hours: float = 50.0

    def __post_init__(self):
        if not 0.0 <= self.southward_IMF <= 1.0:
            raise ValueError(
                f"the southward part of a field of 1 is between 0 and 1, got {self.southward_IMF:g}. A northward "
                "field in the plane does not reconnect ahead of a 2D planet: it can only pile up"
            )

    @property
    def IMF(self):
        return (0.0, -self.southward_IMF, sqrt(1.0 - self.southward_IMF**2))

    # ------------------------------------------------------------------------ planet and dipole

    @cached_property
    def scaled_planet(self):
        return units.ScaledPlanet(PLANET_RADIUS)

    @cached_property
    def dipole_strength(self):
        """The strength that puts the magnetopause at STANDOFF_RADII, times the factor."""
        R0 = STANDOFF_RADII * PLANET_RADIUS
        strength = references.strength_for_standoff(R0, WIND.V, 2, STANDOFF_COEFFICIENT)
        if self.has_core:
            strength /= references.strength_with_induced_moment(
                1.0, self.scaled_planet.core_radius, R0, 2, CAVITY_FIELD
            )
        return self.dipole_strength_factor * strength

    @cached_property
    def standoff(self):
        """R0."""
        if self.has_core:
            return references.standoff_with_core(
                self.dipole_strength,
                WIND.V,
                self.scaled_planet.core_radius,
                CAVITY_FIELD,
                STANDOFF_COEFFICIENT,
            )
        return references.standoff_distance(self.dipole_strength, WIND.V, 2, STANDOFF_COEFFICIENT)

    @cached_property
    def planet(self):
        """Its core radius shapes the start and hides the dipole's uniform part. Without
        'has_core' the body is resistive there too."""
        return fields.Planet(
            self.centre,
            PLANET_RADIUS,
            self.scaled_planet.core_radius,
            self.scaled_planet.dipole_north_offset,
        )

    @cached_property
    def dipole(self):
        """Uniform within half a core radius: with the offset it ends 3 d_i inside the core."""
        return fields.planet_dipole(
            self.planet, self.dipole_strength, 0.5 * self.scaled_planet.core_radius
        )

    @property
    def mantle_resistivity(self):
        return self.mantle_resistivity_factor * MANTLE_RESISTIVITY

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
            * HYPER_RESISTIVITY_OVER_MESH_SQUARED
            * self.mesh_size**2
        )

    @property
    def outflow_layer_cells(self):
        """Of level 0."""
        return self._whole_cells(OUTFLOW_LAYER_THICKNESS)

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
        half_width = self.half_width_factor * self.half_width
        return tuple(
            self._whole_cells(length * self.standoff)
            for length in (self.upstream_length, self.downstream_length, half_width)
        )

    @cached_property
    def domain(self):
        return Region(*(cells * self.mesh_size for cells in self._cells_around_centre))

    @property
    def cells(self):
        upstream, downstream, side = self._cells_around_centre
        return (upstream + downstream, 2 * side)

    @property
    def centre(self):
        """On a corner of the cells of level 0: the staircase of the planet is symmetric."""
        return (self.domain.upstream, self.domain.half_width)

    # ----------------------------------------------------------------------- the refined levels

    def planet_region(self, level):
        reach = PLANET_RADIUS + PLANET_MARGIN_CELLS * self.mesh_size_of(level)
        return Region(reach, reach, reach)

    def stairs(self, level):
        """What a refined level covers, on whole cells of the coarser one. They follow each other along the wind."""
        layout = self.refined_regions[level - 1]
        if layout in STAIRCASES:
            return STAIRCASES[layout][level]
        if layout == "magnetopause":
            return (self._box_around_magnetopause(level),)
        raise ValueError(f"unknown region to refine: {layout}")

    def _box_around_magnetopause(self, level):
        coarse_mesh = self.mesh_size_of(level - 1)

        def on_whole_cells(length):
            return coarse_mesh * ceil(round(length / coarse_mesh, 9))

        around_planet = self.planet_region(level)
        around_magnetopause = MAGNETOPAUSE_REGION * self.standoff
        half_width = on_whole_cells(max(around_magnetopause, around_planet.half_width))
        return Stair(
            begins=-on_whole_cells(max(around_magnetopause, around_planet.upstream)),
            ends=on_whole_cells(around_planet.downstream),
            south=-half_width,
            north=half_width,
        )

    def refinement_boxes(self, level):
        """(lower, upper) cells of the coarser level, upper included, of each stair."""
        coarse_mesh = self.mesh_size_of(level - 1)
        x_centre, y_centre = self.centre

        def cell_from(position):
            return round(position / coarse_mesh)

        return [
            (
                (cell_from(x_centre + stair.begins), cell_from(y_centre + stair.south)),
                (cell_from(x_centre + stair.ends) - 1, cell_from(y_centre + stair.north) - 1),
            )
            for stair in self.stairs(level)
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

    def nbr_cells(self, level):
        if level == 0:
            return self.cells[0] * self.cells[1]
        return sum(
            4 * (x_upper - x_lower + 1) * (y_upper - y_lower + 1)
            for (x_lower, y_lower), (x_upper, y_upper) in self.refinement_boxes(level)
        )

    # ------------------------------------------------------------------------- the initial state

    @property
    def front_width(self):
        return max(FRONT_WIDTH_CELLS * self.mesh_size, SMALLEST_FRONT_WIDTH)

    @cached_property
    def start(self):
        return fields.ImageDipoleStart(
            self.planet,
            self.dipole,
            fields.Wind(WIND.V, self.IMF),
            x_plane=self.centre[0] - self.standoff,
            transition_width=self.front_width,
            density_at_rest=DENSITY_AT_REST,
            mesh_size=(self.mesh_size, self.mesh_size),
            sides=fields.MagnetosphereSides(
                inner=START_SIDES_IN_STANDOFFS * self.standoff,
                outer=self.domain.half_width - SIDE_FACE_MARGIN_CELLS * self.mesh_size,
            ),
        )


# The upstream edge of level 1, at 33 d_i, holds the bow shock 6 d_i short of its place; north and south level 1 ends
# within 5 cells of the flanks of the magnetopause. Kept: the published numbers of scan refer to this box. The shock is
# to be read without level 1 (--no-fine-level) or in showcase. A checkpoint every 40 minutes or so on 12 ranks
SCAN = Mercury2D("scan", nbr_restart_files=8, borders_may_hold_fronts=True, max_core_hours=100.0)

# Three levels, the bow shock on level 0. Jobs of 3 h on Adastra: a checkpoint every 8 / Omega_ci, about 2000 steps
SHOWCASE = Mercury2D(
    "showcase",
    refined_regions=("staircase", "staircase"),
    nbr_restart_files=20,
    max_core_hours=600.0,
)

# The wind's field reconnects with the planet's, ahead of it and in the tail. In 2D no steady state exists with a
# conducting core: see 'southward' in README.md, for the half of the field and the length of the box too
SOUTHWARD = Mercury2D(
    "southward",
    southward_IMF=0.5,
    has_core=False,
    refined_regions=("long staircase",),
    downstream_length=7.0,
    nbr_restart_files=20,
    measures_bow_shock=False,
    max_core_hours=200.0,
)

# Goes through every ingredient of the scan deck in a minute, and measures nothing: 3 cells in the
# mantle, 20 / Omega_ci
SMOKE = Mercury2D(
    "smoke",
    mesh_size=2.0,
    particles_per_cell=10,
    upstream_length=3.0,
    downstream_length=2.5,
    half_width=4.0,
    run_length=4.5,
    first_dump_period=0.05,
    nbr_restart_files=2,
    measures_bow_shock=False,
    borders_may_hold_fronts=True,
)

CASES = {case.name: case for case in (SMOKE, SCAN, SHOWCASE, SOUTHWARD)}


def variant(case, **changes):
    """The case with some parameters changed, and a name that says which."""
    changes = {key: value for key, value in changes.items() if value != getattr(case, key)}
    suffix = "".join(f"_{key}-{_short(value)}" for key, value in sorted(changes.items()))
    return replace(case, name=case.name + suffix, **changes)


def _short(value):
    if isinstance(value, tuple):
        return "+".join(str(v).replace(" ", "-") for v in value) or "none"
    return f"{value:g}" if isinstance(value, float) else str(value)
