"""
The parameters of the 2D runs of Mercury's magnetosphere, and what follows from them.

    Mercury2D   everything a run is made of, frozen; no PHARE in it
    CASES       smoke, scan, showcase, southward

What they share with the 3D runs is in mercury_run.py. Frame: wind along +x, north along +y. R0 is the standoff distance
expected for the dipole of the run: the box, the refined regions and the duration are given in R0
and R0 / V, so that they follow the magnetopause when the dipole changes.
"""

from dataclasses import dataclass
from functools import cached_property
from math import ceil, sqrt
from typing import ClassVar

import mercury_references as references
from mercury_run import (
    DENSITY_AT_REST,
    DENSITY_FLOOR,
    PLANET_MARGIN_CELLS,
    STANDOFF_COEFFICIENT,
    WIND,
    MercuryRun,
    variant,
)

__all__ = [
    "CASES", "DENSITY_AT_REST", "DENSITY_FLOOR", "PLANET_MARGIN_CELLS", "PLANET_RADIUS", "SCAN", "SHOWCASE", "SMOKE",
    "SOUTHWARD", "STAIRCASES", "WIND", "Mercury2D", "Stair", "variant",
]  # fmt: skip

# The smallest scaled planet of the plan: its magnetopause is 20 d_i away or more
PLANET_RADIUS = 15.0
# Mercury's mean magnetopause (Winslow et al. 2013, quoted by the scout report S3), in radii. In 2D
# the dipole strength is chosen to get it
STANDOFF_RADII = 1.45
# Field of the magnetopause currents at the planet over M / R0^2 (scout report S3)
CAVITY_FIELD = 0.557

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

# The front of the start is spread over 4 cells of level 0
FRONT_WIDTH_CELLS = 4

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

    @property
    def lower(self):
        return (self.begins, self.south)

    @property
    def upper(self):
        return (self.ends, self.north)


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
class Mercury2D(MercuryRun):
    ndim: ClassVar[int] = 2
    PLANET_RADIUS: ClassVar[float] = PLANET_RADIUS
    MANTLE_RESISTIVITY: ClassVar[float] = MANTLE_RESISTIVITY
    CAVITY_FIELD: ClassVar[float] = CAVITY_FIELD
    HYPER_RESISTIVITY_OVER_MESH_SQUARED: ClassVar[float] = HYPER_RESISTIVITY_OVER_MESH_SQUARED
    OUTFLOW_LAYER_THICKNESS: ClassVar[float] = OUTFLOW_LAYER_THICKNESS
    OUTFLOW_LAYER_RESISTIVITY: ClassVar[float] = OUTFLOW_LAYER_RESISTIVITY
    FRONT_WIDTH_CELLS: ClassVar[int] = FRONT_WIDTH_CELLS
    # GetJ needs B1; the limiter map needs the total B
    DUMPED_FIELDS: ClassVar[tuple] = ("E", "B", "B1")

    # Part of the wind's field in the plane, against the planet's at its equator. The rest is along z, |B| = 1 and
    # the Mach number stay. A field out of the plane is carried round the planet, this one has to reconnect
    southward_IMF: float = 0.0
    # what each refined level is, from level 1: "magnetopause", a box that follows the standoff, or one of STAIRCASES
    refined_regions: tuple = ("magnetopause",)

    # in R0: 25 % beyond the farthest nose of BowShock2D, its downstream reference, 18 % beyond the
    # shock there: ample, that estimate is too large. The shock then leaves through the outflow face and not
    # through the sides
    upstream_length: float = 3.5
    downstream_length: float = references.BowShock2D.DOWNSTREAM
    half_width: float = 12.0

    # a run too short, too small or too coarse for a steady bow shock, or whose bow shock nobody has measured yet, says
    # so, and is not checked for it
    measures_bow_shock: bool = True
    # a run where the border of a refined level may hold the bow shock or the magnetopause says so. Its budget still
    # shows it
    borders_may_hold_fronts: bool = False

    def __post_init__(self):
        if not 0.0 <= self.southward_IMF <= 1.0:
            raise ValueError(
                f"the southward part of a field of 1 is between 0 and 1, got {self.southward_IMF:g}. A northward "
                "field in the plane does not reconnect ahead of a 2D planet: it can only pile up"
            )

    @property
    def IMF(self):
        return (0.0, -self.southward_IMF, sqrt(1.0 - self.southward_IMF**2))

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

    @property
    def _lengths_around_centre(self):
        """The box follows the magnetopause."""
        half_width = self.half_width_factor * self.half_width
        lengths = (self.upstream_length, self.downstream_length, half_width)
        return tuple(length * self.standoff for length in lengths)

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

    def refined_boxes(self, level):
        return self.stairs(level)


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
