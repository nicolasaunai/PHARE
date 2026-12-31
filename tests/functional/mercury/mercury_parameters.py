"""
The parameters of the 2D runs of Mercury's magnetosphere, and what follows from them.

    Mercury2D   everything a run is made of, frozen; no PHARE in it
    CASES       smoke, scan, showcase, bands, southward

What they share with the 3D runs is in mercury_run.py. Frame: wind along +x, north along +y. R0 is the standoff distance
expected for the dipole of the run: the box, the refined regions and the duration are given in R0
and R0 / V, so that they follow the magnetopause when the dipole changes.
"""

from dataclasses import dataclass
from functools import cached_property
from math import ceil, sqrt
from typing import ClassVar

import mercury_level_edges as level_edges
import mercury_references as references
from mercury_run import (
    DENSITY_AT_REST,
    DENSITY_FLOOR,
    PLANET_MARGIN_CELLS,
    STANDOFF_COEFFICIENT,
    WIND,
    MercuryRun,
    check_strength_of_the_wind_field,
    variant,
)

__all__ = [
    "BANDS", "BAND_DENSITIES", "CASES", "DENSITY_AT_REST", "DENSITY_FLOOR", "PLANET_MARGIN_CELLS", "PLANET_RADIUS",
    "SCAN", "SHOCK_FINEST_LEVEL", "SHOWCASE", "SMOKE", "SOUTHWARD", "STAIRCASES", "TAG_BUFFER", "WIND", "Mercury2D",
    "Stair", "variant",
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

# Levels that follow the bow shock and the magnetopause (Mercury2D.nbr_band_levels). Tags where a field changes by more than a
# threshold per cell, over its value + a reference; read on dumps of showcase
#   shock          Bz, over the wind's, for level 1 alone. The shock itself changes by 0.36 to 0.53 per cell of 1 d_i. The
#                  threshold is far lower, under the waves of the sheath: level 1 then holds the WHOLE sheath, without a hole. It
#                  must: where the plasma of a shock leaves the level that holds the shock, it is replaced by the ions of the
#                  coarser level, half as hot (1D, milestone M6h). The wind stays under it: 0 to 2 cells tagged
#   magnetopause   Bx and By of B1, over the field just inside it: up to 100 degrees from the wind on every level. The IMF is out of
#                  the plane: the noise of the wind and of the sheath stays under 0.03
SHOCK_FINEST_LEVEL = 1
SHOCK_TAGS = {"threshold": 0.08, "ref_magnitude": 1.0, "finest_level": SHOCK_FINEST_LEVEL}
MAGNETOPAUSE_TAGS = {"threshold": 0.08, "ref_magnitude": references.ram_pressure_field(WIND.V)}
# Where they are looked for, d_i: on each side of the dipole, and behind the planet's centre. As far as the level 1 that was
# found not to move the fronts (run179, shock and sheath on dx 0.5): the start's front is as high as the box, and level 1
# must not come near to the damping layer
SHOCK_BAND_HALF_HEIGHT = 80.0
MAGNETOPAUSE_BAND_HALF_HEIGHT = 42.0
BAND_ENDS = 40.0
# Cells of the coarser level between the tags and the border: after a regrid, and always. mercury_level_edges.py asks for 5
# from a slow front. Not more than 6 after a regrid: the bow shock of the start crosses the border of level 2, ahead of the
# magnetopause, and must do it while it is fast, within 27 d_i of the dipole. With 6 and the tiles of the clustering level 2
# begins at 25; with 8 it began at 29, and held the shock at 30 from t = 13 on
TAG_BUFFER = 6
REGRID_MARGIN = level_edges.NEAREST_BORDER_CELLS
# Of level 1, 2, 3, in d_i^2, planet included, and their mean density. Estimate from dumps of showcase, t = 6 to 150
BAND_AREAS = (16000.0, 2500.0, 1500.0)
BAND_DENSITIES = (1.5, 1.0, 0.6)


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
    # Its part along x: 1 is a radial field, which leaves the Sun with the wind
    IMF_along_wind: float = 0.0
    # what each refined level is, from level 1: "magnetopause", a box that follows the standoff, or one of STAIRCASES
    refined_regions: tuple = ("magnetopause",)
    # or, with refined_regions=(), how many levels follow the bow shock and the magnetopause in bands
    nbr_band_levels: int = 0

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
        if self.refined_regions and self.nbr_band_levels:
            raise ValueError("refined levels are boxes or bands: give refined_regions=() with nbr_band_levels")
        if not 0.0 <= self.southward_IMF <= 1.0:
            raise ValueError(
                f"the southward part of a field of 1 is between 0 and 1, got {self.southward_IMF:g}. A northward "
                "field in the plane does not reconnect ahead of a 2D planet: it can only pile up"
            )
        check_strength_of_the_wind_field(self.IMF)

    @property
    def IMF(self):
        in_the_plane = self.IMF_along_wind**2 + self.southward_IMF**2
        return (self.IMF_along_wind, -self.southward_IMF, sqrt(max(0.0, 1.0 - in_the_plane)))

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

    # ------------------------------------------------------------------------ levels in bands

    @property
    def nbr_levels(self):
        return super().nbr_levels + self.nbr_band_levels

    @property
    def refinement(self):
        if not self.nbr_band_levels:
            return super().refinement
        magnetopause_tags = {**MAGNETOPAUSE_TAGS, "region": self.magnetopause_band_region}
        return {
            "refinement": "tagging",
            "max_nbr_levels": self.nbr_levels,
            "tag_buffer": TAG_BUFFER,
            "regrid_margin": REGRID_MARGIN,
            "tagging": {
                "method": "gradient-scale",
                "quantities": {
                    "Bx": magnetopause_tags,
                    "By": magnetopause_tags,
                    "Bz": {**SHOCK_TAGS, "region": self.shock_band_region},
                },
            },
        }

    @property
    def shock_band_region(self):
        return self._region_from_the_inflow_face(SHOCK_BAND_HALF_HEIGHT)

    @property
    def magnetopause_band_region(self):
        return self._region_from_the_inflow_face(MAGNETOPAUSE_BAND_HALF_HEIGHT)

    def _region_from_the_inflow_face(self, half_height):
        """(lower, upper) corners in the domain, around the dipole's row."""
        x_centre, y_dipole = self.centre[0], self.dipole.position[1]
        return ((0.0, y_dipole - half_height), (x_centre + BAND_ENDS, y_dipole + half_height))

    def without_finest_level(self):
        """What to change for it, see variant."""
        if self.nbr_band_levels:
            return {"nbr_band_levels": self.nbr_band_levels - 1}
        return super().without_finest_level()

    def nbr_cells(self, level):
        """An estimate for a level in bands."""
        if level == 0 or not self.nbr_band_levels:
            return super().nbr_cells(level)
        return round(BAND_AREAS[level - 1] / self.mesh_size_of(level) ** 2)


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

# The same with levels that follow the fronts: level 1 the bow shock, the sheath and the magnetopause, the finer ones the
# magnetopause alone. More levels with --nbr-band-levels
BANDS = Mercury2D(
    "bands",
    refined_regions=(),
    nbr_band_levels=2,
    nbr_restart_files=20,
    max_core_hours=900.0,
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

CASES = {case.name: case for case in (SMOKE, SCAN, SHOWCASE, BANDS, SOUTHWARD)}
