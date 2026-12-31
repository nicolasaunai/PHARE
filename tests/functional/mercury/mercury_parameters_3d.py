"""
The parameters of the 3D runs of Mercury's magnetosphere, and what follows from them.

    Mercury3D   everything a run is made of, frozen; no PHARE in it
    CASES       smoke3d, small3d, small3d_south, small3d_spiral

What they share with the 2D runs is in mercury_run.py. Frame: wind along +x, north along +z. The box and the refined
level are in d_i, for the dipole of the run: they do not follow another one.

Aizawa et al. 2021 case (a), with a planet of 8 d_i in radius instead of 58.7. README.md, "The 3D deck", says what such
a planet can tell.
"""

from dataclasses import dataclass, replace
from functools import cached_property
from typing import ClassVar

import mercury_fields as fields
import mercury_level_edges as level_edges
import mercury_references as references
import mercury_units as units
from mercury_run import (
    STANDOFF_COEFFICIENT,
    WIND,
    MercuryRun,
    check_strength_of_the_wind_field,
    variant,
)

__all__ = ["CASES", "SMALL3D", "SMALL3D_SOUTH", "SMALL3D_SPIRAL", "SMOKE3D", "Block", "Mercury3D", "variant"]

# 200 nT over the 20 nT of the wind: in 3D a scaled planet keeps it, and with it the standoff in planetary radii
EQUATORIAL_SURFACE_FIELD = units.equatorial_surface_field(
    units.AIZAWA_2021_CASE_A, units.DIPOLE_AIZAWA_2021_NT
)


@dataclass(frozen=True)
class Block:
    """A box of a refined level. x along the wind, y, z north, d_i from the planet's centre."""

    begins: float
    ends: float
    half_width: float  # along y
    south: float
    north: float

    @property
    def lower(self):
        return (self.begins, -self.half_width, self.south)

    @property
    def upper(self):
        return (self.ends, self.half_width, self.north)


# One refined level, fixed from t = 0. The magnetopause (11.4 d_i, 12.4 by another formula) and the bow shock (17) are 5 or 6
# coarse cells apart: no border can be 5 from both, so the nose of the shock is inside, with room up to 2.6 R_M. North and
# south are around the dipole, 1.6 d_i north of the centre, as the fronts are. The sides are 5 cells from the farther
# magnetopause, which leaves through the downstream border, across it; they are wider where it is.
# The shock leaves through the sides, and the rule of mercury_level_edges.py cannot be obeyed there: the normals are 46
# degrees apart if the nose is at 17, not 50, in a strip along the middle of each side, and not where |y| = |z|. Sides
# near enough to the axis (22) would hold the magnetopause; a box wide enough to let the shock out downstream (+-45)
# costs 3 times more
AROUND_THE_NOSES = {1: (Block(-26, 3, 25, -23, 27), Block(3, 13, 28, -26, 30))}

AROUND_THE_PLANET = {1: (Block(-14, 14, 14, -14, 14),)}


@dataclass(frozen=True)
class Mercury3D(MercuryRun):
    ndim: ClassVar[int] = 3
    # Decision of the plan: two jobs of 3 h on 192 cores or so. The cost goes as its fourth power
    PLANET_RADIUS: ClassVar[float] = 8.0
    # That of 2D times 8 / 15, so that the field crosses a mantle of 0.2 R_M in the same fraction of R_M / V
    MANTLE_RESISTIVITY: ClassVar[float] = 8.0
    # A plane magnetopause, as STANDOFF_COEFFICIENT: the image dipole is 2 R0 away, M / (2 R0)^3 at the planet
    CAVITY_FIELD: ClassVar[float] = 1.0 / 8.0
    # A quarter of 2D's. |B| is 39 at the north pole of the surface, 0.8 R_M from the dipole, and an empty cell there
    # has to stay in the diffusion budget. 1.4 times what holds the noise at the edge of a refined level
    HYPER_RESISTIVITY_OVER_MESH_SQUARED: ClassVar[float] = 0.0025
    # The layer of 2D is 20 thick. In the same model of the face (B = 1.2 to 2, n = 0.01, this hyper-resistivity) the
    # whistlers grow at 0.6 to 1.0 Omega_ci without layer, 0.07 with 8 instead of 15, not at all with this one
    OUTFLOW_LAYER_THICKNESS: ClassVar[float] = 16.0
    OUTFLOW_LAYER_RESISTIVITY: ClassVar[float] = 15.0
    # 4 d_i in every case: the front of the start stands 3.4 d_i ahead of the surface, there is no room for more
    FRONT_WIDTH_CELLS: ClassVar[int] = 2
    # The total field is B1 and the dipole's, which is known. No script reads E yet: along y at the magnetopause, it is
    # the rate of reconnection of a southward run
    DUMPED_FIELDS: ClassVar[tuple] = ("E", "B1")

    # The wind's field, of strength 1. Northward as Aizawa et al. The wind blows along x and north is z, so y is dawnward
    IMF_north: float = 1.0
    IMF_along_wind: float = 0.0
    IMF_dawnward: float = 0.0
    # what each refined level is, from level 1: the boxes of a level
    refined_regions: tuple = ("noses",)

    # d_i. Twice the expected distance of the shock ahead, a short tail that ends in the damping layer, and sides that
    # the shock reaches behind the outflow face
    upstream: float = 36.0
    downstream: float = 44.0
    half_width: float = 64.0

    # Degrees between the normals of the bow shock and of the side of a refined level it leaves through: a run where it
    # is less than the 50 of the rule says how little it accepts
    smallest_shock_crossing: float = level_edges.PARALLEL_BELOW
    # False: a run that only goes through the code. Neither its fronts nor its length are checked
    measures: bool = True

    def __post_init__(self):
        check_strength_of_the_wind_field(self.IMF)

    @property
    def IMF(self):
        return (self.IMF_along_wind, self.IMF_dawnward, self.IMF_north)

    @cached_property
    def dipole_strength(self):
        surface_field = self.dipole_strength_factor * EQUATORIAL_SURFACE_FIELD
        return fields.dipole_strength(surface_field, self.PLANET_RADIUS, self.ndim)

    @cached_property
    def standoff(self):
        """R0."""
        core_radius = self.scaled_planet.core_radius if self.has_core else 0.0
        return references.standoff_with_core(
            self.dipole_strength, WIND.V, core_radius, self.CAVITY_FIELD, STANDOFF_COEFFICIENT, ndim=self.ndim
        )

    @property
    def _lengths_around_centre(self):
        return (self.upstream, self.downstream, self.half_width_factor * self.half_width)

    def refined_boxes(self, level):
        """On whole cells of the coarser level."""
        return REFINED_REGIONS[self.refined_regions[level - 1]][level]


REFINED_REGIONS = {"noses": AROUND_THE_NOSES, "planet": AROUND_THE_PLANET}


# 60 / Omega_ci: 26 R0 / V, 3.8 crossings of the box. In 2D the nose had made 95 % of its way at 10 R0 / V and stood
# from 23 on; the sheath is thinner in 3D. A checkpoint every 6 / Omega_ci, 1500 steps: a whole number of dumps, so that
# they are evenly spaced, as the job counts on
SMALL3D = Mercury3D(
    "small3d",
    largest_patch=12,
    particles_per_cell=40,  # 50 fills the two jobs. 30 on level 1 once the wind has renewed them: 6 for 8 cells
    run_length=26.0,
    dump_period=2.0,
    nbr_restart_files=10,
    smallest_shock_crossing=42.0,
    max_core_hours=1152.0,
)

# The same run with the field of the wind turned: it reconnects with the planet's
SMALL3D_SOUTH = replace(SMALL3D, name="small3d_south", IMF_north=-1.0)

# Along the Parker spiral, 37 degrees from the wind, away from the Sun: duskward as it leaves, no part north or south.
# Ballerini et al. 2026 (10.1186/s40623-026-02562-0) have (-0.8, 0.6, 0.1) with x to the Sun and y to dusk
SMALL3D_SPIRAL = replace(
    SMALL3D, name="small3d_spiral", IMF_north=0.0, IMF_along_wind=0.8, IMF_dawnward=-0.6
)

# Goes through every ingredient in 6 / Omega_ci, and measures nothing: 1.6 cells in the mantle
SMOKE3D = Mercury3D(
    "smoke3d",
    mesh_size=2.0,
    largest_patch=16,
    particles_per_cell=10,
    refined_regions=("planet",),
    upstream=28.0,
    downstream=36.0,
    half_width=40.0,
    run_length=2.2,
    dump_period=1.0,
    first_dump_period=0.05,
    nbr_restart_files=2,
    measures=False,
)

CASES = {case.name: case for case in (SMOKE3D, SMALL3D, SMALL3D_SOUTH, SMALL3D_SPIRAL)}
