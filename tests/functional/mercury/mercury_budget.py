"""
What to look at before launching a Mercury run: stability numbers, geometry, cost.

    budget = Budget(parameters)     the numbers, 2D. Budget3D is in mercury_budget_3d.py
    budget.table()                  as text
    budget.check()                  raises BudgetError, listing every budget that is broken

    python3 mercury_2d.py --case scan --budget
"""

from functools import cached_property
from math import inf, pi
from typing import ClassVar

import mercury_level_edges as level_edges
import mercury_references as references
import numpy as np
from mercury_parameters import (
    BAND_DENSITIES,
    LARGEST_MESH_AT_SHOCK,
    SHOCK_FINEST_LEVEL,
    STAIRCASES,
)
from mercury_run import DENSITY_AT_REST, DENSITY_FLOOR, WIND

# Seconds per push of one macro-particle on one core: measured on level 0 (LOG, M0), 2D order 1.
# With a refined level the log gives 1.9 us per particle of level 0 and coarse step, in a run where
# those are 5 pushes (the level has as many particles as level 0 and makes 4 steps): 0.38 us.
SECONDS_PER_PUSH = (0.31e-6, 0.47e-6)
# Seconds of core per cell and step of its level, on top of the pushes: fields, exchanges, ions of the ghost cells,
# and the ranks that wait for the busiest one. Measured on scan, 16 ranks, patches of 10 to 40 cells
SECONDS_PER_CELL_STEP = 26e-6
# Mean density in the staircases, planet and tail included: 0.73 in level 1 and 0.70 in level 2 on the dumps of
# edge_none_long (see MeasuredFronts2D), t = 45 to 157
STAIRCASE_DENSITY = 0.75
# Particle, its copies and the buffers (cost table of the contradictor C2, section 4)
BYTES_PER_PARTICLE = 100

# An ion at the wind speed plus this many thermal speeds must not cross a cell in a step: beyond a
# face there is one cell of ions. The number pharein's own warning uses.
FASTEST_ION_THERMAL_SPEEDS = 3.0
# The mantle's memory of the start must be gone before the end
SHORTEST_RUN_IN_MANTLE_TIMES = 10.0
# Steady boundaries need this part of BowShock2D.SETTLING_TIME, at least
SHORTEST_RUN_IN_SETTLING_TIMES = 0.95


class BudgetError(ValueError):
    pass


class RunBudget:
    """What does not depend on the dimension. Budget and Budget3D give the density of each level, the fronts, and what
    else can be broken."""

    SECONDS_PER_PUSH: ClassVar[tuple] = SECONDS_PER_PUSH
    SECONDS_PER_CELL_STEP: ClassVar[float] = SECONDS_PER_CELL_STEP
    BYTES_PER_PARTICLE: ClassVar[float] = BYTES_PER_PARTICLE
    COST_LABEL: ClassVar[str] = "cost, ranks that wait included"

    def __init__(self, parameters):
        self.parameters = parameters
        self._check_room_for_the_start()

    def _check_room_for_the_start(self):
        """The front of the start must end before the surface. No other number exists without a start."""
        p = self.parameters
        nearest_front = p.PLANET_RADIUS + 0.5 * p.front_width
        if p.start_front <= nearest_front:
            raise BudgetError(
                f"{p.name}: the dipole holds the wind at {p.start_front:.1f} d_i, the start needs more "
                f"than {nearest_front:.1f} (planet and half of the front)"
            )

    # ------------------------------------------------------------------------------- stability

    def whistler_number(self, B, n, limited):
        p = self.parameters
        if limited:
            n = max(n, DENSITY_FLOOR, p.limiter_constant * B)
        return references.whistler_number(B, n, p.time_step, p.mesh_size)

    def diffusion_number(self, resistivity, B, level=0):
        """Of this resistivity and of the hyper-resistivity of an empty cell with the field B, together. The same on
        every level."""
        p = self.parameters
        in_an_empty_cell = references.spatial_hyper_resistivity_factor(B, n=0.0) / 4**level
        return references.diffusion_number(
            resistivity,
            p.hyper_resistivity * in_an_empty_cell,
            p.time_step_of(level),
            (p.mesh_size_of(level),) * p.ndim,
        )

    @property
    def largest_resistivity(self):
        """Next to the strong field of the surface."""
        return self.parameters.mantle_resistivity

    def dissipation_number(self, B, level=0):
        """An upper bound: the solver turns the hyper-resistivity off in the body, the two only meet at its surface."""
        return self.diffusion_number(self.largest_resistivity, B, level)

    @property
    def largest_field_in_budget(self):
        """The |B| of an empty cell where dissipation_number, linear in B, fills the budget."""
        without_field = self.dissipation_number(0.0)
        per_unit_field = self.dissipation_number(1.0) - without_field
        return (references.STABILITY_BUDGET - without_field) / per_unit_field

    @property
    def hyper_resistivity_margin(self):
        """Over the smallest value that holds the noise at the edge of a refined level."""
        p = self.parameters
        smallest = references.smallest_hyper_resistivity(p.mesh_size, DENSITY_FLOOR)
        return p.hyper_resistivity / smallest

    @cached_property
    def largest_surface_field(self):
        """|B| of the start on the planet's surface."""
        p = self.parameters
        surface = [c + p.PLANET_RADIUS * u for c, u in zip(p.centre, directions(p.ndim), strict=True)]
        B1 = np.array([component(*surface) for component in p.start.magnetic_functions()])
        return np.max(np.linalg.norm(B1 + p.dipole.field(*surface), axis=0))

    def limiter_radius(self, n):
        """Distance to the dipole within which C |B| > n on the dayside equator. The field there is
        the dipole's and the magnetopause currents', M / r^d + CAVITY_FIELD M / R0^d (without the
        core's answer). Not beyond R0, where the dipole's field stops."""
        p = self.parameters
        weakest_limited_field = n / p.limiter_constant
        dipole_at_standoff = p.dipole_strength / p.standoff**p.ndim
        dipole_part = weakest_limited_field - p.CAVITY_FIELD * dipole_at_standoff
        if dipole_part <= dipole_at_standoff:
            return p.standoff
        return (p.dipole_strength / dipole_part) ** (1.0 / p.ndim)

    @property
    def cells_per_step_of_a_fast_ion(self):
        p = self.parameters
        speed = WIND.V + FASTEST_ION_THERMAL_SPEEDS * WIND.ion_vth
        return speed * p.time_step / p.mesh_size

    # ------------------------------------------------------------------------- times and lengths

    @property
    def mantle_diffusion_time(self):
        p = self.parameters
        core_radius = p.planet.core_radius if p.has_core else 0.0
        return references.diffusion_decay_time(
            p.PLANET_RADIUS, p.mantle_resistivity, p.ndim, core_radius
        )

    @property
    def mantle_cells(self):
        p = self.parameters
        thickness = p.PLANET_RADIUS - p.planet.core_radius
        return thickness / p.mesh_size_of(p.nbr_levels - 1)

    @property
    def box_crossing_time(self):
        domain = self.parameters.domain
        return (domain.upstream + domain.downstream) / WIND.V

    def cells_to_fronts(self, level):
        """{front: cells of the coarser level between it and the nearest border of 'level' parallel to it}."""
        p = self.parameters
        boxes, coarse_mesh = p.refined_boxes(level), p.mesh_size_of(level - 1)
        return {
            front.name: level_edges.cells_to_front(front, boxes, coarse_mesh)
            for front in self.slow_fronts
        }

    @property
    def gap_before_outflow_layer(self):
        """From the edge of level 1, or from the planet without it, to the damping layer."""
        p = self.parameters
        reach = p.PLANET_RADIUS
        if p.refined_regions:
            reach = max(box.upper[0] for box in p.refined_boxes(1))
        return p.domain.downstream - p.OUTFLOW_LAYER_THICKNESS - reach

    # ------------------------------------------------------------------------------------- cost

    def nbr_particles(self, level):
        p = self.parameters
        return self.mean_density(level) * p.particles_per_cell * p.nbr_cells(level)

    def nbr_steps(self, level):
        return self.parameters.nbr_steps * 4**level

    @property
    def nbr_pushes(self):
        return sum(self.nbr_particles(level) * self.nbr_steps(level) for level in self._levels)

    @property
    def nbr_cell_steps(self):
        return sum(self.parameters.nbr_cells(level) * self.nbr_steps(level) for level in self._levels)

    @property
    def core_hours(self):
        """(lowest, highest): the pushes, and what goes with the cells. Output not counted."""
        cells = self.nbr_cell_steps * self.SECONDS_PER_CELL_STEP
        return tuple((self.nbr_pushes * push + cells) / 3600.0 for push in self.SECONDS_PER_PUSH)

    @property
    def memory_GB(self):
        return sum(self.nbr_particles(level) for level in self._levels) * self.BYTES_PER_PARTICLE / 1e9

    @property
    def _levels(self):
        return range(self.parameters.nbr_levels)

    @property
    def _levels_in_boxes(self):
        """The levels whose borders are known before the run. Those in bands are looked at after it, mercury_2d_borders.py."""
        return range(1, 1 + len(self.parameters.refined_regions))

    # ----------------------------------------------------------------------------- the verdict

    def _broken_stability(self):
        dissipation = self.dissipation_number(self.largest_surface_field)
        if dissipation > references.STABILITY_BUDGET:
            yield f"dissipation number {dissipation:.3f}, above {references.STABILITY_BUDGET:g}"
        if self.hyper_resistivity_margin < 1.0:
            yield f"hyper-resistivity {self.hyper_resistivity_margin:.2f} times the smallest one"
        if self.cells_per_step_of_a_fast_ion > 1.0:
            yield f"a fast ion crosses {self.cells_per_step_of_a_fast_ion:.2f} cells in a step"

    def _broken_layer(self):
        if self.gap_before_outflow_layer <= 0.0:
            yield "the damping layer of the outflow face reaches level 1 or the planet"

    def _held_fronts(self):
        for level in self._levels_in_boxes:
            for front, cells in self.cells_to_fronts(level).items():
                if cells < level_edges.NEAREST_BORDER_CELLS:
                    yield (
                        f"a border of level {level} may hold the {front}: parallel to it, {cells:.1f} cells of level "
                        f"{level - 1} away, less than {level_edges.NEAREST_BORDER_CELLS:g}"
                    )

    def _broken_mantle_memory(self):
        if self.parameters.final_time < SHORTEST_RUN_IN_MANTLE_TIMES * self.mantle_diffusion_time:
            yield f"the mantle needs {self.mantle_diffusion_time:.2f} to forget the start"

    def _broken_cost(self):
        lowest_cost, _ = self.core_hours
        if lowest_cost > self.parameters.max_core_hours:
            yield (
                f"the run costs {lowest_cost:.0f} core-hours or more, above max_core_hours = "
                f"{self.parameters.max_core_hours:g}"
            )

    def check(self):
        broken = self.broken()
        if broken:
            raise BudgetError(f"{self.parameters.name}: " + "; ".join(broken))

    # -------------------------------------------------------------------------------- the table

    def table(self):
        width = max(len(label) for label, _ in self._rows())
        rows = [f"  {label:<{width}}  {value}" for label, value in self._rows()]
        return "\n".join([f"{self.parameters.name}", *rows])

    def _per_level(self, quantity, form):
        return " / ".join(format(quantity(level), form) for level in self._levels)

    def _rows_of_the_mesh(self):
        p = self.parameters
        cells = " x ".join(str(cells) for cells in p.cells)
        return [
            ("dipole strength M, standoff R0", f"{p.dipole_strength:.0f}, {p.standoff:.2f} d_i"),
            ("box, cells of level 0", f"{cells}, planet at {p.centre}"),
            ("box around the planet", f"-{p.domain.upstream:g} .. {p.domain.downstream:g}, "
                                      f"+-{p.domain.half_width:g} d_i"),
            ("dx per level", self._per_level(p.mesh_size_of, "g")),
            ("dt per level", self._per_level(p.time_step_of, ".3g")),
        ]  # fmt: skip

    def _rows_of_stability(self):
        p = self.parameters
        surface = (self.largest_surface_field, DENSITY_FLOOR)
        wind = (1.0, 1.0)
        densities = (DENSITY_FLOOR, DENSITY_AT_REST, 1.0)
        radii = ", ".join(f"{self.limiter_radius(n):.1f} (n = {n:g})" for n in densities)
        return [
            ("whistler number at the surface", f"{self.whistler_number(*surface, False):.2f}, "
                                               f"limited {self.whistler_number(*surface, True):.2f}"),
            ("whistler number in the wind", f"{self.whistler_number(*wind, False):.3f}, "
                                            f"limited {self.whistler_number(*wind, True):.3f}"),
            ("limiter constant C", f"{p.limiter_constant:g}"),
            ("limiter on within, from the dipole", radii),
            ("mantle resistivity", f"{p.mantle_resistivity:g}, "
                                   f"{self.mantle_cells:g} cells in the mantle"),
            ("hyper-resistivity, 'spatial' mode", f"{p.hyper_resistivity:g}, "
                                                  f"{self.hyper_resistivity_margin:.1f} times its bound"),
            ("dissipation number, all levels", f"{self.dissipation_number(surface[0]):.3f} in an empty "
                                               f"cell at the surface, |B| = {surface[0]:.1f}; 1 at "
                                               f"|B| = {self.largest_field_in_budget:.0f}"),
            ("damping layer at the outflow face", f"{p.OUTFLOW_LAYER_THICKNESS:g} d_i, resistivity up to "
                                                  f"{p.OUTFLOW_LAYER_RESISTIVITY:g}, "
                                                  f"{self.gap_before_outflow_layer:.0f} d_i behind "
                                                  f"{'level 1' if p.refined_regions else 'the planet'}"),
            ("mantle diffusion time", f"{self.mantle_diffusion_time:.3f}"),
        ]  # fmt: skip

    def _rows_of_fronts(self):
        """Borders that lie across a front are not counted: 'none' if there is no other."""

        def distance_to(front, cells):
            return f"{cells:.1f} ({front})" if np.isfinite(cells) else f"none ({front})"

        for level in self._levels_in_boxes:
            distances = ", ".join(distance_to(*item) for item in self.cells_to_fronts(level).items())
            yield (
                f"cells to a front, level {level}",
                f"{distances}; {level_edges.NEAREST_BORDER_CELLS:g} wanted",
            )

    def _rows_of_cost(self):
        low_cost, high_cost = self.core_hours
        return [
            ("cells per level", self._per_level(self.parameters.nbr_cells, "d")),
            ("macro-particles per level", self._per_level(self.nbr_particles, ".2e")),
            ("memory", f"{self.memory_GB:.1f} GB"),
            (self.COST_LABEL, f"{low_cost:.3g} to {high_cost:.3g} core-hours"),
        ]


def directions(ndim):
    """Unit vectors all around, a degree or less apart: one array per coordinate."""
    if ndim == 2:
        angle = np.linspace(0.0, 2.0 * pi, 721)
        return np.cos(angle), np.sin(angle)
    from_north, around = np.meshgrid(np.linspace(0.0, pi, 181), np.linspace(0.0, 2.0 * pi, 361))
    return (
        np.sin(from_north).ravel() * np.cos(around).ravel(),
        np.sin(from_north).ravel() * np.sin(around).ravel(),
        np.cos(from_north).ravel(),
    )


class Budget(RunBudget):
    """2D."""

    @property
    def largest_resistivity(self):
        """Mantle or damping layer, the latter as if it met the field of the surface."""
        p = self.parameters
        return max(p.mantle_resistivity, p.OUTFLOW_LAYER_RESISTIVITY)

    @property
    def slow_fronts(self):
        return level_edges.slow_fronts(self.parameters)

    @property
    def time_to_open_the_day_side(self):
        """The closed flux ahead of the core, over the flux V b the wind brings per unit time. In 2D the lines the tail
        closes do not come back ahead of a core that holds them, so nothing replaces this flux."""
        p = self.parameters
        flux_of_the_wind = WIND.V * p.southward_IMF
        if flux_of_the_wind == 0.0:
            return inf
        core_begins = p.centre[0] - p.planet.core_radius
        x = np.linspace(0.0, core_begins, 2000)
        y = np.full_like(x, p.dipole.position[1])
        A_z = (p.start.vector_potential_B1(x, y) + p.dipole.potential(x, y))[2]
        at_magnetopause, at_core = np.max(A_z), A_z[-1]
        return (at_magnetopause - at_core) / flux_of_the_wind

    @property
    def run_in_settling_times(self):
        p = self.parameters
        settling = references.BowShock2D.SETTLING_TIME * p.standoff / WIND.V
        return p.final_time / settling

    @property
    def standing_nose(self):
        """Of the bow shock, where it was measured, at the size of this magnetosphere."""
        measured = references.MeasuredFronts2D
        return measured.BOW_SHOCK_NOSE / measured.STANDOFF * self.parameters.standoff

    @property
    def mesh_at_the_nose(self):
        """Of the finest level that reaches the nose of the shock."""
        p = self.parameters
        if p.nbr_band_levels:
            return p.mesh_size_of(min(p.nbr_band_levels, SHOCK_FINEST_LEVEL))
        holds_the_nose = [
            level
            for level in self._levels_in_boxes
            if -p.stairs(level)[0].begins > self.standing_nose
        ]
        return p.mesh_size_of(max(holds_the_nose, default=0))

    @property
    def shock_height_at_outflow(self):
        """For a box that ends at BowShock2D.DOWNSTREAM. The gas estimate, too large: 148 to 159 d_i in the run of
        MeasuredFronts2D, for 222."""
        return max(references.BowShock2D.HEIGHT_DOWNSTREAM) * self.parameters.standoff

    @property
    def measured_shock_height_at_outflow(self):
        """With the field out of the plane, at the size of this magnetosphere, straight on behind the place where it was
        measured: the shock bends towards the wind, so not more."""
        measured, p = references.MeasuredFronts2D, self.parameters
        size = p.standoff / measured.STANDOFF
        farther = p.domain.downstream - size * measured.BEHIND
        return size * measured.BOW_SHOCK_HEIGHT_BEHIND + measured.BOW_SHOCK_SLOPE_BEHIND * farther

    @property
    def side_face_field(self):
        """Field the side faces add at the subsolar magnetopause, over the field there. The normal
        field is 0 on them, as with mirror dipoles 2 k H away, k = +-1, +-2...: at most
        2 sum_k M / (2 k H)^2 = pi^2 M / (12 H^2)."""
        p = self.parameters
        added = pi**2 * p.dipole_strength / (12.0 * p.domain.half_width**2)
        return added / references.ram_pressure_field(WIND.V)

    def mean_density(self, level):
        """Particles per cell over the nominal number: the shocked wind is denser."""
        if level == 0:
            return max(references.BowShock2D.MEAN_DENSITY_IN_DOMAIN)
        if self.parameters.nbr_band_levels:
            return BAND_DENSITIES[level - 1]
        if self.parameters.refined_regions[level - 1] in STAIRCASES:
            return STAIRCASE_DENSITY
        return max(references.BowShock2D.MEAN_DENSITY_AT_MAGNETOPAUSE)

    def broken(self):
        """One sentence per broken budget."""
        broken = [*self._broken_stability(), *self._broken_layer()]
        if self.parameters.has_core and self.parameters.final_time > self.time_to_open_the_day_side:
            broken.append(
                "the conducting core holds Ez = 0 and the wind Ez = V b: no steady state in 2D, the closed flux ahead of "
                f"the planet lasts {self.time_to_open_the_day_side:.0f} / Omega_ci. Use --no-core or a shorter run"
            )
        if not self.parameters.borders_may_hold_fronts:
            broken += self._held_fronts()
        if self.parameters.measures_bow_shock:
            broken += self._broken_geometry()
        return [*broken, *self._broken_cost()]

    def _broken_geometry(self):
        p = self.parameters
        if self.standing_nose >= p.domain.upstream:
            yield f"the bow shock ({self.standing_nose:.0f}) reaches the inflow face"
        if self.mesh_at_the_nose > LARGEST_MESH_AT_SHOCK:
            yield (
                f"the bow shock is on a mesh of {self.mesh_at_the_nose:g}, it was only tried up to "
                f"{LARGEST_MESH_AT_SHOCK:g}"
            )
        if self.shock_height_at_outflow >= p.domain.half_width:
            yield f"the bow shock ({self.shock_height_at_outflow:.0f}) reaches the side faces"
        if self.run_in_settling_times < SHORTEST_RUN_IN_SETTLING_TIMES:
            yield f"the run lasts {self.run_in_settling_times:.2f} settling times of the bow shock"
        yield from self._broken_mantle_memory()

    def _rows(self):
        p = self.parameters
        return [
            *self._rows_of_the_mesh(),
            ("run length", f"{p.final_time:g} / Omega_ci, {p.nbr_steps} steps, "
                           f"{p.final_time / self.box_crossing_time:.1f} box crossings, "
                           f"{self.run_in_settling_times:.2f} settling times"),
            *self._rows_of_stability(),
            ("bow shock expected at", f"{self.standing_nose:.1f} d_i, as measured without refined level"),
            *self._rows_of_fronts(),
            ("shock height at the outflow face", f"{self.shock_height_at_outflow:.0f} d_i for a gas and "
                                                 f"3.5 R0, {self.measured_shock_height_at_outflow:.0f} as measured"),
            ("field added by the side faces", f"{100 * self.side_face_field:.2f} % at the "
                                              "magnetopause"),
            *self._rows_of_cost(),
        ]  # fmt: skip
