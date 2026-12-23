"""
What to look at before launching a 3D Mercury run: see mercury_budget.py.

    python3 mercury_3d.py --case small3d --budget
"""

from functools import cached_property
from typing import ClassVar

import mercury_level_edges as level_edges
import mercury_references as references
import numpy as np
from mercury_budget import RunBudget
from mercury_run import DENSITY_AT_REST, WIND

# Measured with order 1, 6 refined particles, a uniform wind on a planet, patches of 12 cells (m8/cost_3d.txt). Per push,
# 1 and 8 ranks: 0.38 and 0.40. Per cell and step of its level, exchanges and a dipole in B0 included, 8 ranks. No rank waited for ions there
SECONDS_PER_PUSH_3D = 0.38e-6
SECONDS_PER_CELL_STEP_3D = 14.3e-6
# The time of the busiest rank over the mean one. PHARE gives every rank as many cells, and the sheath has the ions. A
# model of the patches of small3d on 192 ranks gives 1.76 (m8/ranks_and_patches_3d.py); in 2D the same model gave 1.3 to
# 2 times what was then measured. NOT MEASURED in 3D
LARGEST_WAIT_3D = 1.76 / 1.3
BYTES_PER_PARTICLE_3D = 180
BYTES_PER_CELL_3D = 5000
RANK_ALONE_GB = 0.25  # each rank, before any cell

BYTES_PER_SAVED_PARTICLE = 68  # weight, cell, place in it, velocity

# In units of R0 / V. In 2D (MeasuredFronts2D) the nose of the shock stood from 99 / Omega_ci on
STEADY_IN_2D = 99.0 * WIND.V / references.MeasuredFronts2D.STANDOFF
# |B| in the lobes at 25 d_i behind a planet of 15 is 3 (2D, southward field): nearer than the layer, so not more there
LARGEST_FIELD_IN_THE_LAYER = 3.0

BYTES_PER_VALUE, GHOST_NODES = 4, 2  # of the files of the fields
VALUES_PER_NODE = 10  # E, B1, bulk velocity, density


class Budget3D(RunBudget):
    COST_LABEL: ClassVar[str] = "cost, without and with ranks that wait"

    # ------------------------------------------------------------------------------- stability

    @property
    def dissipation_in_the_layer(self):
        """Apart from the mantle's: the layer is far from the surface and from its field."""
        return self.diffusion_number(self.parameters.OUTFLOW_LAYER_RESISTIVITY, LARGEST_FIELD_IN_THE_LAYER)

    # ---------------------------------------------------------------------------------- fronts

    @cached_property
    def slow_fronts(self):
        return level_edges.slow_fronts_3d(self.parameters)

    def shock_crossings(self, level):
        """{shock: degrees between its normal and that of the border it leaves the level through}"""
        boxes = self.parameters.refined_boxes(level)
        return {
            shock.name: level_edges.angle_where_it_crosses(shock, boxes)
            for shock in level_edges.bow_shocks_3d(self.parameters)
        }

    def noses_of_the_shock(self):
        """d_i: the nearest, the expected and the farthest one."""
        return [nose * self.parameters.PLANET_RADIUS for nose in references.PublishedFronts3D.BOW_SHOCK_NOSES]

    def distance_to_the_axis(self, profile, x):
        """Of a front of references.PublishedFronts3D, x from the planet's centre. 0 ahead of its nose."""
        along, outwards = profile.T
        return np.interp(x, along, outwards, left=0.0)

    @property
    def shock_height_at_outflow(self):
        """For the expected nose."""
        _, expected, _ = self.noses_of_the_shock()
        shock = references.PublishedFronts3D.bow_shock(expected)
        return self.distance_to_the_axis(shock, self.parameters.domain.downstream)

    # ------------------------------------------------------------------------------------- cost

    def mean_density(self, level):
        """Of a sheath compressed everywhere as at its nose, too much for its flanks, between the wind and an empty
        magnetosphere, on level 0 or in the boxes of the level."""
        p = self.parameters
        if level > 0:
            boxes = p.refined_boxes(level)
            volumes = [np.prod(np.subtract(box.upper, box.lower)) for box in boxes]
            return np.average([self._mean_density_in(box.lower, box.upper) for box in boxes], weights=volumes)
        lower = (-p.domain.upstream, -p.domain.half_width, -p.domain.half_width)
        upper = (p.domain.downstream, p.domain.half_width, p.domain.half_width)
        return self._mean_density_in(lower, upper)

    def _mean_density_in(self, lower, upper):
        x, y, z = np.meshgrid(
            *(np.arange(first + 0.5, last) for first, last in zip(lower, upper, strict=True)), indexing="ij"
        )
        from_axis = np.hypot(y, z - self.parameters.planet.dipole_north_offset)
        _, nose, _ = self.noses_of_the_shock()
        shapes = references.PublishedFronts3D
        in_shock = from_axis < self.distance_to_the_axis(shapes.bow_shock(nose), x)
        in_magnetopause = from_axis < self.distance_to_the_axis(shapes.magnetopause(self.parameters.standoff), x)
        in_planet = x**2 + y**2 + z**2 < self.parameters.PLANET_RADIUS**2
        compression = references.perpendicular_shock_compression(WIND.M_A, WIND.beta_i, WIND.beta_e)
        n = np.where(in_shock, compression, 1.0)
        n = np.where(in_magnetopause, DENSITY_AT_REST, n)
        return np.mean(np.where(in_planet, 0.0, n))

    @property
    def core_hours(self):
        """(if no rank waits, if they wait for the busiest one as much as expected). Output not counted."""
        seconds = self.nbr_pushes * SECONDS_PER_PUSH_3D + self.nbr_cell_steps * SECONDS_PER_CELL_STEP_3D
        return (seconds / 3600.0, LARGEST_WAIT_3D * seconds / 3600.0)

    @property
    def memory_GB(self):
        """Of the particles and the cells, all ranks together: RANK_ALONE_GB per rank on top."""
        cells = sum(self.parameters.nbr_cells(level) for level in self._levels)
        return (self._nbr_particles_in_all * BYTES_PER_PARTICLE_3D + cells * BYTES_PER_CELL_3D) / 1e9

    @property
    def _nbr_particles_in_all(self):
        return sum(self.nbr_particles(level) for level in self._levels)

    @property
    def checkpoint_GB(self):
        """The ions alone."""
        return self._nbr_particles_in_all * BYTES_PER_SAVED_PARTICLE / 1e9

    @property
    def files_GB(self):
        """All the dumps of the fields, the ghost nodes of patches of the largest size included. No checkpoint."""
        p = self.parameters
        with_ghosts = (1.0 + (2 * GHOST_NODES + 1) / p.largest_patch) ** p.ndim
        nodes = sum(p.nbr_cells(level) for level in self._levels) * with_ghosts
        return nodes * VALUES_PER_NODE * BYTES_PER_VALUE * len(p.dump_times) / 1e9

    # ----------------------------------------------------------------------------- the verdict

    def broken(self):
        """One sentence per broken budget."""
        broken = [*self._broken_stability(), *self._broken_layer()]
        if self.parameters.measures:
            broken += [*self._held_fronts(), *self._broken_geometry(), *self._broken_mantle_memory()]
        return [*broken, *self._broken_cost()]

    def _broken_layer(self):
        yield from super()._broken_layer()
        if self.dissipation_in_the_layer > references.STABILITY_BUDGET:
            yield f"dissipation number {self.dissipation_in_the_layer:.3f} in the damping layer"

    def _held_fronts(self):
        yield from super()._held_fronts()
        accepted = self.parameters.smallest_shock_crossing
        for level in self._levels_in_boxes:
            for shock, degrees in self.shock_crossings(level).items():
                if degrees < accepted:
                    yield (
                        f"a side of level {level} may hold the {shock}, which crosses it at {degrees:.0f} degrees, "
                        f"less than {accepted:g}"
                    )

    def _broken_geometry(self):
        p = self.parameters
        *_, farthest_nose = self.noses_of_the_shock()
        if farthest_nose > 0.75 * p.domain.upstream:
            yield f"the bow shock ({farthest_nose:.0f}) may come near the inflow face"
        if self.shock_height_at_outflow + p.planet.dipole_north_offset >= p.domain.half_width:
            yield f"the bow shock ({self.shock_height_at_outflow:.0f}) reaches the side faces"
        if p.run_length < STEADY_IN_2D:
            yield f"the run lasts {p.run_length:g} R0 / V, the shock needed {STEADY_IN_2D:.0f} to stand in 2D"

    # -------------------------------------------------------------------------------- the table

    def _rows(self):
        p = self.parameters
        noses = " / ".join(f"{nose:.1f}" for nose in self.noses_of_the_shock())
        return [
            *self._rows_of_the_mesh(),
            ("field of the wind", f"{p.IMF}"),
            ("run length", f"{p.final_time:g} / Omega_ci, {p.nbr_steps} steps, "
                           f"{p.final_time / self.box_crossing_time:.1f} box crossings, "
                           f"{p.final_time * WIND.V / p.standoff:.0f} R0 / V"),
            *self._rows_of_stability(),
            ("dissipation number in the damping layer", f"{self.dissipation_in_the_layer:.3f} at |B| = "
                                                        f"{LARGEST_FIELD_IN_THE_LAYER:g}"),
            ("bow shock, nearest / expected / farthest", f"{noses} d_i"),
            *self._rows_of_fronts(),
            *self._rows_of_crossings(),
            ("shock height at the outflow face", f"{self.shock_height_at_outflow:.0f} d_i"),
            *self._rows_of_cost(),
            ("memory of each rank on top", f"{RANK_ALONE_GB} GB"),
            ("files of the fields", f"{self.files_GB:.0f} GB in {len(p.dump_times)} dumps"),
            ("checkpoints", f"{p.nbr_restart_files}, {self.checkpoint_GB:.0f} GB of ions in each"),
        ]  # fmt: skip

    def _rows_of_crossings(self):
        accepted = self.parameters.smallest_shock_crossing
        for level in self._levels_in_boxes:
            angles = ", ".join(
                f"{degrees:.0f} ({shock})" for shock, degrees in self.shock_crossings(level).items()
            )
            yield (
                f"degrees where it crosses, level {level}",
                f"{angles}; {level_edges.PARALLEL_BELOW:g} wanted, {accepted:g} accepted",
            )
