"""
The absorbing body in the plasma of a hybrid simulation.
"""

import math
import numbers

import numpy as np

from ..core import phare_utilities
from . import global_vars
from .boundary_layers import damping_layers, mask_layers

_CPPDICT_PATH = "simulation/planet"
_MIN_CELLS_TO_FACES = 2
# minCellsToLevelBorder of amr/tagging/planet_tags.hpp, which says why
_MIN_CELLS_TO_LEVEL_BORDERS = 2


def _is_finite_number(value):
    return isinstance(value, numbers.Real) and math.isfinite(value)


def _check_center(center, ndim):
    center = phare_utilities.listify(center)
    if len(center) != ndim:
        raise ValueError(
            f"Error: planet 'center' must have {ndim} components, got {len(center)}"
        )
    if not all(_is_finite_number(c) for c in center):
        raise ValueError(f"Error: planet 'center' must be finite numbers, got {center}")
    return tuple(float(c) for c in center)


def _check_positive(name, value):
    if not _is_finite_number(value) or value <= 0.0:
        raise ValueError(
            f"Error: planet '{name}' must be a finite number > 0, got {value!r}"
        )
    return float(value)


def _check_interior(radius, core_radius, mantle_resistivity):
    if core_radius is not None:
        core_radius = _check_positive("core_radius", core_radius)
        if core_radius > radius:
            raise ValueError(
                f"Error: planet 'core_radius' {core_radius} is larger than its 'radius' {radius}"
            )
    if mantle_resistivity is not None:
        mantle_resistivity = _check_positive("mantle_resistivity", mantle_resistivity)

    core_fills_planet = core_radius == radius
    has_core_in_mantle = core_radius is not None and not core_fills_planet
    if has_core_in_mantle and mantle_resistivity is None:
        raise ValueError("Error: a planet with a core smaller than it needs 'mantle_resistivity'")
    if core_fills_planet and mantle_resistivity is not None:
        raise ValueError(
            "Error: 'mantle_resistivity' is given for a planet without mantle, all core"
        )
    return core_radius, mantle_resistivity


def _check_away_from_layers(center, radius, sim):
    """The damping and mask layers act on the same fields as the interior of the planet."""
    layers = {
        "damping": damping_layers(sim),
        "mask": mask_layers(sim),
    }
    for kind, layers_of_kind in layers.items():
        for layer in layers_of_kind:
            gap = abs(center[layer["direction"]] - layer["face"]) - radius
            if gap < layer["thickness"]:
                raise ValueError(
                    f"Error: a planet with a core or a mantle must be out of the {kind} layers:"
                    f" the one at {'xyz'[layer['direction']]} = {layer['face']} is"
                    f" {layer['thickness']} thick, the planet is at {gap} from the face"
                )


def _check_away_from_faces(center, radius, sim):
    """Periodic images and planets cut by a face are not handled: the margin keeps an ion from
    going from beyond a face into the planet in one step."""
    margin = _MIN_CELLS_TO_FACES * np.array(sim.dl)
    lower = np.array(center) - radius
    upper = np.array(center) + radius
    if np.any(lower < margin) or np.any(upper > sim.simulation_domain() - margin):
        raise ValueError(
            f"Error: the planet must be at least {_MIN_CELLS_TO_FACES} cells of level 0 away from "
            f"the faces of the domain {tuple(sim.simulation_domain())}, "
            f"it extends from {tuple(lower.tolist())} to {tuple(upper.tolist())}"
        )


def _cells_near_planet(center, radius, *, mesh_size, nbr_cells):
    """Indices, one row per cell, of those of the domain within _MIN_CELLS_TO_LEVEL_BORDERS cells of the
    planet."""
    center = np.array(center)
    margin = _MIN_CELLS_TO_LEVEL_BORDERS
    # one cell more: a planet that ends on a face touches the cell beyond
    lowest = np.floor((center - radius) / mesh_size).astype(int) - margin - 1
    highest = np.floor((center + radius) / mesh_size).astype(int) + margin + 1
    lowest, highest = np.maximum(lowest, 0), np.minimum(highest, nbr_cells - 1)
    around = [np.arange(low, high + 1) for low, high in zip(lowest, highest)]
    cells = np.stack(np.meshgrid(*around, indexing="ij"), axis=-1).reshape(-1, len(center))
    nearest = np.clip(center, (cells - margin) * mesh_size, (cells + 1 + margin) * mesh_size)
    return cells[np.sum((nearest - center) ** 2, axis=-1) <= radius**2]


def _are_in_a_box(cells, boxes):
    """Mask of the cells, one per row, that one of the boxes holds."""
    in_each_box = [np.all((cells >= box.lower) & (cells <= box.upper), axis=-1) for box in boxes]
    return np.any(in_each_box, axis=0)


def _check_away_from_level_borders(center, radius, sim):
    """Next to a border of a refined level that crosses the mantle, the ions would feel eta_m J.
    With tagging the refined levels cover the planet by themselves."""
    for level_key, boxes in (sim.refinement_boxes or {}).items():
        level = int(level_key[1:])
        cells_per_level0_cell = sim.refinement_ratio**level
        near_planet = _cells_near_planet(
            center,
            radius,
            mesh_size=np.array(sim.dl) / cells_per_level0_cell,
            nbr_cells=np.array(sim.cells) * cells_per_level0_cell,
        )
        is_refined = _are_in_a_box(near_planet, boxes)
        border_is_too_close = is_refined.any() and not is_refined.all()
        if border_is_too_close:
            raise ValueError(
                f"Error: the border of refined level {level + 1} crosses a planet with a mantle, or"
                f" is less than {_MIN_CELLS_TO_LEVEL_BORDERS} cells of level {level} away from it:"
                f" the boxes of L{level} must cover the cells from {near_planet.min(axis=0).tolist()}"
                f" to {near_planet.max(axis=0).tolist()}, the planet and its margin, or none of them"
            )


class Planet:
    """
    A body that absorbs the ions of a Hybrid simulation: a disc in 2D, a sphere in 3D.
    Declare it at most once, after the :class:`~pyphare.pharein.Simulation`.

    An ion is removed at the end of the time step that brings it into a cell whose centre is
    inside the body, whatever its refinement level: the surface is a staircase of the finest
    cells there. No ion is loaded inside.

    The fields do not see the body, unless it has an interior: a perfectly conducting core
    (``core_radius``), where the electric field is 0, in a resistive mantle
    (``mantle_resistivity``), where it is ``mantle_resistivity * J`` plus the electron pressure
    term. To give it an interior, give at least one of the two.

    The border of a refined level must not cross a mantle, and no level may appear over a core
    during the run. With ``refinement="tagging"`` the refined levels, up to ``max_nbr_levels``, cover
    a body that has an interior from the start. ``refinement_boxes`` that cross a mantle are refused.

    What is absorbed is written by ``ph.InfoDiagnostics(quantity="absorbed_ions")``.

    **Usage example:**

    .. code-block:: python

        import pyphare.pharein as ph

        ph.Simulation(...)
        ph.Planet(center=(30.0, 20.0), radius=8.0, core_radius=6.0, mantle_resistivity=2.0)
        ph.MaxwellianFluidModel(...)

    **Parameters**:

        * **center** (*tuple*), one component per dimension, measured from the lower corner of
          the domain.
        * **radius** (*float*), > 0. The body must stay at least 2 cells of level 0 away from
          the faces of the domain.
        * **core_radius** (*float*), optional, > 0 and at most ``radius``. If it is equal, the
          body has no mantle.
        * **mantle_resistivity** (*float*), optional, > 0. Needed if the core does not fill the
          body. Without a core the whole body is the mantle. It limits the time step as
          ``resistivity`` does, wherever it is.
    """

    def __init__(self, *, center, radius, core_radius=None, mantle_resistivity=None):
        sim = global_vars.sim
        if sim is None:
            raise RuntimeError("A simulation must be declared before a planet")
        if sim.planet is not None:
            raise RuntimeError("A planet is already declared")
        if "MHDModel" in sim.model_options:
            raise ValueError(
                f"Error: a planet needs a simulation in the HybridModel alone, got {sim.model_options}"
            )
        if sim.ndim == 1:
            raise ValueError("Error: a planet makes no sense in 1D")

        self.center = _check_center(center, sim.ndim)
        self.radius = _check_positive("radius", radius)
        self.core_radius, self.mantle_resistivity = _check_interior(
            self.radius, core_radius, mantle_resistivity
        )
        _check_away_from_faces(self.center, self.radius, sim)
        if self.has_interior():
            _check_away_from_layers(self.center, self.radius, sim)
        if self.mantle_resistivity is not None:
            _check_away_from_level_borders(self.center, self.radius, sim)

        sim.set_planet(self)

    def has_interior(self):
        return self.core_radius is not None or self.mantle_resistivity is not None

    def positions_outside(self, *positions):
        """Those of these points, one array per direction, that are out of the body."""
        squared_distance = sum((x - c) ** 2 for x, c in zip(positions, self.center))
        outside = squared_distance > self.radius**2
        return tuple(x[outside] for x in positions)

    def populate_dict(self, dp):
        """
        :meta private:
        """
        for axis, component in zip("xyz", self.center):
            dp.add_double(f"{_CPPDICT_PATH}/center/{axis}", component)
        dp.add_double(f"{_CPPDICT_PATH}/radius", self.radius)
        if self.core_radius is not None:
            dp.add_double(f"{_CPPDICT_PATH}/core_radius", self.core_radius)
        if self.mantle_resistivity is not None:
            dp.add_double(f"{_CPPDICT_PATH}/mantle_resistivity", self.mantle_resistivity)
