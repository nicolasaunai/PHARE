"""
The absorbing body in the plasma of a hybrid simulation.
"""

import math
import numbers

import numpy as np

from ..core import phare_utilities
from . import global_vars

_CPPDICT_PATH = "simulation/planet"
_MIN_CELLS_TO_FACES = 2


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


def _check_radius(radius):
    if not _is_finite_number(radius) or radius <= 0.0:
        raise ValueError(
            f"Error: planet 'radius' must be a finite number > 0, got {radius!r}"
        )
    return float(radius)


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


class Planet:
    """
    A body that absorbs the ions of a Hybrid simulation: a disc in 2D, a sphere in 3D.
    Declare it at most once, after the :class:`~pyphare.pharein.Simulation`.

    An ion is removed at the end of the time step that brings it into a cell whose centre is
    inside the body, whatever its refinement level: the surface is a staircase of the finest
    cells there. No ion is loaded inside. The fields do not see the body.

    What is absorbed is written by ``ph.InfoDiagnostics(quantity="absorbed_ions")``.

    **Usage example:**

    .. code-block:: python

        import pyphare.pharein as ph

        ph.Simulation(...)
        ph.Planet(center=(30.0, 20.0), radius=8.0)
        ph.MaxwellianFluidModel(...)

    **Parameters**:

        * **center** (*tuple*), one component per dimension, measured from the lower corner of
          the domain.
        * **radius** (*float*), > 0. The body must stay at least 2 cells of level 0 away from
          the faces of the domain.
    """

    def __init__(self, *, center, radius):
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
        self.radius = _check_radius(radius)
        _check_away_from_faces(self.center, self.radius, sim)

        sim.set_planet(self)

    def populate_dict(self, dp):
        """
        :meta private:
        """
        for axis, component in zip("xyz", self.center):
            dp.add_double(f"{_CPPDICT_PATH}/center/{axis}", component)
        dp.add_double(f"{_CPPDICT_PATH}/radius", self.radius)
