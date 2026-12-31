"""
Boundary-condition resolution and validation for pharein.Simulation.

'domain_boundaries' (the public Simulation constructor option) is a per-location dict:
  {"xlower": {"type": "open"}, "xupper": {"type": "super-magnetofast-inflow", "density": ..., ...}}

Each type lists the models that support it (attribute 'models'): super-magnetofast-inflow is MHD
only, super-magnetofast-hybrid-inflow is hybrid only, open and reflective are both.

Each location dict holds the boundary type and, at the same level, the parameters of that type.

A direction is periodic unless one of its locations appears in 'domain_boundaries', in which case it is
physical and both of its locations must be given.

resolve_boundaries(ndim, **kwargs) is the single entry point used by Simulation's checker()
pipeline; it returns the per-direction periodicity flags, stored as Simulation.periodicities, and
a dict[location] -> Boundary stored as Simulation.domain_boundaries.

The layers next to the faces are in boundary_layers.py; what the mesh, the time step and the model say
of the faces is checked in boundary_checks.py.
"""

import inspect
import math
import numbers
from abc import ABC
from dataclasses import MISSING, InitVar, dataclass, fields
from inspect import signature

import numpy as np

from ..core import phare_utilities
from .boundary_layers import read_damping_layer, read_mask_layer
from .face import Face


@dataclass
class Boundary(ABC):
    """Base class holding the serialisation entry point common to every BC type."""

    type = None
    models = frozenset({"MHDModel", "HybridModel"})

    def populate_dict(self, dp, bc_path, ndim):
        dp.add_enum_int(
            f"{bc_path}/type", "BoundaryType", boundary_type_enum_member(self.type)
        )


def boundary_type_enum_member(boundary_type):
    return boundary_type.replace("-", "_")


@dataclass
class NoneBoundary(Boundary):
    type = "none"


@dataclass
class OpenBoundary(Boundary):
    """Open face. MHD: zero-gradient. Hybrid: outflow (particles leave, nothing comes back),
    with an optional damping layer (see read_damping_layer). The layer is taken by hybrid
    open faces only; inflow and reflective faces refuse the key, and
    in a mixed hybrid/MHD run the MHD levels ignore it.

    Hybrid outflow is only valid for a plasma that leaves faster than its fast speed (see
    warn_hybrid_open_faces_need_super_fast_outflow)."""

    type = "open"
    damping_layer: object = None
    location: InitVar[str] = None
    ndim: InitVar[int] = None

    def __post_init__(self, location, ndim):
        if self.damping_layer is not None:
            self.damping_layer = read_damping_layer(location, self.damping_layer)


@dataclass
class ReflectiveBoundary(Boundary):
    type = "reflective"


def _nbr_arguments_to_give(location, key, fn):
    """The number of arguments a call must give to the function of a face quantity: its
    positional parameters without a default. A parameter with a default keeps it (it is not
    taken for a coordinate or the time), and *args is refused: it cannot say whether the
    function takes the time."""
    parameters = inspect.signature(fn).parameters.values()
    if any(p.kind is p.VAR_POSITIONAL for p in parameters):
        raise ValueError(
            f"'{key}' at inflow boundary '{location}' is a function of *args: name its "
            f"arguments, the coordinates optionally followed by the time"
        )
    return sum(
        p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD) and p.default is p.empty
        for p in parameters
    )


def _as_function_of_space_and_time(location, key, fn, ndim):
    """A face quantity given as a function, as the function of the coordinates and the time
    that C++ calls with arrays of coordinates and one time.

    The user function takes the coordinates, f(x[, y[, z]]), or the coordinates and the time,
    f(x[, y[, z]], t). The returned function gives one float per point: a user function that
    returns a number gives that number at every point."""
    nbr_arguments = _nbr_arguments_to_give(location, key, fn)
    if nbr_arguments not in (ndim, ndim + 1):
        raise ValueError(
            f"'{key}' at inflow boundary '{location}' is a function of {nbr_arguments} "
            f"argument(s); it must take the {ndim} coordinate(s), optionally followed by the time"
        )

    def values_at(*coordinates_and_time):
        # a function of the coordinates only is not given the time, the last argument
        values = fn(*coordinates_and_time[:nbr_arguments])
        points_shape = np.shape(coordinates_and_time[0])
        return np.broadcast_to(np.asarray(values, dtype=np.float64), points_shape).copy()

    return values_at


def _normalize_inflow_scalar(
    location, key, val, ndim=None, positive=False, may_be_a_function=False
):
    """A prescribable inflow scalar: a finite float. With may_be_a_function (hybrid faces), also
    a function of the coordinates, optionally followed by the time: it is returned as a function
    of the coordinates and the time, and its values are checked when they are used (C++)."""
    if may_be_a_function and callable(val):
        return _as_function_of_space_and_time(location, key, val, ndim)
    if (
        not isinstance(val, numbers.Real)
        or not math.isfinite(val)
        or (positive and not val > 0)
    ):
        raise ValueError(
            f"'{key}' at inflow boundary '{location}' must be a finite "
            f"{'positive ' if positive else ''}scalar, got {val!r}"
        )
    return float(val)


def _normalize_inflow_vector(location, key, vec, ndim=None, may_be_a_function=False):
    """A prescribable inflow 3-vector of finite floats; with may_be_a_function, each component
    is a float or a function (see _normalize_inflow_scalar)."""
    try:
        comps = list(vec)
    except TypeError:
        raise TypeError(
            f"'{key}' at inflow boundary '{location}' must be a 3-vector of floats"
            f"{' or functions' if may_be_a_function else ''}, got {vec!r}"
        )
    if len(comps) != 3:
        raise ValueError(
            f"'{key}' at inflow boundary '{location}' must be a 3-vector, "
            f"got a {len(comps)}-element sequence"
        )
    return tuple(
        _normalize_inflow_scalar(
            location, f"{key}[{i}]", c, ndim, may_be_a_function=may_be_a_function
        )
        for i, c in enumerate(comps)
    )


def _normalize_inflow_velocity(
    location, velocity, thermal_source=False, ndim=None, may_be_a_function=False
):
    """Return velocity as a (vx, vy, vz) tuple of floats.

    A scalar constant is interpreted as the inward-normal speed: it is stored with a
    positive sign for lower boundaries (flow enters in the +direction) and a
    negative sign for upper boundaries (flow enters in the -direction).

    The normal component must point into the domain. With thermal_source
    (super-magnetofast-hybrid-inflow), a zero normal component is accepted too: only the
    thermal motion of the particles then carries them in. Only a velocity pointing out of the
    box is refused.

    With may_be_a_function, a component of the vector may be a function (see
    _normalize_inflow_scalar). The direction of a normal component given as a function is not
    checked here but by check_function_winds_enter, which knows the face.
    """
    face = Face(location)
    normal_idx, sign = face.normal, face.inward_sign
    if isinstance(velocity, numbers.Real):
        v = [0.0, 0.0, 0.0]
        v[normal_idx] = sign * _normalize_inflow_scalar(location, "velocity", velocity)
        v = tuple(v)
    else:
        v = _normalize_inflow_vector(
            location, "velocity", velocity, ndim, may_be_a_function
        )
    if callable(v[normal_idx]):
        return v
    inward = sign * v[normal_idx]
    if thermal_source:
        if inward < 0:
            raise ValueError(
                f"'velocity' at inflow boundary '{location}': the wind must not point out of "
                f"the box, i.e. its {location[0]} component must be "
                f"{'>= 0' if sign > 0 else '<= 0'} (0 is a thermal source), got {velocity!r}"
            )
    elif not inward > 0:
        raise ValueError(
            f"'velocity' at inflow boundary '{location}' must point into the domain, i.e. "
            f"have a {'positive' if sign > 0 else 'negative'} {location[0]} component "
            f"(or be a positive scalar), got {velocity!r}"
        )
    return v


@dataclass
class SuperMagnetofastInflowBoundary(Boundary):
    type = "super-magnetofast-inflow"
    models = frozenset({"MHDModel"})
    density: object
    pressure: object
    velocity: object
    B: object
    location: InitVar[str]
    ndim: InitVar[int]

    def __post_init__(self, location, ndim):
        self.density = _normalize_inflow_scalar(
            location, "density", self.density, positive=True
        )
        self.pressure = _normalize_inflow_scalar(
            location, "pressure", self.pressure, positive=True
        )
        self.velocity = _normalize_inflow_velocity(location, self.velocity)
        self.B = _normalize_inflow_vector(location, "B", self.B)

    def populate_dict(self, dp, bc_path, ndim):
        super().populate_dict(dp, bc_path, ndim)
        dp.add_double(f"{bc_path}/density", self.density)
        dp.add_double(f"{bc_path}/pressure", self.pressure)
        add_face_vector(dp, bc_path, "velocity", self.velocity, ndim)
        add_face_vector(dp, bc_path, "B", self.B, ndim)


def _normalize_thermal_velocity(location, vth, ndim):
    """Return the thermal velocity as a (vthx, vthy, vthz) tuple, each component a non-negative
    float or a function (see _normalize_inflow_scalar)."""
    v = _normalize_inflow_vector(location, "vth", vth, ndim, may_be_a_function=True)
    if any(c < 0 for c in v if not callable(c)):
        raise ValueError(
            f"'vth' at inflow boundary '{location}' must have non-negative components, "
            f"got {vth!r}"
        )
    return v


def _normalize_inflow_population(location, name, pop, face_velocity, ndim=None):
    """Return the wind of one population as a dict {density, velocity, vth}.

    'density' and 'vth' are required. 'velocity' is the population's own velocity; without it,
    the population moves with the face velocity (SuperMagnetofastHybridInflowBoundary checks
    that one of the two is given).
    """
    if not isinstance(name, str):
        raise TypeError(
            f"population names at inflow boundary '{location}' must be strings, got {name!r}"
        )
    if not isinstance(pop, dict):
        raise TypeError(
            f"population '{name}' at inflow boundary '{location}' must be a dict, got {pop!r}"
        )

    allowed = ("density", "vth", "velocity")
    unexpected = [key for key in pop if key not in allowed]
    if unexpected:
        raise ValueError(
            f"population '{name}' at inflow boundary '{location}' does not take "
            f"{unexpected}; expected keys: {list(allowed)}"
        )
    for key in ("density", "vth"):
        if key not in pop:
            raise KeyError(
                f"population '{name}' at inflow boundary '{location}' requires '{key}'"
            )

    velocity = pop.get("velocity")
    return {
        "density": _normalize_inflow_scalar(
            location,
            f"{name}/density",
            pop["density"],
            ndim,
            positive=True,
            may_be_a_function=True,
        ),
        "velocity": face_velocity
        if velocity is None
        else _normalize_inflow_velocity(
            location, velocity, thermal_source=True, ndim=ndim, may_be_a_function=True
        ),
        "vth": _normalize_thermal_velocity(location, pop["vth"], ndim),
    }


@dataclass
class SuperMagnetofastHybridInflowBoundary(Boundary):
    """Inflow of a drifting Maxwellian plasma into a hybrid simulation.

    'populations' gives the wind of each population that enters through the face, for
    example {"protons": {"density": 1.0, "vth": [...]}, "alpha": {...}}. Each one takes a
    'density' and a 'vth'. Particles of these populations are drawn beyond the face and
    enter the domain.

    The velocity of the wind is given in ONE of two ways, never both, never a mix:
      - the face 'velocity': every population moves at it;
      - a 'velocity' for every population, and no face 'velocity'.

    B is imposed, and E = -V_q x B, with V_q = sum q n V / sum q n the charge-weighted velocity
    of the wind populations (computed in C++, where the charges are known): the electron
    velocity of Ohm's law in a uniform wind. With the face velocity, V_q is that velocity.

    The plasma may vary along the face and in time: a 'density', and each component of a
    'velocity', of a 'vth' and of 'B', is a number or a function of the coordinates, optionally
    followed by the time: f(x, y) or f(x, y, t) in 2D, called with arrays. The particles of a
    ghost cell are drawn from the plasma at the centre of that cell at the time of the draw;
    B and E = -V_q x B are imposed node by node, at the time of each fill. The functions are
    read beyond the face (x < 0 at 'xlower'): a pattern carried by the wind is f(x - V t, y).
    They must describe a plasma the face can impose: nothing checks that B and E are those of
    a solution (a normal B that changes in time must agree with the E along the face).
    The density of a population may vanish on a part of the face (nothing is drawn there), but
    the charge density of the wind must stay positive everywhere on the face: E = -V_q x B has
    no meaning without a plasma, and the run stops.

    Super-magnetofast: these are the field conditions of super-magnetofast-inflow (MHD). They
    are right only while the wind is faster than the fast wave. A slower wind piles B up
    against the fixed ghost B and the run blows up. Only the field conditions depend on that;
    the particle inflow does not.

    Populations that are not listed do not enter: for them the face is open, their
    particles leave freely.

    'mask_layer' (optional): a layer where the tangential part of B - B0 is damped, so the waves
    going back toward the face fade out (see read_mask_layer).
    """

    type = "super-magnetofast-hybrid-inflow"
    models = frozenset({"HybridModel"})
    B: object
    populations: object
    location: InitVar[str]
    ndim: InitVar[int]
    velocity: object = None  # optional: see the class docstring
    mask_layer: object = None  # optional: see read_mask_layer

    def __post_init__(self, location, ndim):
        if self.mask_layer is not None:
            self.mask_layer = read_mask_layer(location, self.mask_layer)
        if self.velocity is not None:
            self.velocity = _normalize_inflow_velocity(
                location, self.velocity, thermal_source=True, ndim=ndim, may_be_a_function=True
            )
        self.B = _normalize_inflow_vector(location, "B", self.B, ndim, may_be_a_function=True)

        if not isinstance(self.populations, dict) or not self.populations:
            raise ValueError(
                f"'populations' at inflow boundary '{location}' must be a non-empty dict "
                f"{{population name: {{density, vth[, velocity]}}}}, got {self.populations!r}"
            )
        with_velocity = [
            name
            for name, pop in self.populations.items()
            if isinstance(pop, dict) and "velocity" in pop
        ]
        if self.velocity is not None and with_velocity:
            raise ValueError(
                f"inflow boundary '{location}': give the face 'velocity' or a 'velocity' for "
                f"every population, not both (populations with one: {with_velocity})"
            )
        if self.velocity is None and len(with_velocity) != len(self.populations):
            missing = [name for name in self.populations if name not in with_velocity]
            raise ValueError(
                f"inflow boundary '{location}': without a face 'velocity', every population "
                f"needs its own 'velocity'; missing for {missing}"
            )
        self.populations = {
            name: _normalize_inflow_population(location, name, pop, self.velocity, ndim)
            for name, pop in self.populations.items()
        }

    def populate_dict(self, dp, bc_path, ndim):
        super().populate_dict(dp, bc_path, ndim)
        add_face_vector(dp, bc_path, "B", self.B, ndim)
        # one velocity per population: C++ computes the velocity of E from them
        for name, pop in self.populations.items():
            pop_path = f"{bc_path}/populations/{name}"
            add_face_quantity(dp, f"{pop_path}/density", pop["density"], ndim)
            add_face_vector(dp, pop_path, "velocity", pop["velocity"], ndim)
            add_face_vector(dp, pop_path, "vth", pop["vth"], ndim)


def hybrid_inflow_faces(boundaries):
    """(face, boundary) of every face where a wind enters a hybrid run."""
    return [
        (Face(location), boundary)
        for location, boundary in boundaries.items()
        if isinstance(boundary, SuperMagnetofastHybridInflowBoundary)
    ]


# ------------------------------------------------------------------------------

# this dict fills itself automatically once a Boundary's subclass
# has been declared with it type attribute
_type_to_class = {
    el.type: el
    for el in globals().values()
    if isinstance(el, type) and issubclass(el, Boundary) and el is not Boundary
}


def resolve_boundaries(ndim, **kwargs):
    all_directions = ["x", "y", "z"][:ndim]
    sides = ("lower", "upper")

    all_boundary_locations = [
        f"{direction}{side}" for side in sides for direction in all_directions
    ]
    raw = kwargs.get("domain_boundaries", {})
    if not isinstance(raw, dict):
        raise TypeError("A dict should be passed to argument 'domain_boundaries'")

    for location in raw:
        if location not in all_boundary_locations:
            raise ValueError(
                f"Wrong boundary name {location}: should belong to {all_boundary_locations}"
            )

    periodicities = []
    for direction in all_directions:
        given = [f"{direction}{side}" in raw for side in sides]
        if any(given) and not all(given):
            missing = [f"{direction}{side}" for side, g in zip(sides, given) if not g]
            raise ValueError(
                f"Direction '{direction}' is physical since one of its boundaries is given in "
                f"'domain_boundaries', but {missing[0]} is missing"
            )
        periodicities.append(not all(given))

    model_options = phare_utilities.listify(kwargs.get("model_options", "HybridModel"))

    user_types = tuple(t for t in _type_to_class if t != "none")
    resolved = {}
    for location in all_boundary_locations:
        if location not in raw:
            resolved[location] = NoneBoundary()
            continue

        bc = raw[location]
        if not isinstance(bc, dict):
            raise TypeError(
                f"A dict should be passed to the boundary {location} for specifying a "
                f"boundary condition"
            )
        if "type" not in bc:
            raise KeyError(
                f"No key 'type' found in the domain_boundaries dict passed to {location}"
            )
        boundary_type = bc["type"]
        if boundary_type not in user_types:
            raise ValueError(
                f"Boundary type {boundary_type} is not valid: it should belong to {user_types}"
            )

        ctor = _type_to_class[boundary_type]
        if not ctor.models.intersection(model_options):
            raise ValueError(
                f"Boundary type '{boundary_type}' at '{location}' is only supported by "
                f"{sorted(ctor.models)}; got model_options={model_options}"
            )
        params = {key: val for key, val in bc.items() if key != "type"}
        expected = [field.name for field in fields(ctor)]

        unexpected = [key for key in params if key not in expected]
        if unexpected:
            raise ValueError(
                f"Boundary type '{boundary_type}' at '{location}' does not take "
                f"{unexpected}; expected keys: {expected}"
            )
        required = [field.name for field in fields(ctor) if field.default is MISSING]
        for key in required:
            if key not in params:
                raise KeyError(
                    f"Boundary type '{boundary_type}' at '{location}' requires '{key}'"
                )

        # some Boundary subclass needs to be passed location and ndim at construct, see
        # SuperMagnetofastInflowBoundary for instance
        if "location" in signature(ctor).parameters:
            resolved[location] = ctor(**params, location=location, ndim=ndim)
        else:
            resolved[location] = ctor(**params)

        # the damping layer acts in the hybrid Ohm's law only
        if getattr(resolved[location], "damping_layer", None) is not None:
            if "HybridModel" not in model_options:
                raise ValueError(
                    f"'damping_layer' at '{location}' is only supported by the HybridModel; "
                    f"got model_options={model_options}"
                )

    return periodicities, resolved


def add_face_quantity(dp, path, quantity, ndim):
    """Serialise a quantity of a hybrid prescribed face: a number as a double, a function as a
    function of the coordinates and the time (C++: FaceProfile)."""
    if callable(quantity):
        dp.add_space_time_function(ndim, path, quantity)
    else:
        dp.add_double(path, quantity)


def add_face_vector(dp, bc_path, key, vec, ndim):
    """add_face_quantity for each component of a 3-vector."""
    for axis, component in zip("xyz", list(vec), strict=True):
        add_face_quantity(dp, f"{bc_path}/{key}/{axis}", component, ndim)
