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
from dataclasses import MISSING, InitVar, dataclass, fields

import numpy as np

from ..core.phare_utilities import check_keys, listify
from .boundary_layers import read_damping_layer, read_mask_layer
from .face import Face

# ------------------------------------------------------------------------------ types of faces


@dataclass(kw_only=True)
class Boundary:
    """What all types of faces have in common. The fields of a type are the parameters it takes; it
    reads them in __post_init__, where 'location' and 'ndim' say of which face they are."""

    type = None
    models = frozenset({"MHDModel", "HybridModel"})
    hybrid_parameters = ()  # those that an MHD run does not have

    location: InitVar[str] = None
    ndim: InitVar[int] = None

    def __post_init__(self, location, ndim):
        pass

    def populate_dict(self, dp, bc_path, ndim):
        dp.add_enum_int(f"{bc_path}/type", "BoundaryType", boundary_type_enum_member(self.type))


def boundary_type_enum_member(boundary_type):
    return boundary_type.replace("-", "_")


@dataclass
class NoneBoundary(Boundary):
    type = "none"


@dataclass
class OpenBoundary(Boundary):
    """Open face. MHD: zero-gradient. Hybrid: outflow (particles leave, nothing comes back),
    with an optional damping layer (see read_damping_layer). The layer is taken by hybrid
    open faces only; inflow and reflective faces refuse the key, and in a mixed hybrid/MHD run the
    MHD levels ignore it.

    Hybrid outflow is only valid for a plasma that leaves faster than its fast speed (see
    warn_hybrid_open_faces_need_super_fast_outflow)."""

    type = "open"
    hybrid_parameters = ("damping_layer",)
    damping_layer: object = None

    def __post_init__(self, location, ndim):
        if self.damping_layer is not None:
            self.damping_layer = read_damping_layer(location, self.damping_layer)


@dataclass
class ReflectiveBoundary(Boundary):
    type = "reflective"


@dataclass
class SuperMagnetofastInflowBoundary(Boundary):
    type = "super-magnetofast-inflow"
    models = frozenset({"MHDModel"})
    density: object
    pressure: object
    velocity: object
    B: object

    def __post_init__(self, location, ndim):
        self.density = _positive_number(location, "density", self.density)
        self.pressure = _positive_number(location, "pressure", self.pressure)
        self.velocity = _read_velocity(location, self.velocity, _finite_number)
        _check_wind_enters(location, self.velocity)
        self.B = _read_vector(location, "B", self.B, _finite_number)

    def populate_dict(self, dp, bc_path, ndim):
        super().populate_dict(dp, bc_path, ndim)
        dp.add_double(f"{bc_path}/density", self.density)
        dp.add_double(f"{bc_path}/pressure", self.pressure)
        add_face_vector(dp, bc_path, "velocity", self.velocity, ndim)
        add_face_vector(dp, bc_path, "B", self.B, ndim)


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
    velocity: object = None
    mask_layer: object = None

    def __post_init__(self, location, ndim):
        if self.mask_layer is not None:
            self.mask_layer = read_mask_layer(location, self.mask_layer)
        self.B = _read_vector(location, "B", self.B, _or_function(_finite_number, ndim))
        if self.velocity is not None:
            self.velocity = _read_hybrid_velocity(location, self.velocity, ndim)
        _check_populations(location, self.populations)
        _check_one_velocity_per_population(location, self.velocity, self.populations)
        self.populations = {
            name: _read_population(location, name, population, self.velocity, ndim)
            for name, population in self.populations.items()
        }

    def populate_dict(self, dp, bc_path, ndim):
        super().populate_dict(dp, bc_path, ndim)
        add_face_vector(dp, bc_path, "B", self.B, ndim)
        # one velocity per population: C++ computes the velocity of E from them
        for name, population in self.populations.items():
            path = f"{bc_path}/populations/{name}"
            add_face_quantity(dp, f"{path}/density", population["density"], ndim)
            add_face_vector(dp, path, "velocity", population["velocity"], ndim)
            add_face_vector(dp, path, "vth", population["vth"], ndim)


def hybrid_inflow_faces(boundaries):
    """(face, boundary) of every face where a wind enters a hybrid run."""
    return [
        (Face(location), boundary)
        for location, boundary in boundaries.items()
        if isinstance(boundary, SuperMagnetofastHybridInflowBoundary)
    ]


# ------------------------------------------------------------- reading the plasma of an inflow face
#
# A reader takes (location, key, value), and returns the value it has checked


def _finite_number(location, key, value):
    if not isinstance(value, numbers.Real) or not math.isfinite(value):
        raise ValueError(
            f"'{key}' at inflow boundary '{location}' must be a finite number, got {value!r}"
        )
    return float(value)


def _positive_number(location, key, value):
    number = _finite_number(location, key, value)
    if number <= 0:
        raise ValueError(f"'{key}' at inflow boundary '{location}' must be > 0, got {value!r}")
    return number


def _non_negative_number(location, key, value):
    number = _finite_number(location, key, value)
    if number < 0:
        raise ValueError(f"'{key}' at inflow boundary '{location}' must be >= 0, got {value!r}")
    return number


def _or_function(read_number, ndim):
    """The reader of a quantity of a hybrid face: a number, or a function whose values are checked
    when they are used (C++)."""

    def read(location, key, value):
        if callable(value):
            return _as_function_of_space_and_time(location, key, value, ndim)
        return read_number(location, key, value)

    return read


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


def _read_vector(location, key, vector, read_component):
    try:
        components = list(vector)
    except TypeError as error:
        raise TypeError(
            f"'{key}' at inflow boundary '{location}' must be a 3-vector, got {vector!r}"
        ) from error
    if len(components) != 3:
        raise ValueError(
            f"'{key}' at inflow boundary '{location}' must be a 3-vector, "
            f"got a {len(components)}-element sequence"
        )
    return tuple(
        read_component(location, f"{key}[{i}]", component) for i, component in enumerate(components)
    )


def _read_velocity(location, velocity, read_component):
    """A vector, or a number: the speed along the normal, positive into the domain."""
    if isinstance(velocity, numbers.Real):
        face = Face(location)
        components = [0.0, 0.0, 0.0]
        components[face.normal] = face.inward_sign * _finite_number(location, "velocity", velocity)
        return tuple(components)
    return _read_vector(location, "velocity", velocity, read_component)


def _check_wind_enters(location, velocity):
    face = Face(location)
    if not face.inward_sign * velocity[face.normal] > 0:
        raise ValueError(
            f"'velocity' at inflow boundary '{location}' must point into the domain, i.e. "
            f"have a {'positive' if face.is_lower else 'negative'} {face.axis} component "
            f"(or be a positive number), got {velocity}"
        )


def _read_hybrid_velocity(location, velocity, ndim):
    """The wind may not point out of the box. Without a normal component it is a thermal source: only
    the thermal motion of the particles carries them in. A normal component given as a function is
    checked by check_function_winds_enter, which knows the mesh of the face."""
    velocity = _read_velocity(location, velocity, _or_function(_finite_number, ndim))
    face = Face(location)
    normal_velocity = velocity[face.normal]
    if not callable(normal_velocity) and face.inward_sign * normal_velocity < 0:
        raise ValueError(
            f"'velocity' at inflow boundary '{location}': the wind must not point out of "
            f"the box, i.e. its {face.axis} component must be "
            f"{'>= 0' if face.is_lower else '<= 0'} (0 is a thermal source; a number "
            f"alone is the speed into the domain), got {velocity}"
        )
    return velocity


def _check_populations(location, populations):
    if not isinstance(populations, dict) or not populations:
        raise ValueError(
            f"'populations' at inflow boundary '{location}' must be a non-empty dict "
            f"{{population name: {{density, vth[, velocity]}}}}, got {populations!r}"
        )
    for name, population in populations.items():
        if not isinstance(name, str):
            raise TypeError(
                f"population names at inflow boundary '{location}' must be strings, got {name!r}"
            )
        owner = f"population '{name}' at inflow boundary '{location}'"
        if not isinstance(population, dict):
            raise TypeError(f"{owner} must be a dict, got {population!r}")
        check_keys(owner, population, required=("density", "vth"), optional=("velocity",))


def _check_one_velocity_per_population(location, face_velocity, populations):
    """Given for the face or by every population, never both, never a mix."""
    with_velocity = [name for name, population in populations.items() if "velocity" in population]
    without_velocity = [name for name in populations if name not in with_velocity]
    if face_velocity is not None and with_velocity:
        raise ValueError(
            f"inflow boundary '{location}': give the face 'velocity' or a 'velocity' for "
            f"every population, not both (populations with one: {with_velocity})"
        )
    if face_velocity is None and without_velocity:
        raise ValueError(
            f"inflow boundary '{location}': without a face 'velocity', every population "
            f"needs its own 'velocity'; missing for {without_velocity}"
        )


def _read_population(location, name, population, face_velocity, ndim):
    """The wind of one population: {density, velocity, vth}."""
    read_density = _or_function(_positive_number, ndim)
    read_vth_component = _or_function(_non_negative_number, ndim)
    velocity = face_velocity
    if "velocity" in population:
        velocity = _read_hybrid_velocity(location, population["velocity"], ndim)
    return {
        "density": read_density(location, f"{name}/density", population["density"]),
        "velocity": velocity,
        "vth": _read_vector(location, f"{name}/vth", population["vth"], read_vth_component),
    }


# ------------------------------------------------------------------------ writing it for C++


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


# -------------------------------------------------------------- the boundaries of a simulation


_SIDES = ("lower", "upper")
_BOUNDARY_CLASSES = {
    boundary_class.type: boundary_class
    for boundary_class in Boundary.__subclasses__()
    if boundary_class is not NoneBoundary
}


def resolve_boundaries(ndim, **kwargs):
    """See the top of the file."""
    directions = "xyz"[:ndim]
    locations = [f"{direction}{side}" for side in _SIDES for direction in directions]
    declarations = kwargs.get("domain_boundaries", {})
    _check_locations(declarations, locations)
    model_options = listify(kwargs.get("model_options", "HybridModel"))

    periodicities = [_read_periodicity(direction, declarations) for direction in directions]
    boundaries = {
        location: _read_boundary(location, declarations[location], ndim, model_options)
        if location in declarations
        else NoneBoundary()
        for location in locations
    }
    return periodicities, boundaries


def _check_locations(declarations, locations):
    if not isinstance(declarations, dict):
        raise TypeError("A dict should be passed to argument 'domain_boundaries'")
    for location in declarations:
        if location not in locations:
            raise ValueError(f"Wrong boundary name {location}: should belong to {locations}")


def _read_periodicity(direction, declarations):
    """True if neither of its faces is declared. One alone is refused."""
    missing = [f"{direction}{side}" for side in _SIDES if f"{direction}{side}" not in declarations]
    if len(missing) == 1:
        raise ValueError(
            f"Direction '{direction}' is physical since one of its boundaries is given in "
            f"'domain_boundaries', but {missing[0]} is missing"
        )
    return bool(missing)


def _read_boundary(location, declaration, ndim, model_options):
    boundary_class = _boundary_class(location, declaration)
    parameters = {key: value for key, value in declaration.items() if key != "type"}
    _check_models(location, boundary_class, parameters, model_options)
    check_keys(
        f"Boundary type '{boundary_class.type}' at '{location}'",
        parameters,
        required=[field.name for field in fields(boundary_class) if field.default is MISSING],
        optional=[field.name for field in fields(boundary_class) if field.default is not MISSING],
    )
    return boundary_class(**parameters, location=location, ndim=ndim)


def _boundary_class(location, declaration):
    if not isinstance(declaration, dict):
        raise TypeError(
            f"A dict should be passed to the boundary {location} for specifying a "
            f"boundary condition"
        )
    if "type" not in declaration:
        raise KeyError(f"No key 'type' found in the domain_boundaries dict passed to {location}")
    if declaration["type"] not in _BOUNDARY_CLASSES:
        raise ValueError(
            f"Boundary type {declaration['type']} is not valid: "
            f"it should belong to {tuple(_BOUNDARY_CLASSES)}"
        )
    return _BOUNDARY_CLASSES[declaration["type"]]


def _check_models(location, boundary_class, parameters, model_options):
    if not boundary_class.models.intersection(model_options):
        raise ValueError(
            f"Boundary type '{boundary_class.type}' at '{location}' is only supported by "
            f"{sorted(boundary_class.models)}; got model_options={model_options}"
        )
    for key in boundary_class.hybrid_parameters:
        if parameters.get(key) is not None and "HybridModel" not in model_options:
            raise ValueError(
                f"'{key}' at '{location}' is only supported by the HybridModel; "
                f"got model_options={model_options}"
            )
