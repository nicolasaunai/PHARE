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
"""

import inspect
import math
import numbers
from abc import ABC
from dataclasses import MISSING, InitVar, dataclass, fields
from inspect import signature

from ..core import phare_utilities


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


def _is_number(val):
    """A finite real number, not a bool."""
    return (
        isinstance(val, numbers.Real)
        and not isinstance(val, bool)
        and math.isfinite(val)
    )


def _layer_thickness(location, name, layer, keys):
    """Check the keys of the layer dict `name` ('damping_layer', 'mask_layer') of a face and
    return its 'thickness': a whole number of level-0 cells >= 1."""
    if not isinstance(layer, dict):
        raise TypeError(
            f"'{name}' at '{location}' must be a dict with keys {keys}, got {layer!r}"
        )
    unexpected = [key for key in layer if key not in keys]
    if unexpected:
        raise ValueError(
            f"'{name}' at '{location}' does not take {unexpected}; expected keys: {keys}"
        )
    if "thickness" not in layer:
        raise KeyError(f"'{name}' at '{location}' requires 'thickness' (in cells)")
    thickness = layer["thickness"]
    if (
        isinstance(thickness, bool)
        or not isinstance(thickness, numbers.Integral)
        or thickness < 1
    ):
        raise ValueError(
            f"'thickness' of the {name.replace('_', ' ')} at '{location}' must be a whole "
            f"number of cells >= 1, got {thickness!r}"
        )
    return int(thickness)


def normalize_damping_layer(location, layer):
    """The 'damping_layer' of a face (hybrid only), near which Ohm's law damps the waves:

        {"thickness": cells, "eta_max": resistivity, "nu_max": hyper-resistivity}

    'thickness' is a whole number of level-0 cells (>= 1). 'eta_max' and 'nu_max' are added to
    the resistivity and the hyper-resistivity at the face, with the ramp max * (1 - d/L)^2 (d the
    distance to the face, L the thickness): 0 at the inner edge, the max at the face. Each
    defaults to 0, at least one must be > 0. Returns a dict with the three keys."""
    keys = ("thickness", "eta_max", "nu_max")
    out = {"thickness": _layer_thickness(location, "damping_layer", layer, keys)}
    for key in ("eta_max", "nu_max"):
        val = layer.get(key, 0.0)
        if not _is_number(val) or val < 0:
            raise ValueError(
                f"'{key}' of the damping layer at '{location}' must be a finite number >= 0, "
                f"got {val!r}"
            )
        out[key] = float(val)
    if out["eta_max"] == 0.0 and out["nu_max"] == 0.0:
        raise ValueError(
            f"the damping layer at '{location}' damps nothing: give 'eta_max' and/or 'nu_max' > 0"
        )
    return out


def normalize_mask_layer(location, layer):
    """The 'mask_layer' of a hybrid inflow face: B = B0 + B1, B0 the face's B. After each step,
    in the layer, the tangential components of B1 are multiplied by

        F = 1 - strength * (1 - d/L)^2        (d the distance to the face, L the thickness)

    so the waves going back toward the face are eaten and the wind (B1 = 0) is left alone
    (Li, Fu & Dorfman 2022, ApJ 924 33, doi 10.3847/1538-4357/ac32c0: strength 0.01, L 5 d_i).

        {"thickness": cells, "strength": 0.01, "ions": False}

    'thickness' is a whole number of level-0 cells (>= 1), 'strength' is in (0, 1], default 0.01.
    'ions' (default False): also mask the ions of the wind populations, with the
    same F, just before the final push of each step: each particle in the layer gets
        v <- v - (1 - F) (V - V0)          w <- w (n0 + F (n - n0)) / n
    (n, V the population's density and bulk velocity at the particle, n0, V0 those of the face):
    the bulk departure from the wind is damped, the thermal spread is kept.
    Returns a dict with the three keys."""
    keys = ("thickness", "strength", "ions")
    thickness = _layer_thickness(location, "mask_layer", layer, keys)
    strength = layer.get("strength", 0.01)
    if not _is_number(strength) or not 0 < strength <= 1:
        raise ValueError(
            f"'strength' of the mask layer at '{location}' must be a number in (0, 1], "
            f"got {strength!r}"
        )
    ions = layer.get("ions", False)
    if not isinstance(ions, bool):
        raise ValueError(
            f"'ions' of the mask layer at '{location}' must be True or False, got {ions!r}"
        )
    return {"thickness": thickness, "strength": float(strength), "ions": ions}


@dataclass
class OpenBoundary(Boundary):
    """Open face. MHD: zero-gradient. Hybrid: outflow (particles leave, nothing comes back),
    with an optional damping layer (see normalize_damping_layer). The layer is taken by hybrid
    open faces only (and later daughton-open); inflow and reflective faces refuse the key, and
    in a mixed hybrid/MHD run the MHD levels ignore it.

    Hybrid outflow is only valid for a plasma that leaves faster than its fast speed (see
    warn_hybrid_open_faces_need_super_fast_outflow)."""

    type = "open"
    damping_layer: object = None
    location: InitVar[str] = None
    ndim: InitVar[int] = None

    def __post_init__(self, location, ndim):
        if self.damping_layer is not None:
            self.damping_layer = normalize_damping_layer(location, self.damping_layer)


@dataclass
class ReflectiveBoundary(Boundary):
    type = "reflective"


_BOUNDARY_NORMAL_INDEX = {"x": 0, "y": 1, "z": 2}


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
    import numpy as np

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
    normal_idx = _BOUNDARY_NORMAL_INDEX[location[0]]
    side = location[1:]
    sign = 1.0 if side == "lower" else -1.0
    if isinstance(velocity, numbers.Real):
        v = [0.0, 0.0, 0.0]
        v[normal_idx] = sign * float(velocity)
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


def particle_ghost_width(interp_order):
    """Cells of the particle ghost layer (GridLayout::ghostWidthForParticles): 1 at order 1,
    2 at orders 2 and 3. It is the thickness of the stock beyond a hybrid inflow face."""
    return interp_order // 2 + 1 if interp_order % 2 == 0 else (interp_order + 1) // 2


def warn_if_particles_cross_the_ghost_layer(
    location,
    population,
    normal_speed,
    normal_vth,
    time_step,
    dl,
    interp_order,
    boundary_kind="inflow",
    nbr_vth=3.0,
):
    """Warn when a particle of the boundary's plasma may cross more than the particle ghost
    layer in one time step:

        (|V_n| + nbr_vth * vth_n) * dt  >  w * dx        w = particle_ghost_width(interp_order)

    Beyond a face the particles come from a layer w cells thick. A faster particle, which
    should come from further away, is missing: the flux through the face is too low.
    Returns True if it warned. Meant for any face that draws or keeps particles beyond it
    (hybrid inflow, open).
    """
    import warnings

    distance = (abs(normal_speed) + nbr_vth * normal_vth) * time_step
    layer = particle_ghost_width(interp_order) * dl
    if distance <= layer:
        return False
    warnings.warn(
        f"{boundary_kind} boundary '{location}', population '{population}': in one time step "
        f"a particle moves up to (|V_n| + {nbr_vth:g} vth_n) dt = {distance:.6g}, more than the "
        f"particle ghost layer ({particle_ghost_width(interp_order)} cell(s) = {layer:.6g}). "
        f"The faster particles are missing beyond the face: the flux through it will be too "
        f"low. Use a smaller time step, a larger cell, or a higher interpolation order.",
        UserWarning,
        stacklevel=3,
    )
    return True


def check_ghost_layer_crossing(boundaries, time_step, cells, dl, interp_order):
    """warn_if_particles_cross_the_ghost_layer for every population of every hybrid inflow
    face.
    A velocity or a thermal velocity given as a function is taken where it is largest on the
    face at t = 0. Nothing to check without a fixed time step (adaptive time stepping)."""
    import numpy as np

    if time_step is None:
        return
    for location, bc in boundaries.items():
        if not isinstance(bc, SuperMagnetofastHybridInflowBoundary):
            continue
        normal = _BOUNDARY_NORMAL_INDEX[location[0]]
        face_centres = _face_cell_centres(location, cells, dl)
        for name, pop in bc.populations.items():
            normal_speed = _values_at(pop["velocity"][normal], face_centres, time=0.0)
            normal_vth = _values_at(pop["vth"][normal], face_centres, time=0.0)
            warn_if_particles_cross_the_ghost_layer(
                location,
                name,
                np.max(np.abs(normal_speed)),
                np.max(normal_vth),
                time_step,
                dl[normal],
                interp_order,
            )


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
        _add_inflow_vector(dp, bc_path, "velocity", self.velocity)
        _add_inflow_vector(dp, bc_path, "B", self.B)


def check_function_winds_enter(boundaries, cells, dl):
    """The direction rule of _normalize_inflow_velocity for the normal velocities given as
    functions (a number is checked when the face is declared): read at the cell centres of the
    face at t = 0, they must not point out of the box (0 is a thermal source). Later
    times are the user's to keep right. Raises ValueError."""
    import numpy as np

    for location, bc in boundaries.items():
        if not isinstance(bc, SuperMagnetofastHybridInflowBoundary):
            continue
        normal = _BOUNDARY_NORMAL_INDEX[location[0]]
        inward_sign = 1.0 if location[1:] == "lower" else -1.0
        face_centres = _face_cell_centres(location, cells, dl)
        for name, pop in bc.populations.items():
            normal_velocity = pop["velocity"][normal]
            if not callable(normal_velocity):
                continue
            inward = inward_sign * _values_at(normal_velocity, face_centres, time=0.0)
            if np.any(inward < 0):
                raise ValueError(
                    f"'velocity' of population '{name}' at inflow boundary '{location}': the "
                    f"wind must not point out of the box, and its {location[0]} component, a "
                    f"function, does at t = 0 (as low as {inward_sign * np.min(inward):g})"
                )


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
    going back toward the face fade out (see normalize_mask_layer).
    """

    type = "super-magnetofast-hybrid-inflow"
    models = frozenset({"HybridModel"})
    B: object
    populations: object
    location: InitVar[str]
    ndim: InitVar[int]
    velocity: object = None  # optional: see the class docstring
    mask_layer: object = None  # optional: see normalize_mask_layer

    def __post_init__(self, location, ndim):
        if self.mask_layer is not None:
            self.mask_layer = normalize_mask_layer(location, self.mask_layer)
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
        _add_face_vector(dp, bc_path, "B", self.B, ndim)
        # one velocity per population: C++ computes the velocity of E from them
        for name, pop in self.populations.items():
            pop_path = f"{bc_path}/populations/{name}"
            _add_face_quantity(dp, f"{pop_path}/density", pop["density"], ndim)
            _add_face_vector(dp, pop_path, "velocity", pop["velocity"], ndim)
            _add_face_vector(dp, pop_path, "vth", pop["vth"], ndim)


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


def check_inflow_normal_b(sim, b_functions, rtol=1e-6):
    """On every inflow face (super-magnetofast-inflow, super-magnetofast-hybrid-inflow), the
    initial normal magnetic field must equal the normal component of the boundary B, at every
    cell centre of the face. The face keeps the normal B of the initial state (its ghosts are filled
    divergence-free): a different B_n in the inflow would be a jump of B_n, so div B != 0.

    b_functions: the initial (bx, by, bz) functions of the model. Raises ValueError.
    """
    import numpy as np

    for location, bc in sim.domain_boundaries.items():
        if not isinstance(
            bc, (SuperMagnetofastInflowBoundary, SuperMagnetofastHybridInflowBoundary)
        ):
            continue

        normal = "xyz".index(location[0])
        face_centres = _face_cell_centres(location, sim.cells, sim.dl)
        bn = np.broadcast_to(
            np.asarray(b_functions[normal](*face_centres), dtype=float),
            face_centres[0].shape,
        )

        # b_functions are the initial state, also on a restart: a B given as a function is
        # read at t = 0 too
        face_B = [_values_at(component, face_centres, time=0.0) for component in bc.B]
        expected = face_B[normal]
        scale = np.max(np.linalg.norm(face_B, axis=0)) or 1.0
        deviation = np.abs(bn - expected)
        if not np.all(deviation <= rtol * scale):
            worst = np.argmax(deviation)
            raise ValueError(
                f"the initial {'xyz'[normal]} magnetic field on the inflow boundary "
                f"'{location}' must equal the boundary value B[{normal}]={expected[worst]}, "
                f"since the normal magnetic field stays at its initial value on an inflow "
                f"face; max deviation {deviation[worst]}"
            )


def check_wind_populations_exist(sim, model_populations):
    """Every population listed in the 'populations' of a super-magnetofast-hybrid-inflow face
    must be a population of the model. Called when the model is declared (the boundaries are
    read before the model exists). A typo would otherwise reach C++, which refuses it too
    (safety net for dicts written by hand). Raises ValueError naming the face, the name and the
    model's populations."""
    for location, bc in sim.domain_boundaries.items():
        if not isinstance(bc, SuperMagnetofastHybridInflowBoundary):
            continue
        for name in bc.populations:
            if name not in model_populations:
                raise ValueError(
                    f"{location} super-magnetofast-hybrid-inflow lists population '{name}', "
                    f"which the model does not have "
                    f"(model populations: {', '.join(model_populations)})."
                )


def _add_inflow_vector(dp, bc_path, key, vec):
    """Serialise a prescribed inflow 3-vector, one double per component."""
    for axis, c in zip("xyz", list(vec), strict=True):
        dp.add_double(f"{bc_path}/{key}/{axis}", c)


def _add_face_quantity(dp, path, quantity, ndim):
    """Serialise a quantity of a hybrid prescribed face: a number as a double, a function as a
    function of the coordinates and the time (C++: FaceProfile)."""
    if callable(quantity):
        dp.add_space_time_function(ndim, path, quantity)
    else:
        dp.add_double(path, quantity)


def _add_face_vector(dp, bc_path, key, vec, ndim):
    """_add_face_quantity for each component of a 3-vector."""
    for axis, component in zip("xyz", list(vec), strict=True):
        _add_face_quantity(dp, f"{bc_path}/{key}/{axis}", component, ndim)


def _face_cell_centres(location, cells, dl):
    """The coordinates of the cell centres of the face at 'location', one flat array per
    direction (the normal one holds the position of the face)."""
    import numpy as np

    normal = _BOUNDARY_NORMAL_INDEX[location[0]]
    face_position = 0.0 if location[1:] == "lower" else cells[normal] * dl[normal]
    axes = [
        np.array([face_position])
        if idir == normal
        else (np.arange(cells[idir]) + 0.5) * dl[idir]
        for idir in range(len(cells))
    ]
    return [c.ravel() for c in np.meshgrid(*axes, indexing="ij")]


def _values_at(quantity, coordinates, time):
    """The values of a face quantity (a number or a function of the coordinates and the time) at
    'coordinates', at 'time'."""
    import numpy as np

    if callable(quantity):
        return quantity(*coordinates, time)
    return np.full(coordinates[0].shape, float(quantity))


def _layers(boundaries, key):
    """(location, boundary, layer) of every face that has a `key` layer."""
    return [
        (location, bc, getattr(bc, key))
        for location, bc in (boundaries or {}).items()
        if getattr(bc, key, None) is not None
    ]


def _check_layer_fits(location, name, thickness, cells):
    d = _BOUNDARY_NORMAL_INDEX[location[0]]
    if thickness > cells[d]:
        raise ValueError(
            f"the {name} at '{location}' is {thickness} cells thick, but "
            f"the domain has only {cells[d]} cells along {location[0]}"
        )


def _layer_geometry(sim, location, layer):
    """Where a face layer is, as the C++ reads it: the direction (0, 1, 2), the side, the
    position of the face and the thickness, lengths from the AMR index 0 of the domain (as in
    GridLayout::fieldNodeCoordinates)."""
    d = _BOUNDARY_NORMAL_INDEX[location[0]]
    lower = location.endswith("lower")
    return {
        "direction": d,
        "lower": lower,
        "face": 0.0 if lower else sim.cells[d] * sim.dl[d],
        "thickness": layer["thickness"] * sim.dl[d],
    }


def check_damping_layers(boundaries, cells):
    """Refuse a damping layer thicker than the domain, and the layers of two opposite faces that
    overlap (together thicker than the domain along their direction): no undamped region would be
    left, almost surely a typo."""
    thickness = {}
    for location, _, layer in _layers(boundaries, "damping_layer"):
        _check_layer_fits(location, "damping layer", layer["thickness"], cells)
        thickness[location] = layer["thickness"]
    for axis, d in _BOUNDARY_NORMAL_INDEX.items():
        lower, upper = thickness.get(f"{axis}lower"), thickness.get(f"{axis}upper")
        if lower is not None and upper is not None and lower + upper > cells[d]:
            raise ValueError(
                f"the damping layers at '{axis}lower' ({lower} cells) and '{axis}upper' "
                f"({upper} cells) overlap: the domain has only {cells[d]} cells along {axis}"
            )


def damping_layers(sim):
    """The damping layers of the faces, as Ohm reads them: _layer_geometry, eta_max, nu_max."""
    check_damping_layers(sim.domain_boundaries, sim.cells)
    return [
        {
            **_layer_geometry(sim, location, layer),
            "eta_max": layer["eta_max"],
            "nu_max": layer["nu_max"],
        }
        for location, _, layer in _layers(sim.domain_boundaries, "damping_layer")
    ]


def mask_layers(sim):
    """The mask layers of the hybrid inflow faces, as the hybrid solver reads them:
    _layer_geometry, the strength, B0 (the face's B) and, when the ions are masked too, the wind
    of each population."""
    layers = []
    for location, bc, layer in _layers(sim.domain_boundaries, "mask_layer"):
        _check_layer_fits(location, "mask layer", layer["thickness"], sim.cells)
        winds = {
            name: {"density": pop["density"], "velocity": tuple(pop["velocity"])}
            for name, pop in bc.populations.items()
        }
        layers.append(
            {
                **_layer_geometry(sim, location, layer),
                "strength": layer["strength"],
                "B0": tuple(bc.B),
                "winds": winds if layer.get("ions", False) else {},
            }
        )
    return layers


def warn_if_damping_layer_unstable(
    boundaries, time_step, dl, eta, nu, eta_limit=0.003, nu_limit=2.0
):
    """Warn when η or ν at a face with a damping layer (background + layer maximum) may make the
    run unstable on level 0.

    η: measured limit, not the diffusion estimate. A uniform η blew up a 2D periodic box (dx 0.2,
    flow along B, ppc 100) at η dt/dx² = 0.0063 and was stable at 0.0031 (kaa, 2026-11-30), 40
    times below the explicit diffusion limit: warn above

        η dt / min(dx)²  >  0.003       (one 2D data set: a rough bound)

    ν: explicit hyper-diffusion estimate for a forward-Euler-like step, only a necessary
    condition (PHARE's predictor-corrector is not forward Euler; stable at 1.6 and 2 on kaa):

        ν dt (Σ 4/dx²)²  >  2

    Each finer level halves dx and dt: η gets 2 times closer to its limit, ν 8 times (4 times less
    in hyper_mode "spatial", which divides ν by 4 per level). Returns True if it warned."""
    import warnings

    if time_step is None:
        return False
    k2 = sum(4.0 / d**2 for d in dl)
    warned = False
    for location, _, layer in _layers(boundaries, "damping_layer"):
        eta_face = eta + layer["eta_max"]
        nu_face = nu + layer["nu_max"]
        for name, value, number, limit, what in (
            (
                "η",
                eta_face,
                eta_face * time_step / min(dl) ** 2,
                eta_limit,
                "η dt/dx² above the measured limit",
            ),
            (
                "ν",
                nu_face,
                nu_face * time_step * k2 * k2,
                nu_limit,
                "ν dt (Σ4/dx²)² above the explicit hyper-diffusion estimate",
            ),
        ):
            if number > limit:
                warnings.warn(
                    f"damping layer at '{location}': {name} = {value:g} at the face gives "
                    f"{what}: {number:.2g} > {limit:g} (dt = {time_step:g}, dl = {list(dl)}). "
                    f"The run may blow up: lower the maximum, or dt",
                    stacklevel=2,
                )
                warned = True
    return warned


def warn_hybrid_open_faces_need_super_fast_outflow(boundaries, model_options):
    """Warn once when a hybrid run has open faces: outflow sends no ion back, which is only right
    where the plasma leaves faster than its fast speed, V_n > sqrt(vA² + cs²).

    Where it leaves slower (plasma at rest, hot plasma behind a shock), the ions that should come
    back from outside are missing: the plasma drains through the face, its density near the face
    drops and the drop runs into the box as a rarefaction at the sound or fast speed. Measured
    (kaa, 2026-12-16, 2D, dx 0.2): plasma at rest, B along the normal: n 0.6 at the face (-40 %),
    the drop moving in at 0.63 (sound speed 0.58); hot plasma behind a M3 shock leaving at 0.82 of
    its fast speed: n -19 to -23 % near the face. A damping layer does not cure it (it acts on
    the fields, the particles are missing). Returns True if it warned."""
    import warnings

    if "HybridModel" not in model_options:
        return False
    locations = [
        location
        for location, bc in (boundaries or {}).items()
        if isinstance(bc, OpenBoundary)
    ]
    if not locations:
        return False
    warnings.warn(
        f"hybrid open faces {locations}: ions leave and none come back, which is only valid "
        f"where the plasma leaves faster than its fast speed, V_n > sqrt(vA² + cs²). Where it "
        f"is slower (plasma at rest, plasma behind a shock), the face drains it: the density "
        f"near the face drops (20-40 % measured) and a thinning wave runs into the box",
        stacklevel=2,
    )
    return True
