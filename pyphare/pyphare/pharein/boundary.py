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
from dataclasses import MISSING, InitVar, dataclass, field, fields
from enum import Enum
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

    def hybrid_only_keys_given(self):
        """The keys of this face that only the hybrid model reads, given with a value other
        than their default (resolve_boundaries refuses them in a run without a hybrid model)."""
        return []


def boundary_type_enum_member(boundary_type):
    return boundary_type.replace("-", "_")


@dataclass
class NoneBoundary(Boundary):
    type = "none"


_DAMPING_LAYER_KEYS = ("thickness", "eta_max", "nu_max")


def normalize_damping_layer(location, layer):
    """The 'damping_layer' of a face (hybrid only), near which Ohm's law damps the waves:

        {"thickness": cells, "eta_max": resistivity, "nu_max": hyper-resistivity}

    'thickness' is a whole number of level-0 cells (>= 1). 'eta_max' and 'nu_max' are added to
    the resistivity and the hyper-resistivity at the face, with the ramp max * (1 - d/L)^2 (d the
    distance to the face, L the thickness): 0 at the inner edge, the max at the face. Each
    defaults to 0, at least one must be > 0. Returns a dict with the three keys."""
    if not isinstance(layer, dict):
        raise TypeError(
            f"'damping_layer' at '{location}' must be a dict with keys {_DAMPING_LAYER_KEYS}, "
            f"got {layer!r}"
        )
    unexpected = [key for key in layer if key not in _DAMPING_LAYER_KEYS]
    if unexpected:
        raise ValueError(
            f"'damping_layer' at '{location}' does not take {unexpected}; "
            f"expected keys: {_DAMPING_LAYER_KEYS}"
        )
    if "thickness" not in layer:
        raise KeyError(
            f"'damping_layer' at '{location}' requires 'thickness' (in cells)"
        )
    thickness = layer["thickness"]
    if (
        isinstance(thickness, bool)
        or not isinstance(thickness, numbers.Integral)
        or thickness < 1
    ):
        raise ValueError(
            f"'thickness' of the damping layer at '{location}' must be a whole number of "
            f"cells >= 1, got {thickness!r}"
        )
    out = {"thickness": int(thickness)}
    for key in ("eta_max", "nu_max"):
        val = layer.get(key, 0.0)
        if (
            isinstance(val, bool)
            or not isinstance(val, numbers.Real)
            or not math.isfinite(val)
            or val < 0
        ):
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


def _checked_number(where, key, val, rule, holds):
    """val as a float if it is a finite number (not a bool) for which holds(val) is true;
    otherwise a ValueError saying 'key' at 'where' must be a finite number 'rule'."""
    if (
        isinstance(val, bool)
        or not isinstance(val, numbers.Real)
        or not math.isfinite(val)
        or not holds(val)
    ):
        raise ValueError(
            f"'{key}' at {where} must be a finite number {rule}, got {val!r}"
        )
    return float(val)


def _checked_cell_count(where, key, val):
    """val as an int if it is a whole number >= 0 (not a bool); otherwise a ValueError."""
    is_a_cell_count = (
        not isinstance(val, bool)
        and isinstance(val, numbers.Real)
        and math.isfinite(val)
        and val >= 0
        and val == int(val)
    )
    if not is_a_cell_count:
        raise ValueError(
            f"'{key}' at {where} must be a whole number of cells >= 0, got {val!r}"
        )
    return int(val)


@dataclass
class OpenBoundary(Boundary):
    """Open face. MHD: zero-gradient.

    Hybrid: particles leave, and a reservoir drawn from ONE ghost state per face node comes in
    (IMPL_SPEC_v1). The ghost state is the plasma fitted inside plus one incoming fast wave of
    amplitude a. The outside is not known: the wave is what the plasma itself brings to the
    face. It is measured against the plasma 'reference_inside' cells inside the box, as it was
    when the plasma now at the face was there: a wave on its way out changes nothing there, and
    what the flow carries out (a shock, vortices, a compression) is in the reference before it
    is at the face. No key is needed. The particles
    alone carry the wave: the ghost B is a plain mirror (scaling it by 1 + a with B_n != 0 puts
    a current sheet on the face whose Hall field rotates B_t, unstable); the wave's B forms
    inside, from E. The outside sends no stream in: where the plasma just inside moves toward the
    box faster than a fifth of its thermal speed, the entering particles are drawn at that speed,
    with the same temperature (open_face_ghost_state.hpp, withoutStreamTowardsTheBox, says why).
    Keys:

        reference_inside  whole number of level-0 cells >= 0 (default 8): where the reference
                        of the incoming waves (the fast one, and the Alfvén one when B crosses
                        the face) is read. The domain must hold reference_inside + 3 cells
                        along the normal of the face. 0: the faces of before, which the three
                        keys below set (no wave at all without them).
        stiffness       r >= 0 (default 0): how fast the normal stress at the face is pulled
                        to total_pressure, for a face told the pressure outside
        total_pressure  P_tot,ref > 0, required when stiffness > 0; the normal stress
                        reference is P_tot,ref - B_n^2 / 2
        max_amplitude   0 < a_max < 1 (default 0.2): clamp of |a| (the formula is linear, and
                        a >= 1 would give a negative ghost density)
        wave_memory     >= 0 (default 0), with reference_inside = 0 only: the reference is
                        remembered at the face instead, and this is the time over which the
                        face forgets the incoming wave
                        it keeps out. 0: the face holds its total pressure at once (reflects
                        a pulse, inverted). A few fast crossing times of the box (4 L / c_f is
                        the usual choice): pulses leave, the box still relaxes to
                        total_pressure over that time. The fitted plasma itself has no memory:
                        a reservoir that does not follow the inside is unstable when B crosses
                        the face, and the slow part is carried by this reference. wave_memory
                        also holds the incoming Alfvén wave when B crosses the face (0: none).

    Optional damping layer (see normalize_damping_layer). The layer and the five keys above
    are taken by hybrid open faces only: a run without a hybrid model refuses them, and in a
    mixed hybrid/MHD run the MHD levels ignore them. Inflow, daughton-open and reflective
    faces refuse the keys."""

    type = "open"
    damping_layer: object = None
    stiffness: object = 0.0
    total_pressure: object = None
    max_amplitude: object = 0.2
    wave_memory: object = 0.0
    reference_inside: object = 8
    location: InitVar[str] = None
    ndim: InitVar[int] = None

    _HYBRID_ONLY_KEYS = (
        "damping_layer",
        "stiffness",
        "total_pressure",
        "max_amplitude",
        "wave_memory",
        "reference_inside",
    )

    def __post_init__(self, location, ndim):
        if self.damping_layer is not None:
            self.damping_layer = normalize_damping_layer(location, self.damping_layer)
        self._check_the_ghost_state_options(f"open boundary '{location}'")

    def _check_the_ghost_state_options(self, where):
        self.stiffness = _checked_number(
            where, "stiffness", self.stiffness, ">= 0", lambda r: r >= 0
        )
        self.max_amplitude = _checked_number(
            where,
            "max_amplitude",
            self.max_amplitude,
            "> 0 and < 1",
            lambda a: 0 < a < 1,
        )
        self.wave_memory = _checked_number(
            where, "wave_memory", self.wave_memory, ">= 0", lambda tau: tau >= 0
        )
        if self.total_pressure is not None:
            self.total_pressure = _checked_number(
                where, "total_pressure", self.total_pressure, "> 0", lambda p: p > 0
            )
        self.reference_inside = _checked_cell_count(
            where, "reference_inside", self.reference_inside
        )
        reads_its_reference_inside = self.reference_inside > 0
        if reads_its_reference_inside and self.wave_memory > 0:
            raise ValueError(
                f"'wave_memory' > 0 at {where} is for a face that remembers its reference: "
                f"give 'reference_inside' = 0 with it (the default reads the reference "
                f"{self.reference_inside} cells inside the box, and remembers none)"
            )
        pulls_towards_a_reference = self.stiffness > 0
        if pulls_towards_a_reference and self.total_pressure is None:
            raise ValueError(
                f"'stiffness' > 0 at {where} pulls the face towards 'total_pressure': give it "
                f"(> 0, the total pressure P + B^2 / 2 the face should hold)"
            )

    def hybrid_only_keys_given(self):
        return [
            f.name
            for f in fields(self)
            if f.name in self._HYBRID_ONLY_KEYS and getattr(self, f.name) != f.default
        ]

    def populate_dict(self, dp, bc_path, ndim):
        # the damping layer goes to Ohm's law (initialize/hybrid.py), not to the face
        super().populate_dict(dp, bc_path, ndim)
        dp.add_double(f"{bc_path}/stiffness", self.stiffness)
        dp.add_double(f"{bc_path}/max_amplitude", self.max_amplitude)
        dp.add_double(f"{bc_path}/wave_memory", self.wave_memory)
        dp.add_int(f"{bc_path}/reference_inside", self.reference_inside)
        if self.total_pressure is not None:
            dp.add_double(f"{bc_path}/total_pressure", self.total_pressure)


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
    location, key, val, ndim, positive=False, may_be_a_function=False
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


def _normalize_inflow_vector(location, key, vec, ndim, may_be_a_function=False):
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


class NormalWind(Enum):
    """Which directions the normal component V_n of a face's wind may take."""

    # V_n into the box (super-magnetofast-inflow, MHD)
    INWARD = "inward"
    # V_n = 0 too: a thermal source, only the thermal motion of the particles enters
    INWARD_OR_ZERO = "inward or zero"
    # also out of the box: a prescribed face may let a known plasma out
    ANY = "any"


def _normalize_inflow_velocity(
    location, velocity, ndim, normal_wind=NormalWind.INWARD, may_be_a_function=False
):
    """Return velocity as a (vx, vy, vz) tuple of floats.

    A scalar constant is interpreted as the inward-normal speed: it is stored with a
    positive sign for lower boundaries (flow enters in the +direction) and a
    negative sign for upper boundaries (flow enters in the -direction).

    normal_wind (a NormalWind) says which normal directions are accepted.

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
    direction_is_not_checked_here = normal_wind is NormalWind.ANY or callable(v[normal_idx])
    if direction_is_not_checked_here:
        return v
    inward = sign * v[normal_idx]
    if normal_wind is NormalWind.INWARD_OR_ZERO:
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
    """warn_if_particles_cross_the_ghost_layer for every population of every face that draws a
    known plasma (prescribed-hybrid-face and its special case super-magnetofast-hybrid-inflow).
    A velocity or a thermal velocity given as a function is taken where it is largest on the
    face at t = 0. Nothing to check without a fixed time step (adaptive time stepping)."""
    import numpy as np

    if time_step is None:
        return
    for location, bc in boundaries.items():
        if not isinstance(bc, PrescribedHybridFaceBoundary):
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
                boundary_kind=bc.type,
            )


@dataclass
class SuperMagnetofastInflowBoundary(Boundary):
    type = "super-magnetofast-inflow"
    models = frozenset({"MHDModel"})
    # B along the face is imposed (check_inflow_normal_b); a class attribute, not a user key
    fixed_B = True
    density: object
    pressure: object
    velocity: object
    B: object
    location: InitVar[str]
    ndim: InitVar[int]

    def __post_init__(self, location, ndim):
        self.density = _normalize_inflow_scalar(
            location, "density", self.density, ndim, positive=True
        )
        self.pressure = _normalize_inflow_scalar(
            location, "pressure", self.pressure, ndim, positive=True
        )
        self.velocity = _normalize_inflow_velocity(location, self.velocity, ndim)
        self.B = _normalize_inflow_vector(location, "B", self.B, ndim)

    def populate_dict(self, dp, bc_path, ndim):
        super().populate_dict(dp, bc_path, ndim)
        dp.add_double(f"{bc_path}/density", self.density)
        dp.add_double(f"{bc_path}/pressure", self.pressure)
        _add_inflow_vector(dp, bc_path, "velocity", self.velocity)
        _add_inflow_vector(dp, bc_path, "B", self.B)


def check_function_winds_enter(boundaries, cells, dl):
    """The direction rule of _normalize_inflow_velocity for the normal velocities given as
    functions (a number is checked when the face is declared): read at the cell centres of the
    face at t = 0, they must not point out of the box where the face type forbids it. Later
    times are the user's to keep right. Raises ValueError."""
    import numpy as np

    for location, bc in boundaries.items():
        if not isinstance(bc, PrescribedHybridFaceBoundary):
            continue
        if bc.normal_wind is NormalWind.ANY:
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


def _normalize_inflow_population(location, name, pop, face_velocity, ndim, normal_wind):
    """Return the wind of one population as a dict {density, velocity, vth}.

    'density' and 'vth' are required. 'velocity' is the population's own velocity, whose normal
    direction must be one normal_wind accepts; without it, the population moves with the face
    velocity (PrescribedHybridFaceBoundary checks that one of the two is given).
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
            location, velocity, ndim, normal_wind, may_be_a_function=True
        ),
        "vth": _normalize_thermal_velocity(location, pop["vth"], ndim),
    }


@dataclass(kw_only=True)
class PrescribedHybridFaceBoundary(Boundary):
    """A hybrid face where a known plasma is drawn beyond the face, with B and E each either
    imposed or free.

    'populations' gives the plasma of each population drawn at the face, for example
    {"protons": {"density": 1.0, "vth": [...]}, "alpha": {...}}. Each one takes a 'density' and
    a 'vth'. Particles of these populations are drawn beyond the face; those that cross it enter
    the domain. Populations that are not listed are not drawn: for them the face is open, their
    particles leave freely.

    The velocity of the plasma is given in ONE of two ways, never both, never a mix:
      - the face 'velocity': every population moves at it;
      - a 'velocity' for every population, and no face 'velocity'.
    Its normal component may point in any direction (normal_wind).

    The plasma may vary along the face and in time: a 'density', and each component of a
    'velocity', of a 'vth' and of 'B', is a number or a function of the coordinates, optionally
    followed by the time: f(x, y) or f(x, y, t) in 2D, called with arrays. The particles of a
    ghost cell are drawn from the plasma at the centre of that cell at the time of the draw;
    B and E = -V_q x B are imposed node by node, at the time of each fill. The functions are
    read beyond the face (x < 0 at 'xlower'): a pattern carried by the wind is f(x - V t, y).
    They must describe a plasma the face can impose: nothing checks that B and E are those of
    a solution (a normal B that changes in time must agree with the E along the face).
    The density of a population may vanish on a part of the face (nothing is drawn there), but
    with fixed_E the charge density of the wind must stay positive everywhere on the face:
    E = -V_q x B has no meaning without a plasma, and the run stops.

    Fields, chosen by two flags (default False):

        fixed_B   True: B along the face set to 'B' (div B = 0 gives the normal one)
                  False: zero gradient, as an open face
        fixed_E   True: E = -V_q x B, with V_q = sum q n V / sum q n the charge-weighted
                  velocity of the listed populations (computed in C++, where the charges are
                  known): the electron velocity of Ohm's law in a uniform wind
                  False: zero gradient, as an open face

    'B' is required when a flag is True (E = -V_q x B reads it too); with both False it is not
    used and may be left out. Both False: a known plasma through mirror fields. fixed_E only: a
    driven face (E along the face is the drive, B along it floats). Both True:
    super-magnetofast-hybrid-inflow, if the wind enters.

    'ramp_time' (>= 0, default 0 = none): the drive starts smoothly instead of as a step, which
    would launch a fast front. The imposed E and the bulk velocity of the drawn particles are both
    f(t) times their value, f = sin^2(pi t / (2 ramp_time)) up to ramp_time, then 1. B, the
    densities and the thermal velocities are not ramped.
    """

    type = "prescribed-hybrid-face"
    models = frozenset({"HybridModel"})
    normal_wind = NormalWind.ANY
    populations: object
    location: InitVar[str]
    ndim: InitVar[int]
    velocity: object = None  # optional: see the class docstring
    B: object = None  # required when fixed_B or fixed_E
    fixed_B: object = False
    fixed_E: object = False
    ramp_time: object = 0.0  # 0: no ramp

    def __post_init__(self, location, ndim):
        where = f"{self.type} boundary '{location}'"
        for key in ("fixed_B", "fixed_E"):
            if not isinstance(getattr(self, key), bool):
                raise TypeError(
                    f"'{key}' at {where} must be True or False, got {getattr(self, key)!r}"
                )
        self.ramp_time = _checked_number(
            where, "ramp_time", self.ramp_time, ">= 0", lambda t: t >= 0
        )
        if self.velocity is not None:
            self.velocity = _normalize_inflow_velocity(
                location, self.velocity, ndim, self.normal_wind, may_be_a_function=True
            )

        fields_read_the_face_B = self.fixed_B or self.fixed_E
        if self.B is not None:
            self.B = _normalize_inflow_vector(
                location, "B", self.B, ndim, may_be_a_function=True
            )
        elif fields_read_the_face_B:
            raise KeyError(f"{where} requires 'B' when fixed_B or fixed_E is True")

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
            name: _normalize_inflow_population(
                location, name, pop, self.velocity, ndim, self.normal_wind
            )
            for name, pop in self.populations.items()
        }

    def populate_dict(self, dp, bc_path, ndim):
        super().populate_dict(dp, bc_path, ndim)
        if self.B is not None:
            _add_face_vector(dp, bc_path, "B", self.B, ndim)
        dp.add_bool(f"{bc_path}/fixed_B", self.fixed_B)
        dp.add_bool(f"{bc_path}/fixed_E", self.fixed_E)
        dp.add_double(f"{bc_path}/ramp_time", self.ramp_time)
        # one velocity per population: C++ computes the velocity of E from them
        for name, pop in self.populations.items():
            pop_path = f"{bc_path}/populations/{name}"
            _add_face_quantity(dp, f"{pop_path}/density", pop["density"], ndim)
            _add_face_vector(dp, pop_path, "velocity", pop["velocity"], ndim)
            _add_face_vector(dp, pop_path, "vth", pop["vth"], ndim)


@dataclass(kw_only=True)
class SuperMagnetofastHybridInflowBoundary(PrescribedHybridFaceBoundary):
    """Inflow of a drifting Maxwellian plasma into a hybrid simulation: a prescribed-hybrid-face
    with B and E both imposed (not user keys here, nor is ramp_time) and a wind that does not
    leave the box.

    The normal velocity of the wind may be zero: a thermal source, only the thermal motion of
    the particles then carries them in. 'B' is required.

    Super-magnetofast: these are the field conditions of super-magnetofast-inflow (MHD). They
    are right only while the wind is faster than the fast wave. A slower wind piles B up
    against the fixed ghost B and the run blows up. Only the field conditions depend on that;
    the particle inflow does not.
    """

    type = "super-magnetofast-hybrid-inflow"
    normal_wind = NormalWind.INWARD_OR_ZERO
    B: object  # required: both fields read it
    fixed_B: object = field(default=True, init=False)
    fixed_E: object = field(default=True, init=False)
    # the wind is there from the start: no ramp
    ramp_time: object = field(default=0.0, init=False)


@dataclass
class DaughtonOpenBoundary(Boundary):
    """Hybrid open face with the Daughton, Scudder & Karimabadi 2006 injection (Sec. II.A).

    Particles leave freely through the face. New particles come in from a drifting Maxwellian
    fitted to the plasma at the face. The paper's two filters can be switched on, both are off by
    default: 'space_filter' = a 9-point filter centred on the face node, 'time_filter' = a memory
    of tau_R (in 1/Omega_ci, default 1, read only with the time filter). The face node also holds
    the ghost layer drawn from the previous state, so in effect the memory is about 2 tau_R; with
    no time filter about one step of memory is left.

    'populations' names the populations that come in, for example ["protons"]. Populations not
    named only leave.

    Fields: without 'B', B is divergence-free Neumann (zero gradient). With 'B' = [Bx, By, Bz],
    the components of B along the face are set to it (Dirichlet) and the normal one comes from
    div B = 0. E: zero gradient in both cases.
    """

    type = "daughton-open"
    models = frozenset({"HybridModel"})
    populations: object
    location: InitVar[str]
    ndim: InitVar[int]
    space_filter: object = False  # True: box9 on the face node sums
    time_filter: object = False  # True: Eq. 5 with memory tau_R
    tau_R: object = 1.0
    B: object = None  # optional: Dirichlet on the components of B along the face
    # with B: "constant" = ghost B_t = B; "linear" = ghost B_t = 2 B - inside, so B_t = B on the face
    B_extrapolation: object = "constant"

    def __post_init__(self, location, ndim):
        where = f"daughton-open boundary '{location}'"
        if isinstance(self.populations, str) or not isinstance(
            self.populations, (list, tuple)
        ):
            raise TypeError(
                f"'populations' at {where} must be a list of population names, "
                f"got {self.populations!r}"
            )
        if not self.populations:
            raise ValueError(f"'populations' at {where} must name at least one population")
        for name in self.populations:
            if not isinstance(name, str):
                raise TypeError(f"population names at {where} must be strings, got {name!r}")
        if len(set(self.populations)) != len(self.populations):
            raise ValueError(f"'populations' at {where} names a population twice: {self.populations!r}")
        self.populations = list(self.populations)

        tau_R = self.tau_R
        if (
            isinstance(tau_R, bool)
            or not isinstance(tau_R, numbers.Real)
            or not math.isfinite(tau_R)
            or tau_R < 0
        ):
            raise ValueError(
                f"'tau_R' at {where} must be a finite number >= 0 (in 1/Omega_ci), got {tau_R!r}"
            )
        self.tau_R = float(tau_R)

        for key in ("space_filter", "time_filter"):
            if not isinstance(getattr(self, key), bool):
                raise TypeError(f"'{key}' at {where} must be True or False, got {getattr(self, key)!r}")

        if self.B is not None:
            self.B = _normalize_daughton_vector(location, "B", self.B)
        if self.B_extrapolation not in ("constant", "linear"):
            raise ValueError(
                f"'B_extrapolation' at {where} must be 'constant' or 'linear', got {self.B_extrapolation!r}"
            )
        if self.B is None and self.B_extrapolation != "constant":
            raise ValueError(f"'B_extrapolation' at {where} needs 'B'")

    def populate_dict(self, dp, bc_path, ndim):
        super().populate_dict(dp, bc_path, ndim)
        dp.add_vector_string(f"{bc_path}/populations", self.populations)
        dp.add_double(f"{bc_path}/tau_R", self.tau_R)
        dp.add_bool(f"{bc_path}/space_filter", self.space_filter)
        dp.add_bool(f"{bc_path}/time_filter", self.time_filter)
        if self.B is not None:
            _add_inflow_vector(dp, bc_path, "B", self.B)
            dp.add_string(f"{bc_path}/B_extrapolation", self.B_extrapolation)


def _normalize_daughton_scalar(location, key, val):
    """A finite float of a daughton-open face (a bool is refused, it is not a number here)."""
    if isinstance(val, bool) or not isinstance(val, numbers.Real) or not math.isfinite(val):
        raise ValueError(
            f"'{key}' at daughton-open boundary '{location}' must be a finite number, got {val!r}"
        )
    return float(val)


def _normalize_daughton_vector(location, key, vec):
    """A 3-vector of finite floats of a daughton-open face."""
    try:
        comps = list(vec)
    except TypeError:
        raise TypeError(
            f"'{key}' at daughton-open boundary '{location}' must be a 3-vector, got {vec!r}"
        )
    if len(comps) != 3:
        raise ValueError(
            f"'{key}' at daughton-open boundary '{location}' must be a 3-vector, "
            f"got {len(comps)} components"
        )
    return tuple(_normalize_daughton_scalar(location, f"{key}[{i}]", c) for i, c in enumerate(comps))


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
        # the user keys: a field the type sets itself (init=False) is not one
        user_fields = [f for f in fields(ctor) if f.init]
        expected = [f.name for f in user_fields]

        unexpected = [key for key in params if key not in expected]
        if unexpected:
            raise ValueError(
                f"Boundary type '{boundary_type}' at '{location}' does not take "
                f"{unexpected}; expected keys: {expected}"
            )
        required = [f.name for f in user_fields if f.default is MISSING]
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

        # e.g. the damping layer (Ohm's law) and the ghost state of an open face
        hybrid_only = resolved[location].hybrid_only_keys_given()
        if hybrid_only and "HybridModel" not in model_options:
            raise ValueError(
                f"{hybrid_only} at '{location}' only supported by the HybridModel; "
                f"got model_options={model_options}"
            )

    return periodicities, resolved


def check_inflow_normal_b(sim, b_functions, rtol=1e-6):
    """On every face that reads its 'B' (super-magnetofast-inflow,
    super-magnetofast-hybrid-inflow, prescribed-hybrid-face with fixed_B or fixed_E), the
    initial normal magnetic field must equal the normal component of the boundary B, at every
    cell centre of the face. The face keeps the normal B of the initial state (its ghosts are
    filled divergence-free): with fixed_B, a different B_n in the inflow would be a jump of B_n,
    so div B != 0; with fixed_E, E = -V x B would be the field of another B_n than the box's.

    b_functions: the initial (bx, by, bz) functions of the model. Raises ValueError.
    """
    import numpy as np

    for location, bc in sim.domain_boundaries.items():
        reads_its_B = getattr(bc, "fixed_B", False) or getattr(bc, "fixed_E", False)
        if not reads_its_B:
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
        if not isinstance(bc, (PrescribedHybridFaceBoundary, DaughtonOpenBoundary)):
            continue
        for name in bc.populations:
            if name not in model_populations:
                raise ValueError(
                    f"{location} {bc.type} lists population '{name}', "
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


def damping_layers(sim):
    """The damping layers of the faces, as Ohm reads them: per layer the direction (0, 1, 2),
    the side, the position of the face, the thickness (lengths: the AMR index 0 of the domain is
    at 0, as in GridLayout::fieldNodeCoordinates), eta_max, nu_max."""
    layers = []
    for location, bc in (sim.domain_boundaries or {}).items():
        layer = getattr(bc, "damping_layer", None)
        if layer is None:
            continue
        d = _BOUNDARY_NORMAL_INDEX[location[0]]
        if layer["thickness"] > sim.cells[d]:
            raise ValueError(
                f"the damping layer at '{location}' is {layer['thickness']} cells thick, but "
                f"the domain has only {sim.cells[d]} cells along {location[0]}"
            )
        lower = location.endswith("lower")
        layers.append(
            {
                "direction": d,
                "lower": lower,
                "face": 0.0 if lower else sim.cells[d] * sim.dl[d],
                "thickness": layer["thickness"] * sim.dl[d],
                "eta_max": layer["eta_max"],
                "nu_max": layer["nu_max"],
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
    for location, bc in (boundaries or {}).items():
        layer = getattr(bc, "damping_layer", None)
        if layer is None:
            continue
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
